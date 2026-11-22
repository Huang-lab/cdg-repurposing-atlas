"""Stage 1: turn UniProt entries and the CTD bulk file into evidence records.

An evidence record is a dict with the keys documented in `new_record`.
The rules (kinds, strength, parser, transport orientation) live in rules.py and vocab.py,
which are pinned in PROTOCOL.md; this module is glue.
"""

from __future__ import annotations

import gzip
import re
from collections import defaultdict

import rules
import vocab as V
from chebi import Chebi
from common import DATA  # v2: copied from the first program; ctd_records takes the family list
from resolver import ChemResolver

_CHARGE = re.compile(r"\(\d*[+-]\)$")


def new_record(acc, kind, chemical, **kw):
    """chemical is a dict from ChemResolver.resolve (or a stub for unresolved names)."""
    rec = {
        "accession": acc,
        "kind": kind,
        "chebi": chemical.get("chebi"),
        "chemical_name": chemical.get("name", ""),
        "family": chemical.get("family"),
        "klass": chemical.get("klass"),
        "subclass": chemical.get("subclass", ""),
        "ubiquitous": chemical.get("ubiquitous", False),
        "ion": chemical.get("ion", False),
        "eco": [],
        "pubmed": [],
        "text": "",
        "exclusive": False,
        "orientation": None,
        "role": "",
        "source_detail": "",
        "polarity": None,
        "alias_class": None,
        "label": chemical.get("label", chemical.get("name", "")),
    }
    rec.update(kw)
    rec["strength"] = rules.eco_strength(rec["eco"])
    rec["eco_label"] = rules.eco_label(rec["eco"])
    return rec


def _evidence(evs):
    codes = sorted({e["evidenceCode"] for e in evs or [] if "evidenceCode" in e})
    pmids = sorted({e["id"] for e in evs or [] if e.get("source") == "PubMed"})
    return codes, pmids


def _stub(name, chebi=None):
    return {
        "chebi": chebi,
        "name": name,
        "family": None,
        "klass": V.CLASS_OTHER,
        "subclass": V.SUB_UNCLASSIFIED,
        "ubiquitous": False,
        "ion": False,
        "label": name,
    }


def _plain_name(name: str) -> str:
    return _CHARGE.sub("", name).strip().lower()


def _loose_name(name: str) -> str:
    """Plain name without single-letter stereo descriptors (CDP-L-ribitol and CDP-ribitol match)."""
    return re.sub(r"-[ld]-", "-", _plain_name(name))


def _name_to_chebi(term: str, participant_ids: list[str], chebi: Chebi) -> str | None:
    """Map a substance name from a reaction string to a ChEBI id of that reaction."""
    if term in V.ION_SYMBOLS:
        return V.ION_SYMBOLS[term]
    if term in V.NAME_ALIASES:
        return V.NAME_ALIASES[term]
    t = term.lower()
    for pid in participant_ids:
        nm = chebi.name.get(chebi.canonical(pid), "")
        if _plain_name(nm) == t:
            return chebi.canonical(pid)
    lt = _loose_name(term)
    for pid in participant_ids:
        nm = chebi.name.get(chebi.canonical(pid), "")
        if _loose_name(nm) == lt:
            return chebi.canonical(pid)
    return None


def _candidate_key(cid: str, resolver: ChemResolver, chebi: Chebi) -> str | None:
    """Key of the candidate a transported participant can become (family, precursor family or ion id)."""
    chem = resolver.resolve(cid)
    if chem["family"] and chem["group"] in ("trace_metal", "mineral_anion", "vitamin"):
        return chem["family"]
    if chem["ubiquitous"] and chem["ion"]:
        return chem["chebi"]
    return rules.precursor_family(cid, chebi.closure(cid))


def cofactor_records(acc, entry, resolver: ChemResolver) -> list[dict]:
    out = []
    for ci, c in enumerate(entry.get("comments", [])):
        if c["commentType"] != "COFACTOR":
            continue
        cfs = c.get("cofactors", [])
        note = ""
        if c.get("note"):
            note = " ".join(t.get("value", "") for t in c["note"].get("texts", []))
        for cf in cfs:
            cid = (cf.get("cofactorCrossReference") or {}).get("id")
            chem = resolver.resolve(cid) if cid else _stub(cf["name"])
            if cid:
                chem = dict(chem)
                chem["name"] = cf["name"]
            codes, pmids = _evidence(cf.get("evidences"))
            out.append(
                new_record(
                    acc,
                    rules.KIND_COFACTOR,
                    chem,
                    eco=codes,
                    pubmed=pmids,
                    text=note,
                    exclusive=len(cfs) == 1,
                    role="cofactor",
                    source_detail=f"COFACTOR comment {ci}; {len(cfs)} cofactor(s) listed",
                )
            )
    return out


def binding_records(acc, entry, resolver: ChemResolver) -> list[dict]:
    out = []
    for f in entry.get("features", []):
        if f["type"] != "Binding site":
            continue
        lig = f.get("ligand") or {}
        cid = (lig.get("id") or "").replace("ChEBI:", "")
        if not cid:
            continue
        chem = resolver.resolve(cid)
        note = (lig.get("note") or "").lower()
        is_cofactor_class = (
            chem["klass"] in (V.CLASS_VITAMIN, V.CLASS_TRACE_METAL) or chem["subclass"] == V.SUB_OTHER_COFACTOR
        )
        if not (
            is_cofactor_class
            or chem["ubiquitous"]
            or chem["subclass"] in (V.SUB_NON_NUTRIENT_METAL, V.SUB_GENERIC_METAL)
        ):
            continue  # substrate-like ligand: not a cofactor
        codes, pmids = _evidence(f.get("evidences"))
        loc = f.get("location", {})
        pos = f"{loc.get('start', {}).get('value')}"
        if "inhibitor" in note:
            kind, role = rules.KIND_INHIBITOR, "binding_site_inhibitor"
        else:
            kind, role = (
                rules.KIND_BINDING,
                "structural" if "structural" in note else ("catalytic" if "catalytic" in note else "bound"),
            )
        out.append(
            new_record(
                acc,
                kind,
                chem,
                eco=codes,
                pubmed=pmids,
                text=f"binding site at {pos}" + (f" (note: {note})" if note else ""),
                role=role,
                source_detail=f"binding site {pos}",
            )
        )
    return out


def reaction_records(acc, entry, resolver: ChemResolver, chebi: Chebi) -> tuple[list[dict], dict]:
    """Co-substrate cofactor records and transported-substance records for one entry.

    Returns (records, info) where info has `transporter` (bool) and `orientations`.
    """
    records: list[dict] = []
    # transported[chebi] = dict(orients, eco, pubmed, names, n_substances_in_reactions)
    transported: dict[str, dict] = {}
    n_transport = 0
    cos: dict[str, dict] = {}
    for c in entry.get("comments", []):
        if c["commentType"] != "CATALYTIC ACTIVITY":
            continue
        r = c["reaction"]
        name = r["name"]
        codes, pmids = _evidence(r.get("evidences"))
        ids = [x["id"] for x in r.get("reactionCrossReferences", []) if x["database"] == "ChEBI"]
        rhea = [
            x["id"]
            for x in r.get("reactionCrossReferences", [])
            if x["database"] == "Rhea" and x["id"].startswith("RHEA:")
        ]
        orient = rules.parse_transport(name)
        if orient:
            n_transport += 1
            resolved_terms = {term: _name_to_chebi(term, ids, chebi) for term in orient}
            keys_in_reaction = {_candidate_key(cid, resolver, chebi) for cid in resolved_terms.values() if cid}
            keys_in_reaction.discard(None)
            for term, o in orient.items():
                cid = resolved_terms[term]
                if cid is None:
                    continue
                d = transported.setdefault(
                    cid,
                    {"orients": [], "eco": set(), "pubmed": set(), "names": set(), "rhea": set(), "exclusive": False},
                )
                d["orients"].append(o)
                d["eco"].update(codes)
                d["pubmed"].update(pmids)
                d["names"].add(term)
                d["rhea"].update(rhea)
                if _candidate_key(cid, resolver, chebi) and len(keys_in_reaction) == 1:
                    d["exclusive"] = True
        else:
            for pid in ids:
                chem = resolver.resolve(pid)
                if chem["klass"] == V.CLASS_VITAMIN or chem["subclass"] == V.SUB_OTHER_COFACTOR:
                    d = cos.setdefault(
                        chem["family"] or chem["chebi"], {"chem": chem, "eco": set(), "pubmed": set(), "rhea": set()}
                    )
                    d["eco"].update(codes)
                    d["pubmed"].update(pmids)
                    d["rhea"].update(rhea)
    for d in cos.values():
        records.append(
            new_record(
                acc,
                rules.KIND_COSUBSTRATE,
                d["chem"],
                eco=sorted(d["eco"]),
                pubmed=sorted(d["pubmed"]),
                role="co-substrate",
                text="participant of " + ", ".join(sorted(d["rhea"])[:4]),
                source_detail="catalytic reaction participant",
            )
        )
    orientations = {}
    for cid, d in transported.items():
        orient = rules.merge_orientations(d["orients"])
        chem = resolver.resolve(cid)
        orientations[cid] = orient
        base = dict(
            eco=sorted(d["eco"]),
            pubmed=sorted(d["pubmed"]),
            orientation=orient,
            text="transport reaction(s) " + ", ".join(sorted(d["rhea"])[:4]) + f"; written as {sorted(d['names'])}",
            source_detail="transport reaction",
        )
        counter = cid in V.COUNTER_SUBSTRATE_NUCLEOTIDES or any(
            x in V.COUNTER_SUBSTRATE_NUCLEOTIDES for x in chebi.closure(cid)
        )
        if counter:
            continue
        if chem["family"] and chem["group"] in ("trace_metal", "mineral_anion", "vitamin"):
            records.append(
                new_record(acc, rules.KIND_TRANSPORTED, chem, role="transported", exclusive=d["exclusive"], **base)
            )
        elif chem["ubiquitous"] and chem["ion"]:
            records.append(
                new_record(
                    acc,
                    rules.KIND_TRANSPORTED,
                    chem,
                    role="transported_ubiquitous_ion",
                    exclusive=d["exclusive"],
                    **base,
                )
            )
        else:
            fam = rules.precursor_family(cid, chebi.closure(cid))
            if fam:
                f = resolver.fam_by_key[fam]
                pre = {
                    "chebi": f["rep"],
                    "name": chem["name"],
                    "family": fam,
                    "klass": f["klass"],
                    "subclass": f.get("subclass", ""),
                    "ubiquitous": False,
                    "ion": False,
                    "label": f["label"],
                }
                base["text"] = f"precursor of transported {chem['name']} ({cid}); " + base["text"]
                records.append(
                    new_record(
                        acc,
                        rules.KIND_PRECURSOR,
                        pre,
                        role="precursor_of_transported",
                        exclusive=d["exclusive"],
                        **base,
                    )
                )
    info = {"transporter": n_transport > 0, "orientations": orientations, "n_transport_reactions": n_transport}
    return records, info


def activity_records(acc, entry, resolver: ChemResolver) -> tuple[list[dict], list[dict]]:
    """Records from ACTIVITY REGULATION comments, and a review table of every sentence parse."""
    recs: list[dict] = []
    review: list[dict] = []
    for c in entry.get("comments", []):
        if c["commentType"] != "ACTIVITY REGULATION":
            continue
        for t in c.get("texts", []):
            codes, pmids = _evidence(t.get("evidences"))
            parsed = rules.parse_activity_regulation(t["value"])
            if not parsed:
                review.append(
                    {
                        "accession": acc,
                        "sentence": t["value"],
                        "polarity": "",
                        "phrase": "",
                        "resolution": "unparsed",
                        "eco": ";".join(codes),
                    }
                )
            for p in parsed:
                res = rules.resolve_phrase(p["phrase"])
                kind = {
                    "activator": rules.KIND_ACTIVATOR,
                    "inhibitor": rules.KIND_INHIBITOR,
                    "regulator": rules.KIND_REGULATOR,
                }[p["polarity"]]
                chem = None
                alias_class = None
                if res["kind"] == "ion":
                    chem = resolver.resolve(res["chebi"])
                elif res["kind"] == "family":
                    chem = resolver.resolve(res["chebi"])
                elif res["kind"] == "alias":
                    alias_class = res["alias_class"]
                    if alias_class == "ubiquitous":
                        chem = resolver.resolve(res["chebi"])
                    elif alias_class == "non_nutrient_metal":
                        chem = resolver.resolve(res["chebi"])
                    elif alias_class == "chelator":
                        chem = {
                            "chebi": None,
                            "name": p["phrase"],
                            "family": None,
                            "klass": V.CLASS_OTHER,
                            "subclass": V.SUB_CHELATOR,
                            "ubiquitous": False,
                            "ion": False,
                            "label": p["phrase"],
                        }
                    else:  # endogenous or lipid
                        klass = V.CLASS_ALLOSTERIC if kind == rules.KIND_ACTIVATOR else V.CLASS_OTHER
                        chem = {
                            "chebi": res["chebi"],
                            "name": p["phrase"],
                            "family": None,
                            "klass": klass,
                            "subclass": "endogenous_metabolite" if alias_class == "endogenous" else "lipid",
                            "ubiquitous": False,
                            "ion": False,
                            "label": p["phrase"],
                        }
                review.append(
                    {
                        "accession": acc,
                        "sentence": t["value"],
                        "polarity": p["polarity"],
                        "phrase": p["phrase"],
                        "resolution": (res["kind"] + ":" + str(res.get("key"))) if chem else "unresolved",
                        "eco": ";".join(codes),
                    }
                )
                if chem is None:
                    continue
                recs.append(
                    new_record(
                        acc,
                        kind,
                        chem,
                        eco=codes,
                        pubmed=pmids,
                        text=p["sentence"],
                        role=p["polarity"],
                        polarity=p["polarity"],
                        alias_class=alias_class,
                        source_detail="ACTIVITY REGULATION",
                    )
                )
    return recs, review


def uniprot_records(entries: dict, resolver: ChemResolver, chebi: Chebi) -> tuple[list[dict], dict, list[dict]]:
    """All UniProt-derived records, per-accession info, and the activity-regulation review table."""
    records: list[dict] = []
    info: dict[str, dict] = {}
    review: list[dict] = []
    for acc in sorted(entries):
        e = entries[acc]
        records += cofactor_records(acc, e, resolver)
        records += binding_records(acc, e, resolver)
        rr, rinfo = reaction_records(acc, e, resolver, chebi)
        records += rr
        ar, rv = activity_records(acc, e, resolver)
        records += ar
        review += rv
        kws = [k["name"] for k in e.get("keywords", [])]
        info[acc] = {
            **rinfo,
            "geneid": [x["id"] for x in e.get("uniProtKBCrossReferences", []) if x["database"] == "GeneID"],
            "pdb": [x["id"] for x in e.get("uniProtKBCrossReferences", []) if x["database"] == "PDB"],
            "keywords": kws,
            "transport_keywords": [
                k
                for k in kws
                if k
                in (
                    "Sugar transport",
                    "Ion transport",
                    "Antiport",
                    "Symport",
                    "Zinc transport",
                    "Potassium transport",
                    "Sodium transport",
                    "Hydrogen ion transport",
                )
            ],
            "reviewed": e.get("entryType", ""),
            "id": e.get("uniProtkbId", ""),
        }
    return records, info, review


# ---------------------------------------------------------------------------
# CTD
# ---------------------------------------------------------------------------
def load_ctd_chemicals() -> dict[str, dict]:
    chem = {}
    with gzip.open(DATA / "ctd" / "CTD_chemicals.tsv.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            chem[p[1]] = {"name": p[0], "parents": [x for x in p[8].split("|") if x]}
    return chem


def ctd_records(info: dict[str, dict], families: list[dict] | None = None) -> tuple[list[dict], dict]:
    """CTD records (rule 2.5) for the CDG gene ids; also returns coverage counters."""
    gene_to_acc: dict[str, str] = {}
    for acc, i in info.items():
        for g in i["geneid"]:
            gene_to_acc[g] = acc
    chems = load_ctd_chemicals()
    idx = rules.CtdFamilyIndex(families)
    agg: dict[tuple, dict] = defaultdict(lambda: {"pmids": set(), "examples": [], "chem_names": set()})
    counters = defaultdict(int)
    with gzip.open(DATA / "ctd" / "CTD_chem_gene_ixns.tsv.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            counters["rows"] += 1
            if p[4] not in gene_to_acc:
                continue
            rec = rules.ctd_record(p[8], p[9], p[7])
            if rec is None:
                counters["cdg_rows_not_counted"] += 1
                continue
            counters["cdg_rows_counted"] += 1
            cid = "MESH:" + p[1] if not p[1].startswith("MESH:") else p[1]
            parents = chems.get(cid, {}).get("parents", [])
            fam = idx.family(p[0], parents)
            if fam is None:
                continue
            counters["nutrient_rows"] += 1
            key = (gene_to_acc[p[4]], fam, rec["sign"], rec["object"])
            a = agg[key]
            a["pmids"].update(x for x in p[10].split("|") if x)
            a["chem_names"].add(p[0])
            if len(a["examples"]) < 2:
                a["examples"].append(p[8])
    out = []
    for (acc, fam, sign, obj), a in sorted(agg.items()):
        out.append(
            {
                "accession": acc,
                "family": fam,
                "sign": sign,
                "object": obj,
                "pmids": sorted(a["pmids"]),
                "chem_names": sorted(a["chem_names"]),
                "examples": a["examples"],
            }
        )
    return out, dict(counters)


def ctd_to_records(ctd_rows: list[dict], resolver: ChemResolver) -> list[dict]:
    recs = []
    for r in ctd_rows:
        f = resolver.fam_by_key[r["family"]]
        chem = {
            "chebi": f["rep"],
            "name": f["label"],
            "family": f["key"],
            "klass": f["klass"],
            "subclass": f.get("subclass", ""),
            "ubiquitous": False,
            "ion": False,
            "label": f["label"],
        }
        kind = rules.KIND_CTD_UP if r["sign"] > 0 else rules.KIND_CTD_DOWN
        recs.append(
            new_record(
                r["accession"],
                kind,
                chem,
                eco=[],
                pubmed=r["pmids"],
                text=f"CTD human, direct: {', '.join(r['chem_names'])} {'increases' if r['sign'] > 0 else 'decreases'} {r['object']}; e.g. {r['examples'][0]}",
                role=f"ctd_{r['object']}",
                source_detail="CTD",
            )
        )
    return recs
