"""Stage 1 of the v2 cofactor sweep: evidence layers for every gene of the universe.

Usage:
    .venv/bin/python -I code/layers.py variants      # disease missense per accession -> build/variants.json, build/structure_targets.txt
    .venv/bin/python -I code/layers.py all           # every layer -> results/stage1/

No truth file is read here.
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import extract  # noqa: E402
import rules  # noqa: E402
import vocab as V  # noqa: E402
import vocab_v2 as V2  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import BUILD, DATA, RESULTS, write_csv  # noqa: E402
from resolver import ChemResolver  # noqa: E402
from variants import merge_variants, read_clinvar, read_humsavar  # noqa: E402

OUT = RESULTS / "stage1"
WINDOW = 3  # residues on either side of a binding residue
CUTOFF_3D = 6.0  # angstrom, minimum heavy-atom distance to a binding residue
COFACTOR_GROUPS = ("vitamin", "trace_metal", "other_cofactor")


# ---------------------------------------------------------------------------
# loading
# ---------------------------------------------------------------------------
def load_universe() -> list[dict]:
    with open(BUILD / "universe.csv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_entries() -> tuple[dict[str, dict], dict[str, str]]:
    """primary accession -> entry, and requested accession -> primary accession."""
    c = json.loads((DATA / "uniprot" / "entries.json").read_text(encoding="utf-8"))
    entries = {}
    req_to_primary = {}
    wanted = {r["accession"] for r in load_universe()}
    for req, e in c["entries"].items():
        if req not in wanted:
            continue  # cached for an earlier (interim) universe
        entries[e["primaryAccession"]] = e
        req_to_primary[req] = e["primaryAccession"]
    return entries, req_to_primary


def acc_to_genes(universe, req_to_primary) -> dict[str, list[str]]:
    out: dict[str, list[str]] = defaultdict(list)
    for r in universe:
        p = req_to_primary.get(r["accession"])
        if p:
            out[p].append(r["gene"])
    return out


def seen_chebi_ids(entries: dict[str, dict]) -> set[str]:
    ids = set()
    for e in entries.values():
        for c in e.get("comments", []):
            if c["commentType"] == "COFACTOR":
                for cf in c.get("cofactors", []):
                    x = (cf.get("cofactorCrossReference") or {}).get("id")
                    if x:
                        ids.add(x)
            if c["commentType"] == "CATALYTIC ACTIVITY":
                for x in c["reaction"].get("reactionCrossReferences", []):
                    if x["database"] == "ChEBI":
                        ids.add(x["id"])
        for f in e.get("features", []):
            lig = f.get("ligand") or {}
            if lig.get("id"):
                ids.add(lig["id"].replace("ChEBI:", ""))
    return ids


# ---------------------------------------------------------------------------
# reaction sides
# ---------------------------------------------------------------------------
_STOICH = re.compile(r"^(?:\d+|n|\d+n|\(n\+\d\)|\(n-\d\))\s+")


def split_terms(side: str) -> list[str]:
    return [_STOICH.sub("", t.strip()) for t in side.split(" + ") if t.strip()]


_ZW = re.compile(r"\s+zwitterion$|\(\d*[+-]\)$|\s+residue$")


def _names_of(cid: str, chebi: Chebi) -> set[str]:
    """Plain lower-case names of a ChEBI id and of its conjugate acid, base, tautomer and enantiomer forms."""
    out = set()
    for x in chebi.closure(cid):
        nm = chebi.name.get(x, "")
        if nm:
            p = _ZW.sub("", nm.strip()).strip().lower()
            out.add(p)
            out.add(re.sub(r"-[ld]-", "-", p))
    for full, abbr in V2.NAME_ABBREVIATIONS.items():
        if full in out:
            out.add(abbr)
    return out


_RHEA: dict[str, tuple[list[str], list[str]]] = {}


def load_rhea() -> dict[str, tuple[list[str], list[str]]]:
    """Rhea id -> (left ChEBI ids, right ChEBI ids) from rhea-reactions.txt.gz (equation order)."""
    if _RHEA:
        return _RHEA
    cur = None
    with gzip.open(DATA / "rhea" / "rhea-reactions.txt.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ENTRY"):
                cur = line.split()[1]
            elif line.startswith("EQUATION") and cur:
                eq = line[len("EQUATION") :].strip()
                parts = re.split(r" (?:=|<=>|=>|<=) ", eq)
                if len(parts) != 2:
                    continue
                side = [re.findall(r"CHEBI:\d+", p) for p in parts]
                comp = ["RHEA-COMP:" in p or "POLYMER:" in p or "GENERIC:" in p for p in parts]
                _RHEA[cur] = (side[0], side[1], comp[0], comp[1])
    return _RHEA


def reaction_sides(reaction: dict, chebi: Chebi) -> dict | None:
    """Left and right ChEBI ids of a UniProt catalytic-activity reaction, from the Rhea equation.

    UniProt lists a reaction's ChEBI ids sorted by number, so the sides come from the Rhea master
    equation (same left-to-right orientation as the UniProt reaction name).
    Reactions without a Rhea id fall back to name matching (reaction_sides_by_name).
    """
    if rules.parse_transport(reaction["name"]):
        return None
    rhea = [x["id"] for x in reaction.get("reactionCrossReferences", []) if x["database"] == "Rhea"]
    rh = load_rhea()
    for rid in rhea:
        if rid in rh:
            left, right, lcomp, rcomp = rh[rid]
            return {
                "left": [chebi.canonical(x) for x in left],
                "right": [chebi.canonical(x) for x in right],
                "left_macromolecule": lcomp,
                "right_macromolecule": rcomp,
                "how": "rhea",
                "n_terms": len(left) + len(right),
                "n_unmatched": 0,
            }
    return reaction_sides_by_name(reaction, chebi)


def reaction_sides_by_name(reaction: dict, chebi: Chebi) -> dict | None:
    """Left and right ChEBI ids of a UniProt catalytic-activity reaction.

    UniProt lists the reaction's ChEBI ids sorted by number, not in equation order, so each term of the
    equation is matched by name: first the fixed symbols and aliases of the first program, then the
    names of the participant's ChEBI closure (conjugate acid or base, tautomer, enantiomer), without
    charge and zwitterion suffixes and stereo letters.
    A single remaining term and a single remaining id are paired by elimination.
    Unmatched terms are dropped and counted.
    Returns None for transport reactions and reactions that cannot be split.
    """
    name = reaction["name"]
    if rules.parse_transport(name):
        return None
    parts = name.split(" = ")
    if len(parts) != 2:
        return None
    left, right = split_terms(parts[0]), split_terms(parts[1])
    ids = [chebi.canonical(x["id"]) for x in reaction.get("reactionCrossReferences", []) if x["database"] == "ChEBI"]
    terms = left + right
    names = {cid: _names_of(cid, chebi) for cid in ids}
    mapped: list[str | None] = []
    for t in terms:
        m = None
        if t in V.ION_SYMBOLS or t in V.NAME_ALIASES:
            m = extract._name_to_chebi(t, ids, chebi)
        if m is None:
            tl = _ZW.sub("", t).strip().lower()
            tl2 = re.sub(r"-[ld]-", "-", tl)
            hits = [cid for cid in ids if tl in names[cid] or tl2 in names[cid]]
            if len(hits) == 1:
                m = hits[0]
        mapped.append(m)
    used = {m for m in mapped if m}
    free_ids = [cid for cid in ids if cid not in used]
    free_terms = [i for i, m in enumerate(mapped) if m is None]
    how = "name"
    if len(free_terms) == 1 and len(free_ids) == 1:
        mapped[free_terms[0]] = free_ids[0]
        how = "name+elimination"
    elif free_terms:
        how = "partial"
    lids = [m for m in mapped[: len(left)] if m]
    rids = [m for m in mapped[len(left) :] if m]
    # an id on both sides by name is a catalytic participant (for example a cofactor regenerated): keep both
    return {"left": lids, "right": rids, "how": how, "n_terms": len(terms), "n_unmatched": len([m for m in mapped if m is None])}


def physiological_direction(comment: dict) -> str:
    dirs = {p.get("directionType") for p in comment.get("physiologicalReactions", [])}
    if dirs == {"left-to-right"}:
        return "left-to-right"
    if dirs == {"right-to-left"}:
        return "right-to-left"
    if dirs == {"left-to-right", "right-to-left"}:
        return "both"
    return "as_written"


def reaction_participants(acc: str, entry: dict, chebi: Chebi) -> tuple[list[dict], Counter]:
    """One row per (reaction, participant) with side relative to the physiological direction."""
    rows = []
    stats: Counter = Counter()
    for c in entry.get("comments", []):
        if c["commentType"] != "CATALYTIC ACTIVITY":
            continue
        r = c["reaction"]
        sides = reaction_sides(r, chebi)
        if sides is None:
            stats["transport_or_unsplit"] += 1
            continue
        stats["map_" + sides["how"]] += 1
        d = physiological_direction(c)
        codes, pmids = extract._evidence(r.get("evidences"))
        rhea = [x["id"] for x in r.get("reactionCrossReferences", []) if x["database"] == "Rhea"]
        if d == "right-to-left":
            subs, prods = sides["right"], sides["left"]
            prod_macro = sides.get("left_macromolecule", False)
        else:
            subs, prods = sides["left"], sides["right"]
            prod_macro = sides.get("right_macromolecule", False)
        # a product-side residue (for example N6-biotinyl-L-lysine residue) also marks a macromolecule
        prod_macro = prod_macro or any(chebi.name.get(chebi.canonical(x), "").endswith("residue") for x in prods)
        for side, ids in (("substrate", subs), ("product", prods)):
            for cid in ids:
                rows.append(
                    {
                        "accession": acc,
                        "chebi": chebi.canonical(cid),
                        # as_written (no physiological direction in UniProt) keeps the written orientation;
                        # direction_basis tells the scorer that it is unverified
                        "side": side if d != "both" else "both",
                        "direction_basis": d,
                        "rhea": ";".join(rhea),
                        "strength": rules.eco_strength(codes),
                        "pubmed": ";".join(pmids[:8]),
                        "reaction": r["name"][:300],
                        "product_side_macromolecule": "yes" if prod_macro else "no",
                    }
                )
    return rows, stats


# ---------------------------------------------------------------------------
# layer (b): cofactor pathway
# ---------------------------------------------------------------------------
def pathway_records(acc: str, entry: dict, part_rows: list[dict], v1_records: list[dict], resolver) -> list[dict]:
    out = []
    pats = [(re.compile(p, re.I), ks) for p, ks in V2.PATHWAY_PATTERNS]
    excl = [re.compile(p, re.I) for p in V2.PATHWAY_EXCLUDE]
    for c in entry.get("comments", []):
        if c["commentType"] != "PATHWAY":
            continue
        for t in c.get("texts", []):
            txt = t["value"]
            if not txt.startswith(V2.PATHWAY_PREFIXES) or any(x.search(txt) for x in excl):
                continue
            codes, pmids = extract._evidence(t.get("evidences"))
            for rx, keys in pats:
                if rx.search(txt):
                    for k in keys:
                        out.append(_prec(acc, k, "pathway_comment", txt, codes, pmids))
                    break
    for kw in entry.get("keywords", []):
        for k in V2.KEYWORD_PATHWAY.get(kw["name"], []):
            out.append(_prec(acc, k, "pathway_keyword", "keyword " + kw["name"], [], []))
    # Reaction rules, in the physiological direction (rule V2-3b):
    # - synthesis_or_release: a member of a cofactor family is a product and no member of that family is
    #   a substrate. A product released from a carrier-loaded substrate (CoA from an acyl-CoA, glutathione
    #   from an S-substituted glutathione) is cofactor use, not synthesis, and is skipped: a product is
    #   skipped when one of its names occurs inside the name of a substrate of the same reaction.
    # - activation: a family member is on both sides, the product-side ids differ from the substrate-side
    #   ids, and a nucleoside triphosphate is a substrate (thiamine to TPP, FMN to FAD, cob(I)alamin to
    #   adenosylcobalamin, NAD to NADP).
    # - attachment: a family member is a substrate, no member of the family is a product, the product
    #   side has a macromolecule, and a product name shows the attached cofactor (vocab_v2.ATTACHABLE:
    #   biotin, lipoate, heme, phosphopantetheine). Methyl or acyl transfer from SAM or CoA is not attachment.
    chebi = resolver.chebi
    rx: dict[str, dict] = {}
    for r in part_rows:
        d = rx.setdefault(r["reaction"], {"substrate": [], "product": [], "both": [], "meta": r})
        d[r["side"]].append(r["chebi"])
    for rxn, d in rx.items():
        m = d["meta"]
        pm = m["pubmed"].split(";") if m["pubmed"] else []
        sub_names = [n for x in d["substrate"] for n in sorted(_names_of(x, chebi))]
        sf: dict[str, set] = defaultdict(set)
        pf: dict[str, set] = defaultdict(set)
        for x in d["substrate"]:
            f = _cof_family(x, resolver)
            if f:
                sf[f].add(x)
        for x in d["product"]:
            f = _cof_family(x, resolver)
            if f and not _carrier_release(x, sub_names, chebi):
                pf[f].add(x)
        both_f = {_cof_family(x, resolver) for x in d["both"]} - {None}
        ntp = any(chebi.canonical(x) in V2.NTP_IDS for x in d["substrate"])
        tag = "" if m["direction_basis"] != "as_written" else "_as_written"
        for f in sorted(set(pf) - set(sf) - both_f):
            out.append(_prec(acc, f, "reaction_synthesis_or_release" + tag, rxn, [], pm, strength=m["strength"]))
        for f in sorted(set(pf) & set(sf)):
            if ntp and not pf[f] <= sf[f]:
                out.append(_prec(acc, f, "reaction_activation" + tag, rxn, [], pm, strength=m["strength"]))
        if m.get("product_side_macromolecule") == "yes":
            prod_names = " ".join(n for x in d["product"] for n in sorted(_names_of(x, chebi)))
            for f in sorted(set(sf) - set(pf)):
                rxp = V2.ATTACHABLE.get(f)
                if rxp is not None and re.search(rxp, prod_names):
                    out.append(_prec(acc, f, "reaction_attachment" + tag, rxn, [], pm, strength=m["strength"]))
    # transport of a cofactor family member (any cofactor group, read from the transport reactions)
    for c in entry.get("comments", []):
        if c["commentType"] != "CATALYTIC ACTIVITY":
            continue
        r = c["reaction"]
        if not rules.parse_transport(r["name"]):
            continue
        codes, pmids = extract._evidence(r.get("evidences"))
        fams = set()
        for x in r.get("reactionCrossReferences", []):
            if x["database"] == "ChEBI":
                f = _cof_family(x["id"], resolver)
                if f:
                    fams.add(f)
        for f in sorted(fams):
            out.append(_prec(acc, f, "transport", r["name"][:200], codes, pmids))
    # function text: uptake, transport, delivery or processing of a named cofactor (no reaction needed)
    fun = " ".join(t["value"] for c in entry.get("comments", []) if c["commentType"] == "FUNCTION" for t in c.get("texts", []))
    for sent in re.split(r"(?<=[.;])\s+", fun):
        if not V2.FUNCTION_ACTION.search(sent):
            continue
        for rxp, keys in V2.FUNCTION_COFACTOR:
            if re.search(rxp, sent, re.I):
                for k in keys:
                    out.append(_prec(acc, k, "function_text", sent[:300], [], []))
    # secondary links (heme -> iron, molybdopterin -> molybdenum, cobalamin -> cobalt)
    extra = []
    for r in out:
        for k2 in V2.SECONDARY_LINKS.get(r["family"], []):
            e = dict(r)
            e["family"] = k2
            e["route"] = r["route"] + "_secondary_link"
            extra.append(e)
    return out + extra


def _cof_family(cid: str, resolver) -> str | None:
    f = resolver.family_of(cid)
    if f is None or resolver.fam_by_key[f]["group"] not in COFACTOR_GROUPS:
        return None
    return f


def _carrier_release(product: str, substrate_names: list[str], chebi: Chebi) -> bool:
    """True if a plain name of the product (at least 3 characters) is a proper part of a substrate name."""
    for pn in _names_of(product, chebi):
        if len(pn) < 3:
            continue
        for sn in substrate_names:
            if pn != sn and pn in sn:
                return True
    return False


def _prec(acc, fam, route, text, codes, pmids, strength=None):
    return {
        "accession": acc,
        "family": fam,
        "route": route,
        "strength": strength or rules.eco_strength(codes),
        "pubmed": ";".join(sorted(p for p in pmids if p)[:8]),
        "text": text[:300],
    }


def keyword_cofactor_records(acc: str, entry: dict) -> list[dict]:
    out = []
    for kw in entry.get("keywords", []):
        for k in V2.KEYWORD_COFACTOR.get(kw["name"], []):
            out.append({"accession": acc, "family": k, "keyword": kw["name"]})
    return out


# ---------------------------------------------------------------------------
# layer (a): Km-mutant likelihood
# ---------------------------------------------------------------------------
def binding_sites(entry: dict, resolver) -> dict[str, dict]:
    """family -> {'residues': set, 'ligands': set} for cofactor-class binding-site ligands."""
    out: dict[str, dict] = {}
    for f in entry.get("features", []):
        if f["type"] != "Binding site":
            continue
        lig = f.get("ligand") or {}
        cid = (lig.get("id") or "").replace("ChEBI:", "")
        if not cid:
            continue
        fam = resolver.family_of(cid)
        if fam is None or resolver.fam_by_key[fam]["group"] not in COFACTOR_GROUPS:
            continue
        loc = f.get("location", {})
        s, e = loc.get("start", {}).get("value"), loc.get("end", {}).get("value")
        if s is None or e is None:
            continue
        d = out.setdefault(fam, {"residues": set(), "ligands": set()})
        d["residues"].update(range(int(s), int(e) + 1))
        d["ligands"].add(lig.get("name", cid))
    return out


def binom_sf(k: int, n: int, p: float) -> float:
    """P(X >= k) for X ~ Binomial(n, p)."""
    if k <= 0:
        return 1.0
    if p <= 0:
        return 0.0
    if p >= 1:
        return 1.0
    return min(1.0, sum(math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k, n + 1)))


def model_matches_sequence(model: dict, seq: str) -> bool:
    """True if the model covers the UniProt sequence with the same residue at every position."""
    from variants import AA3

    if len(model) != len(seq):
        return False
    return all(AA3.get(model[i]["aa3"].capitalize()) == seq[i - 1] for i in model if i <= len(seq))


def km_rows(acc: str, entry: dict, variants: list[dict], resolver, model_path) -> list[dict]:
    from structure import read_model, residues_near_site

    sites = binding_sites(entry, resolver)
    if not sites:
        return []
    length = entry.get("sequence", {}).get("length") or len(entry.get("sequence", {}).get("value", ""))
    model = read_model(model_path) if model_path and model_path.exists() else None
    if model is not None and not model_matches_sequence(model, entry.get("sequence", {}).get("value", "")):
        model = None  # the AlphaFold model was built on a different sequence version
    rows = []
    positions = [v["pos"] for v in variants]
    for fam, d in sorted(sites.items()):
        site = d["residues"]
        win = {i for s in site for i in range(s - WINDOW, s + WINDOW + 1) if 1 <= i <= length}
        n = len(positions)
        k_win = sum(1 for p in positions if p in win)
        exp_win = len(win) / length if length else float("nan")
        row = {
            "accession": acc,
            "family": fam,
            "ligands": ";".join(sorted(d["ligands"])),
            "n_site_residues": len(site),
            "protein_length": length,
            "n_disease_missense": n,
            "n_in_window": k_win,
            "frac_in_window": round(k_win / n, 4) if n else "",
            "expected_frac_window": round(exp_win, 4),
            "p_window": f"{binom_sf(k_win, n, exp_win):.3g}" if n else "",
            "structure": "",
            "n_within_3d": "",
            "frac_within_3d": "",
            "expected_frac_3d": "",
            "p_3d": "",
            "mean_plddt_site": "",
            "variants_near": "",
        }
        near_ids = [f"{v['ref']}{v['pos']}{v['alt']}" for v in variants if v["pos"] in win]
        if model is not None:
            near = residues_near_site(model, site, CUTOFF_3D)
            k3 = sum(1 for p in positions if p in near)
            e3 = len(near) / len(model) if model else float("nan")
            pl = [model[s]["plddt"] for s in site if s in model]
            row.update(
                structure="AlphaFold " + model_path.name,
                n_within_3d=k3,
                frac_within_3d=round(k3 / n, 4) if n else "",
                expected_frac_3d=round(e3, 4),
                p_3d=f"{binom_sf(k3, n, e3):.3g}" if n else "",
                mean_plddt_site=round(sum(pl) / len(pl), 1) if pl else "",
            )
            near_ids = [f"{v['ref']}{v['pos']}{v['alt']}" for v in variants if v["pos"] in win or v["pos"] in near]
        row["variants_near"] = ";".join(near_ids[:40])
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------
def cmd_variants() -> None:
    universe = load_universe()
    entries, req_to_primary = load_entries()
    sequences = {a: e.get("sequence", {}).get("value", "") for a, e in entries.items()}
    hs, release = read_humsavar(DATA / "humsavar" / "humsavar.txt")
    # residue check for humsavar too (should always pass for the canonical isoform)
    hs_ok, hs_bad = defaultdict(list), 0
    for acc, vs in hs.items():
        if acc not in entries:
            continue
        for v in vs:
            seq = sequences[acc]
            if v["pos"] <= len(seq) and seq[v["pos"] - 1] == v["ref"]:
                hs_ok[acc].append(v)
            else:
                hs_bad += 1
    sym_to_acc = {}
    for r in universe:
        p = req_to_primary.get(r["accession"])
        if p:
            sym_to_acc[r["gene"]] = p
    cv, cv_counts = read_clinvar(DATA / "clinvar" / "variant_summary.txt.gz", sym_to_acc, sequences)
    merged = merge_variants(hs_ok, cv)
    BUILD.mkdir(parents=True, exist_ok=True)
    (BUILD / "variants.json").write_text(json.dumps(merged, sort_keys=True), encoding="utf-8")
    # structure targets: accessions with a cofactor-class binding site and at least one disease missense
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    fams, _ = V2.families_v2(chebi, seen_chebi_ids(entries))
    resolver = ChemResolver(chebi, fams)
    targets = sorted(a for a in merged if a in entries and binding_sites(entries[a], resolver))
    (BUILD / "structure_targets.txt").write_text("\n".join(targets) + "\n", encoding="utf-8")
    summary = {
        "humsavar_release": release,
        "humsavar_accessions_in_universe": len(hs_ok),
        "humsavar_missense_kept": sum(len(v) for v in hs_ok.values()),
        "humsavar_residue_mismatch": hs_bad,
        "clinvar": cv_counts,
        "clinvar_accessions": len(cv),
        "merged_accessions": len(merged),
        "merged_missense": sum(len(v) for v in merged.values()),
        "structure_targets": len(targets),
    }
    (BUILD / "variants_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))


def cmd_all() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    universe = load_universe()
    entries, req_to_primary = load_entries()
    a2g = acc_to_genes(universe, req_to_primary)
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    fams, exp_log = V2.families_v2(chebi, seen_chebi_ids(entries))
    write_csv(OUT / "family_expansion.csv", exp_log, ["family", "chebi", "name", "rule"])
    resolver = ChemResolver(chebi, fams)
    counts: dict = {"universe_genes": len(universe), "uniprot_entries": len(entries)}

    # ---- first-program kinds, universe-wide
    records, info, _review = extract.uniprot_records(entries, resolver, chebi)
    ctd_rows, ctd_counters = extract.ctd_records(info, fams)
    ctd_recs = extract.ctd_to_records(ctd_rows, resolver)
    by_acc_v1: dict[str, list[dict]] = defaultdict(list)
    for r in records:
        by_acc_v1[r["accession"]].append(r)
    long_rows = []
    for r in records + ctd_recs:
        tier = rules.evidence_tier(r["kind"], r["strength"])
        ctd_expr = r["kind"] in (rules.KIND_CTD_UP, rules.KIND_CTD_DOWN) and r["role"] == "ctd_expression"
        sign = rules.KIND_SIGN.get(r["kind"])
        if r["kind"] in (rules.KIND_TRANSPORTED, rules.KIND_PRECURSOR):
            sign = ""  # depends on orientation and membrane; resolved in Stage 2
        for g in a2g.get(r["accession"], []):
            long_rows.append(
                {
                    "gene": g,
                    "accession": r["accession"],
                    "kind": r["kind"],
                    "tier_v1": 7 if ctd_expr else tier,
                    "family": r["family"] or "",
                    "chebi": r["chebi"] or "",
                    "chemical_name": r["chemical_name"],
                    "group": resolver.fam_by_key[r["family"]]["group"] if r["family"] else "",
                    "ubiquitous": "yes" if r["ubiquitous"] else "no",
                    "strength": r["strength"],
                    "sign_if_supplied": sign,
                    "orientation": r["orientation"] or "",
                    "exclusive": "yes" if r["exclusive"] else "no",
                    "role": r["role"],
                    "pubmed": ";".join(r["pubmed"][:8]),
                    "text": (r["text"] or "")[:300],
                }
            )
    long_rows.sort(key=lambda d: (d["gene"], d["tier_v1"], d["kind"], d["family"], d["chebi"], d["text"]))
    _write_gz(OUT / "evidence_v1kinds_long.csv.gz", long_rows)
    counts["v1kinds_records"] = len(long_rows)
    counts["v1kinds_by_kind"] = dict(Counter(r["kind"] for r in long_rows))
    counts["ctd_counters"] = ctd_counters
    counts["ctd_expression_only_records"] = sum(1 for r in long_rows if r["tier_v1"] == 7)
    counts["genes_with_v1kind_family_tier1to5"] = len(
        {r["gene"] for r in long_rows if r["family"] and r["tier_v1"] <= 5}
    )

    # ---- reaction participants (product and substrate sides)
    part_all = []
    rx_stats: Counter = Counter()
    part_by_acc: dict[str, list[dict]] = defaultdict(list)
    for acc in sorted(entries):
        rows, st = reaction_participants(acc, entries[acc], chebi)
        rx_stats.update(st)
        part_by_acc[acc] = rows
        part_all += rows
    prod_rows = []
    for r in part_all:
        cid = r["chebi"]
        nm = chebi.name.get(cid, "")
        res = resolver.resolve(cid)
        if res["ubiquitous"] or cid in V2.PRODUCT_EXCLUDED_IDS or V2.GENERIC_NAME.search(nm):
            continue
        for g in a2g.get(r["accession"], []):
            prod_rows.append({"gene": g, **r, "chebi_name": nm, "family": res["family"] or ""})
    prod_rows.sort(key=lambda d: (d["gene"], d["side"], d["chebi"], d["reaction"]))
    _write_gz(OUT / "reaction_participants.csv.gz", prod_rows)
    counts["reaction_mapping"] = dict(rx_stats)
    counts["participant_rows"] = len(prod_rows)
    counts["genes_with_product"] = len({r["gene"] for r in prod_rows if r["side"] in ("product", "both")})
    counts["direction_basis"] = dict(Counter(r["direction_basis"] for r in prod_rows))

    # ---- cofactor-pathway layer and cofactor keywords
    pw_rows, kw_rows = [], []
    for acc in sorted(entries):
        for r in pathway_records(acc, entries[acc], part_by_acc[acc], by_acc_v1.get(acc, []), resolver):
            for g in a2g.get(acc, []):
                pw_rows.append({"gene": g, **r})
        for r in keyword_cofactor_records(acc, entries[acc]):
            for g in a2g.get(acc, []):
                kw_rows.append({"gene": g, **r})
    pw_rows = _dedupe(pw_rows, ("gene", "family", "route", "text"))
    write_csv(OUT / "cofactor_pathway.csv", pw_rows, ["gene", "accession", "family", "route", "strength", "pubmed", "text"])
    write_csv(OUT / "cofactor_keywords.csv", _dedupe(kw_rows, ("gene", "family", "keyword")), ["gene", "accession", "family", "keyword"])
    counts["pathway_records"] = len(pw_rows)
    counts["pathway_genes"] = len({r["gene"] for r in pw_rows})
    counts["pathway_by_route"] = dict(Counter(r["route"] for r in pw_rows))
    counts["pathway_genes_by_family"] = dict(
        sorted(Counter(f for g, f in {(r["gene"], r["family"]) for r in pw_rows}).items())
    )
    counts["keyword_genes"] = len({r["gene"] for r in kw_rows})

    # ---- Km-mutant layer
    variants = json.loads((BUILD / "variants.json").read_text(encoding="utf-8"))
    km_all = []
    for acc in sorted(entries):
        vs = variants.get(acc, [])
        model = DATA / "alphafold" / f"{acc}.pdb"
        for r in km_rows(acc, entries[acc], vs, resolver, model):
            for g in a2g.get(acc, []):
                km_all.append({"gene": g, **r})
    cols = ["gene"] + [k for k in km_all[0] if k != "gene"] if km_all else ["gene"]
    write_csv(OUT / "km_binding.csv", km_all, cols)
    counts["km_rows"] = len(km_all)
    counts["km_rows_with_variants"] = sum(1 for r in km_all if r["n_disease_missense"])
    counts["km_rows_with_structure"] = sum(1 for r in km_all if r["structure"])
    counts["km_rows_any_variant_near_window"] = sum(1 for r in km_all if r["n_in_window"])
    counts["km_rows_any_variant_near_3d"] = sum(1 for r in km_all if r["n_within_3d"] not in ("", 0))
    counts["km_rows_p3d_below_0.05"] = sum(1 for r in km_all if r["p_3d"] and float(r["p_3d"]) < 0.05)
    counts["km_rows_pwin_below_0.05"] = sum(1 for r in km_all if r["p_window"] and float(r["p_window"]) < 0.05)
    (OUT / "layer_counts.json").write_text(json.dumps(counts, indent=1, sort_keys=True), encoding="utf-8")
    print(json.dumps(counts, indent=1, sort_keys=True))


def _dedupe(rows, keys):
    seen, out = set(), []
    for r in rows:
        k = tuple(r[x] for x in keys)
        if k in seen:
            continue
        seen.add(k)
        out.append(r)
    return out


def _write_gz(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    # mtime=0 and no file name in the header make the gzip bytes deterministic
    import io

    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        fh = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        fh.flush()
        fh.detach()


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "variants":
        cmd_variants()
    elif cmd == "all":
        cmd_all()
    else:
        print(__doc__)
        sys.exit(2)
