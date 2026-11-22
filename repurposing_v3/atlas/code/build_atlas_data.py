"""Assemble the atlas data file (atlas tool).

Usage: python -I build_atlas_data.py <repurposing root> <model.xml[.gz]> <leads.json> <litcheck_v3_pairs.csv> <out atlas.json>
Reads the lead records of build_leads_all.py, the gene profiles of the original assessment, the blinded literature check and builds
  genes, leads (with tier, grade, explanation, map), a route library to the main glycosylation precursors, nutrient profiles and themes.
"""
from __future__ import annotations

import json
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import leads as L  # noqa: E402
import leads_build as LB  # noqa: E402
import render_svg as RS  # noqa: E402

root, model, leads_json, litpairs, out_path = Path(sys.argv[1]), (Path(sys.argv[2]) if sys.argv[2] != '-' else None), Path(sys.argv[3]), Path(sys.argv[4]), Path(sys.argv[5])
t0 = time.time()
res = L.Resources(root, model)
B = LB.Builder(res)
leads = json.loads(leads_json.read_text(encoding="utf-8"))
hits = res.hits

def clean_pmid(x) -> tuple[str | None, str | None]:
    """A PMID cell of the literature check ('38063077.0', 'nan', 'PMC9999999') as (PMID digits, PMC id); a missing value gives (None, None)."""
    s = "" if x is None else str(x).strip()
    if not s or s.lower() in ("nan", "none"):
        return None, None
    if s.upper().startswith("PMC"):
        return None, s.upper()
    m = re.fullmatch(r"(\d{5,9})(?:\.0+)?", s)
    if not m:
        raise ValueError(f"unreadable PMID cell: {s!r}")
    return m.group(1), None


def split_ids(s) -> list[str]:
    """A ';' or ',' separated identifier cell as a list (a missing value is an empty list)."""
    t = "" if s is None else str(s)
    return [] if t.strip().lower() in ("nan", "none") else [p.strip() for p in re.split(r"[;,]", t) if p.strip()]


# the earlier prior-art check of the shortlist: its PMIDs and trial ids are the sources of the 'Earlier prior-art check' of a lead card
SHORT = pd.read_csv(res.lay.shortlist, dtype=str).fillna("").set_index("pair_id")
# hand-written notes on a pair (inputs/sources/pair_notes.csv): a paper that the pair's text cites for more than its abstract shows
PAIR_NOTES = defaultdict(list)
_pair_notes = Path(__file__).resolve().parent.parent / "inputs" / "sources" / "pair_notes.csv"
if _pair_notes.exists():
    for _, _pn in pd.read_csv(_pair_notes, dtype=str).fillna("").iterrows():
        PAIR_NOTES[_pn["pair"]].append(_pn["note"])
# the gene universe holds the identifiers of every gene (HGNC, Entrez, Ensembl, UniProt) and the disease records (OMIM, MONDO)
UNIV = pd.read_csv(res.lay.universe, dtype=str).fillna("").set_index("gene")
# the 33-row CDG truth set: a lead that is one of its nutrient or cofactor rows carries the row, its evidence tier and the id of its benchmark entry (the key of the papers behind it)
TRUTH = defaultdict(list)
for _, tr in pd.read_csv(res.lay.shared / "library_v2" / "truth_cdg33_mapped.csv", dtype=str).fillna("").iterrows():
    if tr["library"] == "L_nutr" and tr["label"].startswith("positive"):
        TRUTH[(tr["gene"], res.canon.get(tr["intervention_id"], tr["intervention_id"]))].append(tr)

# ---------------------------------------------------------------------------------------------------------------------------
# literature grades of the blinded check (hit pairs), matched through equivalence groups
# ---------------------------------------------------------------------------------------------------------------------------
lit = {}
lp = pd.read_csv(litpairs)
lp = lp[lp["kind"] == "hit"]
for _, r in lp.iterrows():
    lit[(r["gene"], res.canon.get(r["intervention_id"], r["intervention_id"]))] = (str(r["level"]), str(r.get("justification", ""))[:260], *clean_pmid(r.get("best_pmid", "")))

# ---------------------------------------------------------------------------------------------------------------------------
# tiers
# ---------------------------------------------------------------------------------------------------------------------------
TIER_TEXT = {
    "A": "Route-backed: a supplementable item with a computed route or a direct mechanism to this gene's step",
    "B": "Mechanism, weaker: annotation without a route, a non-experimental record, an item that is not a supplement but has precursors, or a pair that the earlier prior-art check found contradicted",
    "C": "Reaction participant: the item takes part in the gene's reaction, is an output of a degradative enzyme, or is a toxic or waste product; it is not a rescue",
    "D": "Curated record only: a toxicology-derived database record without a mechanism",
    "E": "Generic: the base-rate list of treatable metabolic disorders; no evidence for this gene",
}


TIER_ORDER = "ABCDE"

# the label of each primary role, shown on the page and written to the csv table
ROLE_TEXT = {"transported": "Transported species", "precursor_transported": "Precursor of a transported sugar", "bypass": "Bypass in the flux model", "product": "Product of the gene's reaction",
             "cofactor": "Cofactor, activator or ligand", "substrate": "Substrate of the gene's reaction", "participant": "Participant of the gene's reaction", "pathway_member": "Pathway record",
             "ctd_only": "Curated record only", "adjacent_unresolved": "Adjacent to a reaction", "generic": "Base-rate item"}


def tier_of(l: dict, novelty: str = "") -> str:
    t = _tier_of(l)
    caps = [c for c in (l.get("cap"), "B" if (l.get("contradicted") or novelty == "contradicted") else None) if c]
    for c in caps:      # a cap never raises a tier; it lowers a tier above it (contradicted or non-absorbable pairs, toxic items)
        if TIER_ORDER.index(c) > TIER_ORDER.index(t):
            t = c
    return t


def _tier_of(l: dict) -> str:
    ec = str(l.get("evidence_class", ""))
    role = l.get("primary_role")
    act = l.get("actionability")
    if ec.startswith(("generic", "weak")):
        return "E"
    if role == "ctd_only":
        return "D"
    if l.get("ion_participant"):
        return "C"
    if role in ("substrate", "participant", "adjacent_unresolved") or act == "bulk":
        return "C"
    has_route = bool(l.get("route_text"))
    if role in ("transported", "precursor_transported") and act == "supplement":
        return "A"
    if role in ("bypass", "product") and act == "supplement" and has_route:
        return "A"
    if role == "cofactor":
        strengths = [a.get("strength") for a in (l.get("notes") or []) if a.get("kind") == "tier" and a.get("source") in ("cofactor_comment", "activity_activator")]
        if act == "supplement" and "experimental" in strengths and (l.get("category") == "metal" or l.get("route_text")):
            return "A"
        return "B"
    return "B"


# ---------------------------------------------------------------------------------------------------------------------------
# genes
# ---------------------------------------------------------------------------------------------------------------------------
def txt(x) -> str:
    """A table cell as text; a missing value (NaN, None) is an empty string and never the word 'nan'."""
    s = "" if x is None else str(x)
    return "" if s.strip() in ("nan", "None", "NaN") else s


def clean_text(s: str, n: int) -> str:
    s = re.sub(r"\(PubMed:[^)]*\)", "", txt(s))
    s = re.sub(r"\(Probable\)|\(By similarity\)", "", s)
    s = re.sub(r"\s+", " ", s).strip()
    s = re.sub(r"\s+([.,;])", r"\1", s)
    return s if len(s) <= n else s[: n - 1].rsplit(" ", 1)[0] + "..."


svgs: list[str] = []
svg_index: dict[str, int] = {}


def svg_id(s: str | None):
    if not s:
        return None
    if s not in svg_index:
        svg_index[s] = len(svgs)
        svgs.append(s)
    return svg_index[s]


def truth_record(gene: str, canon: str) -> dict | None:
    """The truth-set row of a lead: id (T01), evidence tier, the truth set's note and the benchmark entry (B01) whose papers support the row."""
    rows = TRUTH.get((gene, canon))
    if not rows:
        return None
    tr = rows[0]
    m = re.search(r"\b([BC]\d{2})\b", tr["source"])
    return {"id": tr["truth_id"], "tier": tr["evidence_level"], "note": tr["notes"], "bench": m.group(1) if m else None}


def short_record(row) -> dict | None:
    """The earlier prior-art check of a hit-table row: tier, verdict, evidence level and, from the shortlist, its summary, contrary evidence, PMIDs, preprint ids and trial ids."""
    if row["shortlist_tier"] == "":
        return None
    rec = {"tier": str(row["shortlist_tier"]), "novelty": str(row["shortlist_novelty"]), "level": str(row["shortlist_evidence_level"]), "pair": str(row["shortlist_pair_id"])}
    pid = rec["pair"]
    if pid not in SHORT.index:
        raise KeyError(f"shortlist pair {pid} of the hit table is not in shortlist.csv")
    s = SHORT.loc[pid]
    if s["gene"] != row["gene"]:
        raise ValueError(f"shortlist pair {pid} is for {s['gene']} but the hit-table row is for {row['gene']}")
    toks = split_ids(s["pmids"])
    rec["pmids"] = [t for t in toks if t.isdigit()]
    rec["pprs"] = [t for t in toks if re.fullmatch(r"PPR\d+", t)]
    if len(rec["pmids"]) + len(rec["pprs"]) != len(toks):
        raise ValueError(f"unreadable id in the pmids cell of shortlist pair {pid}: {s['pmids']!r}")
    rec["ncts"] = split_ids(s["nct_ids"])
    rec["line"] = s["one_line_summary"]
    rec["contra"] = s["contra_evidence"]
    rec["pnotes"] = list(PAIR_NOTES.get(pid, []))
    return rec


out_leads = []
by_gene = defaultdict(list)
for i, l in enumerate(leads):
    if "error" in l:
        continue
    row = hits.iloc[l["row_index"]]
    canon = l["canon"]
    grade = lit.get((l["gene"], canon))
    t = tier_of(l, str(row["shortlist_novelty"]))
    atoms_txt = []
    for a in l.get("notes") or []:
        if a["kind"] == "tier":
            atoms_txt.append(f"{L.TIER_KIND.get(a['source'], a['source'].replace('_', ' '))}: {a['ligand']} ({a['strength'].replace('_', '-')})")
        elif a["kind"] == "km" and a.get("near") is not None:
            atoms_txt.append(f"Variants near the site: {a['near']} of {a['total']} disease missense variants within 6 angstrom of the {a['ligand']} site (p = {a['p']:.2g})")
        elif a["kind"] in ("km", "pathway", "transported"):
            atoms_txt.append(a["text"][:200])
    rec = {
        "id": i, "g": l["gene"], "item": l["item"], "syn": l.get("item_synonyms", [])[:6], "cat": l.get("category"), "act": l.get("actionability"), "role": l.get("primary_role"),
        "roles": l.get("roles"), "ec": l.get("evidence_class"), "tier": t, "rank": l.get("release_rank"), "srank": l.get("specific_rank"), "pop": l.get("popularity", 0),
        "score": float(row["release_score"]) if row["release_score"] != "" else None, "explain": l.get("explain", []), "caveats": l.get("caveats", []), "route": l.get("route_text"),
        "route_genes": l.get("route_genes", []), "atoms": atoms_txt, "svg": svg_id(l.get("svg")), "species": l.get("model_species"),
        "lit": ({"grade": grade[0], "note": grade[1], "pmid": grade[2], "pmcid": grade[3]} if grade else None),
        "short": short_record(row), "truth": truth_record(l["gene"], canon),
        "listed_by": str(row["listed_by"]), "element": l.get("element"), "alts": [{"s": a["supplement"], "r": a["route_text"], "n": a["n_steps"]} for a in (l.get("supply_alternatives") or [])[:3]],
    }
    out_leads.append(rec)
    by_gene[l["gene"]].append(rec["id"])

genes = []
for g, sub in hits.groupby("gene", sort=True):
    r0 = sub.iloc[0]
    info = res.rescue.loc[g] if g in res.rescue.index else None
    ctx = res.gene_context(g)
    blocked = []
    for o in sorted(ctx["blocked"]):
        n = re.sub(r"\[[a-z]\]$", "", o)
        if n not in blocked:
            blocked.append(n)
    tiers = Counter(out_leads[k]["tier"] for k in by_gene[g])
    u = UNIV.loc[g]            # every hit-table gene is in the gene universe (checked by the tests)
    genes.append({
        "ids": {"hgnc": u["hgnc_id"], "entrez": u["entrez_id"], "ensembl": u["ensembl_gene_id"], "uniprot": u["uniprot_ids"]},
        "omim": sorted(set(re.findall(r"\b([1-9]\d{5})\b", u["phenotypes"]))), "mondo": sorted(set(re.findall(r"MONDO:\d{7}", u["phenotypes"]))),
        "catalogs": [c.strip() for c in u["catalog_sources"].split(";") if c.strip()],
        "g": g, "label": r0["mechanism_label"], "defect": r0["biochemical_defect"],
        "pathway": L.pathway_short(txt(info["pathway_category"])) if (info is not None and txt(info["pathway_category"])) else "", "pathway_full": txt(info["pathway_category"]) if info is not None else "",
        "compartment": clean_text(str(info["compartment"]), 90).replace(" | ", "; ") if info is not None else "",
        "function": clean_text(str(info["normal_protein_function"]), 520) if info is not None else "",
        "inheritance": txt(info["inheritance"]).split(":")[0].split(",")[0].title() if info is not None else "",
        "rescue_note": clean_text(str(info["rescue_route_assessment"]), 200) if info is not None else "",
        "residual_caveat": clean_text(str(info["residual_function_caveat"]), 200) if info is not None else "",
        "in_model": ctx["in_model"], "blocked": blocked[:12], "n_blocked": len(blocked),
        "tiers": dict(tiers), "leads": by_gene[g],
    })

# ---------------------------------------------------------------------------------------------------------------------------
# route library: how to arrive at the main glycosylation precursors and cofactors
# ---------------------------------------------------------------------------------------------------------------------------
TARGETS = [
    ("GDP-mannose", "nucleotide sugar", "GDP-mannose feeds N-glycan precursors (through dolichol-phosphate-mannose), O-mannosylation and GDP-fucose."),
    ("GDP-L-fucose", "nucleotide sugar", "GDP-fucose is the donor of all fucosylation."),
    ("UDP-galactose", "nucleotide sugar", "UDP-galactose is the donor of galactosylation of N-glycans, O-glycans, glycolipids and proteoglycan linkers."),
    ("UDP-glucose", "nucleotide sugar", "UDP-glucose is the donor of glucosylation in the ER and the precursor of UDP-galactose and UDP-glucuronate."),
    ("UDP-glucuronate", "nucleotide sugar", "UDP-glucuronate is the donor of glucuronidation and of proteoglycan chain building, and the precursor of UDP-xylose."),
    ("UDP-N-acetylglucosamine", "nucleotide sugar", "UDP-GlcNAc starts the N-glycan core, O-GlcNAcylation, GPI anchors and the sialic acid pathway."),
    ("UDP-N-acetylgalactosamine", "nucleotide sugar", "UDP-GalNAc is the donor of mucin-type O-glycosylation and chondroitin building."),
    ("CMP-N-acetylneuraminate", "nucleotide sugar", "CMP-sialic acid is the donor of sialylation."),
    ("CDP-L-ribitol", "nucleotide sugar", "CDP-ribitol builds the ribitol phosphate of matriglycan on alpha-dystroglycan."),
    ("UDP-xylose", "nucleotide sugar", "UDP-xylose starts the proteoglycan linker."),
    ("UMP", "nucleotide", "Pyrimidine nucleotides are the carrier half of all UDP and CMP sugars."),
    ("NAD+", "cofactor form", "NAD+ is the cofactor of the dehydrogenases and epimerases of nucleotide sugar synthesis (UGDH, GALE, GFUS and others)."),
    ("CoA", "cofactor form", "Coenzyme A supplies acetyl groups (GNPNAT1) and acyl groups (GPI anchor remodelling)."),
]


def target_transport(name: str):
    """Transport reactions of a nucleotide sugar into the Golgi or ER: (destination compartment, genes) and the lumen consumers (CDG genes first)."""
    M = res.model
    genes_by_comp = defaultdict(set)
    for rid, r in M.reactions.items():
        if not r["genes"]:
            continue
        sp = [(s, M.species[s]["comp"]) for s, _ in r["subs"] + r["prods"] if s in M.species and M.sname(s) == name]
        comps = {c for _, c in sp}
        if len(comps) > 1 and "c" in comps:
            for c in comps - {"c"}:
                genes_by_comp[c].update(r["genes"])
    dst = "g" if "g" in genes_by_comp else (sorted(genes_by_comp)[0] if genes_by_comp else None)
    cons = set()
    if dst:
        for rid, r in M.reactions.items():
            if M.is_exchange(rid) or not r["genes"]:
                continue
            if any(s in M.species and M.sname(s) == name and M.species[s]["comp"] == dst for s, _ in r["subs"]) and not ({M.sname(s) for s, _ in r["subs"]} & {M.sname(s) for s, _ in r["prods"]}):
                cons.update(r["genes"])
    return dst, sorted(genes_by_comp.get(dst, [])) if dst else [], sorted(cons, key=lambda x: (x not in res.cdg_genes, x))


cof_users = defaultdict(set)
for l in out_leads:
    if l["role"] == "cofactor":
        for a in l["atoms"]:
            for fam, key in (("NAD", "NAD+"), ("coenzyme A", "CoA"), ("CoA", "CoA")):
                if fam in a:
                    cof_users[key].add(l["g"])
library = []
for tname, tcat, why in TARGETS:
    sids = [s for s in res.byname.get(tname, []) if res.model.species[s]["comp"] == "c"]
    if not sids:
        continue
    alts = LB.supply_routes(B, tname, tname, top=3, category=tcat)
    dst, tgenes, cons = target_transport(tname)
    users = sorted(cof_users.get(tname, []))
    tl = L.tidy_species(tname)
    if tcat == "nucleotide sugar" and dst:
        dst_word = LB.COMPARTMENT_WORD.get(dst, dst) + " lumen"
        path = [{"label": tl, "type": "target", "sub": "cytosol"}, {"label": ("/".join(tgenes[:2]) + (f" +{len(tgenes) - 2}" if len(tgenes) > 2 else "")) or "transporter", "type": "met", "sub": "carrier"},
                {"label": tl, "type": "met", "sub": dst_word}, {"label": "used by " + ", ".join(cons[:3]) + (f" +{len(cons) - 3}" if len(cons) > 3 else ""), "type": "out", "sub": "glycosyltransferases"}]
    else:
        path = [{"label": tl, "type": "target", "sub": "cytosol"}, {"label": "needed by " + ", ".join(users[:3]) + (f" +{len(users) - 3}" if len(users) > 3 else "") if users else "cellular use", "type": "out"}]
    feeders = [LB.feeder_from_alt(B, a, attach=0) for a in alts[:3]]
    spec = {"pathway": path, "edges": [{"style": "solid"}, {"style": "solid"}, {"style": "solid"}][: len(path) - 1], "feeders": feeders}
    users_cdg = sorted(g for g in {l["g"] for l in out_leads if l["species"] == tname and l["tier"] in ("A", "B", "C")})
    library.append({"target": tname, "label": tl, "category": tcat, "why": why, "transporters": tgenes, "consumers": cons[:12], "users": users, "alts": [{"s": a["supplement"], "r": a["route_text"], "n": a["n_steps"]} for a in alts],
                    "svg": svg_id(RS.render(spec, f"Routes to {tname}")), "genes_with_leads": users_cdg})

# ---------------------------------------------------------------------------------------------------------------------------
# nutrient profiles
# ---------------------------------------------------------------------------------------------------------------------------
by_item = defaultdict(list)
for l in out_leads:
    if l["tier"] in ("A", "B", "C", "D"):
        by_item[l["item"]].append(l)
nutrients = []
for item, ls in by_item.items():
    cats = Counter(x["cat"] for x in ls)
    roles = Counter(x["role"] for x in ls)
    tiers = Counter(x["tier"] for x in ls)
    elem = next((x["element"] for x in ls if x["element"]), None)
    safety = LB.safety_text(res, elem)
    iid = str(hits.iloc[leads[ls[0]["id"]]["row_index"]]["intervention_id"]).split(";")[0]          # the library item of the first lead; ChEBI and PubChem identifiers come from the frozen library
    lib_row = res.lib_by_id.loc[iid] if iid in res.lib_by_id.index else None
    chebi = txt(lib_row["chebi_id"]) if lib_row is not None else ""
    pubchem = txt(lib_row["pubchem_cid"]).split(".")[0] if lib_row is not None else ""
    nutrients.append({"item": item, "cat": cats.most_common(1)[0][0], "act": ls[0]["act"], "n": len(ls), "genes": sorted({x["g"] for x in ls}), "roles": dict(roles), "tiers": dict(tiers),
                      "safety": safety, "chebi": chebi, "pubchem": pubchem, "leads": [x["id"] for x in sorted(ls, key=lambda z: (z["tier"], z["rank"]))][:80]})
nutrients.sort(key=lambda n: (-(n["tiers"].get("A", 0)), -n["n"], n["item"]))

# ---------------------------------------------------------------------------------------------------------------------------
# themes for the first page
# ---------------------------------------------------------------------------------------------------------------------------
tierA = [l for l in out_leads if l["tier"] == "A"]


def theme(name, test, text, example_ids=None):
    ids = [l["id"] for l in tierA if test(l)]
    return {"name": name, "text": text, "ids": ids, "genes": sorted({out_leads[i]["g"] for i in ids}), "items": sorted({out_leads[i]["item"] for i in ids})}


METALS_SET = {"manganese", "zinc", "copper", "cobalt", "nickel", "selenium", "magnesium", "calcium", "iron (Fe2+)", "iodide"}
themes = [
    theme("Transporters and the nutrients that feed their substrates",
          lambda l: l["role"] in ("transported", "precursor_transported") and l["cat"] != "metal",
          "A deficient carrier limits what reaches the Golgi or the cell: UDP-galactose and GDP-fucose for the nucleotide sugar carriers, sulfate for SLC26A2. If the carrier keeps some activity, more of its substrate can raise the flow (substrate amplification), but not for a null allele. Galactose, fucose, N-acetylglucosamine, sialic acid and ribitol are the dietary routes to the donors."),
    theme("Sugar precursors that go around an enzyme block",
          lambda l: l["role"] in ("bypass", "product") and l["cat"] in ("sugar", "other", "nucleoside or base", "other nutrient"),
          "When an enzyme of a sugar pathway is deficient, a precursor that enters downstream of the block can restore the product. The route comes from the extended Human-GEM; the flux model itself did not pass the sealed test, so these are textbook-logic leads."),
    theme("Manganese and other metals for metal-dependent proteins",
          lambda l: l["cat"] == "metal",
          "UniProt lists manganese as a cofactor of many Golgi glycosyltransferases and, with SLC39A8 and TMEM165, of the manganese transport chain. A listed cofactor is not necessarily limiting; the evidence supports a bench test, not a dose."),
    theme("Vitamins that make the cofactors of nucleotide sugar enzymes",
          lambda l: l["role"] == "cofactor" and l["cat"] != "metal",
          "Several dehydrogenases and epimerases of nucleotide sugar synthesis bind NAD(P)H, and GNPNAT1 uses coenzyme A. Nicotinate, nicotinamide, nicotinamide riboside and pantothenate are the dietary precursors. Binding is annotated; limitation is not shown."),
]
used = {i for t in themes for i in t["ids"]}
themes.append({"name": "Other route-backed leads", "text": "Route-backed leads that do not fit the themes above.", "ids": [l["id"] for l in tierA if l["id"] not in used],
               "genes": sorted({l["g"] for l in tierA if l["id"] not in used}), "items": sorted({l["item"] for l in tierA if l["id"] not in used})})

counts_tier = Counter(l["tier"] for l in out_leads)
spec_rows = [l for l in out_leads if l["ec"].startswith(("specific", "known"))]
built = time.strftime("%Y-%m-%d", time.gmtime(int(os.environ["SOURCE_DATE_EPOCH"]))) if os.environ.get("SOURCE_DATE_EPOCH") else time.strftime("%Y-%m-%d")
meta = {"built": built, "genes": len(genes), "rows": len(out_leads), "specific_rows": len(spec_rows), "tiers": dict(counts_tier),
        "specific_tiers": dict(Counter(l["tier"] for l in spec_rows)), "maps": sum(1 for l in out_leads if l["svg"] is not None), "unique_maps": len(svgs), "tier_text": TIER_TEXT, "role_text": ROLE_TEXT,
        "genes_with_tier_A": len({l["g"] for l in out_leads if l["tier"] == "A"})}
out = {"meta": meta, "genes": genes, "leads": out_leads, "svgs": svgs, "library": library, "nutrients": nutrients, "themes": themes, "map_css": RS.MAP_CSS}
out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text(json.dumps(out, separators=(",", ":")), encoding="utf-8")
print(json.dumps(meta, indent=1))
print(len(library), "library maps;", len(nutrients), "nutrient profiles;", {t["name"]: len(t["ids"]) for t in themes}, f"{out_path.stat().st_size / 1e6:.1f} MB")
