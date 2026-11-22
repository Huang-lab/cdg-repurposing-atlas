"""Build extension/patch.tsv = curated rows (curated.py) + rule-generated rows.

Rules (all generic, applied to every gene or metabolite they match):
  A_TRANSPORT  UniProt (reviewed, human) transport reactions with Rhea ids, "(in)"/"(out)" participants and a
               subcellular location give known-transporter routes: a GPR on an existing gene-free transport of the
               same metabolite between the same compartments, or a new uniport reaction when no route exists.
               New reactions are made only for plasma-membrane routes of metabolites that have an exchange
               reaction, and for organelle routes of a fixed list of glycosylation-relevant species.
  A_GAP        Every exchange metabolite that still has no uptake-capable route and is a plausible nutrient
               (first-program categories) gets a labelled gap-filled uptake (route_class gapfilled_unknown).
  C_RHEA       In a reaction whose GPR is a plain OR of single genes and whose Rhea id is annotated in UniProt to
               at least one of those genes, genes that have UniProt Rhea annotations but not this one are removed.
  E_COFACTOR   Reactions catalysed only by enzymes that list exactly one metal (or one vitamin-derived cofactor)
               in their UniProt COFACTOR comment are coupled to that cofactor with a tiny usage (EPS per unit
               flux), if the cofactor can be delivered to the reaction compartment.

Inputs: Human-GEM pickle (build/humangem_raw.pkl, made from the pinned SBML), the UniProt TSV, curated.py.
Outputs: extension/patch.tsv, extension/gene_ids.tsv, extension/rule_log.tsv.
Usage: .venv/bin/python -I extension/build_patch.py
"""
from __future__ import annotations

import csv
import gzip
import json
import pickle
import re
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "extension"))
sys.path.insert(0, str(ROOT / "code"))
import curated  # noqa: E402

DATA = ROOT / "data"
EXT = ROOT / "extension"
UNIPROT_TSV = DATA / "uniprot_human_reviewed" / "uniprot_human_reviewed.tsv.gz"
HGEM_GENES = DATA / "humangem_v2.1.1" / "genes.tsv"
HGEM_METS = DATA / "humangem_v2.1.1" / "metabolites.tsv"
HGEM_RXNS = DATA / "humangem_v2.1.1" / "reactions.tsv"
CDG_UNIVERSE = ROOT.parent / "shared" / "cdg_gene_universe_v2.csv"
HGNC_CACHE = DATA / "hgnc"
EPS = 1e-6

COLUMNS = ["id", "group", "type", "equation", "gpr", "lb", "ub", "target", "met_name", "formula", "charge",
           "compartment", "chebi", "route_class", "rhea", "uniprot", "evidence", "confidence", "rule", "notes"]

LOC_MAP = [  # (regex on UniProt location text, compartment letter of the "out" side)
    (r"Cell membrane|Apical cell membrane|Basolateral cell membrane|Sarcolemma", "e"),
    (r"Golgi apparatus", "g"),
    (r"Endoplasmic reticulum", "r"),
    (r"Lysosome", "l"),
    (r"Mitochondrion inner membrane", "m"),
    (r"Peroxisome", "x"),
]
# organelle routes are only generated for these Human-GEM bases (nucleotide sugars, PAPS) and new species
ORGANELLE_BASES = {"MAM03111", "MAM03110", "MAM03108", "MAM03112", "MAM03109", "MAM01950", "MAM03107", "MAM01592",
                   "MAM01951", "MAM02682", "MCX_mn2", "MCX_cdprbo"}
# species whose transport routes are curated in curated.py (direction-specific importers and exporters)
CURATED_TRANSPORT_BASES = {"MCX_mn2", "MCX_cdprbo"}
ION_NAMES = {"h(+)", "na(+)", "k(+)", "cl(-)", "hydrogencarbonate", "h2o", "atp", "adp", "phosphate", "ca(2+)"}
# UniProt cofactor ChEBI -> Human-GEM (or new) base id
COFACTOR_BASE = {
    "CHEBI:29035": ("MCX_mn2", "metal"), "CHEBI:29105": ("MAM03157", "metal"), "CHEBI:29033": ("MAM01821", "metal"),
    "CHEBI:18420": ("MAM02482", "metal"), "CHEBI:29036": ("MAM01624", "metal"), "CHEBI:29108": ("MAM01413", "metal"),
    "CHEBI:597326": ("MAM02814", "vitamin"), "CHEBI:57692": ("MAM01802", "vitamin"), "CHEBI:58210": ("MAM01828", "vitamin"),
    "CHEBI:58937": ("MAM02984", "vitamin"),
}
# metals that UniProt lists but Human-GEM cannot carry (no species): counted, never coupled
METAL_CHEBI_OTHER = {"CHEBI:48828": "Co(2+)", "CHEBI:49552": "Cu(+)", "CHEBI:49786": "Ni(2+)", "CHEBI:29101": "Na(+)",
                     "CHEBI:29103": "K(+)", "CHEBI:25516": "Mo", "CHEBI:60240": "divalent metal cation"}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ---------------------------------------------------------------------------------------------------------------
def read_uniprot():
    out = []
    with gzip.open(UNIPROT_TSV, "rt", encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            sym = (r.get("Gene Names (primary)") or "").strip()
            if not sym:
                continue
            cat = r.get("Catalytic activity") or ""
            acts = []
            for block in cat.split("CATALYTIC ACTIVITY: ")[1:]:
                mrx = re.search(r"Reaction=(.*?); Xref=(.*?); ", block)
                if not mrx:
                    continue
                text, xref = mrx.group(1), mrx.group(2)
                rh = re.findall(r"Rhea:(RHEA:\d+)", xref)
                chebi = re.findall(r"ChEBI:(CHEBI:\d+)", xref)
                pd = re.findall(r"PhysiologicalDirection=([a-z-]+)", block)
                pmids = sorted(set(re.findall(r"PubMed:(\d+)", block)))
                acts.append(dict(text=text, rhea=rh[0] if rh else "", chebi=chebi, direction=pd, pmids=pmids))
            cof = r.get("Cofactor") or ""
            cofs = []
            for block in cof.split("COFACTOR: ")[1:]:
                for name, ch in re.findall(r"Name=([^;]+); Xref=ChEBI:(CHEBI:\d+)", block):
                    cofs.append((name, ch))
            loc = re.sub(r"\{[^}]*\}", "", r.get("Subcellular location [CC]") or "")
            ecs = [e.strip() for e in (r.get("EC number") or "").split(";") if e.strip()]
            rhea_all = set((r.get("Rhea ID") or "").split())
            out.append(dict(acc=r["Entry"], sym=sym, acts=acts, cofs=cofs, loc=loc, ec=ecs, rhea=rhea_all))
    return out


# ---------------------------------------------------------------------------------------------------------------
def gene_id_table(symbols, hgem_sym2ens):
    """HGNC symbol -> Ensembl gene id: Human-GEM genes.tsv, then the CDG universe file, then the HGNC REST API
    (cached in data/hgnc/)."""
    cdg = {}
    with open(CDG_UNIVERSE, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            cdg[r["gene"]] = r["ensembl_gene_id"]
    HGNC_CACHE.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in sorted(symbols):
        if s in hgem_sym2ens:
            rows.append((s, hgem_sym2ens[s], "humangem_genes.tsv"))
            continue
        if cdg.get(s):
            rows.append((s, cdg[s], "cdg_gene_universe_v2.csv"))
            continue
        cache = HGNC_CACHE / f"{s}.json"
        if not cache.exists():
            req = urllib.request.Request(f"https://rest.genenames.org/fetch/symbol/{s}",
                                         headers={"Accept": "application/json", "User-Agent": "generic-client"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                cache.write_bytes(resp.read())
            time.sleep(0.6)
        doc = json.loads(cache.read_text())
        docs = doc.get("response", {}).get("docs", [])
        ens = docs[0].get("ensembl_gene_id", "") if docs else ""
        rows.append((s, ens, "rest.genenames.org" if ens else "unresolved"))
    return rows


# ---------------------------------------------------------------------------------------------------------------
def norm_name(n):
    n = n.lower().strip()
    n = re.sub(r"\((in|out)\)$", "", n).strip()
    n = re.sub(r"^(an?|the) ", "", n)
    n = re.sub(r"^(d|l|dl|alpha|beta|aldehydo)-", "", n)
    n = re.sub(r"-?alpha-d-|-?beta-d-|-?beta-l-|-?alpha-l-", "-", n)
    n = n.replace("(2+)", "2+").replace("(+)", "+").replace("(-)", "-").replace("(3+)", "3+")
    return n.strip("- ")


SYNONYMS = {"zn(2+)": "zinc", "glutathione": "gsh", "(s)-lactate": "l-lactate", "2-oxoglutarate": "akg",
            "(s)-malate": "malate", "4-aminobutanoate": "gaba", "nad(+)": "nad+", "nadp(+)": "nadp+",
            "(r)-carnitine": "l-carnitine", "fe(2+)": "fe2+", "cu(2+)": "cu2+", "mg(2+)": "mg2+", "ca(2+)": "ca2+"}


def compact(n):
    n = n.lower().strip()
    n = re.sub(r"\((in|out)\)$", "", n).strip()
    n = SYNONYMS.get(n, n)
    n = re.sub(r"^(an?|the) ", "", n)
    n = re.sub(r"(alpha-|beta-)?\b[dl]-", "", n)
    n = re.sub(r"\b(alpha|beta|aldehydo)-", "", n)
    n = n.replace("(2+)", "2+").replace("(+)", "+").replace("(-)", "-").replace("(3+)", "3+")
    return re.sub(r"[\s\-,']", "", n)


def parse_side(side):
    parts = [p.strip() for p in side.split(" + ")]
    out = []
    for p in parts:
        m = re.match(r"^(\d+|n) (.*)$", p)
        st, name = (m.group(1), m.group(2)) if m else ("1", p)
        tag = "out" if name.endswith("(out)") else ("in" if name.endswith("(in)") else "")
        if tag:
            name = name[: -len(f"({tag})")]
        out.append((st, name.strip(), tag))
    return out


def main():
    t0 = time.time()
    model = pickle.load(open(ROOT / "build" / "humangem_raw.pkl", "rb"))
    up = read_uniprot()
    log(f"UniProt entries: {len(up)}")

    # --- Human-GEM annotation maps -------------------------------------------------------------------------
    hgem_sym2ens = {}
    with open(HGEM_GENES, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["geneSymbols"]:
                hgem_sym2ens[r["geneSymbols"]] = r["genes"]
    ens2sym = {v: k for k, v in hgem_sym2ens.items()}
    chebi2base = defaultdict(set)
    with open(HGEM_METS, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for c in (r["metChEBIID"] or "").split(";"):
                if c.strip():
                    chebi2base[c.strip()].add(r["metsNoComp"])
    met_ids = {m.id for m in model.metabolites}
    base_name = {}
    for m in model.metabolites:
        base_name[m.id[:-1]] = m.name
    name2base = defaultdict(set)
    exact2base = defaultdict(set)
    for b, n in base_name.items():
        name2base[compact(n)].add(b)
        exact2base[n.lower()].add(b)
    rxn_rhea = {}
    with open(HGEM_RXNS, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rh = (r.get("rxnRheaMasterID") or "").strip()
            if rh:
                rxn_rhea[r["rxns"]] = {x.strip() for x in rh.split(";") if x.strip()}

    # curated rows, and the new species they define
    cur = [dict(r) for r in curated.ROWS]
    for r in cur:
        r["rule"] = r.get("rule") or "curated"
        r["source"] = "curated"
    for r in cur:
        if r["type"] == "metabolite":
            met_ids.add(r["id"])
            base_name.setdefault(r["id"][:-1], r["met_name"])
            if r["chebi"]:
                chebi2base[r["chebi"]].add(r["id"][:-1])
            name2base[compact(r["met_name"])].add(r["id"][:-1])
            exact2base[r["met_name"].lower()].add(r["id"][:-1])
    chebi2base["CHEBI:29035"] = {"MCX_mn2"}

    auto, rule_log = [], []

    # ============================== A_TRANSPORT ============================================================
    existing_transport = defaultdict(list)    # (base, comp1, comp2) -> [(rxn, sign)] where sign +1 means comp1 -> comp2
    for r in model.reactions:
        mets = list(r.metabolites.items())
        bases = defaultdict(dict)
        for m, c in mets:
            bases[m.id[:-1]][m.compartment] = c
        for b, comps in bases.items():
            if len(comps) == 2:
                (c1, s1), (c2, s2) = comps.items()
                if s1 * s2 < 0:
                    existing_transport[(b, c1, c2)].append((r, 1 if s1 < 0 else -1))
                    existing_transport[(b, c2, c1)].append((r, 1 if s2 < 0 else -1))
    exch_bases = set()
    for r in model.reactions:
        if len(r.metabolites) == 1:
            m = list(r.metabolites)[0]
            if m.compartment == "e":
                exch_bases.add(m.id[:-1])
    for r in cur:
        if r["type"] == "exchange":
            exch_bases.add(r["equation"].split()[0][:-1])

    routes = defaultdict(lambda: dict(genes=set(), acc=set(), rhea=set(), pmids=set(), dirs=set(), texts=set()))
    for e in up:
        comps_out = [c for pat, c in LOC_MAP if re.search(pat, e["loc"])]
        if not comps_out:
            continue
        for a in e["acts"]:
            if "(in)" not in a["text"] and "(out)" not in a["text"]:
                continue
            if " = " not in a["text"]:
                continue
            left, right = a["text"].split(" = ", 1)
            L, R = parse_side(left), parse_side(right)
            names_l = {(n, t) for _, n, t in L}
            names_r = {(n, t) for _, n, t in R}
            solutes = []
            for _, n, t in L:
                if t and (n, "in" if t == "out" else "out") in names_r and n.lower() not in ION_NAMES:
                    solutes.append((n, t))      # moves from side t (left) to the opposite side
            for n, t in solutes:
                cands = set(exact2base.get(SYNONYMS.get(n.lower(), n.lower()), set()))
                if len(cands) != 1:
                    cands = set(name2base.get(compact(n), set()))
                if len(cands) > 1:
                    viach = {b for ch in a["chebi"] for b in chebi2base.get(ch, ())} & cands
                    cands = viach if viach else cands
                if len(cands) > 1:     # Human-GEM names L-amino acids without the prefix ("alanine")
                    plain = {b for b in cands if base_name.get(b, "").lower() == re.sub(r"^l-", "", n.lower())}
                    cands = plain if len(plain) == 1 else cands
                if len(cands) != 1:
                    rule_log.append(("A_TRANSPORT", e["sym"], a["rhea"], f"unmapped solute '{n}' ({len(cands)} candidates)"))
                    continue
                b = cands.pop()
                if b in CURATED_TRANSPORT_BASES:
                    continue
                for co in comps_out:
                    if co != "e" and b not in ORGANELLE_BASES:
                        continue
                    # direction left-to-right moves the solute from side t to the other side
                    src, dst = (co, "c") if t == "out" else ("c", co)
                    phys = a["direction"][0] if a["direction"] else ""
                    key = (b, co)
                    rt = routes[key]
                    rt["genes"].add(e["sym"]); rt["acc"].add(e["acc"]); rt["rhea"].add(a["rhea"])
                    rt["pmids"].update(a["pmids"]); rt["texts"].add(a["text"][:120])
                    if phys == "left-to-right":
                        rt["dirs"].add((src, dst))
                    elif phys == "right-to-left":
                        rt["dirs"].add((dst, src))
                    else:
                        rt["dirs"].add("rev")
    n_gpr, n_new = 0, 0
    for (b, co), rt in sorted(routes.items()):
        if f"{b}{co}" not in met_ids or f"{b}c" not in met_ids:
            rule_log.append(("A_TRANSPORT", ";".join(sorted(rt["genes"])), ";".join(sorted(rt["rhea"])),
                             f"species {b} missing in compartment {co} or c; no route made"))
            continue
        if co == "e" and b not in exch_bases:
            continue
        group = "a" if (co == "e" or b == "MCX_mn2") else "b"
        gpr = " or ".join(sorted(rt["genes"]))
        ev = f"UniProtKB 2026_04 transport activity: {sorted(rt['texts'])[0]}"
        if rt["pmids"]:
            ev += " (PubMed " + ", ".join(sorted(rt["pmids"])[:4]) + ")"
        ex = existing_transport.get((b, co, "c"), [])
        genefree = [r for r, _ in ex if not r.genes]
        if ex:
            for r in genefree:
                auto.append(dict(id=f"MCX_GPRT_{r.id}", group=group, type="gpr_fix", equation="", gpr=gpr, lb="", ub="",
                                 target=r.id, met_name="", formula="", charge="", compartment="", chebi="",
                                 route_class="known_transporter", rhea=";".join(sorted(rt["rhea"])),
                                 uniprot=";".join(sorted(rt["acc"])), evidence=ev, confidence="A", rule="A_TRANSPORT",
                                 notes=f"GPR added to a gene-free Human-GEM transport of {base_name.get(b, b)} ({co}<->c)",
                                 source="rule"))
                n_gpr += 1
            if not genefree:
                rule_log.append(("A_TRANSPORT", gpr, "", f"{b} {co}<->c already gene-annotated in Human-GEM; unchanged"))
            continue
        dirs = rt["dirs"]
        if "rev" in dirs or len(dirs) != 1:
            eq = f"{b}{co} <=> {b}c"
            note = "reversible (no single physiological direction in UniProt)"
        else:
            s, d = next(iter(dirs))
            eq = f"{b}{s} => {b}{d}"
            note = "direction from UniProt PhysiologicalDirection"
        auto.append(dict(id=f"MCX_TR_{b}_{co}c", group=group, type="transport", equation=eq, gpr=gpr, lb="", ub="",
                         target="", met_name=f"Transport of {base_name.get(b, b)} ({co}<->c)", formula="", charge="",
                         compartment="", chebi="", route_class="known_transporter", rhea=";".join(sorted(rt["rhea"])),
                         uniprot=";".join(sorted(rt["acc"])), evidence=ev, confidence="A", rule="A_TRANSPORT",
                         notes=note + "; uniport (co-transported ions not modelled)", source="rule"))
        n_new += 1
    # one GPR row per target reaction: a co-transport of two mapped solutes yields two candidate rows; merge them
    merged, order_ids = {}, []
    for r in auto:
        if r["rule"] == "A_TRANSPORT" and r["type"] == "gpr_fix":
            if r["id"] in merged:
                m0 = merged[r["id"]]
                genes = sorted(set(m0["gpr"].split(" or ")) | set(r["gpr"].split(" or ")))
                m0["gpr"] = " or ".join(genes)
                m0["rhea"] = ";".join(sorted(set(m0["rhea"].split(";")) | set(r["rhea"].split(";"))))
                m0["uniprot"] = ";".join(sorted(set(m0["uniprot"].split(";")) | set(r["uniprot"].split(";"))))
                m0["notes"] += " | merged: " + r["notes"]
                continue
            merged[r["id"]] = r
        order_ids.append(r)
    auto[:] = order_ids
    n_gpr = sum(1 for r in auto if r["rule"] == "A_TRANSPORT" and r["type"] == "gpr_fix")
    log(f"A_TRANSPORT: {n_gpr} GPRs on gene-free transports, {n_new} new transport reactions")

    # ============================== A_GAP ==================================================================
    import annotate as A
    import protocol as P
    medium_names = {n.lower() for n in P.MEDIUM}
    added_routes = {r["equation"].split()[0][:-1] for r in auto + cur if r["type"] == "transport" and r["equation"]
                    and r["equation"].split()[0].endswith("e")}
    n_gap = 0
    for b in sorted(exch_bases):
        mid_e = f"{b}e"
        if mid_e not in met_ids or b in added_routes:
            continue
        try:
            me = model.metabolites.get_by_id(mid_e)
        except KeyError:
            continue
        if me.name.lower() in medium_names:
            continue
        uptake = False
        for r in me.reactions:
            if len(r.metabolites) < 2:
                continue
            s = r.metabolites[me]
            if (s < 0 and r.upper_bound > 0) or (s > 0 and r.lower_bound < 0):
                if any(m2.id[:-1] == b and m2.compartment != "e" for m2 in r.metabolites):
                    uptake = True
                    break
        if uptake:
            continue
        cat, _icls, needs, _ = A.categorize(dict(id=me.id, name=me.name, formula=me.formula or ""))
        if cat not in P.GAPFILL_CATEGORIES or needs:
            rule_log.append(("A_GAP", me.name, "", f"no uptake route; category {cat}{' needs prodrug' if needs else ''}; not gap-filled"))
            continue
        if f"{b}c" not in met_ids:
            rule_log.append(("A_GAP", me.name, "", "no uptake route and no cytosolic species; not gap-filled"))
            continue
        auto.append(dict(id=f"MCX_GAP_{b}", group="a", type="transport", equation=f"{b}e => {b}c", gpr="", lb="", ub="",
                         target="", met_name=f"Gap-filled uptake of {me.name}", formula="", charge="", compartment="",
                         chebi="", route_class="gapfilled_unknown", rhea="", uniprot="",
                         evidence=f"exchange metabolite without an uptake-capable route in Human-GEM v2.1.1; category {cat}; no UniProt transport annotation",
                         confidence="C", rule="A_GAP", notes="disabled by the no-gapfill switch", source="rule"))
        n_gap += 1
    log(f"A_GAP: {n_gap} labelled gap-filled uptakes")

    # ============================== C_RHEA =================================================================
    sym_rhea = defaultdict(set)
    for e in up:
        sym_rhea[e["sym"]] |= e["rhea"]
    n_prune = 0
    fixed_targets = {r["target"] for r in cur + auto if r["type"] == "gpr_fix"}
    for r in model.reactions:
        if r.id in fixed_targets or not r.genes or " and " in r.gene_reaction_rule:
            continue
        if len({m.compartment for m in r.metabolites}) > 1:
            continue        # transporters: Rhea ids differ by co-substrate, so a missing id is weak evidence
        rh = rxn_rhea.get(r.id)
        if not rh or len(r.genes) < 2:
            continue
        syms = {g.id: ens2sym.get(g.id, g.id) for g in r.genes}
        has = {gid for gid, s in syms.items() if sym_rhea.get(s, set()) & rh}
        if not has:
            continue
        drop = {gid for gid, s in syms.items() if gid not in has and sym_rhea.get(s)}
        if not drop:
            continue
        keep = sorted(syms[g] for g in syms if g not in drop)
        auto.append(dict(id=f"MCX_RHEA_{r.id}", group="c", type="gpr_fix", equation="", gpr=" or ".join(keep), lb="", ub="",
                         target=r.id, met_name="", formula="", charge="", compartment="", chebi="", route_class="",
                         rhea=";".join(sorted(rh)), uniprot="",
                         evidence=f"UniProtKB 2026_04 assigns {';'.join(sorted(rh))} to {', '.join(sorted(syms[g] for g in has))} but not to "
                                  f"{', '.join(sorted(syms[g] for g in drop))}, which have other Rhea annotations",
                         confidence="A", rule="C_RHEA", notes=f"removed: {' '.join(sorted(syms[g] for g in drop))}", source="rule"))
        n_prune += 1
    log(f"C_RHEA: {n_prune} reactions pruned")

    # ============================== E_COFACTOR =============================================================
    sym_cof = {}
    other_metal_genes = defaultdict(set)
    for e in up:
        metals = {COFACTOR_BASE[ch][0] for _, ch in e["cofs"] if ch in COFACTOR_BASE and COFACTOR_BASE[ch][1] == "metal"}
        vits = {COFACTOR_BASE[ch][0] for _, ch in e["cofs"] if ch in COFACTOR_BASE and COFACTOR_BASE[ch][1] == "vitamin"}
        for _, ch in e["cofs"]:
            if ch in METAL_CHEBI_OTHER:
                other_metal_genes[METAL_CHEBI_OTHER[ch]].add(e["sym"])
        req = set()
        if len(metals) == 1:
            req |= metals
        if len(vits) == 1:
            req |= vits
        sym_cof[e["sym"]] = (req, metals, vits)
    # species added by curated rows count as available
    n_cpl = 0
    cpl_by_pair = defaultdict(int)
    for r in model.reactions:
        if not r.genes or len(r.metabolites) < 2:
            continue
        if r.lower_bound < 0:
            continue        # reversible: a usage term would turn into a cofactor source when the flux is negative
        comps = {m.compartment for m in r.metabolites}
        if len(comps) != 1:
            continue
        comp = comps.pop()
        terms = [t.strip(" ()") for t in re.split(r"\bor\b", r.gene_reaction_rule)]
        # requirement of each OR-term = union over its AND genes
        term_req = []
        for t in terms:
            req = set()
            for gid in re.findall(r"ENSG\d+", t):
                req |= sym_cof.get(ens2sym.get(gid, ""), (set(), set(), set()))[0]
            term_req.append(req)
        common = set.intersection(*term_req) if term_req else set()
        for b in sorted(common):
            mid = f"{b}{comp}"
            if mid not in met_ids:
                rule_log.append(("E_COFACTOR", r.id, b, f"cofactor species {mid} absent; not coupled"))
                continue
            auto.append(dict(id=f"MCX_CPL_{r.id}_{b}", group="e", type="cofactor_coupling", equation=f"{EPS} {mid}",
                             gpr="", lb="", ub="", target=r.id, met_name="", formula="", charge="", compartment=comp,
                             chebi="", route_class="", rhea="", uniprot="",
                             evidence=f"UniProtKB 2026_04 COFACTOR of every catalytic alternative lists {base_name.get(b, b)} as the only {'metal' if b in ('MCX_mn2','MAM03157','MAM01821','MAM02482','MAM01624','MAM01413') else 'vitamin-derived cofactor'}",
                             confidence="B", rule="E_COFACTOR",
                             notes=f"usage {EPS} mol per mol of flux, consumed (turnover drain, not mass balanced by design)",
                             source="rule"))
            n_cpl += 1
            cpl_by_pair[mid] += 1
    for r0 in cur:
        if r0["type"] not in ("reaction",) or not r0["gpr"] or "<=>" in r0["equation"]:
            continue
        species = re.findall(r"\b(MAM\d+[a-z]|MCX_\w+?[a-z])\b", r0["equation"])
        comps = {x[-1] for x in species}
        if len(comps) != 1:
            continue
        comp = comps.pop()
        terms = [t.strip(" ()") for t in re.split(r"\bor\b", r0["gpr"])]
        term_req = []
        for t in terms:
            req = set()
            for sym in re.findall(r"[A-Za-z0-9\-\.]+", t):
                if sym != "and":
                    req |= sym_cof.get(sym, (set(), set(), set()))[0]
            term_req.append(req)
        for b in sorted(set.intersection(*term_req) if term_req else set()):
            mid = f"{b}{comp}"
            if mid not in met_ids:
                rule_log.append(("E_COFACTOR", r0["id"], b, f"cofactor species {mid} absent; not coupled"))
                continue
            auto.append(dict(id=f"MCX_CPL_{r0['id']}_{b}", group="e", type="cofactor_coupling", equation=f"{EPS} {mid}",
                             gpr="", lb="", ub="", target=r0["id"], met_name="", formula="", charge="", compartment=comp,
                             chebi="", route_class="", rhea="", uniprot="",
                             evidence=f"UniProtKB 2026_04 COFACTOR of every catalytic alternative lists {base_name.get(b, b)} as the only metal or vitamin-derived cofactor",
                             confidence="B", rule="E_COFACTOR", notes=f"usage {EPS} mol per mol of flux (curated reaction)", source="rule"))
            n_cpl += 1
    for name, gs in sorted(other_metal_genes.items()):
        rule_log.append(("E_COFACTOR", name, "", f"{len(gs)} UniProt entries list this cofactor; no Human-GEM species; never coupled"))
    log(f"E_COFACTOR: {n_cpl} couplings over {len(cpl_by_pair)} (cofactor, compartment) pairs")

    # ============================== gene ids and output ====================================================
    rows = cur + auto
    syms = set()
    for r in rows:
        syms |= set(re.findall(r"[A-Za-z0-9\-\.]+", r["gpr"])) - {"and", "or"}
    gid_rows = gene_id_table(syms, hgem_sym2ens)
    with open(EXT / "gene_ids.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["symbol", "ensembl_gene_id", "source"])
        w.writerows(gid_rows)
    unresolved = [s for s, e, _ in gid_rows if not e]
    if unresolved:
        log("unresolved gene symbols:", unresolved)
    order = {g: i for i, g in enumerate("abcde")}
    rows.sort(key=lambda r: (order[r["group"]], r["source"] != "curated", r["id"]))
    with open(EXT / "patch.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS + ["source"])
        for r in rows:
            w.writerow([str(r.get(c, "")).replace("\t", " ").replace("\n", " ") for c in COLUMNS + ["source"]])
    with open(EXT / "rule_log.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["rule", "subject", "rhea_or_cofactor", "message"])
        w.writerows(rule_log)
    counts = defaultdict(int)
    for r in rows:
        counts[(r["group"], r["type"], r["source"])] += 1
    log(f"patch.tsv: {len(rows)} rows in {time.time()-t0:.0f}s")
    for k in sorted(counts):
        print("   ", k, counts[k])


if __name__ == "__main__":
    main()
