"""Build L_nutr.csv and L_drug.csv following LIBRARY_RULES.md (no treatment label used).

Usage: python3 -I build_libraries.py <repurposing root> <out dir>
"""
import csv
import glob
import gzip
import json
import os
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict, Counter

csv.field_size_limit(1 << 30)
ROOT, OUT = sys.argv[1], sys.argv[2]
T = os.path.join(ROOT, "truth_v2")
DL = os.path.join(T, "downloads")
GEM = os.path.join(ROOT, "metabolic", "data", "humangem_v2.1.1")
OBO = os.path.join(ROOT, "cofactors", "data", "chebi", "chebi_lite.obo.gz")


def gz_rows(path):
    with gzip.open(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def elem_of_inchi(inchi):
    """Return the element symbol for a single-atom InChI (no connection layer), else None."""
    if not inchi:
        return None
    parts = inchi.split("/")
    if len(parts) < 2:
        return None
    formula = parts[1]
    if re.fullmatch(r"[A-Z][a-z]?", formula) and not any(p.startswith("c") for p in parts[2:]):
        return formula
    return None


def ident(inchikey, element):
    return "ELEM:" + element if element else inchikey[:25]


# ---------------- ChEBI ----------------
compounds = {}
secondary = {}
for r in gz_rows(os.path.join(DL, "chebi", "compounds.tsv.gz")):
    cid = r["chebi_accession"]
    compounds[cid] = r
    if r["parent_id"]:
        secondary[cid] = "CHEBI:" + r["parent_id"]
id2acc = {r["id"]: a for a, r in compounds.items()}


def primary(chebi):
    seen = 0
    while chebi in secondary and seen < 5:
        chebi = secondary[chebi]
        seen += 1
    return chebi


structs = {}
for r in gz_rows(os.path.join(DL, "chebi", "structures.tsv.gz")):
    acc = id2acc.get(r["compound_id"])
    if not acc or not r["standard_inchi_key"]:
        continue
    if acc not in structs or r["default_structure"] in ("1", "Y", "True", "true", "t"):
        structs[acc] = (r["standard_inchi_key"], r["standard_inchi"])

chem = {}
for r in gz_rows(os.path.join(DL, "chebi", "chemical_data.tsv.gz")):
    acc = id2acc.get(r["compound_id"])
    if acc:
        chem[acc] = r

pubchem = defaultdict(set)
for r in gz_rows(os.path.join(DL, "chebi", "database_accession.tsv.gz")):
    acc = id2acc.get(r["compound_id"])
    if acc and "pubchem" in (r.get("type", "") + r.get("source_id", "")).lower() and "CID" in r.get("type", "").upper():
        pubchem[acc].add(r["accession_number"])
with gzip.open(os.path.join(DL, "unichem", "src7src22.txt.gz"), "rt") as f:
    next(f)
    for line in f:
        a, b = line.rstrip("\n").split("\t")[:2]
        pubchem["CHEBI:" + a if not a.startswith("CHEBI:") else a].add(b)

# ontology
isa, has_role, conj, names3 = defaultdict(set), defaultdict(set), defaultdict(set), {}
cur = None
with gzip.open(OBO, "rt") as f:
    for line in f:
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = None
        elif line.startswith("id: CHEBI:"):
            cur = line[4:]
        elif cur is None:
            continue
        elif line.startswith("is_a: CHEBI:"):
            isa[cur].add(line.split()[1])
        elif line.startswith("relationship: RO:0000087 "):
            has_role[cur].add(line.split()[2])
        elif line.startswith("relationship: RO:0018033 ") or line.startswith("relationship: RO:0018034 "):
            o = line.split()[2]
            conj[cur].add(o)
            conj[o].add(cur)
children = defaultdict(set)
for c, ps in isa.items():
    for p in ps:
        children[p].add(c)


def desc(root):
    out, st = set(), [root]
    while st:
        x = st.pop()
        if x in out:
            continue
        out.add(x)
        st.extend(children[x])
    return out


ROLE_TARGETS = {"CHEBI:33284": "nutrient", "CHEBI:167164": "mineral_nutrient", "CHEBI:33229": "vitamin",
                "CHEBI:50188": "provitamin", "CHEBI:50733": "nutraceutical", "CHEBI:23357": "cofactor"}
CLASS_TARGETS = {"CHEBI:33709": "amino_acid", "CHEBI:33838": "nucleoside", "CHEBI:18282": "nucleobase",
                 "CHEBI:35381": "monosaccharide", "CHEBI:73693": "ketone_body", "CHEBI:35366": "fatty_acid",
                 "CHEBI:17126": "carnitine", "CHEBI:17387": "acylcarnitine"}
role_desc = {k: desc(k) for k in ROLE_TARGETS}
mamm = desc("CHEBI:75768")


_anc = {}


def ancestors(e):
    """e and all its is_a ancestors (roles are inherited along is_a, as in ChEBI semantics)."""
    if e in _anc:
        return _anc[e]
    out, st = set(), [e]
    while st:
        x = st.pop()
        if x in out:
            continue
        out.add(x)
        st.extend(isa.get(x, ()))
    _anc[e] = out
    return out


def roles_with_conj(e):
    rs = set()
    for m in {e} | conj.get(e, set()):
        for a in ancestors(m):
            rs |= has_role.get(a, set())
    return rs


fam = defaultdict(set)
def direct_roles(e):
    rs = set()
    for m in {e} | conj.get(e, set()):
        rs |= has_role.get(m, set())
    return rs


for e in set(isa) | set(has_role) | set(conj):
    direct = direct_roles(e)
    inherited = roles_with_conj(e)
    endogenous = bool(inherited & mamm)
    for k, d in role_desc.items():
        # (a) the role is asserted on the entity or its conjugate acid/base, or
        # (b) the role is inherited through is_a and the entity is a mammalian metabolite.
        if direct & d or (endogenous and inherited & d):
            fam[e].add("role:" + ROLE_TARGETS[k])
for k, lab in CLASS_TARGETS.items():
    for e in desc(k):
        if e == k:
            continue
        members = {e} | conj.get(e, set())
        if any(roles_with_conj(m) & mamm for m in members):
            for m in members:
                fam[m].add("class:" + lab)

# Human-GEM exchange metabolites
mets = {}
with open(os.path.join(GEM, "metabolites.tsv"), newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        mets[r["mets"]] = r
gem_names = {}
for line in open(os.path.join(GEM, "Human-GEM.xml")):
    m = re.search(r'<species [^>]*id="M_(MAM\w+)"[^>]*name="([^"]*)"', line) or \
        re.search(r'<species [^>]*name="([^"]*)"[^>]*id="M_(MAM\w+)"', line)
    if m:
        a, b = m.groups()
        if a.startswith("MAM"):
            gem_names[a] = b
        else:
            gem_names[b] = a
root = ET.parse(os.path.join(GEM, "Human-GEM.xml")).getroot()
ns = {"s": "http://www.sbml.org/sbml/level3/version1/core"}
GRP = "{http://www.sbml.org/sbml/level3/version1/groups/version1}"
rxn_subsys = defaultdict(set)
for g in root.iter(GRP + "group"):
    nm = g.get(GRP + "name")
    for mem in g.iter(GRP + "member"):
        rxn_subsys[mem.get(GRP + "idRef")].add(nm)
NEUTRAL = {"Exchange/demand reactions", "Transport reactions", "Pool reactions", "Artificial reactions"}
XENO = {"Drug metabolism", "Xenobiotics metabolism"}
exch = set()
met_subsys = defaultdict(set)
for rx in root.iter("{http://www.sbml.org/sbml/level3/version1/core}reaction"):
    sp = [x.get("species") for x in rx.iter("{http://www.sbml.org/sbml/level3/version1/core}speciesReference")]
    if len(sp) == 1:
        exch.add(sp[0][2:])
    for x in sp:
        met_subsys[mets[x[2:]]["metsNoComp"] if x[2:] in mets else x[2:]] |= rxn_subsys.get(rx.get("id"), set())
# S1 keeps a metabolite only if it takes part in at least one reaction of an endogenous metabolic subsystem
# (not only exchange, transport, pool or artificial reactions, and not only drug or xenobiotic metabolism).
xeno_only = {m for m, ss in met_subsys.items() if not (ss - NEUTRAL - XENO)}
n_ex = len(exch)
exch = {m for m in exch if not (m in mets and mets[m]["metsNoComp"] in xeno_only)}
print("Human-GEM exchange species", n_ex, "after keeping only metabolites with an endogenous metabolic reaction", len(exch))
gem_chebi = {}
for mid in sorted(exch):
    r = mets.get(mid)
    if r and r["metChEBIID"]:
        for c in r["metChEBIID"].split(";"):
            c = c.strip()
            if c:
                c = primary(c if c.startswith("CHEBI:") else "CHEBI:" + c)
                gem_chebi.setdefault(c, (gem_names.get(mid, ""), r["metPubChemID"]))
for c in gem_chebi:
    fam[c].add("humangem_exchange")

# candidates and restrictions
stats = Counter()
cands = []
for e, fs in fam.items():
    e = primary(e)
    if e not in compounds:
        stats["no_compound_record"] += 1
        continue
    if e not in structs:
        stats["no_inchikey"] += 1
        continue
    cd = chem.get(e, {})
    formula = cd.get("formula", "") or ""
    if "R" in re.sub(r"(Rb|Re|Rh|Ru|Rn|Ra|Rf|Rg)", "", formula) or "*" in formula or re.search(r"\)[nx]", formula):
        stats["generic_or_polymer"] += 1
        continue
    mass = cd.get("mass") or cd.get("monoisotopic_mass") or ""
    try:
        if mass and float(mass) > 1500:
            stats["mass_gt_1500"] += 1
            continue
    except ValueError:
        pass
    cids = set(pubchem.get(e, ()))
    if e in gem_chebi and gem_chebi[e][1]:
        cids.add(gem_chebi[e][1].split(";")[0])
    cids = {c for c in cids if c.isdigit()}
    if not cids:
        stats["no_pubchem"] += 1
        continue
    ik, inchi = structs[e]
    if re.search(r"/i\d", inchi or ""):
        stats["isotope_labelled"] += 1
        continue
    cands.append({"chebi": e, "fams": fs, "ik": ik, "inchi": inchi, "cids": cids})
print("L_nutr candidate stats", dict(stats), "kept entities", len(cands))

groups = defaultdict(list)
for c in cands:
    groups[ident(c["ik"], elem_of_inchi(c["inchi"]))].append(c)


def pref(c):
    comp = compounds[c["chebi"]]
    return (0 if c["chebi"] in gem_chebi and gem_chebi[c["chebi"]][0] else 1,
            0 if comp["stars"] == "3" else 1, int(c["chebi"].split(":")[1]))


nutr = []
for key, members in groups.items():
    members.sort(key=pref)
    best = members[0]
    name = gem_chebi.get(best["chebi"], ("",))[0] or compounds[best["chebi"]]["name"]
    fams = set().union(*[m["fams"] for m in members])
    nutr.append({"name": name, "chebi_id": best["chebi"],
                 "pubchem_cid": sorted(best["cids"], key=int)[0], "inchikey": best["ik"],
                 "inchikey_connectivity": best["ik"][:14], "families": ";".join(sorted(fams)),
                 "in_humangem_exchange": "yes" if "humangem_exchange" in fams else "no",
                 "sources": "ChEBI_257" + (";HumanGEM_2.1.1" if "humangem_exchange" in fams else ""),
                 "_all_chebi": ";".join(m["chebi"] for m in members),
                 "_all_conn": {m["ik"][:14] for m in members}, "_key": key})
nutr.sort(key=lambda r: (r["name"].lower(), r["chebi_id"]))
for i, r in enumerate(nutr, 1):
    r["intervention_id"] = f"N:{i}"
nutr_conn = set().union(*[r["_all_conn"] for r in nutr])
nutr_elem = {r["_key"] for r in nutr if r["_key"].startswith("ELEM:")}

# ---------------- L_drug ----------------
chembl = {}
for p in sorted(glob.glob(os.path.join(DL, "chembl_rest", "*.json"))):
    for m in json.load(open(p))["molecules"]:
        chembl[m["molecule_chembl_id"]] = m
parent_phase = defaultdict(float)
for cid, m in chembl.items():
    par = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id") or cid
    try:
        ph = float(m.get("max_phase") or 0)
    except ValueError:
        ph = 0
    parent_phase[par] = max(parent_phase[par], ph)
uc_pub = defaultdict(set)
with gzip.open(os.path.join(DL, "unichem", "src1src22.txt.gz"), "rt") as f:
    next(f)
    for line in f:
        a, b = line.rstrip("\n").split("\t")[:2]
        uc_pub[a].add(b)

drug_recs = []
dstats = Counter()
for par, ph in parent_phase.items():
    m = chembl.get(par)
    if m is None:
        dstats["parent_missing"] += 1
        continue
    if m.get("molecule_type") != "Small molecule":
        dstats["parent_not_small_molecule"] += 1
        continue
    s = m.get("molecule_structures") or {}
    if not s.get("standard_inchi_key"):
        dstats["no_structure"] += 1
        continue
    if ph < 1:
        dstats["phase_lt1"] += 1
        continue
    cids = sorted(uc_pub.get(par, ()), key=int)
    drug_recs.append({"name": m.get("pref_name") or par, "chembl_id": par, "ik": s["standard_inchi_key"],
                      "elem": elem_of_inchi(s.get("standard_inchi")), "phase": ph,
                      "cid": cids[0] if cids else "", "src": "ChEMBL_REST"})

PHASE = {"Launched": 4, "Phase 3": 3, "Phase 2/Phase 3": 3, "Phase 2": 2, "Phase 1/Phase 2": 2, "Phase 1": 1}


def read_hub(path):
    lines = [l for l in open(path, encoding="utf-8", errors="replace") if not l.startswith("!")]
    return list(csv.DictReader(lines, delimiter="\t"))


hub_drugs = {r["pert_iname"]: r for r in read_hub(os.path.join(DL, "repohub", "repo-drug-annotation-20250818.txt"))}
hub_samples = defaultdict(list)
for r in read_hub(os.path.join(DL, "repohub", "repo-sample-annotation-20250818.txt")):
    hub_samples[r["pert_iname"]].append(r)
chembl_by_name = {}
for d in drug_recs:
    chembl_by_name.setdefault(d["name"].lower(), d)
SINGLE = re.compile(r"^\[([A-Z][a-z]?)[+\-0-9]*\]$")
for name, r in hub_drugs.items():
    ph = PHASE.get(r["clinical_phase"])
    if ph is None:
        continue
    cm = chembl_by_name.get(name.lower())
    if cm is not None:
        # Hub drug matched to a ChEMBL parent by exact name: use the parent structure (salt forms differ).
        dstats["hub_matched_by_name"] += 1
        s = [x for x in hub_samples.get(name, []) if x.get("pubchem_cid")]
        drug_recs.append({"name": cm["name"], "chembl_id": cm["chembl_id"], "ik": cm["ik"], "elem": cm["elem"],
                          "phase": ph, "cid": cm["cid"] or ((s[0]["pubchem_cid"] or "").split(".")[0] if s else ""),
                          "src": "RepurposingHub_20250818"})
        continue
    s = [x for x in hub_samples.get(name, []) if re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", x.get("InChIKey") or "")]
    if not s:
        dstats["hub_no_inchikey"] += 1
        continue
    smi = s[0]["smiles"].split(" ")[0]
    mm = SINGLE.match(smi)
    drug_recs.append({"name": name, "chembl_id": "", "ik": s[0]["InChIKey"], "elem": mm.group(1) if mm else None,
                      "phase": ph, "cid": (s[0].get("pubchem_cid") or "").split(".")[0], "src": "RepurposingHub_20250818"})

dgroups = defaultdict(list)
for d in drug_recs:
    dgroups[ident(d["ik"], d["elem"])].append(d)
drug = []
removed = Counter()
for key, ms in dgroups.items():
    conns = {m["ik"][:14] for m in ms}
    if conns & nutr_conn or key in nutr_elem:
        removed["in_L_nutr"] += 1
        continue
    ms.sort(key=lambda d: (0 if d["chembl_id"] else 1, -d["phase"]))
    best = ms[0]
    cid = best["cid"] or next((m["cid"] for m in ms if m["cid"]), "")
    drug.append({"name": best["name"], "chembl_id": best["chembl_id"], "pubchem_cid": cid,
                 "inchikey": best["ik"], "inchikey_connectivity": best["ik"][:14],
                 "max_phase": int(max(m["phase"] for m in ms)),
                 "sources": ";".join(sorted({m["src"] for m in ms}))})
drug.sort(key=lambda r: (r["name"].lower(), r["chembl_id"]))
for i, r in enumerate(drug, 1):
    r["intervention_id"] = f"D:{i}"
print("L_drug stats", dict(dstats), "removed", dict(removed), "drugs", len(drug),
      "no_cid", sum(1 for r in drug if not r["pubchem_cid"]),
      "by_source", Counter(r["sources"] for r in drug))

os.makedirs(OUT, exist_ok=True)
NF = ["intervention_id", "name", "chebi_id", "pubchem_cid", "inchikey", "inchikey_connectivity", "families",
      "in_humangem_exchange", "sources"]
with open(os.path.join(OUT, "L_nutr.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=NF, extrasaction="ignore")
    w.writeheader()
    w.writerows(nutr)
with open(os.path.join(T, "build", "L_nutr_members.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["intervention_id", "member_chebi_ids", "member_connectivities"])
    for r in nutr:
        w.writerow([r["intervention_id"], r["_all_chebi"], ";".join(sorted(r["_all_conn"]))])
DF = ["intervention_id", "name", "chembl_id", "pubchem_cid", "inchikey", "inchikey_connectivity", "max_phase", "sources"]
with open(os.path.join(OUT, "L_drug.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=DF, extrasaction="ignore")
    w.writeheader()
    w.writerows(drug)
print("L_nutr", len(nutr), Counter(f for r in nutr for f in r["families"].split(";")))
