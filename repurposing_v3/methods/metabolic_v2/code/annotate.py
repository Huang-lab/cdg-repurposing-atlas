"""Annotation helpers for candidate interventions and CDG rows (no truth-set use)."""
from __future__ import annotations

import re
from collections import defaultdict

import numpy as np

import hgem_core as C

# model metabolite name -> conventional agent name (only where the model uses an unusual name)
NAME_MAP = {
    "mannose": "D-mannose", "galactose": "D-galactose", "fructose": "D-fructose", "glucose": "D-glucose",
    "ribose": "D-ribose", "6-deoxy-L-galactose": "L-fucose", "glucosamine": "D-glucosamine",
    "N-acetylglucosamine": "N-acetyl-D-glucosamine", "N-acetylgalactosamine": "N-acetyl-D-galactosamine",
    "D-Galactosamine": "D-galactosamine", "N-acetylneuraminate": "N-acetylneuraminic acid (sialic acid)",
    "inositol": "myo-inositol", "D-tagatose": "D-tagatose", "xylitol": "xylitol", "ribitol": "ribitol",
    "orotate": "orotic acid", "nicotinamide": "nicotinamide", "pyridoxine": "pyridoxine (vitamin B6)",
    "thiamin": "thiamine", "riboflavin": "riboflavin", "folate": "folic acid", "biotin": "biotin",
    "pantothenate": "pantothenic acid", "aquacob(III)alamin": "hydroxocobalamin (vitamin B12)",
    "choline": "choline", "lipoic acid": "lipoic acid", "retinoate": "retinoic acid",
    "cytidine": "cytidine", "uridine": "uridine", "thymidine": "thymidine", "adenosine": "adenosine",
    "guanosine": "guanosine", "inosine": "inosine", "hypoxanthine": "hypoxanthine",
}

VITAMIN_COFACTOR_PATTERNS = [
    "thiamin", "riboflavin", "pyridox", "nicotinamide", "nicotinate", "niacin", "folate", "folic", "biotin",
    "pantothen", "cobalamin", "alamin", "ascorb", "retinol", "retinoate", "retinal", "tocopherol", "phylloquinone",
    "menaquinone", "ubiquinol", "ubiquinone", "lipoic", "choline", "carnitine", "heme", "tetrahydrofolate", "THF",
    "NAD", "FAD", "coenzyme", "biopterin", "vitamin", "calciol", "calcitriol",
]

CURRENCY_NAMES = {"H2O", "H+", "Pi", "PPi", "CO2", "O2", "NH3", "NH4+", "H2O2", "hydroxide"}


def formula_counts(formula: str):
    d = defaultdict(int)
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula or ""):
        d[el] += int(n) if n else 1
    return d


VITAMIN_EXACT = {
    "thiamin", "riboflavin", "pyridoxine", "pyridoxal", "pyridoxamine", "pyridoxal-phosphate", "nicotinamide",
    "nicotinate", "folate", "biotin", "pantothenate", "aquacob(iii)alamin", "cobalamin", "ascorbate", "choline",
    "lipoic acid", "heme", "l-carnitine", "phylloquinone", "ubiquinol", "ubiquinone", "retinoate", "retinol",
    "nicotinamide riboside", "nmn", "nad+", "nadh", "nadp+", "nadph", "fad", "fadh2", "coenzyme a", "tetrahydrobiopterin",
    "thf", "5-methyl-thf", "5-formyl-thf", "5,10-methylene-thf", "10-formyl-thf", "dhf", "folic acid",
}
VITAMIN_REGEX = re.compile(r"(tocopherol|calciol|calcitriol|vitamin [a-z]|^(11-cis|13-cis|9-cis|all-trans)-?retin)", re.I)
NUCLEO_REGEX = re.compile(
    r"^(deoxy)?(adenosine|guanosine|cytidine|uridine|inosine|thymidine|xanthosine)$|"
    r"^(adenine|guanine|cytosine|uracil|thymine|hypoxanthine|xanthine|orotate|urate|5,6-dihydrouracil|dihydrothymine|\(s\)-dihydroorotate)$",
    re.I)


def categorize(mi):
    """Return (category, intervention_class, needs_prodrug, note) for an exchange metabolite record."""
    name, formula = mi["name"], mi["formula"]
    nl = name.lower()
    d = formula_counts(formula)
    c, h, o, n, p, s = d["C"], d["H"], d["O"], d["N"], d["P"], d["S"]
    phos_lipid = bool(re.search(r"(glycero|phosphatidyl|lysopc|sphingomyelin|ceramide|plasmalogen|lpc|lpe|ceramid)", nl))
    peptide = bool(re.match(r"^[A-Z][a-z]+(yl|il)-[A-Z]", name)) or nl.count("yl-") >= 2 or bool(re.search(r"(yl)-?(histidine|lysine|tyrosine)$", nl))
    acylcarnitine = "carnitine" in nl and nl != "l-carnitine"
    needs_prodrug = False
    note = ""
    if p > 0 and not phos_lipid and not re.fullmatch(r"(Pi|PPi|phosphate|diphosphate)", name):
        needs_prodrug = True
        note = "phosphorylated / nucleotide species: poor cell permeability, needs a prodrug or transporter"
    if re.search(r"(UDP-|GDP-|CMP-|ADP-|CDP-|dTDP|UTP|GTP|CTP|ATP|-CoA|coenzyme A|PAPS)", name):
        needs_prodrug = True
        note = "nucleotide sugar / nucleotide / CoA ester: needs a prodrug or transporter"
    if peptide:
        return "peptide", "other", needs_prodrug, note
    if acylcarnitine or phos_lipid:
        return "lipid_or_large", "other", needs_prodrug, note
    if nl in VITAMIN_EXACT or VITAMIN_REGEX.search(name):
        return "vitamin_or_cofactor", "cofactor", needs_prodrug, note
    if NUCLEO_REGEX.match(name):
        return "nucleoside_or_base", "nutrient", needs_prodrug, note
    if p == 0 and n == 0 and s == 0 and 4 <= c <= 8 and h == 2 * c and o == c:
        return "monosaccharide", "nutrient", needs_prodrug, note
    if p == 0 and n == 0 and 4 <= c <= 7 and h == 2 * c + 2 and o == c:
        return "sugar_alcohol", "nutrient", needs_prodrug, note
    if p == 0 and n == 0 and c == 6 and h == 12 and o == 5:
        return "deoxy_sugar", "nutrient", needs_prodrug, note
    if n == 1 and p == 0 and re.search(r"(osamine|neuramin)", nl):
        return "amino_sugar", "nutrient", needs_prodrug, note
    if p > 0:
        return "phosphorylated_metabolite", "other", True, note
    if re.search(r"(acid|ate|ic)$", nl) and n == 0 and c >= 2 and o <= 6 and c <= 30:
        return "fatty_acid_or_organic_acid", "nutrient", needs_prodrug, note
    if n >= 1 and c <= 14 and re.search(r"(ine|ate|amine|ose)$", nl):
        return "amino_acid_or_amine", "nutrient", needs_prodrug, note
    if c >= 14:
        return "lipid_or_large", "other", needs_prodrug, note
    return "other_small_molecule", "other", needs_prodrug, note


def standard_name(model_name: str) -> str:
    return NAME_MAP.get(model_name, model_name)


def intervention_id(mi) -> str:
    if mi["chebi"]:
        return mi["chebi"].split(";")[0] if "CHEBI" in mi["chebi"] else "CHEBI:" + mi["chebi"].split(";")[0]
    if mi["kegg"]:
        return "KEGG:" + mi["kegg"].split(";")[0]
    if mi["hmdb"]:
        return "HMDB:" + mi["hmdb"].split(";")[0]
    return "HumanGEM:" + mi["id"]


def direction_category(desired: str) -> str:
    d = (desired or "").lower()
    if d.startswith("restore") and "inhibition of a deficient enzyme is not rescue" in d:
        return "restore"
    if d.startswith("restore glycosphingolipid"):
        return "restore"
    if d.startswith("restore deficient pathway flux"):
        return "restore_variant_specific"
    if d.startswith("reduce excess sialic"):
        return "reduce"
    if d.startswith("blocked"):
        return "blocked"
    return "unresolved"


def gene_rows(rescue_map_rows):
    by = defaultdict(list)
    for r in rescue_map_rows:
        by[r["gene"]].append(r)
    return by


def direction_for_gene(rows):
    cats = [direction_category(r["desired_therapeutic_direction"]) for r in rows]
    if any(c == "restore" for c in cats):
        status = "yes"
    elif any(c == "restore_variant_specific" for c in cats):
        status = "yes"
    elif all(c == "reduce" for c in cats):
        status = "no"
    elif any(c == "blocked" for c in cats):
        status = "unresolved"
    else:
        status = "unresolved"
    caveat = ""
    if len(set(cats)) > 1:
        caveat = "mixed rows: " + "; ".join(f"{r['mechanism_label']}={direction_category(r['desired_therapeutic_direction'])}" for r in rows)
    if any(c == "blocked" for c in cats):
        caveat = (caveat + " | " if caveat else "") + "gene-phenotype identity BLOCKED in the catalog"
    if any(c == "restore_variant_specific" for c in cats):
        caveat = (caveat + " | " if caveat else "") + "substrate strategies require variant-specific evidence"
    return status, caveat


# ----------------------------------------------------------------------------
# WT route graph (for trivial vs true bypass)
# ----------------------------------------------------------------------------
def hub_metabolites(system, deg_threshold=100):
    S = system["S"].tocsr()
    deg = np.diff(S.indptr)
    hubs = set()
    for i, mi in enumerate(system["met_info"]):
        if deg[i] >= deg_threshold or mi["name"] in CURRENCY_NAMES:
            hubs.add(i)
    return hubs


def route_downstream(system, v_ref, gene_cols, hubs, tol=1e-9):
    """Metabolite names reachable downstream of the products of the gene's reactions along the
    directed wild-type flux route (reference flux v_ref).  Hubs are not traversed."""
    S = system["S"]
    Sr = S.tocsr()
    Sc = S.tocsc()
    names = system["met_info"]
    # products of the deficient reactions
    start = set()
    for c in gene_cols:
        v = v_ref[c]
        if abs(v) <= tol:
            continue
        rows = Sc.indices[Sc.indptr[c]:Sc.indptr[c + 1]]
        coefs = Sc.data[Sc.indptr[c]:Sc.indptr[c + 1]]
        for r, a in zip(rows, coefs):
            if a * np.sign(v) > 0 and r not in hubs:
                start.add(int(r))
    reached = set(start)
    frontier = list(start)
    while frontier:
        m = frontier.pop()
        for j in Sr.indices[Sr.indptr[m]:Sr.indptr[m + 1]]:
            v = v_ref[j]
            if abs(v) <= tol:
                continue
            col_rows = Sc.indices[Sc.indptr[j]:Sc.indptr[j + 1]]
            col_coefs = Sc.data[Sc.indptr[j]:Sc.indptr[j + 1]]
            # is m a substrate in the direction of flux?
            idx = np.nonzero(col_rows == m)[0]
            if not len(idx):
                continue
            if col_coefs[idx[0]] * np.sign(v) >= 0:
                continue
            for r, a in zip(col_rows, col_coefs):
                if a * np.sign(v) > 0 and r not in hubs and r not in reached:
                    reached.add(int(r))
                    frontier.append(int(r))
    return {names[i]["name"].lower() for i in reached}


def shortest_bypass_length(system, ko_cols, start_met, target_met, hubs):
    """Number of reaction steps from a metabolite (index) to the target metabolite (index) in the network
    without the knocked-out reactions; hubs are not traversed; reactions run in their base-bound directions.
    Returns None if unreachable."""
    from collections import deque
    S = system["S"]
    Sc, Sr = S.tocsc(), S.tocsr()
    lb, ub = system["lb"], system["ub"]
    ko = set(ko_cols)
    bcol = system["biomass_col"]
    dist = {start_met: 0}
    q = deque([start_met])
    while q:
        m = q.popleft()
        if m == target_met:
            return dist[m]
        for j in Sr.indices[Sr.indptr[m]:Sr.indptr[m + 1]]:
            if j in ko or j == bcol:
                continue
            rows = Sc.indices[Sc.indptr[j]:Sc.indptr[j + 1]]
            if len(rows) < 2:
                continue                      # exchange / demand
            coefs = Sc.data[Sc.indptr[j]:Sc.indptr[j + 1]]
            cm = coefs[np.nonzero(rows == m)[0][0]]
            if cm < 0 and ub[j] > 0:
                sign = 1.0
            elif cm > 0 and lb[j] < 0:
                sign = -1.0
            else:
                continue
            for r, a in zip(rows, coefs):
                if a * sign > 0 and r not in hubs and r not in dist:
                    dist[int(r)] = dist[m] + 1
                    q.append(int(r))
    return dist.get(target_met)


def flux_path_length(system, v, start_met, target_met, hubs, tol=1e-9):
    """Shortest number of reaction steps from `start_met` to `target_met` using only reactions that carry flux in
    the solution `v` (each reaction is followed in the direction of its flux); hubs are not traversed."""
    from collections import deque
    S = system["S"]
    Sc, Sr = S.tocsc(), S.tocsr()
    dist = {start_met: 0}
    q = deque([start_met])
    while q:
        m = q.popleft()
        if m == target_met:
            return dist[m]
        for j in Sr.indices[Sr.indptr[m]:Sr.indptr[m + 1]]:
            vj = v[j]
            if abs(vj) <= tol:
                continue
            rows = Sc.indices[Sc.indptr[j]:Sc.indptr[j + 1]]
            if len(rows) < 2:
                continue
            coefs = Sc.data[Sc.indptr[j]:Sc.indptr[j + 1]]
            cm = coefs[np.nonzero(rows == m)[0][0]]
            if cm * np.sign(vj) >= 0:
                continue                      # m is not consumed in the direction of flux
            for r, a in zip(rows, coefs):
                if a * np.sign(vj) > 0 and r not in hubs and r not in dist:
                    dist[int(r)] = dist[m] + 1
                    q.append(int(r))
    return dist.get(target_met)
