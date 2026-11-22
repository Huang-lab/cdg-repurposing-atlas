"""Protocol constants of the second program (cdgx extended model).

Written in Stage 1, before shared/truth_v2_dev.csv existed and before the nutrient library was frozen.
The objective set is general (not CDG-specific) and fixed here; nothing in this file was chosen by looking at a
benchmark score.  First-program constants are reused from protocol.py where unchanged.
"""
from __future__ import annotations

import protocol as P1

PROTOCOL_VERSION = "2.0-stage1"
BIOMASS_RXN = P1.BIOMASS_RXN
BIOMASS_FRACTION = P1.BIOMASS_FRACTION          # 0.30
LOSS_THRESHOLD = P1.LOSS_THRESHOLD              # an objective is lost at >= 20 % loss of its wild-type maximum
MIN_PRODUCIBLE_FLUX = P1.MIN_PRODUCIBLE_FLUX
COFACTOR_EPS = 1e-6

# --- medium: first-program defined medium plus two trace components that the extension needs --------------
MEDIUM = dict(P1.MEDIUM)
MEDIUM["Mn2+"] = 0.01                   # trace metal, same cap as Zn2+, Cu2+, Fe2+ (Mn2+ is a new species)
MEDIUM["1,5-anhydro-D-glucitol"] = 0.01  # normal plasma polyol (PMID:30626647), needed for the 1,5-AG6P clearance objective


def apply_medium_cobra(model, medium=None):
    """Close every exchange for uptake, open secretion, open the medium components at their caps."""
    medium = MEDIUM if medium is None else medium
    byname = {}
    for r in model.reactions:
        if len(r.metabolites) == 1:
            m = list(r.metabolites)[0]
            if m.compartment == "e" and r.id != "MAR10024":
                r.bounds = (0.0, 1000.0)
                byname.setdefault(m.name.lower(), []).append(r)
    for name, cap in medium.items():
        rs = byname.get(name.lower(), [])
        if len(rs) != 1:
            continue        # a component absent in a variant model (for example Mn2+ without group a)
        rs[0].lower_bound = -float(cap)
    return model


# --- general objective set -----------------------------------------------------------------------------------
# (objective id, metabolite id or "RXN:<reaction id>", class)
GLYCO = [(o, m, "glycosylation_precursor") for o, m, _ in P1.OBJECTIVES]
GLYCAN_PRODUCTS = [
    ("N-glycoprotein[r]", "MAM00140r", "glycan_product"),          # OST product (Glc3Man9GlcNAc2-Asn)
    ("matriglycan-aDG[g]", "MCX_aDG_MGg", "glycan_product"),
    ("coreM1-O-Man[g]", "MCX_aDG_M1g", "glycan_product"),
    ("Notch-GlcNAc-Fuc[g]", "MCX_egf_GnFg", "glycan_product"),
    ("EGF-Xyl-Xyl-Glc[r]", "MCX_egf_XXGr", "glycan_product"),
    ("EGF-O-GlcNAc[r]", "MCX_egf_Gnr", "glycan_product"),
    ("TSR-Glc-Fuc[r]", "MCX_tsr_GFr", "glycan_product"),
    ("cadherin-O-Man[r]", "MCX_cadh_Mr", "glycan_product"),
    ("IPT-O-Man[r]", "MCX_ipt_Mr", "glycan_product"),
    ("O-GlcNAc-protein[c]", "MCX_oglcnacc", "glycan_product"),
    ("GPI-AP-mature[g]", "MCX_gpiap_matg", "glycan_product"),
    ("1,5-AG6P-clearance", "RXN:MCX_G6PC3_15ag6p", "detox"),
]
NUCLEOTIDES = [(n + "[c]", m, "nucleotide") for n, m in [
    ("ATP", "MAM01371c"), ("GTP", "MAM02034c"), ("CTP", "MAM01623c"), ("UTP", "MAM03130c"), ("dATP", "MAM01642c"),
    ("dCTP", "MAM01645c"), ("dGTP", "MAM01688c"), ("dTTP", "MAM01753c")]]
AMINO_ACID_NAMES = P1.AMINO_ACIDS          # 20 standard amino acids, cytosolic pools resolved by name
LIPIDS = [(n, m, "lipid") for n, m in [
    ("PC[c]", "MAM02684c"), ("PE[c]", "MAM02685c"), ("PS[c]", "MAM02808c"), ("PI[c]", "MAM02750c"),
    ("SM[c]", "MAM02908c"), ("ceramide[c]", "MAM01430c"), ("cholesterol[c]", "MAM01450c"),
    ("dolichol[c]", "MAM01730c"), ("Dol-P[r]", "MAM01733r")]]
COFACTORS = [(n, m, "cofactor") for n, m in [
    ("NAD+[c]", "MAM02552c"), ("NADP+[c]", "MAM02554c"), ("FAD[c]", "MAM01802c"), ("FMN[c]", "MAM01828c"),
    ("CoA[c]", "MAM01597c"), ("PLP[c]", "MAM02814c"), ("TPP[c]", "MAM02984c"), ("THF[c]", "MAM02980c"),
    ("heme[m]", "MAM02049m"), ("SAM[c]", "MAM02877c"), ("GSH[c]", "MAM02026c"), ("BH4[c]", "MAM02978c"),
    ("ubiquinol[m]", "MAM03102m"), ("lipoamide[m]", "MAM02393m"), ("glycogen[c]", "MAM03161c")]]
BIOMASS = [("biomass", "RXN:" + P1.BIOMASS_RXN, "growth")]


def objective_list(model):
    """Resolve the objective set against a model; objectives whose species is absent are dropped (and listed)."""
    objs, missing = [], []
    mets = {m.id for m in model.metabolites}
    rxns = {r.id for r in model.reactions}
    aa = []
    byname = {}
    for m in model.metabolites:
        if m.compartment == "c":
            byname.setdefault(m.name.lower(), m.id)
    for n in AMINO_ACID_NAMES:
        mid = byname.get(n) or byname.get("l-" + n)
        if mid:
            aa.append((n + "[c]", mid, "amino_acid"))
        else:
            missing.append(n)
    for oid, target, cls in GLYCO + GLYCAN_PRODUCTS + NUCLEOTIDES + aa + LIPIDS + COFACTORS + BIOMASS:
        if target.startswith("RXN:"):
            (objs if target[4:] in rxns else missing).append((oid, target, cls) if target[4:] in rxns else oid)
        else:
            (objs if target in mets else missing).append((oid, target, cls) if target in mets else oid)
    return objs, missing
