#!/usr/bin/env python3
"""Biochemical curation rules, by-product filters, degradative-gene guards, and self-sabotage quarantines for version 6.

Combines and extends the audited biochemical rules of versions 3, 4 and 5 in one transparent module:
1. Leaving groups and waste species (`acetate`, `acetic acid`, `hydrogen peroxide`, `urea`) never count as deficient products/cofactors.
2. Degradative / trimming / lyase / phosphatase enzymes (`DEGRADATIVE_GENES`) store their substrate and do not lack their reaction products.
3. Pathway-starvation & self-sabotage quarantines:
   - `CAD` + DHODH inhibitors (`leflunomide`, `teriflunomide`, `brequinar`, `vidofludimus`);
   - `DHDDS` / `NUS1` + FDPS-inhibiting nitrogen bisphosphonates (`alendronate`, `zoledronate`, `risedronate`, `pamidronate`, `ibandronate`, `minodronate`, `neridronate`);
   - Any gene + `SRD5A3` inhibitors (lowers dolichol synthesis);
   - `SRD5A3` + steroid 5-alpha-reductase substrates/hormones and `azelaic acid`;
   - GPI-anchor biosynthesis genes (`PIGA`..`PIGY`, `GPAA1`, `PGAP2`, `PGAP3`) + inositol-depleting `IMPA1`/`IMPA2` inhibitors (`lithium`);
   - Non-glycosphingolipid transferases (`B3GLCT`, `B4GALT7`, `POMGNT1`, `ST3GAL3`, `B4GALT1`) + glucosylceramide synthase (`UGCG`) inhibitors;
   - `B4GALT1` + `lactose` (mammary-only product) and `N-acetylglucosamine` (acceptor substrate, not missing donor);
   - `SLC26A2` + `iodide` / `oxalate` (competing anions at the sulfate transporter);
   - `TMEM165` + `calcium` / `calcium gluconate` (records show rescue by manganese/galactose, none by calcium; withdrawn in v5).
4. Structural non-exchangeable Zn2+ sites (`FKRP`, `NGLY1`, `CAD`, `PIGN`, `PIGO`, `PIGG`) capped at Tier C with an explicit structural-site note.
5. Nutrient excess-intake hazard warnings carried forward from versions 3 and 5.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

BY_PRODUCT_CHEBI = {
    "CHEBI:30089": "acetate, the leaving group of deacetylations",
    "CHEBI:15366": "acetic acid, the same species",
    "CHEBI:16240": "hydrogen peroxide, a by-product of oxidases",
    "CHEBI:16199": "urea, the waste product of the urea cycle",
    "CHEBI:29888": "inorganic pyrophosphate, a nucleotide-transfer leaving group",
    "CHEBI:18361": "diphosphate, a nucleotide-transfer leaving group",
}

DEGRADATIVE_GENES = {
    "NPL": "a lyase that cleaves sialic acid",
    "MAN2B2": "a lysosomal mannosidase that degrades free glycans",
    "MAN2C1": "a cytosolic mannosidase that degrades free glycans",
    "MAN1B1": "an N-glycan trimming mannosidase",
    "MAN2A2": "an N-glycan trimming mannosidase",
    "EDEM3": "a mannosidase of glycoprotein quality control",
    "MOGS": "an N-glycan trimming glucosidase",
    "GANAB": "an N-glycan trimming glucosidase",
    "PRKCSH": "the subunit of an N-glycan trimming glucosidase",
    "GALM": "a mutarotase whose product is the other anomer of its substrate",
    "PGAP1": "an inositol deacylase of GPI anchor remodelling",
    "NGLY1": "an N-glycanase that removes glycans from proteins",
    "TREX1": "an exonuclease that degrades DNA",
    "GLS": "a glutaminase, which degrades glutamine",
    "ALDOB": "an aldolase that cleaves fructose phosphates",
    "G6PC3": "a phosphatase that dephosphorylates glucose-6-phosphate",
    "BPNT2": "a phosphatase that dephosphorylates its substrate",
}

GPI_BIOSYNTHESIS_GENES = frozenset({
    "PIGA", "PIGB", "PIGC", "PIGF", "PIGG", "PIGH", "PIGK", "PIGL", "PIGM",
    "PIGN", "PIGO", "PIGP", "PIGQ", "PIGS", "PIGT", "PIGU", "PIGV", "PIGW",
    "PIGY", "GPAA1", "PGAP2", "PGAP3",
})

NON_GSL_UGCG_QUARANTINE_GENES = frozenset({
    "B3GLCT", "B4GALT7", "POMGNT1", "ST3GAL3", "B4GALT1",
})

SELF_SABOTAGE_QUARANTINE: dict[str, list[tuple[re.Pattern, str]]] = {
    "SRD5A3": [
        (
            re.compile(
                r"dihydrotestosterone|testosterone|androstene|androstan|progesterone|pregnenolone|"
                r"pregnan|dehydroepiandrosterone|androgen|steroid|estradiol|cortisol|\bazelaic acid\b",
                re.I,
            ),
            "SRD5A3-CDG is caused by loss of polyprenol-to-dolichol reduction; steroid 5-alpha-reductase ligands and azelaic acid are not dolichol-pathway rescues.",
        ),
    ],
    "CAD": [
        (
            re.compile(r"leflunomide|teriflunomide|brequinar|vidofludimus|\bDHODH\b", re.I),
            "CAD makes dihydroorotate for DHODH; inhibiting DHODH lowers pyrimidine synthesis further in CAD deficiency.",
        ),
        (
            re.compile(r"\bcarglumic acid\b", re.I),
            "Carglumic acid mimics N-acetylglutamate to activate urea-cycle CPS1 only; it does not activate the CPSase domain of CAD.",
        ),
    ],
    "DHDDS": [
        (
            re.compile(r"alendron|ibandron|minodron|pamidron|risedron|zoledron|neridron|incadron|olpadron|\bFDPS\b", re.I),
            "Nitrogen-containing bisphosphonates inhibit FDPS, depleting the farnesyl-PP substrate needed by DHDDS/NUS1.",
        ),
    ],
    "NUS1": [
        (
            re.compile(r"alendron|ibandron|minodron|pamidron|risedron|zoledron|neridron|incadron|olpadron|\bFDPS\b", re.I),
            "Nitrogen-containing bisphosphonates inhibit FDPS, depleting the farnesyl-PP substrate needed by DHDDS/NUS1.",
        ),
    ],
    "B4GALT1": [
        (
            re.compile(r"\blactose\b", re.I),
            "B4GALT1 makes lactose only with alpha-lactalbumin in lactating mammary gland; lactose is not a deficient N-glycan product in B4GALT1-CDG.",
        ),
        (
            re.compile(r"\bn-acetyl(?:-\s*d-)?glucosamine\b", re.I),
            "N-acetylglucosamine is the glycan acceptor of B4GALT1 rather than its missing UDP-galactose donor.",
        ),
    ],
    "SLC26A2": [
        (
            re.compile(r"\biodide\b|\boxalate\b", re.I),
            "Oxalate and iodide compete with sulfate transport at SLC26A2 and do not restore intracellular sulfate/PAPS.",
        ),
    ],
    "TMEM165": [
        (
            re.compile(r"^calcium\b|\bcalcium gluconate\b|\bcalcium citrate\b|\bcalcium chloride\b|\bcalcium carbonate\b", re.I),
            "Published records on TMEM165 show glycosylation rescue by manganese and D-galactose and none by calcium supplementation.",
        ),
    ],
    "*": [
        (
            re.compile(r"\bon SRD5A3\b|\btarget SRD5A3\b"),
            "SRD5A3 is the polyprenol reductase of dolichol synthesis; inhibiting it lowers dolichol needed for glycosylation.",
        ),
    ],
}

_LITHIUM_IMPA_RX = re.compile(r"\blithium\b|\bIMPA[12]?\b", re.I)
_UGCG_INH_RX = re.compile(r"\b(eliglustat|miglustat|lucerastat|UGCG)\b", re.I)

STRUCTURAL_METAL_SITES: dict[tuple[str, str], str] = {
    ("FKRP", "zinc"): "Zinc is a tightly coordinated structural zinc-finger ion in the FKRP stem domain rather than an exchangeable cofactor.",
    ("NGLY1", "zinc"): "Zinc is structurally bound in the NGLY1 zinc-ribbon domain rather than acting as an exchangeable cofactor.",
    ("CAD", "zinc"): "CAD dihydroorotase coordinates tightly bound structural/active-site zinc; uridine salvage bypasses CAD deficiency.",
    ("PIGN", "zinc"): "PIGN coordinates active-site divalent metal ions inside the ER lumen; oral zinc has no shown ER-lumen rescue.",
    ("PIGO", "zinc"): "PIGO coordinates active-site divalent metal ions inside the ER lumen; oral zinc has no shown ER-lumen rescue.",
    ("PIGG", "zinc"): "PIGG coordinates active-site divalent metal ions inside the ER lumen; oral zinc has no shown ER-lumen rescue.",
}

NUTRIENT_HAZARD_NOTES: dict[str, str] = {
    "zinc": "Excess zinc intake causes copper deficiency (anemia and neutropenia).",
    "manganese": "Excess manganese is neurotoxic and accumulates when liver or bile flow is impaired.",
    "copper": "Excess copper intake is hepatotoxic.",
    "selenium": "Excess selenium intake causes selenosis (hair/nail loss and nerve injury).",
    "iron": "Iron overload damages the liver and heart; iron is given only for documented deficiency.",
    "calcium": "Excess calcium intake causes hypercalcemia and kidney stones.",
    "iodine": "Excess iodide disturbs thyroid function.",
    "iodide": "Excess iodide disturbs thyroid function.",
    "vitamin d3": "Excess vitamin D causes hypercalcemia.",
    "cholecalciferol": "Excess vitamin D causes hypercalcemia.",
    "alpha-tocopherol": "High-dose vitamin E raises bleeding risk.",
    "pyridoxine": "Chronic high-dose pyridoxine causes sensory neuropathy.",
    "pyridoxal": "Chronic high-dose vitamin B6 causes sensory neuropathy.",
    "folic acid": "High-dose folic acid can mask vitamin B12 deficiency.",
    "folinic acid": "High-dose folate can mask vitamin B12 deficiency.",
    "nicotinic acid": "High-dose nicotinic acid causes flushing and liver toxicity.",
    "nicotinate": "High-dose nicotinic acid causes flushing and liver toxicity.",
}

TRACK_B_NON_NUTRIENT_RX = re.compile(
    r"^(h2o|water|pi|ppi|diphosphate|pyrophosphate|nh3|ammonia|urea|hydrogen peroxide|acetate|acetic acid|"
    r"nickel(\s+atom|\(\d+\+\))?|cobalt(\s+atom|\(\d+\+\))?|oxalate|sulfite|galactitol|lactose-6-phosphate|"
    r"galactosylglycerol|chitobiose|"
    r"nad\+|nadh|nadp\+|nadph|amp|adp|atp|gmp|gdp|gtp|cmp|cdp|ctp|ump|udp|utp|coa|coenzyme\s+a|"
    r"prpp|dhap|glucose-1-phosphate|glucose-1,6-bisphosphate|fructose-1,6-bisphosphate)$",
    re.I,
)


def chebi_ids(cell: str) -> set[str]:
    out = set()
    for part in (cell or "").split(";"):
        part = part.strip()
        if part:
            out.add(part if part.startswith("CHEBI:") else "CHEBI:" + part)
    return out


def is_by_product(chebi_cell: str) -> bool:
    return bool(chebi_ids(chebi_cell) & set(BY_PRODUCT_CHEBI))


@dataclass(frozen=True)
class CurationDecision:
    action: str          # "keep", "quarantine", "cap_tier_C"
    max_tier: str | None
    reason: str


def evaluate_gene_compound(gene: str, compound_name: str, detail: str = "", element: str = "") -> CurationDecision:
    g = (gene or "").strip().upper()
    name = (compound_name or "").strip()
    combined = f"{name} {detail}".strip()

    for rx, reason in (*SELF_SABOTAGE_QUARANTINE.get(g, ()), *SELF_SABOTAGE_QUARANTINE.get("*", ())):
        if rx.search(combined):
            return CurationDecision(action="quarantine", max_tier=None, reason=reason)

    if g in GPI_BIOSYNTHESIS_GENES and _LITHIUM_IMPA_RX.search(combined):
        return CurationDecision(
            action="quarantine",
            max_tier=None,
            reason=f"{g} builds the GPI anchor from phosphatidylinositol; inhibiting IMPA1 with lithium depletes myo-inositol and starves the pathway.",
        )

    if g in NON_GSL_UGCG_QUARANTINE_GENES and _UGCG_INH_RX.search(combined):
        return CurationDecision(
            action="quarantine",
            max_tier=None,
            reason=f"{g} acts on protein N-/O-glycans or GAG linkers rather than glycosphingolipid storage; inhibiting glucosylceramide synthase (UGCG) does not target the primary defect.",
        )

    metal_key = (element or "").strip().lower()
    if not metal_key:
        low = name.lower()
        for m in ("zinc", "manganese", "magnesium", "copper", "iron", "calcium", "cobalt", "nickel"):
            if low == m or low.startswith(m + " ") or low.startswith(m + "(") or f"({m})" in low:
                metal_key = m
                break
    if (g, metal_key) in STRUCTURAL_METAL_SITES:
        return CurationDecision(action="cap_tier_C", max_tier="C", reason=STRUCTURAL_METAL_SITES[(g, metal_key)])

    return CurationDecision(action="keep", max_tier=None, reason="")


def nutrient_hazard_note(name: str) -> str:
    low = (name or "").strip().lower()
    for key, sentence in NUTRIENT_HAZARD_NOTES.items():
        if key in low:
            return sentence
    return ""
