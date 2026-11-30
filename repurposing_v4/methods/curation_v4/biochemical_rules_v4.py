#!/usr/bin/env python3
"""Biochemical curation rules and regression filters for repurposing_v4.

Fixes concrete gene-level biochemical defects audited in repurposing_v3 outputs:
1. Non-glycosylation side-activity quarantine (SRD5A3 steroid hormones such as DHT and androstenedione).
2. Dual-function metal transporter curation (MAGT1 magnesium transport/XMEN context).
3. Prodrug / intracellular donor links and antiport/non-substrate caps (SLC26A2 N-acetyl-L-cysteine -> sulfate/PAPS; iodide cap).
4. Structural vs. catalytic/exchangeable metal separation (structural Zn-ribbon/Zn-finger sites in FKRP, NGLY1, CAD).

5. Self-sabotage quarantine (added 28 Nov 2026): a drug whose stated mechanism is to inhibit an enzyme of the gene's own pathway.
   The engines' own documentation names CAD with leflunomide and DHDDS with alendronate as examples to avoid,
   and the rules above already treat SRD5A3 as the dolichol-pathway enzyme, yet the "upstream inhibitor" layers of the metabolic engine
   still listed them (and 13 more drugs of the same kind) as leads.

Every output is a research hypothesis for bench testing, never clinical advice.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

# 1. Non-glycosylation side-activity quarantine: (gene, regex matching mis-attributed compound name) -> rationale
NON_CDG_SIDE_ACTIVITY_QUARANTINE: dict[str, list[tuple[re.Pattern, str]]] = {
    "SRD5A3": [
        (
            re.compile(
                r"dihydrotestosterone|testosterone|androstene|androstan|progesterone|pregnenolone|"
                r"pregnan|dehydroepiandrosterone|androgen|steroid|estradiol|cortisol",
                re.I,
            ),
            "SRD5A3-CDG is caused by loss of polyprenol-to-dolichol reduction (Cantagrel et al. 2010, Cell); "
            "steroid 5-alpha-reductase / androgen / steroidogenesis pathway annotations do not represent a valid CDG rescue target.",
        ),
    ],
    # Self-sabotage: the lead rests on inhibiting an enzyme that belongs to the pathway of the deficient gene.
    # The pattern is applied to the drug name and to the engine's rationale text, so every drug of the same mechanism is caught.
    "CAD": [
        (
            re.compile(r"leflunomide|teriflunomide|brequinar|vidofludimus|\bDHODH\b", re.I),
            "CAD makes dihydroorotate for DHODH; a DHODH inhibitor lowers pyrimidine synthesis further in CAD deficiency, "
            "where uridine salvage (not inhibition of the pathway) is the established bypass.",
        ),
    ],
    "DHDDS": [
        (
            re.compile(r"alendron|ibandron|minodron|pamidron|risedron|zoledron|neridron|incadron|olpadron|\bFDPS\b", re.I),
            "Nitrogen-containing bisphosphonates inhibit FDPS, which makes farnesyl-PP, the substrate of the DHDDS/NUS1 cis-prenyltransferase; "
            "inhibiting FDPS lowers dolichol synthesis further in DHDDS deficiency.",
        ),
    ],
    "NUS1": [
        (
            re.compile(r"alendron|ibandron|minodron|pamidron|risedron|zoledron|neridron|incadron|olpadron|\bFDPS\b", re.I),
            "Nitrogen-containing bisphosphonates inhibit FDPS, which makes farnesyl-PP, the substrate of the DHDDS/NUS1 cis-prenyltransferase; "
            "inhibiting FDPS lowers dolichol synthesis further in NUS1 deficiency.",
        ),
    ],
    # Applies to every gene: SRD5A3 is the polyprenol reductase of dolichol synthesis (see the SRD5A3 rule below), so a lead whose rationale
    # is "inhibits SRD5A3" lowers dolichol for every dolichol-pathway gene that carries it (ALG5, DOLK, DPAGT1, DPM1 to DPM3, POMT1, POMT2, DHRSX, DHDDS).
    "*": [
        (
            re.compile(r"\bon SRD5A3\b|target SRD5A3\b"),
            "SRD5A3 is the polyprenol reductase of dolichol synthesis; a drug that inhibits it lowers the dolichol that this pathway needs.",
        ),
    ],
    "B4GALT1": [
        (
            re.compile(r"\blactose\b", re.I),
            "B4GALT1 synthesizes lactose only in complex with alpha-lactalbumin in lactating mammary gland; "
            "lactose is not a deficient N-glycan rescue product in B4GALT1-CDG.",
        ),
    ],
    "SLC26A2": [
        (
            re.compile(r"\biodide\b|\boxalate\b", re.I),
            "SLC26A2 (DTDST) deficiency causes intracellular sulfate/PAPS depletion in chondrocytes; "
            "oxalate is a competing toxic anion and iodide is not a cartilage GAG sulfation rescue.",
        ),
    ],
}

# 2. Structural (non-exchangeable) metal-binding proteins where tightly coordinated Zn2+/metal maintains fold
# rather than acting as a mass-action supplementable catalytic/transport cofactor.
STRUCTURAL_METAL_SITES: dict[tuple[str, str], str] = {
    ("FKRP", "zinc"): "Zn2+ is a tightly coordinated structural zinc-finger ion in the FKRP stem domain; ribitol/CDP-ribitol supply, not oral zinc, targets the catalytic defect.",
    ("NGLY1", "zinc"): "Zn2+ is structurally bound in the NGLY1 catalytic/zinc-ribbon domain; zinc supplementation does not address cytosolic ENGASE-mediated N-GlcNAc aggregation.",
    ("CAD", "zinc"): "CAD dihydroorotase coordinates tightly bound structural/catalytic Zn2+; pyrimidine salvage (uridine), not zinc, bypasses CAD deficiency.",
    ("PIGN", "zinc"): "PIGN coordinates structural/active-site divalent metal ions inside the ER lumen; bulk oral zinc has no demonstrated ER-lumen rescue mechanism.",
    ("PIGO", "zinc"): "PIGO coordinates structural/active-site divalent metal ions inside the ER lumen; bulk oral zinc has no demonstrated ER-lumen rescue mechanism.",
    ("PIGG", "zinc"): "PIGG coordinates structural/active-site divalent metal ions inside the ER lumen; bulk oral zinc has no demonstrated ER-lumen rescue mechanism.",
}

# 3. Curated dual-function / intracellular metabolic donor hypotheses missed by v3 UniProt-only layers
# (strictly labelled as curated_mechanistic_hypothesis with explicit human-data / preclinical limits).
CURATED_MECHANISTIC_ADDITIONS: list[dict] = [
    {
        "gene": "MAGT1",
        "compound_name": "magnesium",
        "track_a_name": "magnesium sulfate",
        "track_b_name": "magnesium(2+)",
        "therapeutic_class": "supplement_and_approved_salt",
        "mechanism_role": "transported_metal_homeostasis",
        "proposed_tier": "B",
        "evidence_summary": (
            "MAGT1 functions as both an ER OST-B subunit and a Mg2+ homeostasis regulator (XMEN disease); "
            "oral magnesium (Mg L-threonate / Mg sulfate) was studied in patients to raise intracellular free Mg2+ and NKG2D glycosylation (PMID 23887874; NCT02496676), "
            "with mixed controlled trial results (PMID 32040548)."
        ),
        "caveat": "Randomized controlled data showed limited biochemical normalization compared with early open-label reports; hypothesis for mechanistic and allele-stratified study, not prescribing advice.",
    },
    {
        "gene": "SLC26A2",
        "compound_name": "N-acetyl-L-cysteine",
        "therapeutic_class": "approved_drug_and_donor",
        "mechanism_role": "intracellular_sulfate_donor_bypass",
        "proposed_tier": "B",
        "evidence_summary": (
            "N-acetyl-L-cysteine enters cells independently of the SLC26A2 sulfate transporter and is catabolized via cysteine dioxygenase (CDO1) "
            "to intracellular inorganic sulfate and PAPS, rescuing proteoglycan sulfation and skeletal phenotype in Slc26a2 (dtd) mice (PMID 22460903)."
        ),
        "caveat": "Preclinical mouse rescue only; human chondrocyte/cartilage exposure and skeletal efficacy in diastrophic dysplasia remain untested.",
    },
    {
        "gene": "NGLY1",
        "compound_name": "rabeprazole",
        "therapeutic_class": "approved_drug",
        "mechanism_role": "toxic_byproduct_enzyme_inhibitor_ENGASE",
        "proposed_tier": "B",
        "evidence_summary": (
            "In NGLY1 deficiency, cytosolic ENGASE cleaves misfolded N-glycoproteins into aggregating N-GlcNAc proteins; "
            "genetic Engase deletion rescues lethality in Ngly1-/- mice (PMID 28530672) and proton-pump inhibitors including rabeprazole inhibit human ENGASE in vitro (PMID 29066510)."
        ),
        "caveat": "Preclinical biochemical/cellular ENGASE inhibition; unbound brain drug levels versus ENGASE IC50 and human clinical efficacy in NGLY1-CDG are unestablished.",
    },
    {
        "gene": "PMM2",
        "compound_name": "clodronic acid",
        "therapeutic_class": "approved_drug",
        "mechanism_role": "activator_catabolism_inhibitor_PMM1",
        "proposed_tier": "B",
        "evidence_summary": (
            "PMM1 hydrolyzes glucose-1,6-bisphosphate (Glc-1,6-P2), the endogenous dimer-stabilizing cofactor/activator of PMM2; "
            "PMM1 knockout elevates Glc-1,6-P2 and improves glycosylation in PMM2-CDG patient fibroblasts (PMID 40169095), and clodronate binds/inhibits PMM1 (PMID 38458414)."
        ),
        "caveat": "Cell-based target validation and biophysical binding only; clodronate has poor membrane/CNS permeability and requires cellular exposure bridging and missense-allele stratification (ineffective in biallelic catalytic nulls).",
    },
]


@dataclass(frozen=True)
class CurationDecision:
    action: str  # "keep", "quarantine", "cap_tier_C"
    max_tier: str | None
    reason: str


def evaluate_gene_compound(gene: str, compound_name: str, element: str = "") -> CurationDecision:
    """Evaluate a (gene, compound) hypothesis against biochemical sanity and structural-metal rules."""
    g = (gene or "").strip().upper()
    name = (compound_name or "").strip()
    el = (element or "").strip().lower()

    for rx, reason in (*NON_CDG_SIDE_ACTIVITY_QUARANTINE.get(g, ()), *NON_CDG_SIDE_ACTIVITY_QUARANTINE.get("*", ())):
        if rx.search(name):
            return CurationDecision(action="quarantine", max_tier="E", reason=reason)

    # Check structural metal rule
    metal_key = el
    if not metal_key:
        low = name.lower()
        for m in ("zinc", "manganese", "magnesium", "copper", "iron", "calcium", "cobalt", "nickel"):
            if low == m or low.startswith(m + " ") or f"({m})" in low:
                metal_key = m
                break
    if (g, metal_key) in STRUCTURAL_METAL_SITES:
        return CurationDecision(action="cap_tier_C", max_tier="C", reason=STRUCTURAL_METAL_SITES[(g, metal_key)])

    return CurationDecision(action="keep", max_tier=None, reason="")
