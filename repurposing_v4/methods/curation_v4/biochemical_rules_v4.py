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

6. Corrections of 30 Nov 2026: sources that were written from memory and point to unrelated papers are replaced by sources that were checked against
   their abstracts (checked_sources_v4.csv); a lead whose own trial found no benefit says so; and a lead that runs against established dietary
   advice (galactose and lactose in GALE and GALM deficiency) carries that advice as a caveat.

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
        # Corrected on 30 Nov 2026: the two identifiers written here before (PMID 23887874 and 32040548) point to unrelated papers,
        # and the trial that the lead rests on found no benefit (checked against the abstracts, see checked_sources_v4.csv).
        "evidence_summary": (
            "Not supported: in a double-blind placebo-controlled crossover trial of oral magnesium in XMEN disease (the MAGT1 disorder), "
            "EBV levels and the NKG2D marker did not change and the trial was stopped (PMID 34655400; NCT02496676). "
            "A second group found no NKG2D rescue by magnesium in engineered human cells or in a treated patient (PMID 35182234)."
        ),
        "caveat": "Kept in the table only as a record of an idea that was tested and did not help; the evidence argues against pursuing it. Hypothesis for laboratory study, not prescribing advice.",
    },
    {
        "gene": "SLC26A2",
        "compound_name": "N-acetyl-L-cysteine",
        "therapeutic_class": "approved_drug_and_donor",
        "mechanism_role": "intracellular_sulfate_donor_bypass",
        "proposed_tier": "B",
        # Corrected on 30 Nov 2026: PMID 22460903 (cited before) is a physics paper. The CDO1 and PAPS route is not stated in the abstracts of the sources below and is dropped.
        "evidence_summary": (
            "N-acetyl-L-cysteine is a thiol that cells can turn into sulfate, a sulfate source that does not need the SLC26A2 transporter. "
            "In the dtd mouse model of the SLC26A2 disorder it raised cartilage sulfation and partly rescued bone shape (PMID 26206888; PMID 33545117), "
            "and it partly restored sulfation in cells from patients (PMID 14692227)."
        ),
        "caveat": "Preclinical evidence only (mouse and patient-derived cells); cartilage exposure, dose and any skeletal benefit in patients are untested.",
    },
    {
        "gene": "NGLY1",
        "compound_name": "rabeprazole",
        "therapeutic_class": "approved_drug",
        "mechanism_role": "toxic_byproduct_enzyme_inhibitor_ENGASE",
        "proposed_tier": "B",
        # Corrected on 30 Nov 2026: PMID 28530672 and 29066510 (cited before) are unrelated papers, and the Engase deletion only partly rescued the mice.
        "evidence_summary": (
            "In cells without NGLY1, the enzyme ENGASE makes aggregation-prone N-GlcNAc proteins (PMID 25605922), "
            "and deleting Engase partly rescues the lethality and many defects of Ngly1-knockout mice (PMID 28426790). "
            "Rabeprazole was the most potent of the proton pump inhibitors that inhibited ENGASE in a test-tube assay, with an IC50 of about 4.5 micromolar (PMID 28512024)."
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


# 6. Corrections of 30 Nov 2026.
# The frozen metabolic engine (run_metabolic_drug_v4.py) wrote sentences with wrong PubMed identifiers into its hits file.
# Neither the frozen script nor the hits file is edited; the table builder shows the corrected sentence instead (see corrected_rationale).
RETIRED_PMIDS = ("23887874", "32040548", "22460903", "28530672", "29066510")

ENGASE_RABEPRAZOLE_TEXT = (
    "inhibits ENGASE: without NGLY1, ENGASE makes aggregation-prone N-GlcNAc proteins (PMID 25605922), "
    "and deleting Engase partly rescues Ngly1-knockout mice (PMID 28426790). "
    "Rabeprazole was the most potent proton pump inhibitor in a test-tube assay (PMID 28512024)."
)
ENGASE_OTHER_PPI_TEXT = (
    "inhibits ENGASE: without NGLY1, ENGASE makes aggregation-prone N-GlcNAc proteins (PMID 25605922); "
    "deleting Engase partly rescues mice (PMID 28426790). "
    "Same class as rabeprazole, the most potent proton pump inhibitor tested (PMID 28512024); that abstract does not name this drug."
)
NAC_SLC26A2_TEXT = (
    "NAC is a thiol that cells can turn into sulfate without the SLC26A2 transporter; it partly rescued cartilage sulfation and bone shape "
    "in the dtd mouse (PMID 26206888, PMID 33545117) and sulfation in patient cells (PMID 14692227)."
)

# Established dietary advice that runs against a lead that the engines list (checked against the sources named in each sentence).
GALACTOSE_RESTRICTION_CAVEATS: dict[str, str] = {
    "GALE": (
        "In the severe (generalized) form of GALE deficiency infants become ill on milk, and removing galactose and lactose from the diet resolves or prevents the acute illness (PMID 21290786); "
        "the peripheral and intermediate forms are usually well on a normal diet. The evidence argues against this lead."
    ),
    "GALM": (
        "Lactose restriction in infancy is the usual management of galactose mutarotase deficiency (galactosemia type IV), and it prevents or reverses the cataract that can occur (PMID 38762772; PMID 41398038). "
        "Giving galactose runs against that advice, so the evidence argues against this lead."
    ),
}
PAPSS2_SULFATE_CAVEAT = (
    "PAPSS2 is the enzyme that makes activated sulfate (PAPS) from sulfate, so extra sulfate can only help if some working enzyme remains. No study is cited for this lead."
)
_GALACTOSE_ITEM_RX = re.compile(r"^(?:d-)?(?:galactose|lactose)$", re.I)


def corrected_rationale(gene: str, item_name: str, detail: str) -> str:
    """The rationale to show for an engine lead: the engine text, or the corrected sentence when it carries a retired identifier."""
    if not any(pmid in detail for pmid in RETIRED_PMIDS):
        return detail
    g = (gene or "").strip().upper()
    low = (item_name or "").strip().lower()
    if g == "NGLY1" and "ENGASE" in detail:
        return ENGASE_RABEPRAZOLE_TEXT if "rabeprazole" in low else ENGASE_OTHER_PPI_TEXT
    if g == "SLC26A2" and "acetyl" in low and "cysteine" in low:
        return NAC_SLC26A2_TEXT
    raise ValueError(f"no corrected sentence for {g} / {item_name}: {detail[:80]}")


def added_caveats(gene: str, item_name: str) -> list[str]:
    """Caveats that the table builder adds to a row, beyond those of the engines and of the curated records."""
    g = (gene or "").strip().upper()
    low = (item_name or "").strip().lower()
    out: list[str] = []
    if g in GALACTOSE_RESTRICTION_CAVEATS and _GALACTOSE_ITEM_RX.match(low):
        out.append(GALACTOSE_RESTRICTION_CAVEATS[g])
    if g == "PAPSS2" and "acetyl" in low and "cysteine" in low:
        out.append(PAPSS2_SULFATE_CAVEAT)
    return out
