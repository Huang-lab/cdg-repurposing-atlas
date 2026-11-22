"""FROZEN PROTOCOL for the direction-aware target matcher.

Written after probing the public APIs on a handful of genes (GLS, UGCG, SRD5A3, PMM2, SLC37A4) to learn
their schemas, and before the bulk drug-target acquisition and before the benchmark (truth_set.csv) was
evaluated. A docstring-insensitive hash (AST dump without docstrings) of this file is recorded in
results/protocol_frozen.sha256 and benchmark.py refuses to run if it no longer matches, so prose can be
corrected but rules and thresholds cannot change. Do not edit rules after seeing results; if a change is
needed, document it as a protocol amendment in README.md and re-run everything.
"""

PROTOCOL_VERSION = "1.0"

# ---------------------------------------------------------------------------------------------
# 1. Direction vocabulary (rows of cdg_gene_rescue_map.csv -> controlled vocabulary)
# ---------------------------------------------------------------------------------------------
RESTORE = "RESTORE_OR_ACTIVATE"
REDUCE = "REDUCE_OR_INHIBIT"
UNRESOLVED = "UNRESOLVED_OR_BLOCKED"

# Ordered rules on `desired_therapeutic_direction`. First match wins.
# (rule_id, regex (case-insensitive, searched), direction_class, direction_qualifier, rationale)
DIRECTION_RULES = [
    ("D1", r"^BLOCKED", UNRESOLVED, "identity_conflict",
     "Row text states the gene-phenotype identity is blocked (GLS vs glucosidase 1)."),
    ("D2", r"^Unresolved", UNRESOLVED, "no_direction_assigned",
     "Row text says no pharmacological direction is assigned from panel membership alone."),
    ("D3", r"^Resolve variant-level direction", UNRESOLVED, "variant_level_direction_unresolved",
     "Row text says direction must be resolved per variant before activation or inhibition."),
    ("D4", r"global activation/inhibition unresolved", UNRESOLVED, "allele_specific_direction_unresolved",
     "Allele-specific trafficking correction; global activation versus inhibition is explicitly unresolved."),
    ("D5", r"^Correct abnormal localization / homeostasis", UNRESOLVED, "localization_correction_no_activity_direction",
     "Dominant localization phenotype: the desired change is localization, not a signed change in activity."),
    ("D6", r"^Reduce .*do NOT activate", REDUCE, "gain_of_function_excess_product",
     "Gain-of-function / loss of feedback inhibition (GNE sialuria): lowering activity or product is the goal."),
    ("D7", r"^Correct measured allele-specific", RESTORE, "allele_specific_correction",
     "Correct a measured allele-specific biochemical defect; text forbids inhibiting the deficient biosynthesis."),
    ("D8a", r"^Restore OST-A function; any stabilization route requires", RESTORE, "needs_demonstrated_residual_function",
     "Restore function; stabilisation only if residual function is demonstrated."),
    ("D8b", r"^Restore appropriate quality-control function; allele-dependent", RESTORE, "allele_dependent",
     "Restore QC function; allele dependent; generic UPR inhibition not validated."),
    ("D8c", r"^Restore deficient pathway flux; substrate strategies require variant-specific evidence", RESTORE,
     "substrate_strategies_variant_specific", "Restore flux; substrate strategies need variant-level evidence."),
    ("D8d", r"^Restore glycosphingolipid synthesis; substrate-reduction inhibition is not justified", RESTORE,
     "no_substrate_reduction", "Restore synthesis; inhibition-based substrate reduction is explicitly not justified."),
    ("D8", r"^Restore pathway-specific function", RESTORE, "loss_of_function_default",
     "Default loss-of-function row: restore function; inhibiting a deficient enzyme is not rescue."),
]
# Anything not matching a rule above is mapped to UNRESOLVED with qualifier 'unmapped_text' and
# the build step asserts that this never happens on the current map.

# Informational qualifier derived from `rescue_route_assessment` (does not change direction_class).
ROUTE_RULES = [
    ("R1", r"^Residual-function stabilization or gene-specific substrate/cofactor/paralog/bypass is a testable strategy",
     "stabilise_or_bypass_testable"),
    ("R2", r"^Correct gene-specific trafficking / ion / pH defect", "trafficking_ion_pH"),
    ("R3", r"^Separate substrate/cofactor benchmark", "nutrient_cofactor_benchmark_route"),
    ("R4", r"^Phenotype-restricted neuromuscular transmission support", "symptomatic_neuromuscular_route"),
    ("R5", r"^downstream toxic-metabolite reduction", "metabolite_lowering_other_target_route"),
    ("R6", r"downstream|modif|partial|promoter-specific|proposed|Restore degradation", "downstream_or_other_target_route"),
]

# ---------------------------------------------------------------------------------------------
# 2. Action-type normalisation. Each source action label is mapped to (canonical_class, effect)
#    where effect is +1 (raises function of the target), -1 (lowers it) or 0 (not signed).
# ---------------------------------------------------------------------------------------------
# ChEMBL / Open Targets action types (Open Targets reuses the ChEMBL vocabulary).
ACTION_MAP = {
    "ACTIVATOR": ("activator", +1),
    "POSITIVE ALLOSTERIC MODULATOR": ("positive_allosteric_modulator", +1),
    "POSITIVE MODULATOR": ("positive_allosteric_modulator", +1),
    "STABILISER": ("stabiliser", +1),
    "STABILIZER": ("stabiliser", +1),
    "CHAPERONE": ("chaperone", +1),
    "COFACTOR": ("cofactor", +1),
    "OPENER": ("opener", +1),
    "AGONIST": ("agonist", +1),
    "PARTIAL AGONIST": ("agonist", +1),
    "EXOGENOUS PROTEIN": ("replacement", +1),
    "EXOGENOUS GENE": ("replacement", +1),
    "GENE THERAPY": ("replacement", +1),
    # substrate: turned over by the target. Raises flux only if substrate-limited, so it is signed
    # '+' but flagged (see SUBSTRATE_NEEDS_EVIDENCE) and judged 'unresolved' for a restore row.
    "SUBSTRATE": ("substrate", +1),
    "INHIBITOR": ("inhibitor", -1),
    "ANTISENSE INHIBITOR": ("inhibitor", -1),
    "RNAI INHIBITOR": ("inhibitor", -1),
    "BLOCKER": ("inhibitor", -1),
    "ANTAGONIST": ("antagonist", -1),
    "ALLOSTERIC ANTAGONIST": ("antagonist", -1),
    "NEGATIVE ALLOSTERIC MODULATOR": ("negative_modulator", -1),
    "NEGATIVE MODULATOR": ("negative_modulator", -1),
    "INVERSE AGONIST": ("antagonist", -1),
    "DEGRADER": ("degrader", -1),
    "DISRUPTING AGENT": ("inhibitor", -1),
    "GENETIC DISRUPTION": ("inhibitor", -1),
    "SEQUESTERING AGENT": ("inhibitor", -1),
    "CHELATING AGENT": ("inhibitor", -1),
    "CROSS-LINKING AGENT": ("inhibitor", -1),
    "MODULATOR": ("modulator_unspecified", 0),
    "BINDING AGENT": ("binder", 0),
    "RELEASING AGENT": ("other", 0),
    "HYDROLYTIC ENZYME": ("other", 0),
    "PROTEOLYTIC ENZYME": ("other", 0),
    "VACCINE ANTIGEN": ("other", 0),
    "OTHER": ("other", 0),
}
SUBSTRATE_NEEDS_EVIDENCE = True  # substrate '+' is judged 'unresolved' (not 'yes') for RESTORE rows

# DGIdb interaction types (lower-case). Directionality ACTIVATING/INHIBITORY (when given) overrides
# the type-name sign; DIRECTIONALITY_UNCLEAR defers to the type name.
DGIDB_TYPE_MAP = {
    "activator": ("activator", +1),
    "stimulator": ("activator", +1),
    "inducer": ("activator", +1),
    "potentiator": ("positive_allosteric_modulator", +1),
    "positive allosteric modulator": ("positive_allosteric_modulator", +1),
    "positive modulator": ("positive_allosteric_modulator", +1),
    "activating allosteric modulator": ("positive_allosteric_modulator", +1),
    "chaperone": ("chaperone", +1),
    "stabilizer": ("stabiliser", +1),
    "cofactor": ("cofactor", +1),
    "agonist": ("agonist", +1),
    "partial agonist": ("agonist", +1),
    "substrate": ("substrate", +1),
    "inhibitor": ("inhibitor", -1),
    "weak inhibitor": ("inhibitor", -1),
    "gating inhibitor": ("inhibitor", -1),
    "inhibitory allosteric modulator": ("negative_modulator", -1),
    "blocker": ("inhibitor", -1),
    "channel blocker": ("inhibitor", -1),
    "suppressor": ("inhibitor", -1),
    "antagonist": ("antagonist", -1),
    "partial antagonist": ("antagonist", -1),
    "inverse agonist": ("antagonist", -1),
    "negative modulator": ("negative_modulator", -1),
    "antisense oligonucleotide": ("inhibitor", -1),
    "antibody": ("binder", 0),
    "modulator": ("modulator_unspecified", 0),
    "allosteric modulator": ("modulator_unspecified", 0),
    "binder": ("binder", 0),
    "ligand": ("binder", 0),
    "other": ("other", 0),
    "unknown": ("other", 0),
    "n/a": ("other", 0),
}

# Text fallback, used ONLY when the structured action label is non-informative (other/modulator/none).
TEXT_FALLBACK = [
    (r"chaperone", ("chaperone", +1)),
    (r"stabili[sz]er", ("stabiliser", +1)),
    (r"positive (allosteric )?modulator|potentiator", ("positive_allosteric_modulator", +1)),
    (r"activator|agonist", ("activator", +1)),
    (r"inhibitor|antagonist|blocker", ("inhibitor", -1)),
]

# ---------------------------------------------------------------------------------------------
# 3. Direction compatibility (row class x effect of the agent on the protein it acts on)
# ---------------------------------------------------------------------------------------------
# value: yes / no / unresolved
COMPAT = {
    RESTORE: {+1: "yes", -1: "no", 0: "unresolved"},
    REDUCE: {+1: "no", -1: "yes", 0: "unresolved"},
    UNRESOLVED: {+1: "unresolved", -1: "unresolved", 0: "unresolved"},
}
# Documented substrate-redirect rationales that downgrade an inhibitor of a RESTORE row from 'no' to
# 'unresolved'. Key: (row gene, gene symbol of the inhibited protein). Entries must be independent
# of the truth set. Intentionally empty: no tier 1 or tier 2 inhibitor in this panel has a
# documented redirect rationale of this form, so every such inhibitor is 'no'.
SUBSTRATE_REDIRECT_RATIONALES: dict = {}

# ---------------------------------------------------------------------------------------------
# 4. Tiers and thresholds
# ---------------------------------------------------------------------------------------------
TIER_DIRECT = "T1_direct_single_protein"
TIER_COMPLEX = "T1c_direct_complex_or_family"
TIER_PARALOG = "T2_paralog_isozyme"
TIER_SIGNED = "T3_signed_upstream_hypothesis"
TIER_BASE_SCORE = {TIER_DIRECT: 4.0, TIER_COMPLEX: 3.0, TIER_PARALOG: 2.0, TIER_SIGNED: 1.0}
DIRECTION_WEIGHT = {"yes": 1.0, "unresolved": 0.25, "no": 0.0}
SOURCE_BONUS = 0.1  # added per additional independent source supporting the same (gene, agent, tier)

# Potency: pChEMBL >= 5 corresponds to <= 10 uM for IC50, Ki, Kd, EC50, XC50, AC50, Potency (nM-standardised).
PCHEMBL_MIN = 5.0
ACTIVITY_MAX_PAGES = 3  # at most 3000 activity records are paged per target (total_count is always recorded)

# Paralog / isozyme tier: Ensembl Compara within-species paralogues (via Open Targets `homologues`).
PARALOG_MIN_PCT_ID = 30.0        # min(query %id, target %id) when the pair shares a full EC number
PARALOG_MIN_PCT_ID_NO_EC = 40.0  # stricter when neither protein has an EC number: same UniProt family required
PARALOG_HOMOLOGY_TYPES = ("within_species_paralog", "other_paralog")  # human-human only (speciesId 9606); Compara labels old duplications other_paralog
PARALOG_SPECIES_ID = "9606"

# ---------------------------------------------------------------------------------------------
# 5. Stage normalisation
# ---------------------------------------------------------------------------------------------
STAGE_ORDER = ["unknown", "preclinical", "phase1", "phase2", "phase3", "approved"]


def stage_from_chembl_phase(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return "unknown"
    if x >= 4:
        return "approved"
    if x >= 3:
        return "phase3"
    if x >= 2:
        return "phase2"
    if x >= 0.5:
        return "phase1"
    if x >= 0:
        return "preclinical"
    return "unknown"


def stage_from_ot(v):
    if not v:
        return "unknown"
    v = str(v).upper()
    if v in ("APPROVAL", "APPROVED"):
        return "approved"
    if v in ("PHASE_3", "PHASE_2_3", "PHASE_3_4", "PHASE_4"):
        return "phase3" if v != "PHASE_4" else "approved"
    if v in ("PHASE_2", "PHASE_1_2"):
        return "phase2"
    if v in ("PHASE_1", "EARLY_PHASE_1"):
        return "phase1"
    if v in ("PRECLINICAL", "PRE_CLINICAL"):
        return "preclinical"
    return "unknown"


def max_stage(*stages):
    best = "unknown"
    for s in stages:
        if STAGE_ORDER.index(s) > STAGE_ORDER.index(best):
            best = s
    return best


# Endogenous nutrients / cofactors, for intervention_class only (never used to decide direction).
NUTRIENT_NAMES = {
    "D-MANNOSE", "MANNOSE", "D-GALACTOSE", "GALACTOSE", "L-FUCOSE", "FUCOSE", "URIDINE", "URIDINE TRIACETATE",
    "N-ACETYL-D-GLUCOSAMINE", "N-ACETYLGLUCOSAMINE", "GLUCOSE", "DEXTROSE", "L-ASPARTIC ACID", "ASPARTIC ACID",
    "L-GLUTAMIC ACID", "GLUTAMIC ACID", "L-GLUTAMINE", "GLUTAMINE", "RIBITOL", "INOSITOL", "MYO-INOSITOL",
}
COFACTOR_NAMES = {
    "MANGANESE", "MANGANESE SULFATE", "ZINC", "ZINC SULFATE", "ZINC ACETATE", "NADIDE", "NICOTINAMIDE ADENINE DINUCLEOTIDE",
    "NAD", "COENZYME-I", "PYRIDOXAL PHOSPHATE", "PYRIDOXINE", "RIBOFLAVIN", "FOLIC ACID", "BIOTIN", "MAGNESIUM",
    "MAGNESIUM SULFATE", "MAGNESIUM CHLORIDE", "CALCIUM", "COPPER",
}


# ---------------------------------------------------------------------------------------------
# 6. Exploratory tier T3, claim verification, and chemical-matter definition (all fixed before benchmarking)
# ---------------------------------------------------------------------------------------------
T3_REQUIRE_SIGNOR = True          # only SIGNOR-curated signed edges (accessed via OmniPath); other signed edges are listed, not used
T3_REQUIRE_PUBMED = True          # at least one PubMed reference on the edge
T3_AGENT_STAGE = "approved"       # approved agents only, with a recorded signed action on the regulator
# A typed DGIdb-only claim is checked against the drug's recorded mechanism targets in Open Targets (ChEMBL-derived).
# Verdict 'contradicted' (the drug has recorded targets and the protein is not among them) quarantines the claim.
DGIDB_VERIFY_AGAINST_DRUG_MOA = True
# Chemical matter for a gene (any of): (L1) a recorded-mechanism drug or clinical candidate on the protein
# (ChEMBL REST or Open Targets), (L2) a potent bioactive compound: ChEMBL pChEMBL >= PCHEMBL_MIN on the single-protein target,
# or (fallback/cross-check) PubChem record with exact/'<' IC50, Ki, Kd, EC50, AC50 or Potency <= 10 uM,
# (L3) any other claim: DGIdb interaction (typed or not), Open Targets chemical probe.
PUBCHEM_MAX_UM = 10.0
# Scope of the direct-target method for the truth-set audit: a (gene, intervention) pair is in scope iff the intervention's
# recorded targets (Open Targets/ChEMBL drug mechanism or DGIdb drug interactions) include the gene (T1/T1c), a selected
# same-reaction paralog (T2) or a SIGNOR-curated signed regulator of the gene (T3).
