"""Frozen protocol constants for the metabolic rescue perturbation screen.

Every number that shapes a result lives here so that the protocol can be hashed
and frozen BEFORE the truth set is scored.  Nothing in this file refers to the
truth set.
"""

PROTOCOL_VERSION = "1.0"

# ----------------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------------
MODEL_NAME = "Human-GEM"
MODEL_TAG = "v2.1.1"
MODEL_COMMIT = "6812be2a5c1504a89ea9e84d770786a84f5f3ce2"
MODEL_SBML_SHA256 = "dc0efd8009a8b680bde7040440f2e3592027dd118833445092ebd8d7bc425ddf"
BIOMASS_RXN = "MAR13082"            # "Generic human cell biomass reaction"

# ----------------------------------------------------------------------------
# Thresholds
# ----------------------------------------------------------------------------
BIOMASS_FRACTION = 0.30             # biomass >= 30 % of the wild-type maximum
LOSS_THRESHOLD = 0.20               # a precursor is "lost" if it loses >= 20 % of WT flux
RESIDUAL_ACTIVITY = 0.10            # hypomorphic state: reactions capped at 10 % of WT flux
SUPPLEMENT_CAP_FACTOR = 15.0        # uptake cap of a supplement = 15 x the lost flux (amendment A1: a 14-sugar LLO
                                    # needs up to 14 mol of one sugar per mol product; a 2x cap truncated those objectives)
RESTORED_HIT_THRESHOLD = 0.50       # gene-level hit: mean restored fraction >= 0.5
RESTORED_REACTION_THRESHOLD = 0.80  # per-objective "restored" call
MIN_PRODUCIBLE_FLUX = 1e-6          # objective is "producible" in WT if max flux > this
FLUX_TOL = 1e-9                     # a reaction "carries flux" if |v| > this in the reference
RESTORED_NOISE = 1e-4               # restored fractions below this are reported as 0
PFBA_SLACK = 1e-7                   # objective kept >= (1 - slack) * optimum in pFBA

# ----------------------------------------------------------------------------
# Defined medium (Human-GEM "Growth on Ham's media" task list, plus ions)
# uptake caps in mmol / gDW / h.  Everything else: uptake closed, secretion open.
# ----------------------------------------------------------------------------
AMINO_ACIDS = ['arginine', 'histidine', 'lysine', 'methionine', 'phenylalanine', 'tryptophan',
               'tyrosine', 'alanine', 'glycine', 'serine', 'threonine', 'aspartate', 'glutamate',
               'asparagine', 'glutamine', 'isoleucine', 'leucine', 'proline', 'valine', 'cysteine']
VITAMINS_AND_LIPIDS = ['thiamin', 'hypoxanthine', 'folate', 'biotin', 'pantothenate', 'choline',
                       'inositol', 'nicotinamide', 'pyridoxine', 'riboflavin', 'thymidine',
                       'aquacob(III)alamin', 'lipoic acid', 'retinoate', 'alpha-tocopherol',
                       'gamma-tocopherol', 'linoleate', 'linolenate']

MEDIUM = {}
for _n in AMINO_ACIDS:
    MEDIUM[_n] = 0.1
MEDIUM['glutamine'] = 0.5
for _n in VITAMINS_AND_LIPIDS:
    MEDIUM[_n] = 0.01
MEDIUM.update({
    'glucose': 1.0,
    'O2': 10.0,
    'H2O': 1000.0,
    'sulfate': 0.1,
    'Pi': 1.0,
    'Fe2+': 0.01,
    'zinc': 0.01,
    'Cu2+': 0.01,
    'Na+': 10.0,
    'K+': 10.0,
    'Ca2+': 10.0,
    'Mg2+': 10.0,
    'chloride': 10.0,
})

# ----------------------------------------------------------------------------
# Objectives: demand reactions "precursor[comp] -> (nothing)", maximised one at a time.
# (objective id, Human-GEM metabolite id, comment)
# ----------------------------------------------------------------------------
OBJECTIVES = [
    ("GDP-Man[c]",    "MAM01951c", "cytosolic GDP-mannose (ALG1/2/11 donor, DPM synthase donor, GDP-fucose precursor)"),
    ("Dol-P-Man[c]",  "MAM01734c", "dolichol-phosphate-mannose, cytosolic leaflet (DPM synthase product)"),
    ("Dol-P-Man[r]",  "MAM01734r", "dolichol-phosphate-mannose, ER lumenal leaflet (after c->r transport; GPI and ALG3/9/12 donor)"),
    ("Dol-P-Glc[r]",  "MAM01731r", "dolichol-phosphate-glucose, ER (ALG6/8/10 donor)"),
    ("LLO[r]",        "MAM00154r", "(Glc)3(GlcNAc)2(Man)9(PP-Dol)1, the complete lipid-linked oligosaccharide precursor in the ER"),
    ("GPI-anchor[r]", "MAM02020r", "complete GPI-anchor precursor in the ER (model name 'gpi heparan sulfate'), before protein attachment"),
    ("UDP-GlcNAc[c]", "MAM03111c", "cytosolic UDP-N-acetylglucosamine"),
    ("UDP-GlcNAc[g]", "MAM03111g", "Golgi-lumen UDP-GlcNAc (needs a c->g transport reaction)"),
    ("UDP-GalNAc[c]", "MAM03110c", "cytosolic UDP-N-acetylgalactosamine"),
    ("UDP-GalNAc[g]", "MAM03110g", "Golgi-lumen UDP-GalNAc"),
    ("UDP-Gal[c]",    "MAM03107c", "cytosolic UDP-galactose"),
    ("UDP-Gal[g]",    "MAM03107g", "Golgi-lumen UDP-galactose"),
    ("UDP-Glc[c]",    "MAM03108c", "cytosolic UDP-glucose"),
    ("CMP-Sia[c]",    "MAM01592c", "cytosolic CMP-N-acetylneuraminate"),
    ("CMP-Sia[g]",    "MAM01592g", "Golgi-lumen CMP-sialic acid (needs SLC35A1 antiport)"),
    ("GDP-Fuc[c]",    "MAM01950c", "cytosolic GDP-L-fucose"),
    ("GDP-Fuc[g]",    "MAM01950g", "Golgi-lumen GDP-L-fucose (needs SLC35C1 antiport)"),
    ("UDP-Xyl[c]",    "MAM03112c", "cytosolic UDP-xylose"),
    ("UDP-Xyl[g]",    "MAM03112g", "Golgi-lumen UDP-xylose"),
    ("UDP-GlcA[c]",   "MAM03109c", "cytosolic UDP-glucuronate"),
    ("UDP-GlcA[g]",   "MAM03109g", "Golgi-lumen UDP-glucuronate"),
    ("PAPS[c]",       "MAM02682c", "cytosolic PAPS (sulfation donor; extra objective, not in the original list)"),
    ("PAPS[g]",       "MAM02682g", "Golgi-lumen PAPS (SLC35B2 antiport; extra objective)"),
]

# ----------------------------------------------------------------------------
# Screens
# ----------------------------------------------------------------------------
INHIBITION_LEVELS = (0.5, 0.9, 1.0)     # suppressor screen: 50 %, 90 %, complete
SUPPRESSOR_VERIFY_STATES = 6            # states used for the exhaustive monotonicity check

# Reaction-id pattern for generic/pooled/lumped or non-supplementable exchange metabolites
EXCLUDE_NAME_SUBSTRINGS = (
    ' pool', 'pool ', 'lipoprotein', 'biomass', 'xenobiotics', 'steroids', 'arachidonate derivatives',
    'gpi_sig', 'glycophosphatidylinositol-(gpi)', 'lepidimoide', 'gm4-pool',
)

# ----------------------------------------------------------------------------
# Suppressor proxy (substrate-redirect candidates).  Literal FBA suppressor screens cannot raise a
# maximised flux (tightening a bound never helps), so candidates are topological competitors of the
# deficient step's substrate, filtered for tolerability in the wild-type model.
# ----------------------------------------------------------------------------
SUPPRESSOR_INHIBITION = 0.90             # 90 % inhibition == pooled residual activity 10 %
SUPPRESSOR_BIOMASS_RETAIN = 0.90         # WT biomass must stay >= 90 % of its maximum
SUPPRESSOR_OBJECTIVE_RETAIN = 0.80       # every precursor must stay >= 80 % of its WT maximum
HUB_DEGREE = 100                         # metabolites in >= 100 reactions are hubs (not traversed)
CHEMBL_MIN_PHASE = 1                     # clinical-stage inhibitors (max_phase >= 1); 4 = approved

# ----------------------------------------------------------------------------
# Amendment A2 (made before any benchmark run): uptake-route audit.  Plausible nutrient-like exchange
# metabolites that have no extracellular -> cell transport reaction in the model but do have a cytosolic
# counterpart get an irreversible, gene-free passive import reaction ("gap-filled uptake").  Flagged in all
# outputs.  Categories considered plausible supplements:
GAPFILL_CATEGORIES = ("monosaccharide", "sugar_alcohol", "amino_sugar", "deoxy_sugar", "nucleoside_or_base",
                      "vitamin_or_cofactor", "amino_acid_or_amine", "fatty_acid_or_organic_acid")
# Categories excluded from hits.csv (kept in rescue_matrix.csv): not plausible oral/parenteral supplements
EXCLUDE_FROM_HITS = ("peptide", "lipid_or_large")
EXCLUDE_NAME_PATTERNS = ("precursor", "component", "glycogenin", "pa6", "glycogen", "starch", "hyaluron", "heparan",
                         "chondroitin", "keratan", "mucin", "oligosaccharide", "bilirubin")

# Amendments A4/A5 (before the benchmark): a supplement that also raises the WILD-TYPE maximum of the objective by more
# than this fraction while the objective is only partially blocked (J_def > 5 % of J_wt) is a nonspecific carbon /
# energy source, not a bypass; hit ranking uses the shortest bypass path
# (reaction steps from the supplement to the objective in the knockout network) as the last tie-break.
NONSPECIFIC_WT_GAIN = 0.05
