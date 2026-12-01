#!/usr/bin/env python3
"""The CDG literature test and the retrodiction of the curated treatments (protocol section 8.3), and two descriptive analyses.

Nothing here is a blind test. The rule modules were frozen before the graded harvest was read, but some rules were written after a known CDG answer was seen
(`methods/MOTIVATED_BY_TRUTH.csv`), the graded literature is abstracts read by model graders, and many items are well studied in general. Every analysis is a description.
The definitions below were fixed before any result was computed and are written as constants (they are also printed in the report and in the findings file).

A. The registered literature test (protocol 8.3). The unit is a pair (gene, item) and any disease form of the gene counts. A lead of a rule family F on a gene is a pair of the
   frozen table of leads (`stack_v5/cdg_predictions_v5.csv`) where at least one rule of `rules_that_fire` belongs to F; the family `negative` is no treatment lead and is not tested.
   Evidence is at least one graded row (`evidence/evidence_graded_v5.csv.gz`) for the pair with level E3, E4 or E5 and a direction of benefit or mixed, where the pair is none of the
   curated pairs: every pair that matches one of the 33 curated rows is dropped from the leads and from the controls, and the rows flagged as curated are not evidence.
   The controls of F are the pairs (g', i) where i is an item that F lists as a lead on a harvested gene, g' is a harvested gene where F does not list i, and the pair is not curated.
   Statistic: risk difference of the two shares, a one-sided Fisher exact test (leads have more evidence), and a bootstrap of the risk difference over genes (leads and controls follow
   their gene). "Confirmed" needs a risk difference of at least 0.10 and p below 0.05. Sensitivity rows carry no verdict.
   Identity of an item: the key of the evidence table (equivalence group, else library identifier, else a name key), taken from the library item that the table of leads shows.
   The ranker scores a ChEMBL parent and gives all library forms of a parent one score, so the forms of one parent are one lead for the model; this matters for the hexose parent
   that holds glucose, galactose and mannose. The primary test uses the registered identity (the item as listed) and a sensitivity row uses all forms of the parent.
B. The retrodiction of the curated treatments by the frozen model (which has seen no CDG label), with the rules that were written after a known answer flagged, and with whole treatment
   families left out of the training labels in turn: the rule records are refitted by the functions of `stack_v5.py` on the development and block B labels without the labels of the
   family, and the K1 score, the bar and the display rule are recomputed for the curated pairs of the family.
C. Leads per known success, by family (descriptive).
D. The stability of the shown predicted leads under a cluster bootstrap of the training disease clusters (descriptive).

Only the files that the frozen ranker itself reads are read as labels (the development and block B files); no sealed or held-out label file is opened by this module.
This work is for non-commercial research use only. Every lead is a hypothesis for the bench and never a recommendation.

usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/cdg_literature_test_v5.py
"""
from __future__ import annotations

import contextlib
import copy
import io
import math
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(HERE / "stack_v5"))
sys.path.insert(0, str(V5 / "evidence"))
import cdg_predictions_v5 as predictions  # noqa: E402
import consolidate_v3_records_v5 as consolidation  # noqa: E402
import paths_v5  # noqa: E402
import stack_v5 as stack  # noqa: E402
from io_v5 import sha256_file, write_csv, write_json, write_text  # noqa: E402

# ---------------------------------------------------------------------------------------------------------------------------------- the definitions (fixed before any result)
SEED = 20261130                     # the seed of every resample of this module
BOOTSTRAP_DRAWS = 2000              # resamples of genes for the risk difference
STABILITY_DRAWS = 1000              # resamples of the training disease clusters for the stability of the shown leads
INTERVAL = (2.5, 97.5)              # the 95 percent percentile interval
MIN_RISK_DIFFERENCE, ALPHA = 0.10, 0.05      # a family is confirmed when the risk difference is at least the first and the one-sided Fisher p is below the second
TRACKS = ("drug", "nutrient")
TESTED_FAMILIES = ("supply", "reduce", "direct", "indirect")          # the treatment families of the rule table (the family `negative` is not a treatment lead)
NEGATIVE_FAMILY = "negative"
DONOR_RULE, DONOR_FAMILY = "DONOR_LOADING_TRANSPORTER", "donor_loading"   # the donor-loading layer is no rule family of the table; it is described and carries no verdict
EVIDENCE_LEVELS = ("E3", "E4", "E5")
EVIDENCE_DIRECTIONS = ("benefit", "mixed")
POSITIVE_LABELS = ("positive_strict", "positive_weak")           # the curated rows that are positive treatments (21 of the 33)
VERDICT_CONFIRMED, VERDICT_NOT_CONFIRMED = "confirmed", "not confirmed"
VERDICT_NOT_APPLICABLE, VERDICT_DESCRIBED = "not applicable", "described only"

# The treatment families that are left out in turn (analysis B), defined once here from the classes of the curated items and before any computation. A member is an item of the library by
# its exact name (an equivalence group counts as the item), by a tag of the library (`role:vitamin`), by the metal flag of the cofactor evidence that the rules use, or by an ATC class of
# the library (for the drug classes only, and never for an item that is also a supplement, such as tryptophan or glucosamine, which the ATC lists as an antidepressant and an NSAID).
# A training label belongs to the family when the ChEMBL parent of its item is the parent of a member, because the ranker cannot tell the forms of one parent apart.
TREATMENT_FAMILIES = {
    "sugar_donors_and_precursors": {"names": ("mannose", "galactose", "L-fucose", "N-acetyl-D-mannosamine", "uridine", "uridine triacetate", "ribitol")},
    "metals_and_vitamins": {"names": ("manganese", "zinc acetate", "cyanocobalamin", "alpha-tocopherol"), "tags": ("role:vitamin", "role:provitamin"), "metal_flag": True},
    "sglt2_inhibitors": {"names": ("empagliflozin", "dapagliflozin", "canagliflozin", "ertugliflozin", "sotagliflozin", "ipragliflozin", "tofogliflozin", "bexagliflozin", "luseogliflozin"), "atc": ("A10BK",)},
    "chaperones_and_glycosphingolipid_lowering": {"names": ("miglustat", "eliglustat", "migalastat", "lucerastat", "venglustat", "duvoglustat", "ambroxol", "arimoclomol", "sodium phenylbutyrate", "glycerol phenylbutyrate")},
    "statins": {"names": ("atorvastatin", "simvastatin", "lovastatin", "pravastatin", "rosuvastatin", "fluvastatin", "pitavastatin", "cerivastatin", "mevastatin"), "atc": ("C10AA",)},
    "aldose_reductase_inhibitors": {"names": ("govorestat", "epalrestat", "tolrestat", "fidarestat", "ranirestat", "sorbinil"), "atc": ("A10XA",)},
    "downstream_modifier_drugs": {"names": ("prochlorperazine", "quetiapine", "trimipramine", "lithium", "lithium carbonate", "lithium citrate", "ibuprofen", "hydroxypropyl-beta-cyclodextrin"),
                                  "atc": ("N05A", "N06A", "M01A")},
}

# The rows of MOTIVATED_BY_TRUTH.csv that are about a rule (the first words of the column `item`), and the rows that are about a filter or about no rule at all.
MOTIVATED_RULE_ROWS = {
    "Pathway-inhibitor rule limited to the Reactome Metabolism tree": ("M1_reactome",),
    "No activator transfer from a paralog to a loss-of-function gene": ("T2",),
    "Mapped accumulation engine": ("FA_lever",),
    "Donor loading of nucleotide-sugar transporters": (DONOR_RULE,),
}
MOTIVATED_FILTER_ROWS = ("Curated list of degradative genes", "By-product species", "Mechanisms are not inherited", "Hand-written CDG gap-fills")

# the paths of the inputs and outputs
PREDICTIONS_FILE = HERE / "stack_v5" / "cdg_predictions_v5.csv"
GRADED_FILE = V5 / "evidence" / "evidence_graded_v5.csv.gz"
CONSOLIDATED_FILE = V5 / "evidence" / "evidence_v3_consolidated_v5.csv.gz"
HARVEST_FILE = V5 / "evidence" / "harvest" / "harvest_index_v5.csv.gz"
TRUTH_FILE = paths_v5.V3 / "shared" / "truth_set.csv"
MOTIVATED_FILE = V5 / "methods" / "MOTIVATED_BY_TRUTH.csv"
OUT_DIR = HERE / "results" / "cdg_literature"
REPORT = HERE / "results" / "CDG_LITERATURE_TEST_V5.md"
FILES = {"family": "family_test_v5.csv", "sensitivity": "family_test_sensitivity_v5.csv", "retrodiction": "retrodiction_v5.csv",
         "leave_out": "retrodiction_leave_family_out_v5.csv", "per_success": "leads_per_success_v5.csv", "stability": "lead_stability_v5.csv"}
FINDINGS_NAME = "findings_cdg_v5.json"
EM_DASH = chr(0x2014)


# ---------------------------------------------------------------------------------------------------------------------------------- small helpers
def as_bool(value) -> bool:
    return bool(value) if isinstance(value, (bool, np.bool_)) else str(value) == "True"


def split_cell(cell) -> list[str]:
    return [x for x in str(cell).split(";") if x]


def join(items) -> str:
    return ";".join(sorted(set(items)))


def rounded(value: float, digits: int = 4):
    return "" if value is None or (isinstance(value, float) and math.isnan(value)) else round(float(value), digits)


def significant(value: float, digits: int = 4):
    return "" if value is None or (isinstance(value, float) and math.isnan(value)) else float(f"{float(value):.{digits}g}")


def share(part: int, whole: int):
    return rounded(part / whole) if whole else ""


def typed_predictions(frame: pd.DataFrame) -> pd.DataFrame:
    """The table of leads with typed columns; it reads the committed table (text) and a table built in memory (typed) alike."""
    out = frame.copy()
    for column in ("above_the_bar", "donor_loading", "generic_metabolite", "best_rule_tested"):
        out[column] = [as_bool(v) for v in out[column]]
    out["k1_score"] = out["k1_score"].astype(float)
    out["best_record"] = pd.to_numeric(out["best_record"].replace("", np.nan), errors="coerce")
    for column in ("gene", "track", "parent", "therapeutic_id", "name", "best_rule", "rules_that_fire", "rules_above_the_bar", "negative_rule"):
        out[column] = out[column].fillna("").astype(str)
    return out.reset_index(drop=True)


def shown_mask(rows: pd.DataFrame) -> pd.Series:
    """The display rule of the table builder (`shown_predictions` of `atlas_v5/build_atlas_v5.py`): above the bar, no negative rule, not a generic metabolite."""
    return rows["above_the_bar"] & (rows["negative_rule"] == "") & ~rows["generic_metabolite"]


# ---------------------------------------------------------------------------------------------------------------------------------- the inputs
@dataclass
class Inputs:
    predictions: pd.DataFrame           # the frozen table of leads, typed
    graded: pd.DataFrame                # the graded literature, text
    curated: pd.DataFrame               # the 33 curated rows of the consolidated table, text
    truth: pd.DataFrame                 # the curated truth set, text
    motivated: pd.DataFrame             # MOTIVATED_BY_TRUTH.csv, text
    harvested: tuple[str, ...]          # the genes that were harvested, sorted
    cdg_genes: tuple[str, ...]          # the 198 genes of the CDG table
    library: consolidation.Library
    tracks: dict[str, stack.TrackLibrary]
    table: stack.RuleTable


def read_text_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def load_inputs() -> Inputs:
    consolidated = read_text_table(CONSOLIDATED_FILE)
    harvest = read_text_table(HARVEST_FILE)
    return Inputs(
        predictions=typed_predictions(read_text_table(PREDICTIONS_FILE)), graded=read_text_table(GRADED_FILE),
        curated=consolidated[consolidated["from_curated_truth_set"] == "True"].reset_index(drop=True), truth=read_text_table(TRUTH_FILE), motivated=read_text_table(MOTIVATED_FILE),
        harvested=tuple(sorted(set(harvest["gene"]))), cdg_genes=tuple(sorted(set(read_text_table(predictions.CDG_GENES)["gene"]))),
        library=consolidation.Library(), tracks={track: stack.TrackLibrary(track) for track in TRACKS}, table=stack.RuleTable())


def input_hashes() -> dict[str, str]:
    files = {"predictions": PREDICTIONS_FILE, "graded_evidence": GRADED_FILE, "curated_rows": CONSOLIDATED_FILE, "harvest_index": HARVEST_FILE, "truth_set": TRUTH_FILE,
             "motivated_by_truth": MOTIVATED_FILE, "rule_table": stack.RULE_TABLE, "training_labels_dev": stack.TRAINING_TRUTH[0], "training_labels_b": stack.TRAINING_TRUTH[1]}
    return {name: sha256_file(path) for name, path in files.items()}


# ---------------------------------------------------------------------------------------------------------------------------------- the rules that were written after a known answer
def motivated_rule_table(motivated: pd.DataFrame) -> dict[str, tuple[str, tuple[str, ...]]]:
    """rule -> (the item of the row of MOTIVATED_BY_TRUTH.csv, the curated truth identifiers that the row names). Every row of the file is either about a rule or about a filter."""
    items = list(motivated["item"])
    for prefix in (*MOTIVATED_RULE_ROWS, *MOTIVATED_FILTER_ROWS):
        found = [i for i in items if i.startswith(prefix)]
        assert len(found) == 1, f"MOTIVATED_BY_TRUTH.csv must hold exactly one row that starts with {prefix!r}, found {len(found)}"
    assert len(items) == len(MOTIVATED_RULE_ROWS) + len(MOTIVATED_FILTER_ROWS), "a row of MOTIVATED_BY_TRUTH.csv is neither a rule row nor a filter row of this module"
    out: dict[str, tuple[str, tuple[str, ...]]] = {}
    for prefix, rules in MOTIVATED_RULE_ROWS.items():
        row = motivated[motivated["item"].str.startswith(prefix)].iloc[0]
        for rule in rules:
            out[rule] = (row["item"], truth_ids_of_cell(row["truth_ids"]))
    return out


def truth_ids_of_cell(cell: str) -> tuple[str, ...]:
    """The curated identifiers at the start of the cell (`T09;T10 (empagliflozin ...)`); a cell that starts with `none` names none, whatever its prose says."""
    found = re.match(r"^((?:T\d{2};?)+)", cell.strip())
    return tuple(x for x in found.group(1).split(";") if x) if found else ()


# ---------------------------------------------------------------------------------------------------------------------------------- the leads, as pairs of a gene and an item
def key_of(library: consolidation.Library, t4: str) -> str:
    """The key of the evidence table for a library identifier: the equivalence group if there is one, else the identifier."""
    return library.group_of_t4.get(t4) or t4


def forms_keys(inputs: Inputs, track: str, parent: str, tid: str) -> frozenset[str]:
    """The keys of every library form of the parent that a row stands for (the ranker scores the parent); a donor-loading row stands for its own sugar only."""
    forms = inputs.tracks[track].forms.get(parent) or [tid]
    return frozenset({key_of(inputs.library, t) for t in forms} | {key_of(inputs.library, tid)})


def family_of_rule(table: stack.RuleTable, rule: str) -> str:
    return DONOR_FAMILY if rule == DONOR_RULE else table.family(rule)


def build_listing(frame: pd.DataFrame, table: stack.RuleTable, key: Callable[[str], str], forms: Callable[[str, str, str], frozenset], motivated_rules: frozenset[str] = frozenset()) -> pd.DataFrame:
    """One row for every row of the table of leads that at least one positive rule reaches (a row that only a negative rule reaches is no treatment lead), with its item key,
    the keys of all forms of its parent, the families of the rules that fire, the families of the rules above the bar, and the same without the rules that were written after a known answer."""
    rows = []
    for r in frame.itertuples(index=False):
        rules, above = split_cell(r.rules_that_fire), split_cell(r.rules_above_the_bar)
        if not rules:
            continue
        clean, clean_above = [x for x in rules if x not in motivated_rules], [x for x in above if x not in motivated_rules]
        rows.append({"gene": r.gene, "track": r.track, "tid": r.therapeutic_id, "parent": r.parent, "name": r.name, "key": key(r.therapeutic_id), "form_keys": forms(r.track, r.parent, r.therapeutic_id),
                     "rules": tuple(sorted(rules)), "families": frozenset(family_of_rule(table, x) for x in rules), "above_families": frozenset(family_of_rule(table, x) for x in above),
                     "clean_families": frozenset(family_of_rule(table, x) for x in clean), "clean_above_families": frozenset(family_of_rule(table, x) for x in clean_above),
                     "above": bool(r.above_the_bar), "generic": bool(r.generic_metabolite), "negative": r.negative_rule != "", "donor": bool(r.donor_loading), "k1": float(r.k1_score)})
    return pd.DataFrame(rows)


@dataclass(frozen=True)
class Variant:
    """One reading of the test: the registered one (`PRIMARY`) or a sensitivity row."""
    name: str
    tracks: tuple[str, ...] = TRACKS
    levels: tuple[str, ...] = EVIDENCE_LEVELS
    directions: tuple[str, ...] | None = EVIDENCE_DIRECTIONS      # None: any direction
    scopes: tuple[str, ...] | None = None                          # None: any scope
    bar_only: bool = False                                         # a lead of F is a pair with a rule of F above the bar
    drop_generic: bool = False
    drop_motivated: bool = False                                   # the rules named in MOTIVATED_BY_TRUTH.csv do not count
    identity: str = "listed"                                       # "listed": the item as the table lists it (registered); "parent": every form of its ChEMBL parent


PRIMARY = Variant("registered")
SENSITIVITY = (
    Variant("evidence_e4_or_higher", levels=("E4", "E5")),
    Variant("evidence_any_direction", directions=None),
    Variant("leads_above_the_bar", bar_only=True),
    Variant("drug_track_alone", tracks=("drug",)),
    Variant("nutrient_track_alone", tracks=("nutrient",)),
    Variant("not_generic_metabolites", drop_generic=True),
    Variant("evidence_about_the_cause", scopes=("cause",)),
    Variant("identity_by_parent", identity="parent"),
    Variant("without_motivated_rules", drop_motivated=True),
)
VARIANT_LABELS = {
    "evidence_e4_or_higher": "evidence at E4 or higher only",
    "evidence_any_direction": "evidence in any direction at E3 or higher",
    "leads_above_the_bar": "leads above the bar only",
    "drug_track_alone": "drug track alone",
    "nutrient_track_alone": "nutrient track alone",
    "not_generic_metabolites": "leads that are not generic metabolites",
    "evidence_about_the_cause": "evidence about the cause only (scope cause)",
    "identity_by_parent": "every form of the ChEMBL parent counts as the item",
    "without_motivated_rules": "without the rules named in MOTIVATED_BY_TRUTH.csv",
}


def row_families(row, variant: Variant) -> frozenset[str]:
    if variant.drop_motivated:
        return row.clean_above_families if variant.bar_only else row.clean_families
    return row.above_families if variant.bar_only else row.families


def listed_by_family(listing: pd.DataFrame, family: str, variant: Variant) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """(genes, keys): for every item that the family lists, the genes where it lists it (harvested or not) and the keys by which the item is looked up."""
    genes: dict[str, set[str]] = defaultdict(set)
    keys: dict[str, set[str]] = defaultdict(set)
    for r in listing.itertuples(index=False):
        if r.track not in variant.tracks or (variant.drop_generic and r.generic) or (variant.bar_only and not r.above) or family not in row_families(r, variant):
            continue
        genes[r.key].add(r.gene)
        keys[r.key] |= set(r.form_keys) if variant.identity == "parent" else {r.key}
    return genes, keys


# ---------------------------------------------------------------------------------------------------------------------------------- evidence and curated pairs
def evidence_index(frame: pd.DataFrame, variant: Variant, exclude_curated: bool = True) -> set[tuple[str, str]]:
    """The pairs (gene, item key) with at least one graded row of a level and a direction that count, leaving out the rows flagged as curated (unless told otherwise)."""
    keep = frame["gene"].ne("") & frame["item_key"].ne("") & frame["e_level_derived"].isin(variant.levels)
    if variant.directions is not None:
        keep &= frame["direction"].isin(variant.directions)
    if variant.scopes is not None:
        keep &= frame["scope"].isin(variant.scopes)
    if exclude_curated:
        keep &= frame["from_curated_truth_set"].ne("True") & frame["matches_curated_truth_pair"].ne("True")
    sub = frame[keep]
    return set(zip(sub["gene"], sub["item_key"]))


def curated_index(rows: pd.DataFrame) -> set[tuple[str, str]]:
    """The pairs (gene, item key) of curated rows; the components of a combination count as well, so that a lead for one of them is a curated pair."""
    out = set()
    for gene, key, parts in zip(rows["gene"], rows["item_key"], rows["combination_components"]):
        out.add((gene, key))
        out |= {(gene, part) for part in split_cell(parts)}
    return out


def positive_curated_index(inputs: Inputs) -> set[tuple[str, str]]:
    positives = set(inputs.truth[inputs.truth["label"].isin(POSITIVE_LABELS)]["truth_id"])
    return curated_index(inputs.curated[inputs.curated["source_row_id"].isin(positives)])


# ---------------------------------------------------------------------------------------------------------------------------------- the statistic
def fisher_greater(with_evidence_leads: int, leads: int, with_evidence_controls: int, controls: int) -> float:
    """One-sided Fisher exact p of the table (leads, controls) by (evidence, no evidence): the alternative is that the leads have more evidence."""
    if leads == 0 or controls == 0:
        return float("nan")
    table = [[with_evidence_leads, leads - with_evidence_leads], [with_evidence_controls, controls - with_evidence_controls]]
    return float(fisher_exact(table, alternative="greater").pvalue)


def risk_difference(with_evidence_leads: int, leads: int, with_evidence_controls: int, controls: int) -> float:
    if leads == 0 or controls == 0:
        return float("nan")
    return with_evidence_leads / leads - with_evidence_controls / controls


def bootstrap_interval(by_gene: np.ndarray, draws: int = BOOTSTRAP_DRAWS, seed: int = SEED) -> tuple[float, float, int]:
    """The percentile interval of the risk difference over resamples of the genes with replacement: `by_gene` has one row per gene and the columns
    (leads, leads with evidence, controls, controls with evidence); a resample takes the leads and the controls of a gene with the gene. Draws with no lead or no control are skipped and counted."""
    rng = np.random.default_rng(seed)
    n_genes = by_gene.shape[0]
    values, skipped = [], 0
    for _ in range(draws):
        weight = np.bincount(rng.integers(0, n_genes, n_genes), minlength=n_genes)
        leads, lead_hits, controls, control_hits = (int(x) for x in weight @ by_gene)
        if leads == 0 or controls == 0:
            skipped += 1
            continue
        values.append(lead_hits / leads - control_hits / controls)
    if not values:
        return float("nan"), float("nan"), skipped
    low, high = np.percentile(np.array(values), list(INTERVAL))
    return float(low), float(high), skipped


def count_family(genes: dict[str, set[str]], keys: dict[str, set[str]], harvested: tuple[str, ...], evidence: set, curated: set) -> dict:
    """The leads and the controls of one family and the counts that the test needs.
    Leads: pairs that the family lists on a harvested gene and that are not curated. Controls: for every item of those leads, the harvested genes where the family does not list it,
    again without the curated pairs. A pair has evidence when any key of its item has a qualifying graded row on its gene."""
    where = {g: n for n, g in enumerate(harvested)}
    on_harvested = set(harvested)

    def is_curated(gene: str, item: str) -> bool:
        return any((gene, k) in curated for k in keys[item])

    def has_evidence(gene: str, item: str) -> bool:
        return any((gene, k) in evidence for k in keys[item])

    by_gene = np.zeros((len(harvested), 4), dtype=np.int64)
    listed = dropped = 0
    leads: list[tuple[str, str]] = []
    for item in sorted(genes):
        for gene in sorted(genes[item] & on_harvested):
            listed += 1
            if is_curated(gene, item):
                dropped += 1
                continue
            leads.append((gene, item))
            by_gene[where[gene], 0] += 1
            by_gene[where[gene], 1] += has_evidence(gene, item)
    items = sorted({item for _, item in leads})
    controls: list[tuple[str, str]] = []
    for item in items:
        for gene in harvested:
            if gene in genes[item] or is_curated(gene, item):
                continue
            controls.append((gene, item))
            by_gene[where[gene], 2] += 1
            by_gene[where[gene], 3] += has_evidence(gene, item)
    return {"listed": listed, "curated_dropped": dropped, "leads": len(leads), "items": len(items), "controls": len(controls), "by_gene": by_gene,
            "lead_pairs": leads, "control_pairs": controls}


def family_row(counts: dict, family: str, harvested: tuple[str, ...], genes_with_evidence: set[str], draws: int = BOOTSTRAP_DRAWS, seed: int = SEED) -> dict:
    """The row of the test for one family. The last two columns say how well studied the genes are: of the genes that carry a lead, how many have a qualifying graded row on any item, and the
    same for all harvested genes, because a gene that is studied a lot gives every item more chance of evidence."""
    by_gene = counts["by_gene"]
    n1, a, n0, c = int(by_gene[:, 0].sum()), int(by_gene[:, 1].sum()), int(by_gene[:, 2].sum()), int(by_gene[:, 3].sum())
    rd, p = risk_difference(a, n1, c, n0), fisher_greater(a, n1, c, n0)
    low, high, skipped = bootstrap_interval(by_gene, draws, seed) if n1 and n0 else (float("nan"), float("nan"), 0)
    lead_genes = {gene for gene, _ in counts["lead_pairs"]}
    return {"family": family, "leads_on_harvested_genes": counts["listed"], "curated_pairs_dropped": counts["curated_dropped"], "leads": n1, "leads_with_evidence": a, "lead_share": share(a, n1),
            "items": counts["items"], "controls": n0, "controls_with_evidence": c, "control_share": share(c, n0), "risk_difference": rounded(rd), "interval_low": rounded(low), "interval_high": rounded(high),
            "fisher_p_one_sided": significant(p), "draws": draws if n1 and n0 else 0, "draws_skipped": skipped, "lead_genes": len(lead_genes),
            "lead_genes_with_evidence_on_any_item": len(lead_genes & genes_with_evidence), "harvested_genes_with_evidence_on_any_item": len(set(harvested) & genes_with_evidence)}


def verdict_of(row: dict, registered: bool) -> str:
    """Confirmed when the risk difference is at least MIN_RISK_DIFFERENCE and the one-sided Fisher p is below ALPHA."""
    if not registered:
        return VERDICT_DESCRIBED
    if row["risk_difference"] == "" or row["fisher_p_one_sided"] == "":
        return VERDICT_NOT_CONFIRMED
    return VERDICT_CONFIRMED if row["risk_difference"] >= MIN_RISK_DIFFERENCE and row["fisher_p_one_sided"] < ALPHA else VERDICT_NOT_CONFIRMED


def family_tests(listing: pd.DataFrame, inputs: Inputs, variant: Variant, families: tuple[str, ...], graded: pd.DataFrame | None = None, curated: pd.DataFrame | None = None,
                 harvested: tuple[str, ...] | None = None, draws: int = BOOTSTRAP_DRAWS, seed: int = SEED) -> tuple[list[dict], dict[str, dict]]:
    """The rows of the test for each family under one variant, and the counts behind them."""
    graded = inputs.graded if graded is None else graded
    curated = inputs.curated if curated is None else curated
    harvested = inputs.harvested if harvested is None else harvested
    evidence, curated_pairs = evidence_index(graded, variant), curated_index(curated)
    genes_with_evidence = {gene for gene, _ in evidence}
    rows, counted = [], {}
    for family in families:
        genes, keys = listed_by_family(listing, family, variant)
        counts = count_family(genes, keys, harvested, evidence, curated_pairs)
        rows.append(family_row(counts, family, harvested, genes_with_evidence, draws, seed))
        counted[family] = counts
    return rows, counted


def family_table(listing: pd.DataFrame, inputs: Inputs, draws: int = BOOTSTRAP_DRAWS) -> tuple[pd.DataFrame, dict[str, dict]]:
    """The registered test: one row per family of the rule table, the family `negative` as not applicable, and the donor-loading layer described."""
    rows, counted = family_tests(listing, inputs, PRIMARY, (*TESTED_FAMILIES, DONOR_FAMILY), draws=draws)
    out = []
    for row in rows:
        registered = row["family"] in TESTED_FAMILIES
        out.append({**row, "registered_family": registered, "verdict": verdict_of(row, registered)})
    out.insert(len(TESTED_FAMILIES), {"family": NEGATIVE_FAMILY, "registered_family": False, "verdict": VERDICT_NOT_APPLICABLE})
    return pd.DataFrame(out, dtype=object).fillna(""), counted


def sensitivity_table(listing: pd.DataFrame, inputs: Inputs, draws: int = BOOTSTRAP_DRAWS) -> pd.DataFrame:
    out = []
    for variant in SENSITIVITY:
        rows, _ = family_tests(listing, inputs, variant, TESTED_FAMILIES, draws=draws)
        out += [{"variant": variant.name, **row} for row in rows]
    return pd.DataFrame(out, dtype=object).fillna("")


# ---------------------------------------------------------------------------------------------------------------------------------- C: leads per known success
def leads_per_success(listing: pd.DataFrame, inputs: Inputs) -> pd.DataFrame:
    """For each family: the leads on harvested genes, how many have evidence as in the test (curated pairs are not in that count) and how many when the curated pairs count too
    (the graded rows without the curated flag and the 33 curated rows themselves), the curated positive treatments among the leads, and the leads per curated success."""
    harvested = set(inputs.harvested)
    evidence = evidence_index(inputs.graded, PRIMARY)
    with_curated = evidence_index(pd.concat([inputs.graded, inputs.curated], ignore_index=True), PRIMARY, exclude_curated=False)
    curated_pairs, positives = curated_index(inputs.curated), positive_curated_index(inputs)
    rows = []
    for family in (*TESTED_FAMILIES, DONOR_FAMILY):
        record = {"family": family}
        for label, variant in (("", PRIMARY), ("_by_parent", Variant("by parent", identity="parent"))):
            genes, keys = listed_by_family(listing, family, variant)
            listed = [(g, i) for i in sorted(genes) for g in sorted(genes[i] & harvested)]
            found = [(g, i) for g, i in listed if any((g, k) in positives for k in keys[i])]
            if label == "":
                uncurated = [(g, i) for g, i in listed if not any((g, k) in curated_pairs for k in keys[i])]
                record.update({"leads_on_harvested_genes": len(listed), "curated_pairs_among_leads": len(listed) - len(uncurated), "leads_not_curated": len(uncurated),
                               "leads_with_evidence": sum(any((g, k) in evidence for k in keys[i]) for g, i in uncurated),
                               "leads_with_evidence_counting_curated": sum(any((g, k) in with_curated for k in keys[i]) for g, i in listed)})
            record.update({f"curated_positives_among_leads{label}": len(found), f"leads_per_curated_success{label}": rounded(len(listed) / len(found), 2) if found else ""})
        rows.append(record)
    columns = ["family", "leads_on_harvested_genes", "curated_pairs_among_leads", "leads_not_curated", "leads_with_evidence", "leads_with_evidence_counting_curated", "curated_positives_among_leads",
               "leads_per_curated_success", "curated_positives_among_leads_by_parent", "leads_per_curated_success_by_parent"]
    return pd.DataFrame(rows, columns=columns, dtype=object).fillna("")


# ---------------------------------------------------------------------------------------------------------------------------------- B: the curated treatments and the frozen model
@dataclass(frozen=True)
class CuratedItem:
    """One item of a curated row (a combination has one per component)."""
    truth_id: str
    gene: str
    form_label: str
    intervention: str
    component: str
    key: str
    label: str
    ids: tuple[str, ...]            # the library identifiers of the item (the members of its equivalence group)

    @property
    def positive(self) -> bool:
        return self.label in POSITIVE_LABELS


def ids_of_key(library: consolidation.Library, key: str) -> tuple[str, ...]:
    if key in library.group_members:
        return tuple(sorted(library.group_members[key]))
    return (key,) if key.startswith("T4:") else ()


def curated_items(inputs: Inputs) -> list[CuratedItem]:
    """Every item of the 33 curated rows, in the order of the truth set: the gene, the form, the key of the evidence table and the library identifiers behind the key."""
    consolidated = inputs.curated.set_index("source_row_id")
    out = []
    for row in inputs.truth.itertuples(index=False):
        c = consolidated.loc[row.truth_id]
        parts = split_cell(c["combination_components"]) or [c["item_key"]]
        names = [n.strip() for n in row.intervention.split(";")] if len(parts) > 1 else [row.intervention]
        names = names if len(names) == len(parts) else list(parts)
        for part, name in zip(parts, names):
            out.append(CuratedItem(row.truth_id, row.gene, c["form_label"], row.intervention, name, part, row.label, ids_of_key(inputs.library, part)))
    return out


def resolve_family(inputs: Inputs, spec: dict) -> dict[str, set[str]]:
    """The library identifiers of a treatment family, and from them the ChEMBL parents that the family covers in each track."""
    ids: set[str] = set()
    for name in spec.get("names", ()):
        item = consolidation.map_item(name, "", [], inputs.library)
        assert item.library_id or item.equivalence_group, f"the name {name!r} of a treatment family is not in the library"
        ids |= set(inputs.library.group_members.get(item.equivalence_group, [])) | ({item.library_id} if item.library_id else set())
    for track in TRACKS:
        library = pd.read_csv(stack.LIBRARY[track], dtype=str).fillna("")
        for tag in spec.get("tags", ()):
            ids |= {tid for tid, cell in zip(library["therapeutic_id"], library["families"]) if tag in cell.split(";")}
        for prefix in spec.get("atc", ()):
            ids |= {tid for tid, cell, nutrient in zip(library["therapeutic_id"], library["atc_codes"], library["is_supplement_nutrient"])
                    if nutrient != "True" and any(code.startswith(prefix) for code in cell.split(";") if code)}
    if spec.get("metal_flag"):
        cofactors = pd.read_csv(stack.COFACTOR_COMPONENTS, dtype=str).fillna("")
        ids |= set(cofactors[cofactors["is_metal"] == "True"]["intervention_id"])
    parents = {track: {inputs.tracks[track].parent[t] for t in ids if t in inputs.tracks[track].parent} for track in TRACKS}
    return {"ids": ids, **parents}


def pair_view(table: pd.DataFrame, gene: str, track: str, ids: tuple[str, ...], parents: set[str], motivated_rules: dict, rule_table: stack.RuleTable) -> dict:
    """What a table of leads says about one curated item on its gene and track: the rows that are the item (its parent, or the item itself for a donor-loading row), the K1 score and its
    rank among the gene's leads of the track, the rules and families, the bar, the display rule and the rules written after a known answer. `table` is typed (`typed_predictions`)."""
    own = table[(table["gene"] == gene) & (table["track"] == track)]
    matched = own[own["parent"].isin(parents) | own["therapeutic_id"].isin(ids)]
    positive = matched[(matched["rules_that_fire"] != "") & (matched["negative_rule"] == "")]      # a row that a negative rule also reaches is ordered below every unlisted item: no lead
    scored = positive[~positive["donor_loading"]].sort_values(["k1_score", "name"], ascending=[False, True])
    k1_leads = own[~own["donor_loading"] & (own["rules_that_fire"] != "") & (own["negative_rule"] == "")]
    out = {"lead": not positive.empty, "rows": len(positive), "negative_rule": join(r for cell in matched["negative_rule"] for r in split_cell(cell)),
           "donor_loading_row": bool(positive["donor_loading"].any()), "above_the_bar": bool(positive[~positive["donor_loading"]]["above_the_bar"].any()),
           "shown": bool(shown_mask(positive).any()) if not positive.empty else False}
    through = ([] if not shown_mask(positive[~positive["donor_loading"]]).any() else ["rule"]) + (["donor_loading"] if shown_mask(positive[positive["donor_loading"]]).any() else [])
    out["shown_through"] = "+".join(through)           # rule, donor_loading or rule+donor_loading
    rules = sorted({r for cell in positive["rules_that_fire"] for r in split_cell(cell)})
    above = sorted({r for cell in positive[~positive["donor_loading"]]["rules_above_the_bar"] for r in split_cell(cell)})
    out.update({"rules_that_fire": ";".join(rules), "families_that_fire": join(family_of_rule(rule_table, r) for r in rules), "rules_above_the_bar": ";".join(above),
                "motivated_rules_that_fire": ";".join(r for r in rules if r in motivated_rules)})
    if scored.empty:
        out.update({"k1_score": "", "rank": "", "leads_in_track": len(k1_leads), "tied_at_rank": "", "best_rule": "", "best_record": "", "best_rule_tested": "", "generic_metabolite": "", "lead_name": ""})
        if out["donor_loading_row"]:
            out["lead_name"] = positive.iloc[0]["name"]
        return out
    best = scored.iloc[0]
    rank = 1 + int((k1_leads["k1_score"] > best["k1_score"]).sum())
    out.update({"k1_score": rounded(best["k1_score"], 6), "rank": rank, "leads_in_track": len(k1_leads), "tied_at_rank": int((k1_leads["k1_score"] == best["k1_score"]).sum()),
                "best_rule": best["best_rule"], "best_record": rounded(best["best_record"], 6),
                "best_rule_tested": bool(best["best_rule_tested"]), "generic_metabolite": bool(best["generic_metabolite"]), "lead_name": best["name"]})
    return out


def listed_under_own_name(table: pd.DataFrame, gene: str, track: str, key: str, library: consolidation.Library) -> bool:
    """The registered identity: a row of the table of leads for the gene whose own library identifier has the key of the curated item."""
    own = table[(table["gene"] == gene) & (table["track"] == track) & (table["rules_that_fire"] != "") & (table["negative_rule"] == "")]
    return any(key_of(library, t) == key for t in own["therapeutic_id"])


GREEK = {"\u03b1": "alpha", "\u03b2": "beta", "\u03b3": "gamma", "\u03b4": "delta"}


def ascii_name(name: str) -> str:
    """A library name with the Greek letters of stereo prefixes written out, so that the tables stay ASCII."""
    for letter, word in GREEK.items():
        name = name.replace(letter, word)
    return name


def forms_sharing_the_parent(inputs: Inputs, track: str, ids: tuple[str, ...]) -> str:
    """The names of the other library forms that have the same ChEMBL parent as the item in the library of the track (the ranker gives all of them one score)."""
    library = inputs.tracks[track]
    others = {t for parent in {library.parent[t] for t in ids} for t in library.forms[parent]} - set(ids)
    return join(ascii_name(consolidation.norm_name(inputs.library.by_t4.loc[t, "name"])) for t in others if t in inputs.library.by_t4.index)


def retrodiction(inputs: Inputs) -> pd.DataFrame:
    """The curated rows against the frozen table of leads: one row for each item of each curated row and each track whose library holds the item (a row with the track `none` when no
    library holds it)."""
    motivated = motivated_rule_table(inputs.motivated)
    family_ids = {name: resolve_family(inputs, spec)["ids"] for name, spec in TREATMENT_FAMILIES.items()}
    rows = []
    for item in curated_items(inputs):
        base = {"truth_id": item.truth_id, "gene": item.gene, "form": item.form_label, "item": item.component, "curated_label": item.label, "positive_treatment": item.positive, "item_key": item.key,
                "treatment_family": join(name for name, ids in family_ids.items() if set(item.ids) & ids)}
        covered = False
        for track in TRACKS:
            library = inputs.tracks[track]
            ids = tuple(t for t in item.ids if t in library.parent)
            if not ids:
                continue
            covered = True
            view = pair_view(inputs.predictions, item.gene, track, ids, {library.parent[t] for t in ids}, motivated, inputs.table)
            view["motivated_for_this_treatment"] = any(item.truth_id in motivated[r][1] for r in split_cell(view["motivated_rules_that_fire"]))
            rows.append({**base, "track": track, "covered_by_library": True, "listed_under_own_name": listed_under_own_name(inputs.predictions, item.gene, track, item.key, inputs.library),
                         "forms_sharing_the_parent": forms_sharing_the_parent(inputs, track, ids), **view})
        if not covered:
            rows.append({**base, "track": "none", "covered_by_library": False, "listed_under_own_name": False, "lead": False})
    frame = pd.DataFrame(rows, dtype=object)
    return finish_view_frame(frame)


VIEW_COLUMNS = ["lead", "listed_under_own_name", "rows", "lead_name", "k1_score", "rank", "leads_in_track", "tied_at_rank", "best_rule", "best_record", "best_rule_tested", "rules_that_fire",
                "families_that_fire", "rules_above_the_bar", "above_the_bar", "negative_rule", "generic_metabolite", "shown", "shown_through", "donor_loading_row", "motivated_rules_that_fire", "motivated_for_this_treatment", "forms_sharing_the_parent"]


def finish_view_frame(frame: pd.DataFrame) -> pd.DataFrame:
    for column in VIEW_COLUMNS:
        if column not in frame.columns:
            frame[column] = ""
    first = ["truth_id", "gene", "form", "item", "curated_label", "positive_treatment", "item_key", "treatment_family", "track", "covered_by_library"]
    frame = frame[first + VIEW_COLUMNS].copy()
    for column in ("lead", "above_the_bar", "shown", "donor_loading_row", "listed_under_own_name", "motivated_for_this_treatment"):
        frame[column] = [as_bool(v) if v != "" else False for v in frame[column]]
    return frame.fillna("")


# ---------------------------------------------------------------------------------------------------------------------------------- B: leaving a treatment family out of the training labels
def filtered_truth(library: stack.TrackLibrary, removed_parents: frozenset[str], paths: tuple[Path, ...] = stack.TRAINING_TRUTH) -> tuple[tuple[io.StringIO, ...], int, list[str]]:
    """The label tables that the frozen ranker reads, without the labels whose item has a ChEMBL parent in `removed_parents`, as buffers that `stack.TrainingLabels` can read; the number of label
    rows of the track that were taken out; and the names of their items."""
    buffers, removed, names = [], 0, set()
    for path in paths:
        rows = pd.read_csv(path, dtype=str).fillna("")
        out = rows["therapeutic_id"].map(lambda t: library.parent.get(t)).isin(removed_parents)
        removed += int(out.sum())
        names |= set(rows.loc[out, "intervention"].str.lower())
        buffers.append(io.StringIO(rows[~out].to_csv(index=False, lineterminator="\n")))
    return tuple(buffers), removed, sorted(names)


def refit_ranker(base: stack.Ranker, removed_parents: frozenset[str]) -> tuple[stack.Ranker, dict]:
    """The ranker of the track with its rule records refitted on the training labels without a family: the labels are read by `stack.TrainingLabels`, the counts by `stack.RuleCounts`,
    and the scores and records by the methods of the ranker itself. The rules that fire do not depend on any label, so the leads are the same and the records, the bar and the scores move."""
    buffers, removed, names = filtered_truth(base.library, removed_parents)
    labels = stack.TrainingLabels(base.track, base.library, paths=buffers)
    clone = copy.copy(base)
    clone.labels, clone.counts, clone._records = labels, stack.RuleCounts(base.pairs, labels), {}
    positives = lambda lab: sum(1 for kind in lab.kind.values() if kind == "positive")  # noqa: E731
    return clone, {"labels_removed": removed, "positive_pairs_removed": positives(base.labels) - positives(labels), "training_genes_lost": len(base.labels.genes) - len(labels.genes),
                   "clusters_lost": len(set(base.labels.cluster_of.values())) - len(set(labels.cluster_of.values())), "removed_items": ";".join(names)}


@contextlib.contextmanager
def ranker_in_place_of_frozen(ranker: stack.Ranker):
    """The table builder asks the stack for a ranker; for the length of the block it is given this one, so that the frozen builder itself makes the table of the refitted model."""
    original = stack.Ranker
    stack.Ranker = lambda track: ranker if track == ranker.track else original(track)
    try:
        yield
    finally:
        stack.Ranker = original


def table_of_ranker(ranker: stack.Ranker, genes: list[str], donors: pd.DataFrame) -> pd.DataFrame:
    """The table of leads that the frozen builder makes for the genes with this ranker, and the donor-loading rows of the frozen table (they do not depend on a label)."""
    with ranker_in_place_of_frozen(ranker):
        built = predictions.predictions_for_track(ranker.track, genes)
    return typed_predictions(pd.concat([built, donors[(donors["track"] == ranker.track) & donors["gene"].isin(genes)]], ignore_index=True))


PAIR_COLUMNS = ("lead", "k1_score", "rank", "leads_in_track", "best_rule", "best_record", "best_rule_tested", "above_the_bar", "generic_metabolite", "shown", "shown_through")


def leave_family_out(inputs: Inputs, bases: dict[str, stack.Ranker] | None = None) -> pd.DataFrame:
    """For every treatment family and track: one row (`level` family) with what the removal takes out of the training labels, then one row (`level` pair) for every curated item of the family
    that is a positive treatment and that the library of the track holds, with the frozen view and the view after the refit."""
    bases = bases or {track: stack.Ranker(track) for track in TRACKS}
    motivated = motivated_rule_table(inputs.motivated)
    donors = inputs.predictions[inputs.predictions["donor_loading"]]
    items = [i for i in curated_items(inputs) if i.positive]
    rows = []
    for name, spec in TREATMENT_FAMILIES.items():
        family = resolve_family(inputs, spec)
        members = [i for i in items if set(i.ids) & family["ids"]]
        for track in TRACKS:
            library = inputs.tracks[track]
            refit, stats = refit_ranker(bases[track], frozenset(family[track]))
            rows.append({"level": "family", "family_left_out": name, "track": track, "library_items": len([t for t in family["ids"] if t in library.parent]), "parents": len(family[track]), **stats})
            genes = sorted({i.gene for i in members})
            after = table_of_ranker(refit, genes, donors) if genes else inputs.predictions.iloc[0:0]
            for item in members:
                ids = tuple(t for t in item.ids if t in library.parent)
                if not ids:
                    continue
                parents = {library.parent[t] for t in ids}
                before_view, after_view = (pair_view(t, item.gene, track, ids, parents, motivated, inputs.table) for t in (inputs.predictions, after))
                row = {"level": "pair", "family_left_out": name, "track": track, "truth_id": item.truth_id, "gene": item.gene, "item": item.component, "curated_label": item.label}
                for column in PAIR_COLUMNS:
                    row[f"{column}_frozen"], row[f"{column}_refit"] = before_view[column], after_view[column]
                row["changed"] = any(str(row[f"{c}_frozen"]) != str(row[f"{c}_refit"]) for c in ("lead", "above_the_bar", "shown", "rank"))
                rows.append(row)
    columns = ["level", "family_left_out", "track", "truth_id", "gene", "item", "curated_label", "library_items", "parents", "labels_removed", "positive_pairs_removed", "training_genes_lost", "clusters_lost", "removed_items"]
    columns += [f"{c}_{w}" for c in PAIR_COLUMNS for w in ("frozen", "refit")] + ["changed"]
    return pd.DataFrame(rows, columns=columns, dtype=object).fillna("")


# ---------------------------------------------------------------------------------------------------------------------------------- D: the stability of the shown leads
class ResampledCounts:
    """The counts of one resample of training clusters, in the form that `stack.records` reads. The resample is a set of as many clusters as the training labels hold, drawn with replacement:
    a cluster that is drawn k times counts k times in the pairs, in the hits and in the number of clusters that have a pair (each draw is a cluster of the resampled set), which is what
    the frozen counts would give if the cluster were copied k times."""

    def __init__(self, rules: list[str], pairs: np.ndarray, hits: np.ndarray, draw: np.ndarray):
        self.index = {r: n for n, r in enumerate(rules)}
        self.n, self.h, self.k = pairs @ draw, hits @ draw, (pairs > 0).astype(np.int64) @ draw

    def totals(self, rule: str, exclude_cluster: str | None = None) -> tuple[int, int, int]:
        assert exclude_cluster is None, "a gene outside the training labels leaves out no cluster"
        i = self.index[rule]
        return int(self.n[i]), int(self.h[i]), int(self.k[i])


def cluster_count_matrices(base: stack.Ranker) -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    rules = base.table.positive_rules(base.track)
    clusters = sorted(set(base.labels.cluster_of.values()))
    pairs = np.array([[base.counts.n.get(r, {}).get(c, 0) for c in clusters] for r in rules], dtype=np.int64)
    hits = np.array([[base.counts.h.get(r, {}).get(c, 0) for c in clusters] for r in rules], dtype=np.int64)
    return rules, clusters, pairs, hits


def bootstrap_records(base: stack.Ranker, draws: int = STABILITY_DRAWS, seed: int = SEED) -> dict[str, dict[str, np.ndarray]]:
    """For every positive rule of the track and every resample of the training clusters (with replacement): the record `p`, from `stack.records`, and whether the rule is tested."""
    rules, clusters, pairs, hits = cluster_count_matrices(base)
    rng = np.random.default_rng(seed)
    out = {r: {"p": np.empty(draws), "tested": np.empty(draws, dtype=bool)} for r in rules}
    for d in range(draws):
        draw = np.bincount(rng.integers(0, len(clusters), len(clusters)), minlength=len(clusters)).astype(np.int64)
        records = stack.records(ResampledCounts(rules, pairs, hits, draw), base.table, base.track)
        for r in rules:
            out[r]["p"][d], out[r]["tested"][d] = records[r]["p"], records[r]["tested"]
    return out


def lead_stability(inputs: Inputs, bases: dict[str, stack.Ranker] | None = None, draws: int = STABILITY_DRAWS, seed: int = SEED) -> pd.DataFrame:
    """For every lead that the display rule shows (above the bar, no negative rule, not a generic metabolite, the donor-loading rows included): the share of the resamples in which the record
    of its best rule is still at or above the bar (tested and at least 1 in 20, as `stack.above_the_bar` says)."""
    bases = bases or {track: stack.Ranker(track) for track in TRACKS}
    shown = inputs.predictions[shown_mask(inputs.predictions)]
    resampled = {track: bootstrap_records(bases[track], draws, seed) for track in TRACKS}
    rows = []
    for r in shown.sort_values(["gene", "track", "name"]).itertuples(index=False):
        rules = split_cell(r.rules_that_fire)
        base = {"gene": r.gene, "track": r.track, "item": r.name, "therapeutic_id": r.therapeutic_id, "rules_that_fire": r.rules_that_fire, "best_rule": r.best_rule,
                "family": family_of_rule(inputs.table, r.best_rule), "k1_score": rounded(r.k1_score, 6), "best_record": rounded(r.best_record, 6), "best_rule_tested": bool(r.best_rule_tested), "donor_loading": bool(r.donor_loading)}
        if r.donor_loading:
            rows.append({**base, "draws": 0, "share_best_rule_above_bar": "", "share_best_rule_tested": "", "share_any_firing_rule_above_bar": "", "record_low": "", "record_high": "",
                         "note": "donor_loading_has_no_record"})
            continue
        sample = resampled[r.track]
        above = {x: sample[x]["tested"] & (sample[x]["p"] >= stack.BAR) for x in rules}
        best = sample[r.best_rule]
        low, high = np.percentile(best["p"], list(INTERVAL))
        rows.append({**base, "draws": draws, "share_best_rule_above_bar": rounded(float(above[r.best_rule].mean())), "share_best_rule_tested": rounded(float(best["tested"].mean())),
                     "share_any_firing_rule_above_bar": rounded(float(np.any([above[x] for x in rules], axis=0).mean())), "record_low": rounded(low, 6), "record_high": rounded(high, 6), "note": ""})
    columns = ["gene", "track", "item", "therapeutic_id", "rules_that_fire", "best_rule", "family", "k1_score", "best_record", "best_rule_tested", "donor_loading", "draws", "share_best_rule_above_bar",
               "share_best_rule_tested", "share_any_firing_rule_above_bar", "record_low", "record_high", "note"]
    return pd.DataFrame(rows, columns=columns, dtype=object).fillna("")


# ---------------------------------------------------------------------------------------------------------------------------------- the findings file
def plain(value):
    """A value of a table cell as a plain JSON value: whole counts as int, other numbers as float, a blank as null."""
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return None if math.isnan(value) else float(value)
    if value == "":
        return None
    if isinstance(value, str):      # a column that holds blanks is read back as text
        if re.fullmatch(r"-?\d+", value):
            return int(value)
        if re.fullmatch(r"-?\d*\.\d+(?:[eE][-+]?\d+)?|-?\d+[eE][-+]?\d+", value):
            return float(value)
        if value in ("True", "False"):
            return value == "True"
    return value


def records_of(frame: pd.DataFrame) -> list[dict]:
    return [{k: plain(v) for k, v in row.items()} for row in frame.to_dict("records")]


def definitions(inputs: Inputs | None = None) -> dict:
    """The constants of this module as a plain object (the definitions of the report), with the hashes of the inputs."""
    out = {"random_generator": "numpy_default_rng", "seed": SEED, "bootstrap_draws": BOOTSTRAP_DRAWS, "stability_draws": STABILITY_DRAWS, "interval_percentiles": list(INTERVAL), "minimum_risk_difference": MIN_RISK_DIFFERENCE, "alpha": ALPHA,
           "tested_families": list(TESTED_FAMILIES), "not_tested_families": [NEGATIVE_FAMILY], "described_layer": DONOR_FAMILY, "evidence_levels": list(EVIDENCE_LEVELS),
           "evidence_directions": list(EVIDENCE_DIRECTIONS), "positive_curated_labels": list(POSITIVE_LABELS), "bar": stack.BAR, "generic_breadth": predictions.GENERIC_BREADTH,
           "treatment_families": {name: {k: list(v) if isinstance(v, tuple) else v for k, v in spec.items()} for name, spec in TREATMENT_FAMILIES.items()},
           "sensitivity_variants": [v.name for v in SENSITIVITY], "motivated_rules": sorted(r for rules in MOTIVATED_RULE_ROWS.values() for r in rules), "inputs_sha256": input_hashes()}
    if inputs is not None:
        out["harvested_genes"] = len(inputs.harvested)
        out["cdg_genes"] = len(inputs.cdg_genes)
    return out


def findings(frames: dict[str, pd.DataFrame], inputs: Inputs | None = None) -> dict:
    """The numbers of every table as one object: one object per family and per curated treatment, the definitions, and the other tables."""
    retro = frames["retrodiction"]
    treatments = {}
    for truth_id in dict.fromkeys(retro["truth_id"]):
        sub = retro[retro["truth_id"] == truth_id]
        head = sub.iloc[0]
        treatments[truth_id] = {"gene": head["gene"], "form": head["form"], "curated_label": head["curated_label"], "positive_treatment": plain(head["positive_treatment"]),
                                "components": records_of(sub.drop(columns=["truth_id", "gene", "form", "curated_label", "positive_treatment"]))}
    return {"definitions": definitions(inputs), "families": {r["family"]: {k: plain(v) for k, v in r.items() if k != "family"} for r in frames["family"].to_dict("records")},
            "sensitivity": records_of(frames["sensitivity"]), "curated_treatments": treatments, "leave_family_out": records_of(frames["leave_out"]), "leads_per_success": {r["family"]: {k: plain(v) for k, v in r.items() if k != "family"} for r in frames["per_success"].to_dict("records")},
            "lead_stability": records_of(frames["stability"])}


# ---------------------------------------------------------------------------------------------------------------------------------- the report
STEADY_SHARE = 0.95         # a shown lead is called steady when its best rule is above the bar in at least this share of the resamples


def pct(value) -> str:
    return "no pairs" if value == "" else f"{100 * float(value):.1f} percent"


def num(value, digits: int = 3) -> str:
    return "n/a" if value == "" or value is None else f"{float(value):.{digits}f}"


def pval(value) -> str:
    return "n/a" if value == "" else f"{float(value):.2g}"


def plural(n: int, one: str, many: str | None = None) -> str:
    return f"{n} {one}" if n == 1 else f"{n} {many or one + 's'}"


def yes(value) -> str:
    return "yes" if as_bool(value) else "no"


def dash(value) -> str:
    return "-" if value == "" else str(value)


def table_lines(header: list[str], rows: list[list]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |"]
    return out + ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]


def any_true(series: pd.Series) -> bool:
    return bool(series.map(as_bool).any())


def by_item(frame: pd.DataFrame, column: str) -> pd.Series:
    """For every (curated row, item): whether the column is true in any track."""
    return frame.groupby(["truth_id", "item"])[column].apply(any_true) if len(frame) else pd.Series(dtype=bool)


def change_phrase(before, after, as_number: bool = False) -> str:
    fmt = (lambda v: num(v, 4)) if as_number else (lambda v: yes(v) if isinstance(v, (bool, np.bool_)) or v in ("True", "False") else dash(v))
    return fmt(before) if str(before) == str(after) else f"{fmt(before)} to {fmt(after)}"


def report_text(frames: dict[str, pd.DataFrame], context: dict) -> str:
    """The report, written from the tables (read back from the CSV files) and from the counts of `context`; no number in it is typed by hand."""
    family, sens, retro, leave = frames["family"], frames["sensitivity"], frames["retrodiction"], frames["leave_out"]
    per_success, stability = frames["per_success"], frames["stability"]
    out: list[str] = []
    add = out.append
    registered = family[family["registered_family"].map(as_bool)]
    add("# The CDG literature test and the retrodiction of the curated treatments")
    add("")
    add("This file is written by `benchmark/cdg_literature_test_v5.py` from the tables of `benchmark/results/cdg_literature/`; no number in it is typed by hand.")
    add("It follows section 8.3 of `benchmark/PROTOCOL_V5.md` and adds two descriptive analyses.")
    add("It is a description and never a blind test, and every lead named here is a hypothesis for the bench and never a recommendation.")
    add("This work is for non-commercial research use only.")
    add("")
    add("## What was tested")
    add("")
    add("1. The literature test (A): for each family of rules, do its leads on the harvested CDG genes have more evidence in the graded literature than the same items have on the other CDG genes?")
    add("2. The retrodiction (B): would the frozen ranker have listed the curated treatments, and what happens when a whole class of treatments is taken out of its training labels?")
    add("3. Leads per known success (C, descriptive): how many leads a family lists for each curated success.")
    add("4. The stability of the shown leads (D, descriptive): how often the rule behind a shown lead stays above the bar when the training disease clusters are resampled.")
    add("")
    add(f"The frozen ranker was fitted on the development and block B labels only, and {context['training_cdg']}.")
    add("No sealed or held-out label file was read by the code that wrote this file.")
    add("")
    add("## The definitions, fixed before any result")
    add("")
    add("- Unit: a pair (gene, item); any disease form of the gene counts for evidence.")
    add(f"- A lead of a family on a gene is a pair of the table of leads (`benchmark/stack_v5/cdg_predictions_v5.csv`) where at least one rule that fires belongs to the family; the families tested are {', '.join(TESTED_FAMILIES)}.")
    add(f"- The family `{NEGATIVE_FAMILY}` is not a treatment lead and is not tested (not applicable); the donor-loading layer is no family of the rule table and is described only.")
    add("- Both tracks are pooled in the test, and each track alone is a sensitivity row.")
    add(f"- Only the {context['harvested']} genes that were harvested count, for the leads and for the controls.")
    add(f"- Evidence: at least one graded row for the pair with a level in {', '.join(EVIDENCE_LEVELS)} and a direction in {', '.join(EVIDENCE_DIRECTIONS)}, where the pair is not a curated pair.")
    add(f"- Every pair that matches one of the {context['curated_rows']} curated rows is dropped from the leads and from the controls, and a graded row that is flagged as curated is never evidence.")
    add("- Controls of a family: the pairs (g', i) where i is an item that the family lists as a lead on a harvested gene, g' is a harvested gene where the family does not list i, and the pair is not curated.")
    add("- The items of the controls are those of the leads that remain after the curated pairs are dropped, and a gene where the family lists the item, on or below the bar, is never a control for it.")
    add(f"- Statistic: the risk difference (share of leads with evidence minus share of controls with evidence), a one-sided Fisher exact test that the leads have more evidence, and a bootstrap of the risk difference over genes ({BOOTSTRAP_DRAWS:,} resamples, seed {SEED}, the default generator of numpy), where the leads and the controls of a gene follow the gene.")
    add(f"- Verdict: confirmed when the risk difference is at least {MIN_RISK_DIFFERENCE:.2f} and the Fisher p is below {ALPHA:.2f}, otherwise not confirmed; the {len(TESTED_FAMILIES)} families are judged one by one and no correction is made for judging several.")
    add("- Identity of an item: the key of the evidence table (equivalence group, else library identifier), taken from the library item that the table of leads shows.")
    add("- The ranker scores a ChEMBL parent and gives every library form of a parent the same score; a sensitivity row lets every form of the parent count as the item.")
    add(f"- Analysis B leaves these treatment families out in turn, each defined once before any computation: {', '.join(TREATMENT_FAMILIES)}.")
    add("- A family is made of library items by exact name, by library tag, by the metal flag of the cofactor evidence, or by ATC class (drug classes only, never an item that is also a supplement); the lists are in the findings file.")
    add("")
    add("## A. The literature test")
    add("")
    rows = [[r["family"], r["leads"], r["leads_with_evidence"], pct(r["lead_share"]), r["controls"], r["controls_with_evidence"], pct(r["control_share"]), num(r["risk_difference"], 4),
             f"{num(r['interval_low'], 4)} to {num(r['interval_high'], 4)}", pval(r["fisher_p_one_sided"]), r["verdict"]] for r in registered.to_dict("records")]
    out += table_lines(["Family", "Leads", "With evidence", "Share", "Controls", "With evidence", "Share", "Risk difference", "95 percent interval", "Fisher p", "Verdict"], rows)
    add("")
    for r in registered.to_dict("records"):
        add(f"- {r['family']}: leads with evidence {r['leads_with_evidence']} of {r['leads']} ({pct(r['lead_share'])}), control pairs with evidence {r['controls_with_evidence']} of {r['controls']} ({pct(r['control_share'])}); "
            f"risk difference {num(r['risk_difference'], 4)}; verdict {r['verdict']}.")
    confirmed = [r["family"] for r in registered.to_dict("records") if r["verdict"] == VERDICT_CONFIRMED]
    add(f"{plural(len(confirmed), 'family is', 'families are')} confirmed: {', '.join(confirmed)}." if confirmed else "No family is confirmed.")
    donor = family[family["family"] == DONOR_FAMILY].iloc[0]
    add(f"The donor-loading layer lists {donor['leads_on_harvested_genes']} pairs on harvested genes, {donor['leads']} of them not curated, and {donor['leads_with_evidence']} of those have evidence; it is far too small to test and carries no verdict.")
    add("")
    add("### Why the test has so little to compare")
    add("")
    add(f"The graded literature holds {context['evidence_pairs']} pairs of a gene and an item that qualify as evidence and are not curated, on {context['evidence_genes']} genes.")
    add(f"Only {context['evidence_matchable']} of those pairs carry a library identifier, and a pair without one can never match a lead; {context['evidence_unmapped_items']} of the others name a drug or a nutrient that the exact-name mapping did not find in a library (for example a salt, a short name or a class).")
    add(f"{context['evidence_on_leads']} of the matchable pairs are a lead of some family, and {context['evidence_on_listed_items']} are an item that some family lists, on another gene.")
    add(f"A share of leads with evidence near zero is therefore expected, and so is a risk difference far below {MIN_RISK_DIFFERENCE:.2f}; \"not confirmed\" here says that the table cannot show a difference and not that a family has none.")
    add(f"The genes that carry a lead more often have evidence on some item: {context['lead_gene_evidence']} of them do, against {context['other_gene_evidence']} of the other harvested genes.")
    add("")
    add("### Sensitivity rows (no verdict)")
    add("")
    add("Each row changes one reading of the test; the cells read leads with evidence over leads, controls with evidence over controls, the risk difference (RD) and the Fisher p.")
    add("")
    header = ["Variant", *TESTED_FAMILIES]
    rows = []
    for variant in dict.fromkeys(sens["variant"]):
        cells = [VARIANT_LABELS[variant]]
        for fam in TESTED_FAMILIES:
            r = sens[(sens["variant"] == variant) & (sens["family"] == fam)].iloc[0]
            cells.append("no leads" if r["leads"] in (0, "0") else f"{r['leads_with_evidence']}/{r['leads']} vs {r['controls_with_evidence']}/{r['controls']}, RD {num(r['risk_difference'], 4)}, p {pval(r['fisher_p_one_sided'])}")
        rows.append(cells)
    out += table_lines(header, rows)
    add("")
    measured = sens[sens["risk_difference"] != ""].copy()
    measured["risk_difference"] = measured["risk_difference"].astype(float)
    reach = measured[measured["risk_difference"] >= MIN_RISK_DIFFERENCE]
    largest = f"the largest risk difference of any row is {num(measured['risk_difference'].max(), 4)}"
    add((f"{plural(len(reach), 'sensitivity row has', 'sensitivity rows have')} a risk difference of at least {MIN_RISK_DIFFERENCE:.2f}" if len(reach) else f"No sensitivity row has a risk difference of at least {MIN_RISK_DIFFERENCE:.2f}")
        + f" ({len(measured)} rows have leads); {largest}.")
    low_p = measured[measured["fisher_p_one_sided"].astype(float) < ALPHA]
    if len(low_p):
        fragile = all(fisher_greater(int(r["leads_with_evidence"]) - 1, int(r["leads"]), int(r["controls_with_evidence"]), int(r["controls"])) >= ALPHA for r in low_p.to_dict("records"))
        add(f"{plural(len(low_p), 'sensitivity row has', 'sensitivity rows have')} a Fisher p below {ALPHA:.2f}, each resting on at most {plural(int(low_p['leads_with_evidence'].astype(int).max()), 'lead')} with evidence"
            + (f"; the loss of one lead with evidence would put the p value of each of them above {ALPHA:.2f}." if fragile else "."))
    add("")
    add("## B. The retrodiction of the curated treatments")
    add("")
    positives = retro[retro["positive_treatment"].map(as_bool)]
    add(f"The curated set has {context['curated_rows']} rows, and {context['curated_positive_rows']} of them are positive treatments (labels {', '.join(POSITIVE_LABELS)}); they are the rows below, one for each item and each track whose library holds the item.")
    add("A treatment is a lead when a rule of the frozen ranker lists its item for the gene; the ranker scores a ChEMBL parent, so every form of one parent is one lead (the table says when the lead is listed under another name).")
    add("The K1 rank is the place of the score among the gene's leads of the same track (1 is the best, and tied scores share the best place).")
    add("A treatment is shown when its lead is above the bar, has no negative rule and is not a generic metabolite (the display rule of the table builder), or when it comes from donor loading.")
    add("A rule is flagged when it appears in `methods/MOTIVATED_BY_TRUTH.csv`, the list of rules that were written after a known CDG answer was seen.")
    add("")
    rows = []
    for r in positives.to_dict("records"):
        label = r["curated_label"].replace("positive_", "")
        if r["track"] == "none":
            rows.append([r["truth_id"], label, r["gene"], r["item"], "none", "not in a library", "-", "-", "-", "-", "-", "-", "-"])
            continue
        flagged = r["motivated_rules_that_fire"].replace(";", ", ") + (" (for this treatment)" if as_bool(r["motivated_for_this_treatment"]) else "") if r["motivated_rules_that_fire"] != "" else "-"
        lead = as_bool(r["lead"])
        rows.append([r["truth_id"], label, r["gene"], r["item"], r["track"], yes(lead), num(r["k1_score"], 4) if lead and r["k1_score"] != "" else "-", f"{r['rank']} of {r['leads_in_track']}" if lead and r["rank"] != "" else "-",
                     yes(r["above_the_bar"]) if lead else "-", yes(r["shown"]) if lead else "-", r["rules_that_fire"].replace(";", ", ") or "-", r["families_that_fire"].replace(";", ", ") or "-", flagged])
    out += table_lines(["Curated", "Label", "Gene", "Item", "Track", "Lead", "K1 score", "K1 rank", "Above the bar", "Shown", "Rules that fire", "Families", "Rule written after a known answer"], rows)
    add("")
    keyed = positives[positives["track"] != "none"]
    items = positives.drop_duplicates(["truth_id", "item"])
    lead_any, above_any, shown_any = by_item(keyed, "lead"), by_item(keyed, "above_the_bar"), by_item(keyed, "shown")
    covered = len(keyed.drop_duplicates(["truth_id", "item"]))
    add(f"Of the {len(items)} items of the curated positive treatments, {covered} are in a library of a track, {int(lead_any.sum())} are leads, {int(above_any.sum())} are above the bar and {int(shown_any.sum())} are shown.")
    uncovered = positives[positives["track"] == "none"]
    if len(uncovered):
        add(f"{len(uncovered)} items are in no library of the scored tracks ({', '.join(f'{r['truth_id']} {r['item']}' for r in uncovered.to_dict('records'))}), so no ranker of these libraries can list them.")
    leads_only = keyed[keyed["lead"].map(as_bool)]
    firing = {key: ({r for cell in g["rules_that_fire"] for r in split_cell(cell)}, {r for cell in g["motivated_rules_that_fire"] for r in split_cell(cell)},
                    {r for cell in g["rules_above_the_bar"] for r in split_cell(cell)}) for key, g in leads_only.groupby(["truth_id", "item"])}
    only_flagged = [k for k, (fires, flagged, _) in firing.items() if fires <= flagged]
    above_clean = [k for k, (_, flagged, above) in firing.items() if above - flagged]
    add(f"{len(only_flagged)} of the {len(firing)} leads are listed only by rules that were written after a known answer, and {len(firing) - len(only_flagged)} have at least one firing rule that is not named in that file.")
    add(f"{len(above_clean)} of the {int(above_any.sum())} items above the bar are above it through a rule that is not named in that file.")
    other_name = {(t, i) for (t, i), g in leads_only.groupby(["truth_id", "item"]) if not any_true(g["listed_under_own_name"])}
    example = ""
    if other_name:
        first = leads_only[(leads_only["truth_id"] == sorted(other_name)[0][0]) & (leads_only["item"] == sorted(other_name)[0][1])].iloc[0]
        example = f" (for example the lead for {first['item']} on {first['gene']} is listed as {first['lead_name']})"
    add(f"{len(other_name)} of the leads are listed under the name of another form of the same ChEMBL parent and not under their own name{example}.")
    shown_rows = keyed[keyed["shown"].map(as_bool)]
    donor_only = [k for k, g in shown_rows.groupby(["truth_id", "item"]) if all(v == "donor_loading" for v in g["shown_through"])]
    add(f"{len(donor_only)} of the {int(shown_any.sum())} items that are shown are shown only through donor loading, the layer that was drawn from the curated successes.")
    rest = retro[~retro["positive_treatment"].map(as_bool) & (retro["track"] != "none")].drop_duplicates(["truth_id", "item"])
    rest_leads = by_item(retro[~retro["positive_treatment"].map(as_bool) & (retro["track"] != "none")], "lead")
    add(f"The other {context['curated_rows'] - context['curated_positive_rows']} curated rows (symptomatic treatments and treatments that failed) are in `retrodiction_v5.csv` with the same columns; of their {len(rest)} items that a library holds, {plural(int(rest_leads.sum()), 'is a lead', 'are leads')}.")
    for r in retro[~retro["positive_treatment"].map(as_bool) & retro["lead"].map(as_bool)].to_dict("records"):
        add(f"- {r['truth_id']} {r['gene']} {r['item']} (curated label {r['curated_label']}) is a lead in the {r['track']} track, K1 rank {dash(r['rank'])} of {r['leads_in_track']}, listed as {r['lead_name']}.")
    add("")
    add("### Leaving a family of treatments out of the training labels")
    add("")
    add("For each family, the labels of the development and block B files whose item has a ChEMBL parent in the family are removed, the rule records are fitted again by the functions of the ranker, and the curated pairs of the family are scored again.")
    add("Whether a rule fires does not depend on any label, so a lead stays a lead; what can move is the record, the K1 score, the bar and the display rule.")
    add("")
    rows = []
    for name in TREATMENT_FAMILIES:
        fam_rows = leave[(leave["family_left_out"] == name) & (leave["level"] == "family")].set_index("track")
        pair_rows = leave[(leave["family_left_out"] == name) & (leave["level"] == "pair")]
        counts = {c: (int(by_item(pair_rows, f"{c}_frozen").sum()), int(by_item(pair_rows, f"{c}_refit").sum())) for c in ("lead", "above_the_bar", "shown")}
        changed = int(by_item(pair_rows, "changed").sum()) if len(pair_rows) else 0
        rows.append([name, f"{fam_rows.loc['drug', 'labels_removed']} and {fam_rows.loc['nutrient', 'labels_removed']}", len(pair_rows.drop_duplicates(["truth_id", "item"])),
                     *[a if a == b else f"{a} to {b}" for a, b in counts.values()], changed])
    out += table_lines(["Family left out", "Labels removed (drug and nutrient)", "Curated items of the family that a library holds", "Leads", "Above the bar", "Shown", "Items whose status or rank changed"], rows)
    add("")
    add("A cell with two numbers reads: the frozen model, then the model after the refit.")
    changed_rows = leave[(leave["level"] == "pair") & leave["changed"].map(as_bool)]
    if changed_rows.empty:
        add("No curated pair changes its bar, its display status or its rank when its family is left out.")
    else:
        add("These curated pairs change their bar, their display status or their rank when their family is left out:")
        for r in changed_rows.to_dict("records"):
            add(f"- {r['truth_id']} {r['gene']} {r['item']} ({r['track']}), {r['family_left_out']} left out: above the bar {change_phrase(r['above_the_bar_frozen'], r['above_the_bar_refit'])}; shown {change_phrase(r['shown_frozen'], r['shown_refit'])}; "
                f"generic metabolite {change_phrase(r['generic_metabolite_frozen'], r['generic_metabolite_refit'])}; K1 rank {change_phrase(r['rank_frozen'], r['rank_refit'])}; K1 score {change_phrase(r['k1_score_frozen'], r['k1_score_refit'], True)}.")
    add("")
    add("The labels that were taken out, by the names of their items:")
    for name in TREATMENT_FAMILIES:
        for track in TRACKS:
            r = leave[(leave["family_left_out"] == name) & (leave["level"] == "family") & (leave["track"] == track)].iloc[0]
            names = [x for x in str(r["removed_items"]).split(";") if x]
            if track == "drug" or names:
                shown_names = ", ".join(names) if len(names) <= 12 else f"{len(names)} different items"
                add(f"- {name}, {track} track: {r['labels_removed']} labels, positive pairs removed {r['positive_pairs_removed']}, training genes lost {r['training_genes_lost']}; items: {shown_names or 'none'}.")
    add("A ChEMBL parent holds every form of an item, so a family also takes out the labels of other forms of the parents of its members; the list above shows them.")
    add("")
    add("## C. Leads per known success, by family")
    add("")
    rows = [[r["family"], r["leads_on_harvested_genes"], r["curated_pairs_among_leads"], r["leads_with_evidence"], r["leads_with_evidence_counting_curated"], r["curated_positives_among_leads"],
             dash(r["leads_per_curated_success"]), r["curated_positives_among_leads_by_parent"], dash(r["leads_per_curated_success_by_parent"])] for r in per_success.to_dict("records")]
    out += table_lines(["Family", "Leads on harvested genes", "Curated pairs among them", "With evidence (curated pairs not counted)", "With evidence (curated pairs counted)", "Curated positives",
                        "Leads per curated success", "Curated positives (by parent)", "Leads per success (by parent)"], rows)
    add("")
    add("A curated positive among the leads is a curated positive treatment pair that the family lists; the two columns by parent let every library form of a ChEMBL parent count as the item.")
    add("A pair can be a lead of several families, so the families overlap and the rows do not add up.")
    add("")
    add("## D. The stability of the shown leads")
    add("")
    resampled = stability[~stability["donor_loading"].map(as_bool)]
    add(f"The display rule shows {len(stability)} leads before the exclusion policy of the table builder, and {len(stability) - len(resampled)} of them come from donor loading, which has no rule record to resample.")
    add(f"Each of the other {len(resampled)} leads was scored again in {STABILITY_DRAWS:,} resamples of the training disease clusters (drawn with replacement, seed {SEED}, from the {context['clusters']['drug']} clusters of the drug track and the {context['clusters']['nutrient']} of the nutrient track), "
        "and every resample was refitted by the functions of the ranker.")
    add(f"The share is the fraction of resamples in which the record of the lead's best rule is tested and at least 1 in {round(1 / stack.BAR)}.")
    add("")
    grouped = resampled.groupby(["track", "best_rule"], sort=True)
    rows = []
    for (track, rule), g in grouped:
        head = g.iloc[0]
        rows.append([track, rule, len(g), pct(head["share_best_rule_above_bar"]), pct(head["share_best_rule_tested"]), f"{num(head['record_low'])} to {num(head['record_high'])}"])
    out += table_lines(["Track", "Best rule", "Shown leads", "Share of resamples above the bar", "Share of resamples where the rule is tested", "95 percent range of the record"], rows)
    add("")
    steady = resampled[resampled["share_best_rule_above_bar"].astype(float) >= STEADY_SHARE]
    add(f"{len(steady)} of the {len(resampled)} leads have a best rule above the bar in at least {int(STEADY_SHARE * 100)} percent of the resamples.")
    weakest = resampled.sort_values(["share_best_rule_above_bar", "gene", "item"]).iloc[0] if len(resampled) else None
    if weakest is not None:
        add(f"The least steady lead is {weakest['item']} on {weakest['gene']} ({weakest['track']} track, rule {weakest['best_rule']}), above the bar in {pct(weakest['share_best_rule_above_bar'])} of the resamples.")
    add("")
    add("## What this cannot show")
    add("")
    add("- It is a description and never a blind test: some rules were written after a known CDG answer was seen (the flagged rules above), and the others were frozen by people who know the textbook treatments.")
    add("- The graded literature is made of titles, abstracts and trial records read by model graders, not of full texts.")
    add("- Many items are well studied in general, so evidence for an item on a gene is not evidence that a rule found it; the controls keep the item and change the gene, which does not remove the difference in how well the genes are studied.")
    add("- The harvest searched by gene, protein and disease names with generic treatment words, so an item has evidence on a gene only when the harvest happened to retrieve a record about it.")
    add(f"- The counts are small and the intervals are wide, and {len(TESTED_FAMILIES)} families were judged with no correction for judging several.")
    add(f"- {context['not_harvested']}")
    add("- Leaving a family out removes labels from the training of the rule records only; it cannot change which rules fire, and the rules themselves were written by people who knew the family.")
    add("- The exclusion policy of the table builder (hormones, by-products and other classes) is applied after the display rule and is not applied here.")
    add("")
    add("## Files")
    add("")
    for name in FILES.values():
        add(f"- `benchmark/results/cdg_literature/{name}`")
    add(f"- `benchmark/results/cdg_literature/{FINDINGS_NAME}`")
    add("")
    return "\n".join(out)


# ---------------------------------------------------------------------------------------------------------------------------------- run
def report_context(inputs: Inputs, listing: pd.DataFrame, bases: dict[str, stack.Ranker], counted: dict[str, dict]) -> dict:
    """The few counts of the report that no table holds."""
    evidence = evidence_index(inputs.graded, PRIMARY)
    matchable = {p for p in evidence if p[1].startswith(("T4:", "EQ4:"))}
    cdg, harvested = set(inputs.cdg_genes), set(inputs.harvested)
    label_genes = set().union(*(set(pd.read_csv(path, dtype=str)["gene"]) for path in stack.TRAINING_TRUTH))
    training = {track: len(cdg & bases[track].labels.genes) for track in TRACKS}
    if not (cdg & label_genes) and not any(training.values()):
        said = f"none of the {len(cdg)} CDG genes appears in the development or block B label files, so the frozen model has seen no CDG label"
    else:
        said = f"{len(cdg & label_genes)} CDG genes appear in the label files ({training['drug']} in the drug track and {training['nutrient']} in the nutrient track), so the frozen model has seen labels of CDG genes"
    lead_pairs = {pair for family in TESTED_FAMILIES for pair in counted[family]["lead_pairs"]}
    listed_items = {item for family in TESTED_FAMILIES for item in listed_by_family(listing, family, PRIMARY)[0]}
    lead_genes = {gene for gene, _ in lead_pairs}
    evidence_genes = {gene for gene, _ in evidence} & harvested
    graded = inputs.graded
    qualifying = graded[graded["gene"].ne("") & graded["e_level_derived"].isin(EVIDENCE_LEVELS) & graded["direction"].isin(EVIDENCE_DIRECTIONS) & graded["from_curated_truth_set"].ne("True") & graded["matches_curated_truth_pair"].ne("True")]
    unmapped = qualifying[qualifying["item_key"].str.startswith("name:") & qualifying["kind"].isin(["approved drug", "nutrient"])].drop_duplicates(["gene", "item_key"])
    not_harvested = sorted(set(listing["gene"]) - harvested)
    return {"clusters": {track: len(set(bases[track].labels.cluster_of.values())) for track in TRACKS}, "training_cdg": said, "harvested": len(inputs.harvested), "curated_rows": len(inputs.curated), "curated_positive_rows": int(inputs.truth["label"].isin(POSITIVE_LABELS).sum()),
            "evidence_pairs": len(evidence), "evidence_genes": len({g for g, _ in evidence}), "evidence_matchable": len(matchable), "evidence_unmapped_items": len(unmapped),
            "evidence_on_leads": len({(g, k) for g, k in matchable if (g, k) in lead_pairs}), "evidence_on_listed_items": len({(g, k) for g, k in matchable if k in listed_items and (g, k) not in lead_pairs}),
            "lead_gene_evidence": f"{len(lead_genes & evidence_genes)} of {len(lead_genes)}", "other_gene_evidence": f"{len((harvested - lead_genes) & evidence_genes)} of {len(harvested - lead_genes)}",
            "not_harvested": (f"{plural(len(not_harvested), 'gene')} of the table of leads ({', '.join(not_harvested)}) {'was' if len(not_harvested) == 1 else 'were'} not harvested and {'is' if len(not_harvested) == 1 else 'are'} left out of every count above."
                              if not_harvested else "Every gene of the table of leads was harvested.")}


def read_frames(out_dir: Path) -> dict[str, pd.DataFrame]:
    return {key: pd.read_csv(out_dir / name, keep_default_na=False) for key, name in FILES.items()}


def run(out_dir: Path = OUT_DIR, report: Path = REPORT, inputs: Inputs | None = None) -> dict[str, pd.DataFrame]:
    inputs = inputs or load_inputs()
    paths_v5.check_writable(out_dir)
    paths_v5.check_writable(report)
    bases = {track: stack.Ranker(track) for track in TRACKS}
    listing = build_listing(inputs.predictions, inputs.table, lambda t: key_of(inputs.library, t), lambda track, parent, tid: forms_keys(inputs, track, parent, tid),
                            frozenset(motivated_rule_table(inputs.motivated)))
    family, counted = family_table(listing, inputs)
    frames = {"family": family, "sensitivity": sensitivity_table(listing, inputs), "retrodiction": retrodiction(inputs), "leave_out": leave_family_out(inputs, bases),
              "per_success": leads_per_success(listing, inputs), "stability": lead_stability(inputs, bases)}
    for key, name in FILES.items():
        write_csv(out_dir / name, frames[key])
    written = read_frames(out_dir)
    write_json(out_dir / FINDINGS_NAME, findings(written, inputs))
    text = report_text(written, report_context(inputs, listing, bases, counted)) + "\n"
    assert EM_DASH not in text, "the house style has no em dash"
    write_text(report, text)
    return written


def main() -> None:
    frames = run()
    for key, frame in frames.items():
        print(f"{key}: {len(frame)} rows")
    print(f"wrote {REPORT.name}")


if __name__ == "__main__":
    main()
