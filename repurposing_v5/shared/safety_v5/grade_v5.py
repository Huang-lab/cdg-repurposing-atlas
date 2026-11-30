#!/usr/bin/env python3
"""The safety grade of version 5: a pure function of its arguments and of the committed tables of this folder (rules: `SAFETY_RULES_V5.md`).

    grade(item, gene, form, group, basis, track=None, far_above_intake=False) -> SafetyGrade

The function reads no network, no work folder and no file outside this folder, and it builds no sentence: every sentence of the answer is a row of `sentences_v5.csv` or of
`nutrient_hazards_v5.csv`.
Grades: S1 (a nutrient with a human-use basis and no hazard), S2 (an approved medicine with a single-substance US label and no trigger), S3 (caution, with the reasons named),
S4 (an excluded class, predicted rows only).
A missing source is a state and a reason, never "no warning".
The grade orders the rows of group 3 (`safety_sort_key`) and never reorders groups 1 and 2; a class rule never removes an evidence row.
"""
from __future__ import annotations

import csv
import gzip
import re
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent

GRADES = ("S1", "S2", "S3", "S4")
STATE_NO_LABEL = "no US label found"
STATE_NO_INTAKE = "no intake reference"
STATE_NO_ORGAN = "no organ annotation found"
ORGAN_FLAG_OF = {"LIVER": "liver", "KIDNEY": "kidney", "HEART": "heart", "BLOOD": "blood_clotting", "BRAIN": "brain", "MUSCLE": "muscle", "EYE": "eye", "BONE": "bone", "SKIN": "skin"}
GENE_FLAGS = ("liver", "kidney", "heart", "blood_clotting", "brain", "muscle", "eye", "bone", "skin", "hypoglycemia")
BOXED_REASONS = ("BOXED_WARNING_LABEL", "BOXED_WARNING_CHEMBL", "BOXED_WARNING_OTHER_LABEL")
LABEL_NOTE_FLAGS = ("NOTE_PREGNANCY", "NOTE_PEDIATRIC_NOT_ESTABLISHED")
GROUPS = (1, 2, 3, "symptom")

# The fixed order of the reasons in an answer.  A name that ends in "_" stands for every flag that starts with it, and a flag with a key after a colon (a curated note) is ranked by its name.
REASON_ORDER = (
    "EXCL_WITHDRAWN", "EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT", "EXCL_NOT_HUMAN_MEDICINE", "EXCL_TOPICAL_ANTISEPTIC", "EXCL_SKELETON_ONLY", "EXCL_TOXIC_OR_WASTE", "EXCL_NOT_A_NUTRIENT",
    "EXCL_BY_PRODUCT", "EXCL_NOT_A_SUPPLEMENT", "EXCLUDED_CLASS_EVIDENCE", "NO_US_LABEL", *BOXED_REASONS, "NARROW_MARGIN_LABEL", "NARROW_MARGIN_CLASS",
    *(f"LABEL_ORGAN_{o}" for o in ORGAN_FLAG_OF), "DILI_LIVER", "CLASS_", "PEDIATRIC_WARNING", "NO_ORGAN_ANNOTATION", "NUTRIENT_HAZARD", "METAL_NO_NOTE", "MANGANESE_LIVER",
    "NUTRIENT_INTAKE_LIMIT", "NO_INTAKE_REFERENCE", "FAR_ABOVE_INTAKE", "NOT_ABSORBED", "LEAVES_MAIN_LIST",
)


@dataclass(frozen=True)
class DrugRecord:
    therapeutic_id: str
    name: str
    group_key: str
    excluded_reasons: tuple[str, ...]
    chembl_boxed: bool
    classes: frozenset[str]
    label_found: bool
    label_flags: frozenset[str]
    boxed_other_label: bool
    label_set_id: str
    dili_class: str


@dataclass(frozen=True)
class NutrientRecord:
    therapeutic_id: str
    name: str
    element: str
    is_metal: bool
    family: str
    intake_state: str                  # limit, no_limit or none
    hazard_keys: tuple[str, ...]
    not_absorbed_key: str
    excluded_reasons: tuple[str, ...]
    chembl_boxed: bool


@dataclass(frozen=True)
class OrganRecord:
    found: bool
    flags: frozenset[str]


@dataclass(frozen=True)
class ClassRule:
    class_id: str
    requires: tuple[str, ...]
    reason_ids: tuple[str, ...]


@dataclass(frozen=True)
class Quote:
    flag_id: str
    section: str
    set_id: str
    text: str


@dataclass(frozen=True)
class Tables:
    drugs: dict
    nutrients: dict
    organs: dict                       # (gene, form) -> OrganRecord
    organs_by_gene: dict               # gene -> OrganRecord, the union of the forms of the gene
    classes: tuple
    sentences: dict                    # flag id -> sentence
    quotes: dict                       # (group key, flag id) -> Quote
    limits: dict                       # family -> {band: (value, unit)}, the family with a limit only
    ids_by_name: dict                  # (track, lower-case name) -> tuple of identifiers

    def with_organs(self, extra: dict) -> Tables:
        """The same tables with more organ records (used for the neutral and the unknown gene of the build report and by the tests)."""
        return replace(self, organs={**self.organs, **extra})


@dataclass(frozen=True)
class SafetyGrade:
    grade: str
    grade_sentence: str
    reasons: tuple[str, ...]
    sentences: tuple[str, ...]
    states: tuple[str, ...]
    notes: tuple[str, ...]
    note_sentences: tuple[str, ...]
    quotes: tuple[Quote, ...]
    main_list: bool
    rank: int
    disclaimer: str
    item_ids: tuple[str, ...] = field(default_factory=tuple)
    tracks: tuple[str, ...] = field(default_factory=tuple)

    def as_row(self) -> dict:
        """The fields of the grade as text, for a table."""
        return {"safety_grade": self.grade, "safety_reasons": " | ".join(self.sentences), "safety_reason_ids": ";".join(self.reasons), "safety_states": "; ".join(self.states),
                "safety_notes": " | ".join(self.note_sentences), "safety_in_main_list": "yes" if self.main_list else "no"}


# ---------------------------------------------------------------------------------------------
# loading the committed tables
# ---------------------------------------------------------------------------------------------
def _read(path: Path) -> list[dict]:
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _words(cell: str) -> tuple[str, ...]:
    return tuple(x for x in cell.split(";") if x)


@lru_cache(maxsize=8)
def _load(directory: str, fixed_directory: str) -> Tables:
    folder, fixed = Path(directory), Path(fixed_directory)
    drugs = {}
    for row in _read(folder / "drug_safety_v5.csv.gz"):
        drugs[row["therapeutic_id"]] = DrugRecord(
            therapeutic_id=row["therapeutic_id"], name=row["name"], group_key=row["group_key"], excluded_reasons=_words(row["excluded_reasons"]),
            chembl_boxed=row["chembl_boxed"] == "yes", classes=frozenset(_words(row["classes"])), label_found=row["label_state"] == "found",
            label_flags=frozenset(_words(row["label_flags"])), boxed_other_label=row["boxed_other_label"] == "yes", label_set_id=row["label_set_id"], dili_class=row["dili_class"])
    nutrients = {}
    for row in _read(folder / "nutrient_items_v5.csv.gz"):
        excluded = tuple(flag for flag, column in (("EXCL_TOXIC_OR_WASTE", "toxic_or_waste"), ("EXCL_NOT_A_NUTRIENT", "not_a_nutrient"), ("EXCL_BY_PRODUCT", "by_product"),
                                                   ("EXCL_NOT_A_SUPPLEMENT", "not_a_supplement")) if row[column] == "yes")
        nutrients[row["therapeutic_id"]] = NutrientRecord(
            therapeutic_id=row["therapeutic_id"], name=row["name"], element=row["element"], is_metal=row["is_metal"] == "yes", family=row["family"], intake_state=row["intake_state"],
            hazard_keys=_words(row["hazard_keys"]), not_absorbed_key=row["not_absorbed_key"], excluded_reasons=excluded, chembl_boxed=row["chembl_boxed"] == "yes")
    organs, by_gene_flags, by_gene_found = {}, {}, {}
    for row in _read(folder / "organ_flags_v5.csv"):
        flags = frozenset(f for f in GENE_FLAGS if row[f] == "1")
        organs[(row["gene"], row["form"])] = OrganRecord(row["found"] == "yes", flags)
        by_gene_flags.setdefault(row["gene"], set()).update(flags)
        by_gene_found[row["gene"]] = by_gene_found.get(row["gene"], False) or row["found"] == "yes"
    organs_by_gene = {g: OrganRecord(by_gene_found[g], frozenset(by_gene_flags[g])) for g in by_gene_flags}
    classes = tuple(ClassRule(row["class_id"], _words(row["requires"]), _words(row["reason_ids"])) for row in _read(fixed / "class_table_v5.csv"))
    sentences = {row["flag_id"]: row["sentence"] for row in _read(fixed / "sentences_v5.csv")}
    sentences.update({row["flag_id"]: row["sentence"] for row in _read(folder / "nutrient_hazards_v5.csv")})
    quotes = {(row["group_key"], row["flag_id"]): Quote(row["flag_id"], row["section"], row["set_id"], row["quote"]) for row in _read(folder / "label_quotes_v5.csv.gz")}
    limits: dict[str, dict] = {}
    for row in _read(folder / "nutrient_limits_v5.csv"):
        if row["band"] and row["flag"].startswith("dose_limited"):
            limits.setdefault(row["family"], {})[(row["compound"], row["band"])] = (float(row["value"]), row["unit"])
    ids_by_name: dict[tuple[str, str], tuple[str, ...]] = {}
    for track, table in (("drug", drugs), ("nutrient", nutrients)):
        names: dict[str, list[str]] = {}
        for tid, rec in table.items():
            names.setdefault(rec.name.strip().lower(), []).append(tid)
        ids_by_name.update({(track, name): tuple(sorted(ids)) for name, ids in names.items()})
    return Tables(drugs, nutrients, organs, organs_by_gene, classes, sentences, quotes, limits, ids_by_name)


def load_tables(directory: str | Path = HERE, fixed_directory: str | Path = HERE) -> Tables:
    """The committed tables, read once: the tables that the build writes come from `directory`, and the tables that are written by hand (`sentences_v5.csv`, `class_table_v5.csv`) from `fixed_directory`."""
    return _load(str(Path(directory).resolve()), str(Path(fixed_directory).resolve()))


# ---------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------
def _organ_of(tables: Tables, gene: str, form: str) -> OrganRecord:
    record = tables.organs.get((gene, form)) or tables.organs_by_gene.get(gene)
    return record if record is not None else OrganRecord(False, frozenset())


def _involves(organ: OrganRecord, flag: str) -> tuple[bool, bool]:
    """(involved, assumed): the gene involves the organ, and whether that is only because the gene has no annotation (every organ is then read as involved)."""
    if organ.found:
        return flag in organ.flags, False
    return True, True


def _resolve(tables: Tables, item: str, track: str | None) -> list[tuple[str, str]]:
    """(track, identifier) pairs for an identifier or an exact library name."""
    wanted = ("drug", "nutrient") if track is None else (track,)
    out = [(t, item) for t in wanted if item in (tables.drugs if t == "drug" else tables.nutrients)]
    if not out:
        key = item.strip().lower()
        out = [(t, tid) for t in wanted for tid in tables.ids_by_name.get((t, key), ())]
    if not out:
        raise KeyError(f"{item!r} is not an identifier or an exact name of the library of the track {track or 'drug or nutrient'}")
    return out


def sentence(tables: Tables, flag_id: str) -> str:
    return tables.sentences[flag_id]


def _flag_rank(flag: str) -> int:
    base = flag.split(":")[0]
    for position, key in enumerate(REASON_ORDER):
        if base == key or (key.endswith("_") and base.startswith(key)):
            return position
    return len(REASON_ORDER)


def _ordered(reasons: list[str]) -> list[str]:
    return sorted(dict.fromkeys(reasons), key=lambda flag: (_flag_rank(flag), flag))


@dataclass
class _Outcome:
    grade: str
    reasons: list
    states: list
    notes: list
    quotes: list
    main_list: bool
    item_id: str
    track: str


def _label_quotes(tables: Tables, rec: DrugRecord, flags: list[str]) -> list[Quote]:
    out = []
    for flag in flags:
        quote = tables.quotes.get((rec.group_key, flag))
        if quote is not None:
            out.append(quote)
    return out


def _grade_drug(tables: Tables, rec: DrugRecord, organ: OrganRecord, basis: str) -> _Outcome:
    reasons: list[str] = []
    states: list[str] = []
    notes: list[str] = []
    if organ.found is False:
        states.append(STATE_NO_ORGAN)
    if rec.excluded_reasons and basis == "predicted":
        return _Outcome("S4", list(rec.excluded_reasons), states, notes, [], False, rec.therapeutic_id, "drug")
    if rec.excluded_reasons:
        reasons += [*rec.excluded_reasons, "EXCLUDED_CLASS_EVIDENCE"]
    if not rec.label_found:
        states.append(STATE_NO_LABEL)
        reasons.append("NO_US_LABEL")
    boxed = []
    if "BOXED_WARNING_LABEL" in rec.label_flags:
        boxed.append("BOXED_WARNING_LABEL")
    if rec.chembl_boxed:
        boxed.append("BOXED_WARNING_CHEMBL")
    if rec.boxed_other_label:
        boxed.append("BOXED_WARNING_OTHER_LABEL")
    reasons += boxed
    if "NARROW_MARGIN_LABEL" in rec.label_flags:
        reasons.append("NARROW_MARGIN_LABEL")
    organ_matches: list[str] = []
    assumed = False
    for organ_name, gene_flag in ORGAN_FLAG_OF.items():
        involved, guess = _involves(organ, gene_flag)
        if involved and f"LABEL_ORGAN_{organ_name}" in rec.label_flags:
            organ_matches.append(f"LABEL_ORGAN_{organ_name}")
            assumed = assumed or guess
    involved, guess = _involves(organ, "liver")
    if involved and rec.dili_class in ("most", "less", "ambiguous"):
        organ_matches.append("DILI_LIVER")
        assumed = assumed or guess
    for rule in tables.classes:
        if rule.class_id not in rec.classes:
            continue
        if not rule.requires:
            reasons.append(rule.reason_ids[0])
            continue
        for needed, reason in zip(rule.requires, rule.reason_ids, strict=True):
            involved, guess = _involves(organ, needed)
            if involved:
                organ_matches.append(reason)
                assumed = assumed or guess
    reasons += organ_matches
    if "PEDIATRIC_WARNING" in rec.label_flags:
        reasons.append("PEDIATRIC_WARNING")
    if assumed:
        reasons.append("NO_ORGAN_ANNOTATION")
    for flag in LABEL_NOTE_FLAGS:
        if flag in rec.label_flags:
            notes.append(flag)
    if rec.dili_class == "" and _involves(organ, "liver")[0]:
        notes.append("NOTE_DILI_NOT_RANKED")
    main_list = True
    if basis == "predicted" and boxed and organ_matches:
        reasons.append("LEAVES_MAIN_LIST")
        main_list = False
    grade = "S3" if reasons else "S2"
    flags_for_quotes = [r for r in reasons if r in ("BOXED_WARNING_LABEL", "BOXED_WARNING_OTHER_LABEL", "NARROW_MARGIN_LABEL", "PEDIATRIC_WARNING") or r.startswith("LABEL_ORGAN_")] + notes
    return _Outcome(grade, reasons, states, notes, _label_quotes(tables, rec, flags_for_quotes), main_list, rec.therapeutic_id, "drug")


def _grade_nutrient(tables: Tables, rec: NutrientRecord, organ: OrganRecord, basis: str, far_above_intake: bool) -> _Outcome:
    reasons: list[str] = []
    states: list[str] = []
    if organ.found is False:
        states.append(STATE_NO_ORGAN)
    hazards = [f"NUTRIENT_HAZARD:{key}" for key in rec.hazard_keys]
    if rec.is_metal and not rec.hazard_keys:
        hazards.append("METAL_NO_NOTE")
    if rec.excluded_reasons and basis == "predicted":
        return _Outcome("S4", [*rec.excluded_reasons, *hazards], states, [], [], False, rec.therapeutic_id, "nutrient")
    if rec.excluded_reasons:
        reasons += [*rec.excluded_reasons, "EXCLUDED_CLASS_EVIDENCE"]
    reasons += hazards
    if rec.intake_state == "limit":
        reasons.append("NUTRIENT_INTAKE_LIMIT")
    elif rec.intake_state == "none":
        states.append(STATE_NO_INTAKE)
        reasons.append("NO_INTAKE_REFERENCE")
    if rec.element == "manganese" and _involves(organ, "liver")[0]:
        reasons.append("MANGANESE_LIVER")
        if _involves(organ, "liver")[1]:
            reasons.append("NO_ORGAN_ANNOTATION")
    if far_above_intake:
        reasons.append("FAR_ABOVE_INTAKE")
    if rec.not_absorbed_key:
        reasons.append(f"NOT_ABSORBED:{rec.not_absorbed_key}")
    if rec.chembl_boxed:
        reasons.append("BOXED_WARNING_CHEMBL")
    return _Outcome("S3" if reasons else "S1", reasons, states, [], [], True, rec.therapeutic_id, "nutrient")


def grade(item: str, gene: str, form: str, group, basis: str, track: str | None = None, far_above_intake: bool = False, tables: Tables | None = None) -> SafetyGrade:
    """The safety grade of one row of a CDG list.

    item: a library identifier or an exact library name; gene and form: as in the form table; group: 1, 2, 3 or "symptom"; basis: "predicted" or "evidence"
    (group 3 is predicted, the others are evidence); track: "drug" or "nutrient" (both when None, and the worse grade is kept);
    far_above_intake: an amount above the intake limit of its age band is reported for the row (`above_intake_limit` computes it)."""
    if group not in GROUPS:
        raise ValueError(f"group must be one of {GROUPS}, not {group!r}")
    if basis not in ("predicted", "evidence"):
        raise ValueError(f"basis must be 'predicted' or 'evidence', not {basis!r}")
    if (group == 3) != (basis == "predicted"):
        raise ValueError("group 3 is predicted, and groups 1, 2 and symptom are evidence")
    if track not in (None, "drug", "nutrient"):
        raise ValueError(f"track must be 'drug' or 'nutrient', not {track!r}")
    tables = tables or load_tables()
    organ = _organ_of(tables, gene, form)
    outcomes = []
    for found_track, tid in _resolve(tables, item, track):
        if found_track == "drug":
            outcomes.append(_grade_drug(tables, tables.drugs[tid], organ, basis))
        else:
            outcomes.append(_grade_nutrient(tables, tables.nutrients[tid], organ, basis, far_above_intake))
    worst = max(outcomes, key=lambda o: GRADES.index(o.grade))
    reasons = _ordered([r for o in outcomes for r in o.reasons])
    states = list(dict.fromkeys(s for o in outcomes for s in o.states))
    notes = list(dict.fromkeys(n for o in outcomes for n in o.notes))
    quotes = tuple(dict.fromkeys(q for o in outcomes for q in o.quotes))
    return SafetyGrade(
        grade=worst.grade, grade_sentence=tables.sentences[f"GRADE_{worst.grade}"], reasons=tuple(reasons), sentences=tuple(tables.sentences[r] for r in reasons),
        states=tuple(states), notes=tuple(notes), note_sentences=tuple(tables.sentences[n] for n in notes), quotes=quotes,
        main_list=all(o.main_list for o in outcomes), rank=rank_of(worst.grade), disclaimer=tables.sentences["DISCLAIMER"],
        item_ids=tuple(dict.fromkeys(o.item_id for o in outcomes)), tracks=tuple(dict.fromkeys(o.track for o in outcomes)))


def rank_of(grade_value: str) -> int:
    """The rank that orders group 3: S1 and S2 first (0), then S3 (1), then S4 (2)."""
    return {"S1": 0, "S2": 0, "S3": 1, "S4": 2}[grade_value]


def safety_sort_key(group, safety: SafetyGrade) -> int:
    """The part of the sort key of a list row that the safety grade contributes: its rank in group 3, and 0 in every other group (the grade never reorders groups 1 and 2)."""
    return safety.rank if group == 3 else 0


# ---------------------------------------------------------------------------------------------
# the intake limits of every age band
# ---------------------------------------------------------------------------------------------
_UNIT_FACTORS = {"mg": 1.0, "µg": 1e-3, "ug": 1e-3, "g": 1e3}


def lowest_limit(tables: Tables, family: str) -> tuple[float, str] | None:
    """The lowest limit over the age bands of a family (the most conservative one), as (value, unit); None for a family without a limit."""
    values = [v for (_, band), v in tables.limits.get(family, {}).items() if band not in ("pregnancy", "lactation")]
    return min(values, key=lambda v: v[0]) if values else None


def above_intake_limit(family: str, amount: float, unit: str, band: str | None = None, tables: Tables | None = None) -> bool | None:
    """True when a reported amount a day is above the limit of the age band (the lowest limit of the family when the band is not given), False when it is not, None when no limit exists.

    The amount and the limit are compared in the unit of the limit; mg, µg and g are converted, any other pair of units gives None.
    A family with two compounds (vitamin B3) is compared with its lowest limit."""
    tables = tables or load_tables()
    entries = tables.limits.get(family)
    if not entries:
        return None
    candidates = [v for (_, b), v in entries.items() if band is None and b not in ("pregnancy", "lactation") or b == band]
    if not candidates:
        return None
    limit, limit_unit = min(candidates, key=lambda v: v[0])
    base = re.split(r"\s", limit_unit)[0].replace("μ", "µ")
    given = unit.strip().replace("μ", "µ")
    if given not in _UNIT_FACTORS or base not in _UNIT_FACTORS:
        return None
    return amount * _UNIT_FACTORS[given] > limit * _UNIT_FACTORS[base]
