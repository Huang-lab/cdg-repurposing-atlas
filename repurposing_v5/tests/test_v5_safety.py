"""Tests of the safety layer of version 5 (`shared/safety_v5/`, protocol sections 9 and 10): the rules file, the fixed tables, the readers of the sources, the grade, and the
offline rebuild.  No network is used: the sources are small synthetic files with the shape of the real ones, and the committed tables are read as they are.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_safety.py
"""
from __future__ import annotations

import ast
import builtins
import gzip
import hashlib
import io
import json
import re
import socket
import sys
import zipfile
from pathlib import Path

import pandas as pd
import pytest
import requests

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
SAFETY = V5 / "shared" / "safety_v5"
for _folder in (V5 / "shared", SAFETY):
    sys.path.insert(0, str(_folder))

import build_safety_v5 as B  # noqa: E402
import drugs_v5 as D  # noqa: E402
import fetch_v5 as F  # noqa: E402
import grade_v5 as G  # noqa: E402
import io_v5  # noqa: E402
import labels_v5 as L  # noqa: E402
import nutrients_v5 as N  # noqa: E402
import organs_v5 as O  # noqa: E402
import paths_v5  # noqa: E402

EM_DASH = chr(0x2014)
MACHINE_PATH = re.compile("(/" + "Users/|/" + "home/[a-z0-9_-]+/)")      # written in two pieces, so that this file does not hold the path that it looks for
RULES = SAFETY / "SAFETY_RULES_V5.md"
README = SAFETY / "README.md"
TABLE_FILES = B.TABLES
REAL = G.load_tables()
PM2 = ("PMM2", "PMM2-CDG")
COG7 = ("COG7", "COG7-CDG")
JAGN1 = ("JAGN1", "JAGN1-CDG")


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    """No test of this file may reach the network: opening a connection fails the test."""
    def refuse(*args, **kwargs):
        raise AssertionError("a test of the safety layer tried to open a network connection")
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    return tmp_path / "work"


@pytest.fixture()
def fetch_state():
    """The module state of the download client, put back after a test."""
    old_cfg, old_slots = dict(F._cfg), dict(F._next_slot)
    yield F
    F._cfg.clear()
    F._cfg.update(old_cfg)
    F._next_slot.clear()
    F._next_slot.update(old_slots)


def read_csv(name: str) -> pd.DataFrame:
    return pd.read_csv(SAFETY / name, dtype=str, keep_default_na=False)


def drug_id(name: str) -> str:
    frame = read_csv("drug_safety_v5.csv.gz")
    hit = frame[frame["name"].str.lower() == name.lower()]
    assert len(hit) == 1, name
    return hit.iloc[0]["therapeutic_id"]


def nutrient_id(name: str) -> str:
    frame = read_csv("nutrient_items_v5.csv.gz")
    hit = frame[frame["name"].str.lower() == name.lower()]
    assert len(hit) == 1, name
    return hit.iloc[0]["therapeutic_id"]


# ---------------------------------------------------------------------------------------------
# synthetic tables for the rules in isolation
# ---------------------------------------------------------------------------------------------
def drug(tid="D1", name="drug one", **kw) -> G.DrugRecord:
    fields = {"therapeutic_id": tid, "name": name, "group_key": f"G-{tid}", "excluded_reasons": (), "chembl_boxed": False, "classes": frozenset(), "label_found": True,
              "label_flags": frozenset(), "boxed_other_label": False, "label_set_id": "set-1", "dili_class": "none"}
    fields.update(kw)
    return G.DrugRecord(**fields)


def nutrient(tid="N1", name="nutrient one", **kw) -> G.NutrientRecord:
    fields = {"therapeutic_id": tid, "name": name, "element": "", "is_metal": False, "family": "vitamin_B1", "intake_state": "no_limit", "hazard_keys": (), "not_absorbed_key": "",
              "excluded_reasons": (), "chembl_boxed": False}
    fields.update(kw)
    return G.NutrientRecord(**fields)


def organ(*flags, found=True) -> G.OrganRecord:
    return G.OrganRecord(found, frozenset(flags))


def synthetic(drugs=(), nutrients=(), organs=None, classes=None, quotes=None) -> G.Tables:
    ids_by_name = {}
    for track, records in (("drug", drugs), ("nutrient", nutrients)):
        for rec in records:
            ids_by_name.setdefault((track, rec.name.lower()), []).append(rec.therapeutic_id)
    return G.Tables(
        drugs={r.therapeutic_id: r for r in drugs}, nutrients={r.therapeutic_id: r for r in nutrients}, organs=dict(organs or {("G", "F"): organ()}), organs_by_gene={},
        classes=REAL.classes if classes is None else classes, sentences=REAL.sentences, quotes=dict(quotes or {}), limits=REAL.limits,
        ids_by_name={k: tuple(v) for k, v in ids_by_name.items()})


def grade_of(tables, item, group=3, basis="predicted", track="drug", gene="G", form="F", **kw) -> G.SafetyGrade:
    return G.grade(item, gene, form, group, basis, track=track, tables=tables, **kw)


# ---------------------------------------------------------------------------------------------
# the rules file and the fixed tables
# ---------------------------------------------------------------------------------------------
def sentence_style_problems(path: Path) -> list[str]:
    """Lines with an em dash or with two sentences on one line (tables, headings and code are skipped), as for the protocol."""
    problems = []
    in_code = False
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if EM_DASH in line:
            problems.append(f"{path.name}:{number}: em dash")
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        body = re.sub(r"\*\*[^*]*\*\*", "x", body)
        if re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body):
            problems.append(f"{path.name}:{number}: two sentences on one line: {line[:80]}")
    return problems


def test_the_rules_and_the_readme_follow_the_house_style_and_the_licence_statement():
    for path in (RULES, README):
        assert sentence_style_problems(path) == []
        assert "This work is for non-commercial research use only." in path.read_text(encoding="utf-8")
    text = RULES.read_text(encoding="utf-8")
    for needle in ("not a clinical assessment", "implies no dose", "no sentence is written by a model", "at most 25 words", "never worked around", "generic-client", "S1", "S2", "S3", "S4",
                   "no US label found", "no intake reference", "no organ annotation found", "the grade never reorders groups 1 and 2".lower()):
        assert needle.lower() in text.lower(), needle


def test_every_text_file_of_the_layer_has_no_em_dash_and_no_machine_path():
    for path in [*SAFETY.glob("*.py"), *SAFETY.glob("*.md"), *SAFETY.glob("*.csv"), *SAFETY.glob("*.json"), Path(__file__)]:
        text = path.read_text(encoding="utf-8")
        assert EM_DASH not in text, path.name
        if path.suffix in (".py", ".json"):
            assert not MACHINE_PATH.search(text), path.name
    for path in SAFETY.glob("*.py"):
        assert path.stem.endswith("_v5"), path.name        # older packages put generic names on the import path


def doc_cells(line: str) -> list[str]:
    return [cell.strip() for cell in re.split(r"(?<!\\)\|", line.strip())[1:-1]]


def lexicon_rows_of_the_rules() -> set[tuple[str, str, str]]:
    """The (lexicon, kind, value) rows that the tables of section 8 of the rules file define."""
    rows = set()
    for line in RULES.read_text(encoding="utf-8").splitlines():
        if not line.startswith("| `"):
            continue
        cells = doc_cells(line)
        if len(cells) != 2:
            continue
        key, value = cells[0].strip("`"), cells[1]
        if key.startswith("ORGAN_"):
            rows |= {(key, "term", t.strip()) for t in value.split(";") if t.strip()}
        elif key.startswith("SECTIONS_"):
            rows.add((key, "sections", ";".join(re.findall(r"`([^`]+)`", value))))
        elif key in {"PEDIATRIC_WARNING", "NARROW_MARGIN", "PREGNANCY_NOTE", "PEDIATRIC_NOT_ESTABLISHED", "NARROW_MARGIN_NEGATION", "PREGNANCY_NOTE_NEGATION",
                     "HEPATIC_IMPAIRMENT_CONTEXT", "HEPATIC_IMPAIRMENT_RESTRICTION", "HEPATIC_IMPAIRMENT_DOSE_CONTEXT"}:
            rows |= {(key, "regex", span.replace("\\|", "|")) for span in re.findall(r"`([^`]+)`", value)}
    return rows


def test_the_lexicon_file_is_the_content_of_the_tables_of_the_rules():
    csv_rows = {(r["lexicon_id"], r["kind"], r["value"]) for r in read_csv("lexicon_v5.csv").to_dict("records")}
    assert csv_rows == lexicon_rows_of_the_rules()
    lexicon = L.load_lexicon()
    assert set(lexicon.organ) == set(L.ORGANS) and all(lexicon.terms[f"ORGAN_{o}"] for o in L.ORGANS)
    for sections in lexicon.sections.values():
        assert sections and all(re.fullmatch(r"[a-z_]+", s) for s in sections)


def test_the_organ_roots_of_the_code_are_those_of_the_rules():
    section = RULES.read_text(encoding="utf-8").split("**Organs.**")[1].split("**Forms.**")[0]
    from_rules = {}
    for line in section.splitlines():
        cells = doc_cells(line) if line.startswith("| ") else []
        if len(cells) == 2 and "HP:" in cells[1]:
            from_rules[cells[0]] = tuple(re.findall(r"HP:\d{7}", cells[1]))
    names = {"liver": "liver", "kidney": "kidney", "heart": "heart", "blood and clotting": "blood_clotting", "brain": "brain", "muscle": "muscle", "eye": "eye", "bone": "bone",
             "skin": "skin", "low blood sugar (hypoglycemia)": "hypoglycemia"}
    assert {names[k]: v for k, v in from_rules.items()} == O.ORGAN_ROOTS


def test_the_class_table_is_complete_and_its_codes_are_named_in_the_rules():
    rules_text = RULES.read_text(encoding="utf-8")
    rows = read_csv("class_table_v5.csv").to_dict("records")
    assert [r["class_id"] for r in rows] == [c.class_id for c in D.load_class_table()]
    assert len({r["class_id"] for r in rows}) == len(rows) >= 14
    required = {"ANTITHROMBOTIC", "ESTROGEN", "GLUCOSE_LOWERING"}
    assert required <= {r["class_id"] for r in rows}
    for row in rows:
        assert row["justification"].strip()
        for prefix in row["atc_prefixes"].split(";"):
            assert re.fullmatch(r"[A-Z]\d\d(?:[A-Z]{1,2}(?:\d\d)?)?", prefix), prefix
            assert prefix in rules_text, f"{prefix} of {row['class_id']} is not named in the rules"
        needs, reasons = [x for x in row["requires"].split(";") if x], [x for x in row["reason_ids"].split(";") if x]
        assert len(reasons) == max(len(needs), 1), row["class_id"]
        assert set(needs) <= set(G.GENE_FLAGS) and set(reasons) <= set(REAL.sentences)
        re.compile(row["name_regex"] or "x")
    by_id = {r["class_id"]: r for r in rows}
    assert by_id["ANTITHROMBOTIC"]["requires"] == "blood_clotting" and by_id["ESTROGEN"]["requires"] == "blood_clotting" and by_id["GLUCOSE_LOWERING"]["requires"] == "hypoglycemia"


def is_flag_name(name: str) -> bool:
    """A flag of the table of sentences, a family of flags whose names start alike ("CLASS_"), or a curated note that has a key after a colon."""
    return name in REAL.sentences or any(flag.startswith(name if name.endswith("_") else name + ":") for flag in REAL.sentences)


def test_the_sentence_table_has_a_sentence_for_every_flag_and_the_rules_name_every_flag():
    frame = read_csv("sentences_v5.csv")
    assert frame["flag_id"].is_unique and set(frame["kind"]) == {"grade", "disclaimer", "state", "reason", "note"}
    sentences = REAL.sentences
    for flag in [*G.REASON_ORDER, *G.LABEL_NOTE_FLAGS, "NOTE_DILI_NOT_RANKED", *(f"GRADE_{g}" for g in G.GRADES), "DISCLAIMER"]:
        assert is_flag_name(flag), flag
    for rule in REAL.classes:
        assert set(rule.reason_ids) <= set(sentences)
    rules_text = RULES.read_text(encoding="utf-8")
    for flag in frame.loc[frame["kind"].isin(["reason", "note"]), "flag_id"]:
        covered = flag in rules_text or (flag.startswith("CLASS_") and "`CLASS_*`" in rules_text) or (flag.startswith("LABEL_ORGAN_") and "LABEL_ORGAN_<ORGAN>" in rules_text)
        assert covered, f"{flag} is not named in the rules"
    for flag in ("NUTRIENT_HAZARD", "NOT_ABSORBED"):
        assert f"`{flag}`" in rules_text


def test_the_sentences_are_plain_fixed_text_that_never_says_safe_or_gives_a_dose():
    for flag, text in REAL.sentences.items():
        assert text == text.strip() and text.isascii(), flag
        assert EM_DASH not in text and not re.search(r"[{}%]|\$\w", text), flag
        low = text.lower()
        assert not re.search(r"\bsafe(ly|r|st)?\b", low) and "no warning" not in low, flag
        assert not re.search(r"\d", text.replace("B12", "")) or flag.startswith(("NUTRIENT_HAZARD:", "NOT_ABSORBED:")), f"{flag} has a number"
        assert not re.search(r"\b(mg|mcg|g/day|ml)\b", low), flag
        assert len(text.split()) <= 45, flag
    assert "at dietary intake" in REAL.sentences["GRADE_S1"]
    states = {r["flag_id"]: r["sentence"] for r in read_csv("sentences_v5.csv").to_dict("records") if r["kind"] == "state"}
    assert set(states.values()) == {"no US label found", "no intake reference", "no organ annotation found"}
    assert (G.STATE_NO_LABEL, G.STATE_NO_INTAKE, G.STATE_NO_ORGAN) == ("no US label found", "no intake reference", "no organ annotation found")


def test_the_hazard_notes_are_those_of_rules_v5_word_for_word():
    sys.path.insert(0, str(V5 / "methods" / "curation_v5"))
    import rules_v5
    frame = read_csv("nutrient_hazards_v5.csv")
    assert dict(zip(frame["flag_id"], frame["sentence"], strict=True)) == {**{f"NUTRIENT_HAZARD:{k}": v for k, v in rules_v5.HAZARD.items()}, **{f"NOT_ABSORBED:{k}": v for k, v in rules_v5.NOT_ABSORBED.items()}}
    assert N.hazards_frame(rules_v5).equals(frame)
    assert set(N.HAZARD_TIES) == set(rules_v5.HAZARD), "every hazard note is tied to library rows by the rules of nutrients_v5.py"
    for key, sentence in rules_v5.HAZARD.items():
        assert REAL.sentences[f"NUTRIENT_HAZARD:{key}"] == sentence


# ---------------------------------------------------------------------------------------------
# reading a label
# ---------------------------------------------------------------------------------------------
def test_a_quote_has_at_most_25_words_and_holds_the_match():
    text = " ".join(f"w{i}" for i in range(200))
    for start_word in (0, 1, 7, 100, 190, 199):
        start = text.index(f"w{start_word} ") if start_word < 199 else text.index("w199")
        quote = L.cut_quote(text, start, start + len(f"w{start_word}"))
        assert 1 <= L.word_count(quote) <= L.MAX_QUOTE_WORDS and f"w{start_word}" in quote.split()
        assert quote in text, "a quote is a piece of the label text, not a rewrite"
    long_match = " ".join(f"m{i}" for i in range(60))
    assert L.word_count(L.cut_quote("start " + long_match, 6, 6 + len(long_match))) == 25
    assert L.cut_quote("", 0, 0) == "" and L.cut_quote("one two", 0, 3) == "one two"


def test_every_committed_quote_has_at_most_25_words_and_a_label_identifier():
    quotes = read_csv("label_quotes_v5.csv.gz")
    assert len(quotes) > 1000
    assert quotes["quote"].map(L.word_count).max() <= 25 and (quotes["quote"].str.strip() != "").all()
    assert quotes["set_id"].str.fullmatch(r"[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{12}").all()
    assert set(quotes["section"]) <= {"boxed_warning", "contraindications", "warnings_and_cautions", "warnings", "pediatric_use", "pregnancy", "precautions", "dosage_and_administration",
                                      "use_in_specific_populations", "hepatic_impairment"}
    assert quotes.duplicated(["group_key", "flag_id"]).sum() == 0
    for grade_value in G.grade(drug_id("DABIGATRAN ETEXILATE"), *COG7, 3, "predicted", track="drug").quotes:
        assert L.word_count(grade_value.text) <= 25 and grade_value.set_id


def make_record(set_id, substances, generic, brand=("Brand",), *, effective="20250101", version="1", prescription=True, unii=None, epc=(), **sections) -> dict:
    openfda = {"substance_name": list(substances), "unii": list(unii) if unii is not None else [f"UNII{i}" for i, _ in enumerate(substances)], "generic_name": list(generic),
               "brand_name": list(brand), "product_type": ["HUMAN PRESCRIPTION DRUG" if prescription else "HUMAN OTC DRUG"]}
    if epc:
        openfda["pharm_class_epc"] = list(epc)
    record = {"set_id": set_id, "id": set_id + "-v", "effective_time": effective, "version": version, "openfda": openfda}
    record.update({k: [v] for k, v in sections.items() if v})
    return record


def zip_of(records: list[dict], path: Path, extra_meta: bool = True) -> Path:
    meta = {"meta": {"last_updated": "2026-01-01", "results": {"skip": 0, "limit": len(records), "total": len(records)}}} if extra_meta else {"meta": {}}
    path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(path.name.removesuffix(".zip"), json.dumps({**meta, "results": records}))
    return path


def test_the_export_is_streamed_record_by_record_whatever_the_chunk_size(tmp_path):
    records = [make_record(f"id{i}", ["X"], ["X"], warnings="é " * 200 + f" record {i}", boxed_warning="b " * i) for i in range(15)]
    path = zip_of(records, tmp_path / "part-0001.json.zip")
    for chunk in (7, 64, 5000, 1 << 23):
        assert list(L.iter_label_records(path, chunk_size=chunk)) == records
    bad = tmp_path / "bad.json.zip"
    with zipfile.ZipFile(bad, "w") as archive:
        archive.writestr("bad.json", '{"results": [{"a": 1}, {"b": ')
    with pytest.raises(ValueError):
        list(L.iter_label_records(bad))
    empty = zip_of([], tmp_path / "empty.json.zip")
    assert list(L.iter_label_records(empty)) == []


def test_names_are_compared_by_exact_equality_at_two_levels_and_no_stereo_descriptor_is_dropped():
    assert L.LEVELS == ("exact", "salt_free")
    assert L.name_levels("Metformin HYDROCHLORIDE") == ("metformin hydrochloride", "metformin")
    assert L.name_levels("calcium atom")[1] == "calcium atom", "a name with nothing left after the salt words keeps its exact form"
    assert L.name_levels("<small>L</small>-dopa")[0] == "l dopa"
    assert L.name_levels("D-glutamine") != L.name_levels("L-glutamine") and L.name_levels("estradiol-17beta")[1] != "estradiol"
    index = L.NameIndex({"G": ["metformin", "gentamicin"], "H": ["sodium phosphate, monobasic"], "I": ["sodium iodide"]})
    assert index.matches("METFORMIN HYDROCHLORIDE") == [("salt_free", "G")], "a bare drug name matches a salt form of the same drug"
    assert index.matches("metformin") == [("exact", "G")], "two bare names match at the exact level only"
    assert index.matches("POTASSIUM PHOSPHATE, MONOBASIC") == [], "two salts of one moiety are never taken for each other"
    assert index.matches("POTASSIUM IODIDE") == [] and index.matches("sodium iodide")[0] == ("exact", "I")
    assert index.matches("metformin sulfate") == [("salt_free", "G")] and index.matches("unknown thing") == []


def index_with(records, names) -> L.LabelIndex:
    index = L.LabelIndex(names, L.load_lexicon())
    for record in records:
        index.add(record)
    return index


def test_the_boxed_warning_of_a_combination_product_is_never_given_to_one_of_its_components():
    """The first label that the API found for empagliflozin was a metformin combination that carries the boxed warning of metformin."""
    jardiance = make_record("jardiance", ["EMPAGLIFLOZIN"], ["EMPAGLIFLOZIN"], ["Jardiance"], effective="20250101", warnings_and_cautions="Acute kidney injury has been reported.")
    synjardy = make_record("synjardy", ["EMPAGLIFLOZIN", "METFORMIN HYDROCHLORIDE"], ["EMPAGLIFLOZIN AND METFORMIN HYDROCHLORIDE"], ["Synjardy"], effective="20260101",
                           boxed_warning="WARNING: LACTIC ACIDOSIS Postmarketing cases of metformin-associated lactic acidosis have resulted in death.")
    mislabelled = make_record("mislabelled", ["EMPAGLIFLOZIN"], ["EMPAGLIFLOZIN AND LINAGLIPTIN"], ["Glyxambi"], effective="20260301", boxed_warning="WARNING: something")
    no_block = {"set_id": "no_openfda", "effective_time": "20260401", "version": "1", "boxed_warning": ["WARNING"]}
    names = {"E": ["EMPAGLIFLOZIN"], "M": ["metformin hydrochloride", "METFORMIN"]}
    index = index_with([synjardy, mislabelled, no_block, jardiance], names)
    level, slot = index.result("E")
    assert level == "exact" and slot.n_labels == 1 and slot.n_boxed == 0
    assert slot.chosen.identity.set_id == "jardiance" and "BOXED_WARNING_LABEL" not in slot.chosen.flags
    assert slot.chosen.flags["LABEL_ORGAN_KIDNEY"].quote
    counts = index.counts
    assert counts.records == 4 and counts.with_substance == 3 and counts.single_substance == 2 and counts.rejected_generic_mismatch == 1
    assert index.result("M") is None, "the component metformin has no single-substance label here, so it gets none"
    assert not L.label_identity(synjardy).is_single_substance and L.label_identity(jardiance).is_single_substance
    assert L.label_identity(make_record("unii", ["A"], ["A"], unii=["U1", "U2"])).n_substances == 2, "two UNII codes are two substances"
    assert L.label_identity(no_block) is None


def test_the_most_recent_single_substance_label_is_used_and_the_counts_are_recorded():
    old_rx = make_record("m1", ["METFORMIN HYDROCHLORIDE"], ["METFORMIN HYDROCHLORIDE"], effective="20240101", boxed_warning="WARNING: LACTIC ACIDOSIS can occur.")
    new_rx = make_record("m2", ["METFORMIN HYDROCHLORIDE"], ["Metformin Hydrochloride Tablets"], effective="20250601", version="3")
    same_day_higher_version = make_record("m2b", ["METFORMIN HYDROCHLORIDE"], ["METFORMIN HYDROCHLORIDE"], effective="20250601", version="4")
    newest_otc = make_record("m3", ["METFORMIN HYDROCHLORIDE"], ["METFORMIN HYDROCHLORIDE"], effective="20261001", prescription=False)
    index = index_with([old_rx, newest_otc, new_rx, same_day_higher_version], {"M": ["metformin hydrochloride", "METFORMIN"]})
    level, slot = index.result("M")
    assert slot.chosen.identity.set_id == "m2b", "a prescription label before an over-the-counter label, then the latest date, then the highest version"
    assert (slot.n_labels, slot.n_boxed) == (4, 1)
    assert slot.boxed[1] == "m1" and L.word_count(slot.boxed[2]) <= 25, "the boxed warning of another label keeps its own label identifier"
    only_otc = index_with([newest_otc], {"M": ["metformin hydrochloride"]}).result("M")[1]
    assert only_otc.chosen.identity.set_id == "m3" and not only_otc.chosen.identity.is_prescription


def test_a_label_is_found_at_the_first_level_of_the_names_where_one_exists():
    record = make_record("d1", ["DABIGATRAN ETEXILATE MESYLATE"], ["DABIGATRAN ETEXILATE"], boxed_warning="WARNING: PREMATURE DISCONTINUATION INCREASES THE RISK OF THROMBOTIC EVENTS")
    exact_record = make_record("d2", ["DABIGATRAN ETEXILATE"], ["DABIGATRAN ETEXILATE"], effective="20200101")
    index = index_with([record], {"A": ["DABIGATRAN ETEXILATE"]})
    assert index.result("A")[0] == "salt_free"
    index = index_with([record, exact_record], {"A": ["DABIGATRAN ETEXILATE"]})
    level, slot = index.result("A")
    assert level == "exact" and slot.chosen.identity.set_id == "d2", "the exact level is used first, even when a newer label exists at a looser level"
    assert index_with([make_record("e1", ["ESTRADIOL"], ["ESTRADIOL"])], {"A": ["estradiol valerate"]}).result("A") is None, "no fuzzy matching"
    assert index_with([make_record("e1", ["ESTRADIOL"], ["ESTRADIOL"])], {"A": ["estradiol-17beta"]}).result("A") is None, "no stereo descriptor is dropped"
    assert index_with([make_record("g1", ["L-GLUTAMINE"], ["L-GLUTAMINE"])], {"A": ["D-glutamine"]}).result("A") is None, "enantiomers are different drugs"
    assert index_with([make_record("p1", ["POTASSIUM PHOSPHATE, MONOBASIC"], ["POTASSIUM PHOSPHATE, MONOBASIC"])], {"A": ["SODIUM PHOSPHATE, MONOBASIC"]}).result("A") is None
    assert index_with([make_record("c1", ["GENTAMICIN SULFATE"], ["GENTAMICIN SULFATE"])], {"A": ["gentamicin"]}).result("A")[0] == "salt_free"


def test_the_names_check_wants_the_drug_in_a_name_of_the_label_and_no_combination():
    ok = L.label_identity(make_record("a", ["ATORVASTATIN CALCIUM PROPYLENE GLYCOL SOLVATE"], ["ATORVASTATIN CALCIUM"]))
    assert L.names_agree(ok)
    assert L.names_agree(L.label_identity(make_record("a", ["TESTOSTERONE"], ["TESTOSTERONE GEL, 1%"])))
    assert not L.names_agree(L.label_identity(make_record("a", ["SALICYLIC ACID"], ["SKIN TAG REMOVER LIQUID"], ["Remover"]))), "the names say nothing about the substance"
    assert not L.names_agree(L.label_identity(make_record("a", ["EMPAGLIFLOZIN"], ["EMPAGLIFLOZIN AND METFORMIN HYDROCHLORIDE"])))
    assert not L.names_agree(L.label_identity(make_record("a", ["A", "B"], ["A"])))
    assert L.names_agree(L.label_identity(make_record("a", ["SALICYLIC ACID"], ["SKIN TAG REMOVER"], ["Salicylic acid wart remover"])))


def flags_of(**sections) -> dict:
    return L.extract_flags(make_record("x", ["X"], ["X"], **sections), L.load_lexicon())


def test_the_label_lexicons_read_whole_words_in_the_sections_that_the_rules_name():
    assert "LABEL_ORGAN_EYE" in flags_of(warnings="Patients with glaucoma should be monitored.")
    assert "LABEL_ORGAN_BRAIN" not in flags_of(warnings="Do not use if you have glaucoma."), "coma is not found inside glaucoma"
    assert "LABEL_ORGAN_BRAIN" in flags_of(warnings_and_cautions="Seizures have been reported in patients.")
    assert "LABEL_ORGAN_LIVER" in flags_of(contraindications="Contraindicated in patients with hepatic impairment.")
    assert "LABEL_ORGAN_LIVER" not in flags_of(pediatric_use="Hepatotoxicity occurred."), "the pediatric section is read for children, not for the organs"
    assert "LABEL_ORGAN_LIVER" not in flags_of(description="Hepatotoxicity is described here.", clinical_pharmacology="liver failure"), "other sections are not read for the organs"
    boxed = flags_of(boxed_warning="WARNING: HEPATOTOXICITY Severe liver injury can occur. " + "more words " * 30)
    assert boxed["BOXED_WARNING_LABEL"].section == "boxed_warning" and L.word_count(boxed["BOXED_WARNING_LABEL"].quote) == 25
    assert "BOXED_WARNING_LABEL" not in flags_of(warnings="Warning: take with food.")
    for flag in boxed.values():
        assert L.word_count(flag.quote) <= 25


def test_the_hepatic_impairment_text_counts_only_when_it_restricts_the_drug_and_says_nothing_about_dose():
    def hepatic(text):
        return "LABEL_ORGAN_LIVER" in flags_of(use_in_specific_populations=text)
    assert hepatic("8.6 Hepatic Impairment Avoid use in patients with severe hepatic impairment (Child-Pugh C).")
    assert hepatic("Hepatic impairment: Not recommended in moderate or severe hepatic impairment ( 8.7 ).")
    assert not hepatic("8.6 Hepatic Impairment No dose adjustment is necessary for subjects with mild or moderate hepatic impairment.")
    assert not hepatic("Hepatic Impairment Dose adjustment is not recommended in patients with mild hepatic impairment.")
    assert not hepatic("Renal and Hepatic Impairment: No dose adjustment is necessary ( 2.6 , 8.6 ) 8.1 Pregnancy ZOLADEX is contraindicated in pregnant women.")
    assert not hepatic("Renal impairment: avoid use in severe renal impairment.")
    assert not hepatic("The dose of X should not exceed 5 mg in hepatic impairment.")
    assert L.sentences_of("A one. Two ( 8.7 ) Three; Four") == ["A one.", "Two ", " Three;", "Four"], "a sentence is an exact piece of the text and ends at a section reference"


def test_the_pediatric_pregnancy_and_narrow_margin_patterns_read_warnings_and_not_other_text():
    def has(flag, **sections):
        return flag in flags_of(**sections)
    assert has("PEDIATRIC_WARNING", contraindications="Carbinoxamine is contraindicated in children younger than 2 years of age.")
    assert has("PEDIATRIC_WARNING", warnings="Perphenazine products are not recommended for pediatric patients under 12 years of age.")
    assert has("PEDIATRIC_WARNING", warnings="Reye's syndrome has followed aspirin use.")
    assert has("PEDIATRIC_WARNING", warnings_and_cautions="Reported in adult and pediatric patients, including fatal cases.")
    assert has("PEDIATRIC_WARNING", warnings="Serious adverse events, including death in pediatric patients, have been reported.")
    assert not has("PEDIATRIC_WARNING", pediatric_use="Effectiveness has not been established in pediatric patients to reduce the risk of cardiovascular death.")
    assert not has("PEDIATRIC_WARNING", pediatric_use="Safety and effectiveness in pediatric patients have not been established.")
    assert has("NOTE_PEDIATRIC_NOT_ESTABLISHED", pediatric_use="Safety and effectiveness in pediatric patients have not been established.")
    assert has("NARROW_MARGIN_LABEL", dosage_and_administration="Warfarin sodium has a narrow therapeutic range (index).")
    assert has("NARROW_MARGIN_LABEL", precautions="This is a highly toxic drug with a narrow margin of safety.")
    assert not has("NARROW_MARGIN_LABEL", warnings="This drug does not have a narrow therapeutic index.")
    assert not has("NARROW_MARGIN_LABEL", warnings_and_cautions="Drugs that have a narrow therapeutic index, such as digoxin, need monitoring.")
    assert not has("NARROW_MARGIN_LABEL", drug_interactions="X has a narrow therapeutic index."), "the interactions section speaks of other drugs and is not read"
    assert not has("NARROW_MARGIN_LABEL", clinical_pharmacology="X has a narrow therapeutic index.")
    assert has("NOTE_PREGNANCY", pregnancy="Voriconazole can cause fetal harm when administered to a pregnant woman.")
    assert has("NOTE_PREGNANCY", contraindications="Lenalidomide is contraindicated in pregnancy.")
    assert has("NOTE_PREGNANCY", boxed_warning="WARNING: EMBRYO-FETAL TOXICITY Do not use lenalidomide during pregnancy.") and has("NOTE_PREGNANCY", pregnancy="Pregnancy Category X")
    assert not has("NOTE_PREGNANCY", pregnancy="No evidence was found that drug X can cause fetal harm in rats."), "a negated statement is not a warning"
    assert not has("NOTE_PREGNANCY", pregnancy="Embryo-fetal toxicity studies showed no effect. Pregnancy Teratogenic Effects Pregnancy Category B: reproduction studies were performed.")


def test_a_boxed_warning_of_the_library_and_of_the_label_are_both_read_from_committed_tables():
    frame = read_csv("drug_safety_v5.csv.gz")
    assert len(frame) == 4375 and frame["therapeutic_id"].is_unique
    boxed_chembl = (frame["chembl_boxed"] == "yes").sum()
    boxed_label = frame["label_flags"].str.contains("BOXED_WARNING_LABEL").sum()
    assert boxed_chembl > 300 and boxed_label > 300
    empagliflozin = frame[frame["name"] == "EMPAGLIFLOZIN"].iloc[0]
    assert empagliflozin["label_state"] == "found" and empagliflozin["label_set_id"] != "0fdd0255-0055-65f3-b2c0-db8fbb87beae", "that set identifier is the Synjardy combination"
    assert "BOXED_WARNING_LABEL" not in empagliflozin["label_flags"] and empagliflozin["chembl_boxed"] == "no" and empagliflozin["boxed_other_label"] == "no"
    metformin = frame[frame["name"] == "metformin hydrochloride"].iloc[0]
    assert "BOXED_WARNING_LABEL" in metformin["label_flags"] and int(metformin["label_n_single"]) > 100
    for name in ("EPALRESTAT", "CLODRONIC ACID", "ETHINYL ESTRADIOL"):
        row = frame[frame["name"] == name].iloc[0]
        assert row["label_state"] == "none" and row["label_set_id"] == "" and row["label_flags"] == "", name
    found = frame[frame["label_state"] == "found"]
    assert (found["label_set_id"] != "").all() and (found["label_n_single"].astype(int) >= 1).all() and found["label_level"].isin(L.LEVELS).all()
    assert (found["label_n_boxed"].astype(int) <= found["label_n_single"].astype(int)).all()
    assert found["label_product_type"].isin(["prescription", "OTC", "other"]).all()


# ---------------------------------------------------------------------------------------------
# organs from the phenotype annotations
# ---------------------------------------------------------------------------------------------
HP_OBO = """format-version: 1.2
data-version: hp/releases/2026-01-01

[Term]
id: HP:0000118
name: Phenotypic abnormality

[Term]
id: HP:0000005
name: Mode of inheritance

[Term]
id: HP:0034345
name: Mendelian inheritance
is_a: HP:0000005

[Term]
id: HP:0034335
name: Inheritance qualifier
is_a: HP:0000005

[Term]
id: HP:0000007
name: Autosomal recessive inheritance
is_a: HP:0034345

[Term]
id: HP:0000006
name: Autosomal dominant inheritance
is_a: HP:0034345

[Term]
id: HP:0001442
name: Typified by somatic mosaicism
alt_id: HP:0001428
is_a: HP:0034335

[Term]
id: HP:0001871
name: Abnormality of blood and blood-forming tissues
is_a: HP:0000118

[Term]
id: HP:0001875
name: Neutropenia
is_a: HP:0001871

[Term]
id: HP:0001392
name: Abnormality of the liver
is_a: HP:0000118

[Term]
id: HP:0001410
name: Decreased liver function
is_a: HP:0001392

[Term]
id: HP:0001399
name: Hepatic failure
is_a: HP:0001410

[Term]
id: HP:0001943
name: Hypoglycemia
is_a: HP:0000118

[Term]
id: HP:0003011
name: Abnormality of the musculature
is_a: HP:0000118

[Term]
id: HP:0000951
name: Abnormality of the skin
is_a: HP:0000118

[Term]
id: HP:0000478
name: Abnormality of the eye
is_a: HP:0000118

[Term]
id: HP:9999999
name: Obsolete thing
is_obsolete: true
replaced_by: HP:0001875
"""
GENES_TO_PHENOTYPE = "\n".join("\t".join(row) for row in [
    ["ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id"],
    ["1", "AAA1", "HP:0001399", "Hepatic failure", "-", "OMIM:1"], ["1", "AAA1", "HP:0000007", "Autosomal recessive inheritance", "-", "OMIM:1"],
    ["2", "BBB2", "HP:0001875", "Neutropenia", "HP:0040282", "OMIM:2"], ["2", "BBB2", "HP:0000007", "Autosomal recessive inheritance", "-", "OMIM:2"],
    ["3", "CCC3", "HP:0001943", "Hypoglycemia", "-", "OMIM:3"], ["3", "CCC3", "HP:0000007", "Autosomal recessive inheritance", "-", "OMIM:3"],
    ["3", "CCC3", "HP:0003011", "Abnormality of the musculature", "-", "OMIM:4"], ["3", "CCC3", "HP:0000006", "Autosomal dominant inheritance", "-", "OMIM:4"],
    ["3", "CCC3", "HP:0000951", "Abnormality of the skin", "-", "OMIM:5"], ["3", "CCC3", "HP:0001428", "Somatic mutation", "-", "OMIM:5"],
    ["4", "DDD4", "HP:0000478", "Abnormality of the eye", "0/5", "OMIM:6"],
    ["5", "EEE5", "HP:0000478", "Abnormality of the eye", "HP:0040285", "OMIM:7"],
    ["6", "OLD6", "HP:9999999", "Obsolete thing", "-", "OMIM:8"],
]) + "\n"


def mini_forms():
    forms = pd.DataFrame([["AAA1", "AAA1-CDG", "BIALLELIC, autosomal or pseudoautosomal"], ["BBB2", "BBB2-CDG", "Not individually resolved in this catalog"], ["CCC3", "CCC3-CDG(ar)", "ar"],
                          ["CCC3", "CCC3-CDG(ad)", "ad"], ["DDD4", "DDD4-CDG", "BIALLELIC, autosomal or pseudoautosomal"], ["EEE5", "EEE5-CDG", "ar"], ["FFF6", "FFF6-CDG", "ar"],
                          ["OLD6", "OLD6-CDG", "Unknown"]], columns=["gene", "mechanism_label", "inheritance"])
    universe = pd.DataFrame([["AAA1", "1", "", ""], ["BBB2", "2", "", ""], ["CCC3", "3", "", ""], ["DDD4", "4", "", ""], ["EEE5", "5", "", ""], ["FFF6", "99", "FF6|F6", "FFF6OLD"],
                             ["OLD6", "6", "", ""]], columns=["gene", "entrez_id", "aliases", "previous_symbols"])
    return forms, universe


def test_organs_come_from_the_ancestors_of_the_annotated_terms_of_one_release(tmp_path):
    onto = O.parse_obo(HP_OBO)
    assert onto.release == "hp/releases/2026-01-01" and onto.ancestors("HP:0001428") == onto.ancestors("HP:0001442"), "an alternative identifier is the same term"
    assert {"HP:0001875", "HP:0001871", "HP:0000118"} <= set(onto.ancestors("HP:9999999")), "an obsolete term is read as its replacement"
    path = tmp_path / "genes_to_phenotype.txt"
    path.write_text(GENES_TO_PHENOTYPE, encoding="utf-8")
    annotations = O.read_annotations(path)
    assert not {"DDD4", "EEE5"} & set(annotations["gene_symbol"]), "an excluded frequency (HP:0040285 or a count of zero patients) is not read"
    forms, universe = mini_forms()
    results = {r.form: r for r in O.organ_table(forms, universe, annotations, onto)}
    assert results["AAA1-CDG"].flags["blood_clotting"] and results["AAA1-CDG"].flags["liver"], "failing liver function makes the organ blood and clotting involved, as the rules say"
    assert results["BBB2-CDG"].flags["blood_clotting"] and not results["BBB2-CDG"].flags["liver"]
    ar, ad = results["CCC3-CDG(ar)"], results["CCC3-CDG(ad)"]
    assert ar.flags["hypoglycemia"] and not ar.flags["muscle"] and ad.flags["muscle"] and not ad.flags["hypoglycemia"], "a recessive or dominant form uses the diseases of its own mode"
    assert (ar.inheritance_filter, ad.inheritance_filter, ar.n_somatic_dropped, ad.n_somatic_dropped) == ("ar", "ad", 1, 1)
    assert not ar.flags["skin"] and not ad.flags["skin"], "the somatic-only disease is dropped for a germline form"
    assert not results["DDD4-CDG"].found and not results["EEE5-CDG"].found and not any(results["DDD4-CDG"].flags.values())
    assert results["FFF6-CDG"].found is False
    assert results["OLD6-CDG"].flags["blood_clotting"] and not results["OLD6-CDG"].germline_form
    unresolved = O.organ_table(forms.iloc[[2]].assign(inheritance="Not individually resolved"), universe, annotations, onto)[0]
    assert unresolved.flags["skin"] and unresolved.n_somatic_dropped == 0, "the somatic disease is kept when the form table does not say that the form is germline"
    frame = O.flags_frame(list(results.values()))
    assert list(frame["gene"]) == sorted(frame["gene"]) and set(frame.columns) >= set(O.FLAGS)
    terms = O.terms_frame(list(results.values()))
    assert {"AAA1", "BBB2"} <= set(terms["gene"]) and (terms["hpo_id"].str.startswith("HP:")).all()


def test_a_gene_is_matched_by_its_ncbi_identifier_then_its_symbol_then_a_unique_previous_symbol_or_alias(tmp_path):
    onto = O.parse_obo(HP_OBO)
    path = tmp_path / "g.txt"
    path.write_text(GENES_TO_PHENOTYPE + "\t".join(["77", "NEWSYMBOL", "HP:0000951", "Abnormality of the skin", "-", "OMIM:9"]) + "\n", encoding="utf-8")
    annotations = O.read_annotations(path)
    forms = pd.DataFrame([["XXX1", "XXX1-CDG", "ar"], ["YYY1", "YYY1-CDG", "ar"], ["NEWSYMBOL", "NEWSYMBOL-CDG", "ar"], ["ZZZ1", "ZZZ1-CDG", "ar"]], columns=["gene", "mechanism_label", "inheritance"])
    universe = pd.DataFrame([["XXX1", "77", "", ""], ["YYY1", "", "", "NEWSYMBOL"], ["NEWSYMBOL", "", "", ""], ["ZZZ1", "", "AAA1|BBB2", ""]], columns=["gene", "entrez_id", "aliases", "previous_symbols"])
    methods = {r.gene: r.match_method for r in O.organ_table(forms, universe, annotations, onto)}
    assert methods == {"XXX1": "ncbi_gene_id", "YYY1": "previous_symbol", "NEWSYMBOL": "symbol", "ZZZ1": "not_found"}, "two aliases that are two genes are ambiguous and match none"


def test_the_committed_organ_table_covers_the_forms_and_gives_the_examples_of_the_audit():
    frame = read_csv("organ_flags_v5.csv")
    forms = pd.read_csv(paths_v5.V3 / "shared" / "cdg_gene_rescue_map.csv", usecols=["gene", "mechanism_label"], dtype=str, keep_default_na=False)
    assert len(frame) == len(forms) == 209 and set(frame["form"]) == set(forms["mechanism_label"]) and frame["gene"].nunique() == 198
    by_form = frame.set_index("form")
    for form, flag in (("COG7-CDG", "blood_clotting"), ("JAGN1-CDG", "blood_clotting"), ("COG7-CDG", "liver"), ("PMM2-CDG", "liver"), ("COG7-CDG", "hypoglycemia")):
        assert by_form.loc[form, flag] == "1", (form, flag)
    assert by_form.loc["COG7-CDG", "found"] == "yes" and by_form.loc["JAGN1-CDG", "found"] == "yes"
    missing = frame[frame["found"] == "no"]
    assert len(missing) >= 5 and (missing[list(O.FLAGS)] == "0").all().all() and (missing["match_method"] == "not_found").all()
    assert (frame.loc[frame["found"] == "yes", "n_terms"].astype(int) > 0).all()
    terms = read_csv("organ_terms_v5.csv.gz")
    assert set(terms["flag"]) <= set(O.FLAGS) and len(terms) > 1000
    for flag in O.FLAGS:
        flagged = set(frame.loc[frame[flag] == "1", "form"])
        assert set(terms.loc[terms["flag"] == flag, "form"]) == flagged, f"every flag has the terms behind it ({flag})"
    sources = json.loads((SAFETY / "sources_v5.json").read_text(encoding="utf-8"))["sources"]["hpo"]
    assert {v["release_tag"] for v in sources.values()} == {"v2026-09-01"} and set(sources) == {"genes_to_phenotype.txt", "hp.obo"}


# ---------------------------------------------------------------------------------------------
# the liver-injury ranking
# ---------------------------------------------------------------------------------------------
def make_dili_workbook(path: Path) -> Path:
    import openpyxl
    book = openpyxl.Workbook()
    old = book.active
    old.title = "version 1"
    old.append(["Drug Induced Liver Injury Rank (DILIrank) Dataset | FDA"])
    old.append(["LTKBID", "Compound Name", "Severity Class", "Label Section", "vDILIConcern", "Version"])
    old.append(["LT0", "stale", 1, "x", "Most-DILI-Concern", 1])
    new = book.create_sheet("version 2")
    new.append(["Drug Induced Liver Injury Rank (DILIrank) Dataset Ver 2.0 | FDA"])
    new.append(["LTKBID", "CompoundName", "SeverityClass", "LabelSection", "vDILI-Concern", "Comment", None])
    for row in (["LT1", "Empagliflozin", 3, "Adverse reactions", "vLess-DILI-concern", "Unchanged"], ["LT2", "Metformin hydrochloride", 8, "Warnings & precautions", "vMOST-DILI-concern", "Unchanged"],
                ["LT3", "Metformin", 0, "No match", "vNo-DILI-Concern", "New"], ["LT4", "Dabigatran etexilate mesylate", 4, "Adverse reactions", "Ambiguous-DILI-concern", "New"],
                ["LT5", "Unknown thing", 2, "No match", "vNo-DILI-concern", "New"]):
        new.append(row)
    path.parent.mkdir(parents=True, exist_ok=True)
    book.save(path)
    return path


def test_the_liver_injury_ranking_is_read_from_the_second_sheet_and_matched_by_exact_names(tmp_path):
    sheet = D.parse_dilirank(make_dili_workbook(tmp_path / "dili.xlsx"))
    assert list(sheet["ltkb_id"]) == ["LT1", "LT2", "LT3", "LT4", "LT5"], "the sheet of DILIrank 2.0 only"
    assert dict(zip(sheet["ltkb_id"], sheet["concern"], strict=True)) == {"LT1": "less", "LT2": "most", "LT3": "none", "LT4": "ambiguous", "LT5": "none"}
    found, matched = D.match_dilirank({"E": ["EMPAGLIFLOZIN"], "M": ["metformin hydrochloride", "METFORMIN"], "A": ["dabigatran etexilate"], "Z": ["zzz"]}, sheet)
    assert found["E"]["concern"] == "less" and found["M"]["concern"] == "most" and found["M"]["n"] == 2, "the most severe class among the compounds of a group is kept"
    assert found["A"]["concern"] == "ambiguous" and found["A"]["level"] == "salt_free" and "Z" not in found
    assert matched == {"LT1", "LT2", "LT3", "LT4"}


def test_the_committed_ranking_table_is_dilirank_2_and_its_coverage_is_recorded():
    sheet = read_csv("dili_v5.csv.gz")
    assert len(sheet) == 1336 and sheet["ltkb_id"].is_unique
    assert dict(sheet["concern"].value_counts()) == {"none": 414, "ambiguous": 354, "less": 351, "most": 217}
    report = json.loads((SAFETY / "build_report_v5.json").read_text(encoding="utf-8"))["dilirank"]
    drugs = read_csv("drug_safety_v5.csv.gz")
    assert report["rows_with_a_class"] == int((drugs["dili_class"] != "").sum()) and report["compounds"] == 1336
    assert 0.7 < report["compounds_matched_to_a_drug_group"] / 1336 <= 1
    sources = json.loads((SAFETY / "sources_v5.json").read_text(encoding="utf-8"))["sources"]["dilirank_workbook"]
    assert sources["sheet"] == "version 2" and re.fullmatch(r"[0-9a-f]{64}", sources["sha256"]) and sources["url"].startswith("https://www.fda.gov/media/")


# ---------------------------------------------------------------------------------------------
# nutrients
# ---------------------------------------------------------------------------------------------
def test_every_age_band_of_a_limit_is_read_from_its_quote():
    rows = N.parse_limit_quote("zinc", "dose_limited_ul", "25", "Zinc mg/d   7 10 13 18 22 25 25 25 (SCF, 2002c)")
    assert [(r["band"], r["value"]) for r in rows] == list(zip(N.BAND_LAYOUTS[8], ["7", "10", "13", "18", "22", "25", "25", "25"], strict=True)) and rows[0]["unit"] == "mg"
    rows = N.parse_limit_quote("iron", "dose_limited_safe_level", "40", "Iron mg/d 5(c) 5(c) 10 15 20 30 35 40 40 40 (EFSA NDA")
    assert [r["band"] for r in rows][:3] == ["infant_first", "infant_second", "age_1_3"] and [r["value"] for r in rows][:3] == ["5", "5", "10"] and len(rows) == 10
    rows = N.parse_limit_quote("copper", "dose_limited_ul", "5", "Copper(d) mg/d   1 2 3 4 4 5 ND (SCF, 2003a)")
    assert [r["band"] for r in rows] == list(N.BAND_LAYOUTS[6]) and rows[-1]["value"] == "5", "the mark ND is not a value, and the year of the source is not one"
    rows = N.parse_limit_quote("vitamin_D", "dose_limited_ul", "100", "Vitamin D µg VDE(g)/ d 25 35 50 50 50 100 100 100 100 100 (EFSA NDA")
    assert rows[0]["unit"] == "µg VDE(g)" and rows[7]["band"] == "adult" and rows[7]["value"] == "100"
    b3 = N.parse_limit_quote("vitamin_B3", "no_ul_defined", "", "Nicotinamide mg/d  150 220 350 500 700 900 Inadequate data Nicotinic acid mg/d  2 3 4 6 8 10 Inadequate data "
                             "Pantothenic acid  No adequate data to derive a UL (SCF, 2002b)")
    assert {r["compound"] for r in b3} == {"nicotinamide", "nicotinic_acid"} and all(r["flag"] == "dose_limited_ul" and "no_ul_defined" in r["note"] for r in b3)
    assert [r["value"] for r in b3 if r["compound"] == "nicotinic_acid"] == ["2", "3", "4", "6", "8", "10"]
    none = N.parse_limit_quote("vitamin_C", "no_ul_defined", "", "Vitamin C  No adequate data to derive a UL (EFSA NDA")
    assert len(none) == 1 and none[0]["band"] == "" and none[0]["flag"] == "no_ul_defined"
    with pytest.raises(ValueError):
        N.parse_limit_quote("zinc", "dose_limited_ul", "24", "Zinc mg/d 7 10 13 18 22 25 25 25")
    with pytest.raises(ValueError):
        N.parse_limit_quote("zinc", "dose_limited_ul", "25", "Zinc mg/d 7 10 13")


def test_the_committed_limits_hold_every_band_and_the_adult_value_of_the_version_3_file():
    limits = read_csv("nutrient_limits_v5.csv")
    source = pd.read_csv(paths_v5.V3 / "methods" / "cofactors_v2" / "results" / "stage1" / "safety_flags.csv", dtype=str, keep_default_na=False)
    assert set(limits["family"]) == set(source["family"])
    for row in source.itertuples():
        part = limits[(limits["family"] == row.family) & (limits["band"] == "adult")]
        if row.adult_value:
            assert float(part.iloc[0]["value"]) == float(row.adult_value), row.family
    by_family = limits[limits["band"] != ""].groupby(["family", "compound"]).size()
    assert by_family[("vitamin_A", "vitamin_A")] == 10 and by_family[("zinc", "zinc")] == 8 and by_family[("copper", "copper")] == 6
    b3 = limits[limits["family"] == "vitamin_B3"]
    assert set(b3["compound"]) == {"nicotinamide", "nicotinic_acid"} and (b3["flag"] == "dose_limited_ul").all()
    no_limit = limits[limits["flag"].isin(["no_ul_defined", "not_in_source", "not_found_in_source"])]
    assert (no_limit["band"] == "").all() and "vitamin_C" in set(no_limit["family"]) and "carnitine" in set(no_limit["family"])
    for family, sub in limits[limits["band"].isin(N.BAND_ORDER[:8])].groupby(["family", "compound"]):
        values = [float(v) for b in N.BAND_ORDER[:8] for v in sub.loc[sub["band"] == b, "value"]]
        assert values == sorted(values), f"the limits do not fall with age for {family}"
    assert REAL.limits["vitamin_B3"][("nicotinamide", "adult")] == (900.0, "mg")
    lowest = G.lowest_limit(REAL, "iron")
    assert lowest == (5.0, "mg") and G.lowest_limit(REAL, "vitamin_C") is None


def test_the_intake_limit_of_an_age_band_is_what_an_amount_is_compared_with():
    assert G.above_intake_limit("zinc", 30, "mg", tables=REAL) is True, "the lowest band (ages 1 to 3) is the limit when no band is named"
    assert G.above_intake_limit("zinc", 6, "mg", tables=REAL) is False
    assert G.above_intake_limit("zinc", 20, "mg", "adult", tables=REAL) is False and G.above_intake_limit("zinc", 20, "mg", "age_4_6", tables=REAL) is True
    assert G.above_intake_limit("vitamin_D", 60, "µg", "age_1_3", tables=REAL) is True and G.above_intake_limit("vitamin_D", 0.06, "mg", "age_1_3", tables=REAL) is True
    assert G.above_intake_limit("vitamin_D", 0.04, "mg", "age_1_3", tables=REAL) is False
    assert G.above_intake_limit("vitamin_C", 5000, "mg", tables=REAL) is None, "a family without a limit value cannot be compared"
    assert G.above_intake_limit("zinc", 30, "IU", tables=REAL) is None and G.above_intake_limit("nonsense", 1, "mg", tables=REAL) is None


def test_every_row_of_the_nutrient_library_is_tied_by_its_element_family_or_name():
    items = read_csv("nutrient_items_v5.csv.gz")
    library = pd.read_csv(paths_v5.LIBRARY_V4 / "L_nutr_clean_v4.csv", dtype=str, keep_default_na=False)
    assert list(items["therapeutic_id"]) == sorted(library["therapeutic_id"]) and len(items) == 1078
    metals = items[items["is_metal"] == "yes"]
    assert len(metals) >= 25 and (metals["element"] != "").all()
    for row in metals.itertuples():
        result = G.grade(row.therapeutic_id, *PM2, 3, "predicted", track="nutrient")
        has_note = any(r.startswith("NUTRIENT_HAZARD:") for r in result.reasons)
        assert has_note or "METAL_NO_NOTE" in result.reasons, f"{row.name}: every metal nutrient carries a hazard sentence"
        assert result.grade in ("S3", "S4") and result.sentences
    zinc, iodine, dopa = (items[items["name"] == n].iloc[0] for n in ("zinc atom", "iodide", "L-dopa"))
    assert zinc["hazard_keys"] == "zinc" and iodine["hazard_keys"] == "iodine" and dopa["hazard_keys"] == "L-dopa"
    assert set(items.loc[items["element"] == "manganese", "hazard_keys"]) == {"manganese"} and (items["element"] == "manganese").sum() >= 10
    assert {"calcium", "copper", "iron", "selenium", "cobalt", "nickel", "zinc", "manganese"} <= set(items["element"]), "every element of a curated hazard note has rows"
    report = json.loads((SAFETY / "build_report_v5.json").read_text(encoding="utf-8"))["nutrients"]
    assert report["hazard_keys_without_a_library_row"] == sorted(k for k in N.HAZARD_TIES if not items["hazard_keys"].str.split(";").map(lambda ks, k=k: k in ks).any())
    assert items.loc[items["by_product"] == "yes", "name"].tolist() == sorted(["acetate", "H2O2", "urea"], key=lambda n: items.loc[items["name"] == n, "therapeutic_id"].iloc[0])


def test_the_nutrient_tables_are_rebuilt_from_the_repository_files_to_the_committed_bytes(work):
    inputs = B.default_inputs()
    policy, v4_rx, _ = inputs["policy"]()
    drug_ids = set(inputs["drug_library"]["therapeutic_id"])
    items, limits, hazards = B.build_nutrient_tables(inputs, drug_ids, v4_rx)
    for frame, name in ((items, "nutrient_items_v5.csv.gz"), (limits, "nutrient_limits_v5.csv"), (hazards, "nutrient_hazards_v5.csv")):
        io_v5.write_csv(work / name, frame)
        assert (work / name).read_bytes() == (SAFETY / name).read_bytes(), name
    # the metal detection is that of the cofactor mapper of version 5
    sys.path.insert(0, str(V5 / "methods" / "cofactors_v5"))
    sys.path.insert(0, str(V5 / "methods" / "flux_v5"))
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        import map_cofactors_v5 as cofactors
    finally:
        sys.dont_write_bytecode = previous
    element_ions, atom_only = N.load_elements(inputs["vocab_v2"])
    assert element_ions == cofactors.ELEMENT_IONS and atom_only == cofactors.ATOM_ONLY
    ours = N.make_metal_element(element_ions, atom_only)
    library = inputs["nutrient_library"]
    for name, chebi in zip(library["name"], library["chebi_id"], strict=True):
        assert ours(name, chebi) == cofactors.metal_element(name, chebi), name


# ---------------------------------------------------------------------------------------------
# the grade: the rules in isolation
# ---------------------------------------------------------------------------------------------
def test_s2_is_an_approved_medicine_with_a_single_substance_label_and_no_trigger():
    t = synthetic(drugs=[drug("D1")])
    g = grade_of(t, "D1")
    assert g.grade == "S2" and g.reasons == () and g.main_list and g.rank == 0 and g.states == ()
    assert g.grade_sentence == REAL.sentences["GRADE_S2"] and g.disclaimer == REAL.sentences["DISCLAIMER"]
    assert grade_of(t, "D1", group=1, basis="evidence").grade == "S2" and grade_of(t, "drug one").item_ids == ("D1",), "an exact library name is accepted"


def test_a_missing_label_is_its_own_state_and_counts_as_caution():
    t = synthetic(drugs=[drug("D1", label_found=False)])
    g = grade_of(t, "D1")
    assert g.grade == "S3" and g.states == ("no US label found",) and g.reasons == ("NO_US_LABEL",) and g.main_list
    assert g.sentences == (REAL.sentences["NO_US_LABEL"],) and "no warning" not in g.sentences[0].lower()


@pytest.mark.parametrize("flags,chembl,other,expected", [
    (("BOXED_WARNING_LABEL",), False, False, ("BOXED_WARNING_LABEL",)),
    ((), True, False, ("BOXED_WARNING_CHEMBL",)),
    ((), False, True, ("BOXED_WARNING_OTHER_LABEL",)),
    (("BOXED_WARNING_LABEL",), True, True, ("BOXED_WARNING_LABEL", "BOXED_WARNING_CHEMBL", "BOXED_WARNING_OTHER_LABEL")),
])
def test_a_boxed_warning_from_the_label_from_chembl_or_from_another_label_is_caution(flags, chembl, other, expected):
    g = grade_of(synthetic(drugs=[drug("D1", label_flags=frozenset(flags), chembl_boxed=chembl, boxed_other_label=other)]), "D1")
    assert g.grade == "S3" and g.reasons == expected and g.main_list, "a boxed warning alone does not remove a lead"


def test_narrow_margin_pediatric_warning_and_class_cautions_are_s3():
    t = synthetic(drugs=[drug("L1", label_flags=frozenset({"NARROW_MARGIN_LABEL"})), drug("C1", classes=frozenset({"NARROW_MARGIN"})), drug("P1", label_flags=frozenset({"PEDIATRIC_WARNING"})),
                         drug("N1", label_flags=frozenset({"NOTE_PREGNANCY", "NOTE_PEDIATRIC_NOT_ESTABLISHED"}))])
    assert grade_of(t, "L1").reasons == ("NARROW_MARGIN_LABEL",) and grade_of(t, "C1").reasons == ("NARROW_MARGIN_CLASS",) and grade_of(t, "P1").reasons == ("PEDIATRIC_WARNING",)
    notes = grade_of(t, "N1")
    assert notes.grade == "S2" and notes.reasons == () and set(notes.notes) == {"NOTE_PREGNANCY", "NOTE_PEDIATRIC_NOT_ESTABLISHED"}, "a note never changes the grade"
    assert grade_of(t, "C1", gene="UNKNOWN").reasons[0] == "NARROW_MARGIN_CLASS", "a class caution without a gene flag applies whatever the gene"


def test_a_label_warning_is_caution_only_when_it_matches_an_organ_that_the_condition_affects():
    t = synthetic(drugs=[drug("D1", label_flags=frozenset({"LABEL_ORGAN_LIVER", "LABEL_ORGAN_BLOOD"}))],
                  organs={("G", "F"): organ("liver"), ("G", "H"): organ("brain"), ("G", "B"): organ("blood_clotting"), ("G", "K"): organ()})
    assert grade_of(t, "D1", form="F").reasons == ("LABEL_ORGAN_LIVER",)
    assert grade_of(t, "D1", form="B").reasons == ("LABEL_ORGAN_BLOOD",)
    for form in ("H", "K"):
        assert grade_of(t, "D1", form=form).grade == "S2", "a liver warning does not matter for a condition that does not involve the liver"
    g = grade_of(t, "D1", form="F", group=1, basis="evidence")
    assert g.grade == "S3" and g.main_list


def test_a_gene_with_no_organ_annotation_is_a_state_and_every_organ_warning_is_read_as_matching():
    t = synthetic(drugs=[drug("W", label_flags=frozenset({"LABEL_ORGAN_EYE"})), drug("Q")], organs={("G", "F"): organ(found=False)})
    g = grade_of(t, "W")
    assert g.grade == "S3" and g.reasons == ("LABEL_ORGAN_EYE", "NO_ORGAN_ANNOTATION") and g.states == ("no organ annotation found",)
    quiet = grade_of(t, "Q")
    assert quiet.grade == "S2" and quiet.states == ("no organ annotation found",), "the state is told, and it is caution only where an organ rule would have matched"
    assert grade_of(t, "W", gene="NOT_A_GENE", form="X").states == ("no organ annotation found",)
    assert grade_of(t, "W", gene="NOT_A_GENE", form="X").grade == "S3"


def test_the_liver_injury_class_counts_as_a_liver_warning_for_a_liver_condition_only():
    t = synthetic(drugs=[drug("M", dili_class="most"), drug("L", dili_class="less"), drug("A", dili_class="ambiguous"), drug("N", dili_class="none"), drug("U", dili_class="")],
                  organs={("G", "F"): organ("liver"), ("G", "K"): organ("kidney")})
    for tid in "MLA":
        assert grade_of(t, tid, form="F").reasons == ("DILI_LIVER",) and grade_of(t, tid, form="K").grade == "S2"
    assert grade_of(t, "N", form="F").grade == "S2" and grade_of(t, "N", form="F").notes == ()
    unranked = grade_of(t, "U", form="F")
    assert unranked.grade == "S2" and unranked.notes == ("NOTE_DILI_NOT_RANKED",), "not ranked is a note and never worded as no concern"
    assert grade_of(t, "U", form="K").notes == ()


def test_a_class_rule_gives_an_organ_matched_caution_with_its_fixed_sentence():
    t = synthetic(drugs=[drug("AC", classes=frozenset({"ANTITHROMBOTIC"})), drug("ES", classes=frozenset({"ESTROGEN"})), drug("GL", classes=frozenset({"GLUCOSE_LOWERING"})),
                         drug("NS", classes=frozenset({"NSAID"}))],
                  organs={("G", "F"): organ("blood_clotting"), ("G", "H"): organ("hypoglycemia"), ("G", "K"): organ("kidney"), ("G", "Z"): organ("brain")})
    assert grade_of(t, "AC", form="F").reasons == ("CLASS_ANTITHROMBOTIC_CLOTTING",) and grade_of(t, "ES", form="F").reasons == ("CLASS_ESTROGEN_CLOTTING",)
    assert grade_of(t, "GL", form="H").reasons == ("CLASS_GLUCOSE_LOWERING_HYPOGLYCEMIA",) and grade_of(t, "GL", form="F").grade == "S2"
    assert grade_of(t, "NS", form="K").reasons == ("CLASS_NSAID_KIDNEY",) and grade_of(t, "NS", form="F").reasons == ("CLASS_NSAID_BLOOD",)
    assert grade_of(t, "AC", form="Z").grade == "S2"
    for tid in ("AC", "ES"):
        assert grade_of(t, tid, form="F").sentences[0] == REAL.sentences[grade_of(t, tid, form="F").reasons[0]]


def test_a_predicted_row_with_a_boxed_warning_and_a_matching_organ_flag_leaves_the_main_list_and_an_evidence_row_never_does():
    boxed = drug("B", label_flags=frozenset({"BOXED_WARNING_LABEL", "LABEL_ORGAN_LIVER"}))
    boxed_no_match = drug("C", label_flags=frozenset({"BOXED_WARNING_LABEL", "LABEL_ORGAN_LIVER"}))
    chembl_class = drug("E", chembl_boxed=True, classes=frozenset({"ESTROGEN"}))
    organ_only = drug("O", label_flags=frozenset({"LABEL_ORGAN_LIVER"}))
    t = synthetic(drugs=[boxed, boxed_no_match, chembl_class, organ_only], organs={("G", "F"): organ("liver", "blood_clotting"), ("G", "K"): organ("kidney")})
    g = grade_of(t, "B", form="F")
    assert g.grade == "S3" and not g.main_list and g.reasons[-1] == "LEAVES_MAIN_LIST" and g.sentences[-1] == REAL.sentences["LEAVES_MAIN_LIST"]
    assert grade_of(t, "C", form="K").main_list, "no matching organ, so the boxed warning alone keeps it in the list"
    assert not grade_of(t, "E", form="F").main_list, "a boxed warning of the library with an organ-tied class rule leaves as well"
    assert grade_of(t, "O", form="F").main_list, "an organ match without a boxed warning stays"
    for tid in "BCEO":
        evidence = grade_of(t, tid, form="F", group=1, basis="evidence")
        assert evidence.main_list and "LEAVES_MAIN_LIST" not in evidence.reasons and evidence.grade != "S4"


def test_s4_is_an_excluded_class_for_predicted_rows_only_and_a_class_never_deletes_an_evidence_row():
    t = synthetic(drugs=[drug("X", excluded_reasons=("EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT",), label_flags=frozenset({"BOXED_WARNING_LABEL"})), drug("W", excluded_reasons=("EXCL_WITHDRAWN", "EXCL_SKELETON_ONLY"))],
                  nutrients=[nutrient("T", excluded_reasons=("EXCL_TOXIC_OR_WASTE",), hazard_keys=("oxalate",))])
    g = grade_of(t, "X")
    assert g.grade == "S4" and not g.main_list and g.rank == 2 and g.reasons == ("EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT",)
    assert grade_of(t, "W").reasons == ("EXCL_WITHDRAWN", "EXCL_SKELETON_ONLY")
    for group, basis in ((1, "evidence"), (2, "evidence"), ("symptom", "evidence")):
        e = grade_of(t, "X", group=group, basis=basis)
        assert e.grade == "S3" and e.main_list and e.reasons[0] == "EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT" and "EXCLUDED_CLASS_EVIDENCE" in e.reasons
    n = grade_of(t, "T", track="nutrient")
    assert n.grade == "S4" and not n.main_list
    ne = grade_of(t, "T", track="nutrient", group=2, basis="evidence")
    assert ne.grade == "S3" and ne.main_list and "EXCLUDED_CLASS_EVIDENCE" in ne.reasons


def test_s1_is_a_nutrient_with_a_human_use_basis_and_no_hazard_worded_at_dietary_intake():
    t = synthetic(nutrients=[nutrient("N1")], organs={("G", "F"): organ("liver")})
    g = grade_of(t, "N1", track="nutrient")
    assert g.grade == "S1" and g.reasons == () and g.rank == 0 and "at dietary intake" in g.grade_sentence and g.main_list
    assert "safe" not in g.grade_sentence.lower().split()


@pytest.mark.parametrize("fields,expected", [
    ({"hazard_keys": ("zinc",), "element": "zinc", "is_metal": True, "intake_state": "limit"}, ("NUTRIENT_HAZARD:zinc", "NUTRIENT_INTAKE_LIMIT")),
    ({"family": "vitamin_A", "intake_state": "limit"}, ("NUTRIENT_INTAKE_LIMIT",)),
    ({"family": "", "intake_state": "none"}, ("NO_INTAKE_REFERENCE",)),
    ({"is_metal": True, "element": "tin", "family": "", "intake_state": "none"}, ("METAL_NO_NOTE", "NO_INTAKE_REFERENCE")),
    ({"not_absorbed_key": "lactose", "intake_state": "none"}, ("NO_INTAKE_REFERENCE", "NOT_ABSORBED:lactose")),
    ({"chembl_boxed": True}, ("BOXED_WARNING_CHEMBL",)),
])
def test_a_nutrient_hazard_a_limit_a_metal_or_a_missing_reference_is_caution(fields, expected):
    t = synthetic(nutrients=[nutrient("N1", **fields)])
    g = grade_of(t, "N1", track="nutrient")
    assert g.grade == "S3" and g.reasons == expected, g.reasons
    assert all(s in REAL.sentences.values() for s in g.sentences)
    if "NO_INTAKE_REFERENCE" in expected:
        assert g.states == ("no intake reference",)


def test_manganese_with_a_liver_involving_gene_is_s3_with_its_reason_and_amounts_above_the_limit_are_caution():
    t = synthetic(nutrients=[nutrient("MN", element="manganese", is_metal=True, family="manganese", intake_state="limit", hazard_keys=("manganese",)),
                             nutrient("B1")], organs={("G", "F"): organ("liver"), ("G", "K"): organ("kidney")})
    assert grade_of(t, "MN", track="nutrient", form="F").reasons == ("NUTRIENT_HAZARD:manganese", "MANGANESE_LIVER", "NUTRIENT_INTAKE_LIMIT")
    assert "MANGANESE_LIVER" not in grade_of(t, "MN", track="nutrient", form="K").reasons
    far = grade_of(t, "B1", track="nutrient", far_above_intake=True)
    assert far.grade == "S3" and far.reasons == ("FAR_ABOVE_INTAKE",) and grade_of(t, "B1", track="nutrient").grade == "S1"


def test_an_item_of_both_libraries_takes_the_worse_grade_unless_a_track_is_named():
    t = synthetic(drugs=[drug("B", name="both", label_found=True)], nutrients=[nutrient("B", name="both", intake_state="none", family="")])
    assert grade_of(t, "B", track="drug").grade == "S2" and grade_of(t, "B", track="nutrient").grade == "S3"
    both = grade_of(t, "B", track=None)
    assert both.grade == "S3" and both.tracks == ("drug", "nutrient") and both.reasons == ("NO_INTAKE_REFERENCE",) and both.item_ids == ("B",)
    assert grade_of(t, "both", track=None).grade == "S3"
    only_drug = synthetic(drugs=[drug("D1")])
    assert grade_of(only_drug, "D1", track=None).tracks == ("drug",)
    with pytest.raises(KeyError):
        grade_of(only_drug, "D1", track="nutrient")
    with pytest.raises(KeyError):
        grade_of(only_drug, "unknown item", track=None)


def test_the_arguments_are_checked():
    t = synthetic(drugs=[drug("D1")])
    for kwargs in ({"group": 4}, {"group": 3, "basis": "evidence"}, {"group": 1, "basis": "predicted"}, {"basis": "guess"}, {"track": "other"}):
        with pytest.raises(ValueError):
            grade_of(t, "D1", **{"group": 3, "basis": "predicted", "track": "drug", **kwargs})


def test_the_grade_never_reorders_groups_1_and_2_and_orders_group_3_by_its_rank():
    t = synthetic(drugs=[drug("A"), drug("B", label_flags=frozenset({"BOXED_WARNING_LABEL"})), drug("C", excluded_reasons=("EXCL_WITHDRAWN",))])
    grades = {tid: grade_of(t, tid) for tid in "ABC"}
    assert [G.safety_sort_key(3, grades[t_]) for t_ in "ABC"] == [0, 1, 2]
    for group in (1, 2, "symptom"):
        assert {G.safety_sort_key(group, grades[t_]) for t_ in "ABC"} == {0}, "inside groups 1 and 2 and the symptom block the grade adds nothing to the order"
    rows = [("c", 0.9, grades["B"]), ("a", 0.1, grades["A"]), ("b", 0.5, grades["A"])]
    order = [r[0] for r in sorted(rows, key=lambda r: (G.safety_sort_key(3, r[2]), -r[1], r[0]))]
    assert order == ["b", "a", "c"], "S1 and S2 before S3, then the K1 score, then the name"
    assert G.rank_of("S1") == G.rank_of("S2") == 0 < G.rank_of("S3") < G.rank_of("S4")


# ---------------------------------------------------------------------------------------------
# the examples of the audit, on the committed tables
# ---------------------------------------------------------------------------------------------
def test_an_anticoagulant_and_an_estrogen_as_first_leads_of_cog7_and_jagn1_are_s3_with_the_clotting_reason():
    dabigatran = G.grade(drug_id("DABIGATRAN ETEXILATE"), *COG7, 3, "predicted", track="drug")
    assert dabigatran.grade == "S3" and "CLASS_ANTITHROMBOTIC_CLOTTING" in dabigatran.reasons
    assert REAL.sentences["CLASS_ANTITHROMBOTIC_CLOTTING"] in dabigatran.sentences and dabigatran.quotes
    assert not dabigatran.main_list, "it has a boxed warning and a matching organ, so it leaves the main list"
    estrogen = G.grade(drug_id("ETHINYL ESTRADIOL"), *JAGN1, 3, "predicted", track="drug")
    assert estrogen.grade == "S3" and "CLASS_ESTROGEN_CLOTTING" in estrogen.reasons and REAL.sentences["CLASS_ESTROGEN_CLOTTING"] in estrogen.sentences
    for name, form in (("warfarin sodium", COG7), ("rivaroxaban", COG7), ("estradiol valerate", JAGN1), ("DABIGATRAN", JAGN1)):
        g = G.grade(drug_id(name), *form, 3, "predicted", track="drug")
        assert g.grade == "S3" and any(r.startswith("CLASS_") and r.endswith("CLOTTING") for r in g.reasons), name
    assert not any(r.endswith("CLOTTING") for r in G.grade(drug_id("ETHINYL ESTRADIOL"), "SLC35A2", "SLC35A2-CDG", 3, "predicted", track="drug").reasons), \
        "a condition with no blood or clotting term does not get the clotting reason"


def test_every_boxed_warning_drug_is_s3_unless_it_is_an_excluded_class_with_a_predicted_row():
    frame = read_csv("drug_safety_v5.csv.gz")
    boxed = frame[(frame["chembl_boxed"] == "yes") | frame["label_flags"].str.contains("BOXED_WARNING_LABEL") | (frame["boxed_other_label"] == "yes")]
    assert len(boxed) > 500
    for row in boxed.itertuples():
        predicted = G.grade(row.therapeutic_id, *PM2, 3, "predicted", track="drug")
        evidence = G.grade(row.therapeutic_id, *PM2, 1, "evidence", track="drug")
        if row.excluded_reasons:
            assert predicted.grade == "S4" and evidence.grade == "S3"
        else:
            assert predicted.grade == "S3" and any(r.startswith("BOXED_WARNING") for r in predicted.reasons), row.name
        assert evidence.grade == "S3" and evidence.main_list


def test_epalrestat_and_clodronic_acid_have_no_us_label_and_read_no_us_label_found_as_a_caution():
    for name in ("EPALRESTAT", "CLODRONIC ACID"):
        for group, basis in ((3, "predicted"), (1, "evidence")):
            g = G.grade(drug_id(name), *PM2, group, basis, track="drug")
            assert g.grade == "S3" and g.states == ("no US label found",) and "NO_US_LABEL" in g.reasons and g.main_list, name
            assert REAL.sentences["NO_US_LABEL"] in g.sentences


def test_manganese_for_a_gene_with_liver_involvement_is_s3_and_every_hazard_note_is_shown_word_for_word():
    flags = read_csv("organ_flags_v5.csv")
    liver_forms = flags[flags["liver"] == "1"]
    not_liver = flags[(flags["liver"] == "0") & (flags["found"] == "yes")]
    assert len(liver_forms) > 30 and len(not_liver) > 30
    manganese = [nutrient_id("manganese(II) chloride"), nutrient_id("manganese atom")]
    for tid in manganese:
        for form in liver_forms.itertuples():
            g = G.grade(tid, form.gene, form.form, 3, "predicted", track="nutrient")
            assert g.grade == "S3" and "MANGANESE_LIVER" in g.reasons and REAL.sentences["MANGANESE_LIVER"] in g.sentences
        quiet = not_liver.iloc[0]
        g = G.grade(tid, quiet["gene"], quiet["form"], 3, "predicted", track="nutrient")
        assert g.grade == "S3" and "MANGANESE_LIVER" not in g.reasons and "NUTRIENT_HAZARD:manganese" in g.reasons
    for key, tid_name in (("zinc", "zinc atom"), ("copper", "copper atom"), ("iron", "Fe2+"), ("selenium", "selenium atom"), ("calcium", "calcium gluconate"), ("nickel", "nickel atom")):
        g = G.grade(nutrient_id(tid_name), *PM2, 1, "evidence", track="nutrient")
        assert REAL.sentences[f"NUTRIENT_HAZARD:{key}"] in g.sentences, key


def test_the_nutrients_that_are_s1_have_a_stated_outcome_in_the_intake_tables_and_no_hazard():
    items = read_csv("nutrient_items_v5.csv.gz")
    s1 = [r for r in items.itertuples() if G.grade(r.therapeutic_id, *PM2, 3, "predicted", track="nutrient").grade == "S1"]
    assert 10 <= len(s1) <= 40
    for row in s1:
        assert row.intake_state == "no_limit" and row.hazard_keys == "" and row.is_metal == "no" and row.chembl_boxed == "no" and row.not_absorbed_key == "", row.name
        assert row.toxic_or_waste == row.not_a_nutrient == row.by_product == row.not_a_supplement == "no"
    assert {"thiamine", "biotin", "riboflavin"} <= {r.name for r in s1}
    unknown = items[items["family"] == ""].iloc[0]
    g = G.grade(unknown["therapeutic_id"], *PM2, 3, "predicted", track="nutrient")
    assert g.grade in ("S3", "S4") and (g.states == ("no intake reference",) or g.grade == "S4")


def test_the_excluded_classes_are_those_of_the_version_4_policy_and_the_curated_leaving_groups():
    frame = read_csv("drug_safety_v5.csv.gz")
    excluded = frame[frame["excluded_reasons"] != ""]
    report = json.loads((SAFETY / "build_report_v5.json").read_text(encoding="utf-8"))
    assert report["policy"] == "build_atlas_v4.build_atlas_drug_groups"
    assert len(excluded) == report["library"]["rows_excluded"] and 600 < len(excluded) < 700
    reasons = {r for cell in excluded["excluded_reasons"] for r in cell.split(";")}
    assert reasons <= {"EXCL_WITHDRAWN", "EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT", "EXCL_NOT_HUMAN_MEDICINE", "EXCL_TOPICAL_ANTISEPTIC", "EXCL_SKELETON_ONLY", "EXCL_BY_PRODUCT"} and len(reasons) == 6
    for name in ("acetate", "H2O2", "urea"):
        assert "EXCL_BY_PRODUCT" in frame.loc[frame["name"] == name, "excluded_reasons"].iloc[0]
    cyclophosphamide = frame[frame["name"].str.lower() == "cyclophosphamide"].iloc[0]
    assert "EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT" in cyclophosphamide["excluded_reasons"]
    g = G.grade(cyclophosphamide["therapeutic_id"], *PM2, 3, "predicted", track="drug")
    assert g.grade == "S4" and not g.main_list
    e = G.grade(cyclophosphamide["therapeutic_id"], *PM2, 1, "evidence", track="drug")
    assert e.grade == "S3" and e.main_list and "EXCLUDED_CLASS_EVIDENCE" in e.reasons
    items = read_csv("nutrient_items_v5.csv.gz")
    for name in ("nickel atom", "cobalt atom", "acetate", "H2O2", "urea", "NADPH"):
        tid = items.loc[items["name"] == name, "therapeutic_id"].iloc[0]
        assert G.grade(tid, *PM2, 3, "predicted", track="nutrient").grade == "S4", name
        assert G.grade(tid, *PM2, 1, "evidence", track="nutrient").grade == "S3", name


# ---------------------------------------------------------------------------------------------
# no sentence is built, and the grade is a pure function of the committed tables
# ---------------------------------------------------------------------------------------------
def test_every_sentence_that_the_grade_returns_is_a_row_of_the_sentence_tables():
    allowed = set(REAL.sentences.values())
    drugs = read_csv("drug_safety_v5.csv.gz")["therapeutic_id"].tolist()
    nutrients = read_csv("nutrient_items_v5.csv.gz")["therapeutic_id"].tolist()
    contexts = [PM2, COG7, JAGN1, ("GENE_NOT_IN_THE_TABLE", "X")]
    seen = set()
    for gene, form in contexts:
        for track, ids in (("drug", drugs), ("nutrient", nutrients)):
            for tid in ids:
                for group, basis in ((3, "predicted"), (1, "evidence")):
                    g = G.grade(tid, gene, form, group, basis, track=track)
                    assert len(g.sentences) == len(g.reasons) and len(g.note_sentences) == len(g.notes)
                    for sentence_value in (*g.sentences, *g.note_sentences, g.grade_sentence, g.disclaimer):
                        assert sentence_value in allowed
                        seen.add(sentence_value)
    assert len(seen) > 40, "the sweep reached most sentences of the table"
    assert G.grade(nutrients[0], *PM2, 1, "evidence", track="nutrient", far_above_intake=True).sentences[-1] in allowed


def test_the_code_of_the_grade_builds_no_sentence_from_a_template():
    tree = ast.parse((SAFETY / "grade_v5.py").read_text(encoding="utf-8"))
    id_prefixes = ("LABEL_ORGAN_", "NUTRIENT_HAZARD:", "NOT_ABSORBED:", "GRADE_")
    inside_raise = {id(n) for node in ast.walk(tree) if isinstance(node, ast.Raise) for n in ast.walk(node)}
    for node in ast.walk(tree):
        if isinstance(node, ast.JoinedStr) and id(node) not in inside_raise:
            first = node.values[0].value if node.values and isinstance(node.values[0], ast.Constant) else ""
            assert first.startswith(id_prefixes), f"line {node.lineno}: an f-string that is not the name of a flag"
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "format":
            raise AssertionError(f"line {node.lineno}: str.format builds text")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mod) and isinstance(node.left, ast.Constant) and isinstance(node.left.value, str):
            raise AssertionError(f"line {node.lineno}: % formatting builds text")
    # every literal string of the module that holds a flag name is an identifier, not prose
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and re.fullmatch(r"[A-Z][A-Z0-9_]+", node.value):
            assert is_flag_name(node.value) or node.value in {"S1", "S2", "S3", "S4", "LIVER", "KIDNEY", "HEART", "BLOOD", "BRAIN", "MUSCLE", "EYE", "BONE", "SKIN"} \
                or node.value.startswith("GRADE"), node.value


def test_the_grade_reads_no_network_and_no_file_outside_the_folder_and_is_the_same_every_time(monkeypatch, tmp_path):
    def refuse(*args, **kwargs):
        raise AssertionError("the grade must not touch the network")
    opened = []
    real_open = builtins.open

    def recording_open(file, *args, **kwargs):
        opened.append(Path(str(file)).resolve())
        return real_open(file, *args, **kwargs)
    tid = drug_id("DABIGATRAN ETEXILATE")
    G._load.cache_clear()
    with monkeypatch.context() as local:
        local.setattr(socket, "socket", refuse)
        local.setattr(requests, "get", refuse)
        local.setattr(requests.Session, "request", refuse)
        local.setenv("CDG_V5_WORK", str(tmp_path / "an-empty-work-folder"))
        local.setattr(builtins, "open", recording_open)
        first = G.grade(tid, *COG7, 3, "predicted", track="drug")
    assert opened and all(SAFETY.resolve() in p.parents for p in opened), [str(p) for p in opened if SAFETY.resolve() not in p.parents]
    assert not (tmp_path / "an-empty-work-folder").exists(), "the grade does not even create the work folder"
    again = G.grade(tid, *COG7, 3, "predicted", track="drug")
    assert first == again and first.as_row() == again.as_row()
    copy = tmp_path / "copy"
    copy.mkdir()
    for name in (*TABLE_FILES, "sentences_v5.csv", "class_table_v5.csv"):
        (copy / name).write_bytes((SAFETY / name).read_bytes())
    elsewhere = G.grade(tid, *COG7, 3, "predicted", track="drug", tables=G.load_tables(copy, copy))
    assert elsewhere == first, "the grade depends on the tables and on nothing else"
    source = (SAFETY / "grade_v5.py").read_text(encoding="utf-8")
    imported = {n.names[0].name.split(".")[0] for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Import)} | \
        {n.module.split(".")[0] for n in ast.walk(ast.parse(source)) if isinstance(n, ast.ImportFrom) and n.module}
    assert imported <= {"__future__", "csv", "gzip", "re", "dataclasses", "functools", "pathlib"}, imported


def test_the_grade_does_not_change_the_arguments_or_the_tables():
    tid = drug_id("WARFARIN")
    before = REAL.drugs[tid]
    result = G.grade(tid, *COG7, 3, "predicted", track="drug")
    assert REAL.drugs[tid] is before and REAL.drugs[tid] == before
    assert isinstance(result.reasons, tuple) and isinstance(result.sentences, tuple) and isinstance(result.quotes, tuple)
    with pytest.raises(AttributeError):
        result.grade = "S1"       # the answer is a frozen record


# ---------------------------------------------------------------------------------------------
# the committed tables and the record of the sources
# ---------------------------------------------------------------------------------------------
def test_the_committed_tables_are_small_text_and_match_the_hashes_of_the_record_of_the_sources():
    record = json.loads((SAFETY / "sources_v5.json").read_text(encoding="utf-8"))
    assert set(record["tables"]) == set(TABLE_FILES)
    for name in TABLE_FILES:
        path = SAFETY / name
        assert path.stat().st_size < io_v5.MAX_COMMITTED_BYTES and name.endswith((".csv", ".csv.gz")), name
        assert io_v5.sha256_file(path) == record["tables"][name], f"{name} was edited by hand or built from other sources: rebuild it"
        if name.endswith(".csv.gz"):
            assert path.read_bytes()[4:8] == b"\x00\x00\x00\x00", "a gzip file carries no time stamp"
            assert b"\r" not in gzip.decompress(path.read_bytes())
    sources = record["sources"]
    assert len(sources["label_export"]["files"]) == 14 and sources["label_export"]["meta"]["total_records"] == 265130
    for entry in [sources["label_index"], sources["dilirank_page"], sources["dilirank_workbook"], *sources["label_export"]["files"].values(), *sources["hpo"].values()]:
        assert re.fullmatch(r"[0-9a-f]{64}", entry["sha256"]) and entry["bytes"] > 0 and re.fullmatch(r"20\d\d-\d\d-\d\dT\d\d:\d\d:\d\dZ", entry["fetched_at_utc"])
        assert entry["final_url"].startswith("https://") and "?" not in entry["final_url"] and "token" not in entry["final_url"].lower(), "no signed address is stored"
    report = json.loads((SAFETY / "build_report_v5.json").read_text(encoding="utf-8"))
    drugs = read_csv("drug_safety_v5.csv.gz")
    labels = report["labels"]
    assert labels["rows_with_a_label"] == int((drugs["label_state"] == "found").sum()) and labels["rows_with_a_label"] + labels["rows_without_a_label"] == 4375
    assert labels["records"] == 265130 and labels["single_substance_labels"] <= labels["records_with_a_substance"] <= labels["records"]
    assert labels["groups_with_a_label"] == sum(labels["groups_by_match_level"].values())
    assert report["organs"]["forms"] == 209 and report["organs"]["genes"] == 198
    for key, counts in report["grades"].items():
        assert sum(v for k, v in counts.items() if k.startswith("S")) == (4375 if key.startswith("drug") else 1078), key


def test_the_text_that_comes_from_outside_is_stored_as_compressed_files():
    for name in ("drug_safety_v5.csv.gz", "label_quotes_v5.csv.gz", "dili_v5.csv.gz", "organ_terms_v5.csv.gz", "nutrient_items_v5.csv.gz"):
        assert (SAFETY / name).name.endswith(".gz")
    for path in SAFETY.glob("*.json"):
        def strings(node):
            if isinstance(node, str):
                yield node
            elif isinstance(node, dict):
                for key, value in node.items():
                    yield key
                    yield from strings(value)
            elif isinstance(node, list):
                for value in node:
                    yield from strings(value)
        found = list(strings(json.loads(path.read_text(encoding="utf-8"))))
        assert max(len(s) for s in found) < 400 and not any("WARNING:" in s for s in found), f"{path.name} holds text from a label"


# ---------------------------------------------------------------------------------------------
# the download client
# ---------------------------------------------------------------------------------------------
class FakeResponse:
    def __init__(self, status: int, body: bytes = b"", headers: dict | None = None):
        self.status_code, self.body, self.headers = status, body, {k.lower(): v for k, v in (headers or {}).items()}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def iter_content(self, size):
        for i in range(0, len(self.body), size):
            yield self.body[i:i + size]


@pytest.fixture()
def client(work, fetch_state, monkeypatch):
    F.configure(root=work / "cache", offline=False)
    monkeypatch.setattr(F, "MIN_INTERVAL_S", 0.0)
    monkeypatch.setattr(F.time, "sleep", lambda s: None)
    calls = []
    script = {}

    def fake_get(url, headers=None, timeout=None, stream=None, allow_redirects=None, **kw):
        calls.append({"url": url, "headers": dict(headers or {}), "kw": kw, "allow_redirects": allow_redirects})
        answers = script[url]
        return answers.pop(0) if len(answers) > 1 else answers[0]
    monkeypatch.setattr(F.requests, "get", fake_get)
    return calls, script


def test_the_client_sends_only_its_generic_name_and_no_query_and_keeps_what_it_downloaded(client, work):
    calls, script = client
    url = "https://api.fda.gov/download.json"
    script[url] = [FakeResponse(200, b'{"results": {}}', {"content-type": "application/json"})]
    record = F.fetch_file(url, "labels/download.json")
    assert calls[0]["headers"] == {"User-Agent": "generic-client", "Accept": "*/*"} and calls[0]["kw"] == {} and calls[0]["allow_redirects"] is False
    assert record.sha256 == hashlib.sha256(b'{"results": {}}').hexdigest() and record.bytes == 15
    assert (work / "cache" / "labels" / "download.json").read_bytes() == b'{"results": {}}'
    again = F.fetch_file(url, "labels/download.json")
    assert again == record and len(calls) == 1, "the second call is answered from the work folder"
    log = (work / "cache" / "logs" / "fetch_log.csv").read_text(encoding="utf-8").splitlines()
    assert log[0].startswith("timestamp_utc,name,url,outcome") and any(",ok," in row for row in log) and any(",cache," in row for row in log)
    for forbidden in ("@", "password", "email"):
        assert forbidden not in "".join(log).lower().replace("generic-client", "")


def test_the_client_follows_redirects_only_to_allowed_hosts_and_stores_no_signed_address(client, work):
    calls, script = client
    start = "https://purl.obolibrary.org/obo/hp.obo"
    hop1 = "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/hp.obo"
    hop2 = "https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-01-01/hp.obo"
    final = "https://release-assets.githubusercontent.com/asset/1?sig=secret&jwt=abc"
    script[start] = [FakeResponse(302, headers={"location": hop1})]
    script[hop1] = [FakeResponse(302, headers={"location": hop2})]
    script[hop2] = [FakeResponse(302, headers={"location": final})]
    script[final] = [FakeResponse(200, b"format-version: 1.2\n", {"content-type": "application/octet-stream"})]
    record = F.fetch_file(start, "hpo/hp.obo")
    assert [c["url"] for c in calls] == [start, hop1, hop2, final]
    assert record.final_url == "https://release-assets.githubusercontent.com/asset/1" and F.release_tag(record) == "v2026-01-01"
    stored = (work / "cache" / "hpo" / "hp.obo.meta.json").read_text(encoding="utf-8")
    assert "secret" not in stored and "jwt" not in stored
    script["https://purl.obolibrary.org/obo/other"] = [FakeResponse(302, headers={"location": "https://evil.example.org/x"})]
    with pytest.raises(F.HostNotAllowed):
        F.fetch_file("https://purl.obolibrary.org/obo/other", "hpo/other")
    with pytest.raises(F.HostNotAllowed):
        F.fetch_file("https://example.org/file", "x/file")
    with pytest.raises(F.HostNotAllowed):
        F.fetch_file("ftp://api.fda.gov/file", "x/file")
    assert not (work / "cache" / "hpo" / "other").exists()


def test_a_refusal_is_recorded_and_never_retried_or_worked_around(client, work):
    calls, script = client
    for status in (401, 403):
        url = f"https://www.fda.gov/media/{status}/download"
        script[url] = [FakeResponse(status, b"denied")]
        with pytest.raises(F.AccessRefused):
            F.fetch_file(url, f"dilirank/{status}.xlsx")
        assert sum(1 for c in calls if c["url"] == url) == 1 and not (work / "cache" / "dilirank" / f"{status}.xlsx").exists()
    page = "https://www.fda.gov/media/777/download"
    script[page] = [FakeResponse(200, b"<html><head><title>Just a moment...</title></head><body>cf-chl captcha</body></html>", {"content-type": "text/html"})]
    with pytest.raises(F.AccessRefused):
        F.fetch_file(page, "dilirank/777.xlsx", expect="zip")
    log = (work / "cache" / "logs" / "fetch_log.csv").read_text(encoding="utf-8")
    assert log.count(",refused,") == 3
    assert not list((work / "cache").rglob("*.part")), "no half-written file stays"


def test_a_server_error_is_retried_a_web_page_is_not_a_file_and_offline_mode_never_downloads(client, work):
    calls, script = client
    url = "https://download.open.fda.gov/drug/label/drug-label-0001-of-0001.json.zip"
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr("x.json", "{}")
    script[url] = [FakeResponse(503), FakeResponse(429), FakeResponse(200, buffer.getvalue(), {"content-type": "application/zip"})]
    record = F.fetch_file(url, "labels/part.zip", expect="zip")
    assert len(calls) == 3 and record.bytes == len(buffer.getvalue())
    page = "https://www.fda.gov/media/5/download"
    script[page] = [FakeResponse(200, b"<!DOCTYPE html><html><body>an error page</body></html>", {"content-type": "text/html"})]
    with pytest.raises(F.SourceUnavailable):
        F.fetch_file(page, "dilirank/5.xlsx")
    assert not (work / "cache" / "dilirank" / "5.xlsx").exists()
    notzip = "https://www.fda.gov/media/6/download"
    script[notzip] = [FakeResponse(200, b"not a zip at all", {"content-type": "application/zip"})]
    with pytest.raises(F.SourceUnavailable):
        F.fetch_file(notzip, "dilirank/6.xlsx", expect="zip")
    F.configure(offline=True)
    calls.clear()
    with pytest.raises(F.NotCached):
        F.fetch_file("https://www.fda.gov/media/9/download", "dilirank/9.xlsx")
    assert F.fetch_file(url, "labels/part.zip", expect="zip") == record and calls == []


def test_the_link_of_the_ranking_workbook_is_the_one_called_download_complete_list():
    html = ('<a href="/science-research/other">Other page</a><div class="callout"><p><a href="/media/113052/download?attachment" data-entity-type="media">'
            '<strong>Download Complete List</strong></a></p></div>')
    assert F.find_dili_link(html) == "https://www.fda.gov/media/113052/download?attachment"
    with pytest.raises(F.SourceUnavailable):
        F.find_dili_link("<a href='/x'>nothing</a>")
    assert F.public_url("https://h.example/a/b?sig=1#x") == "https://h.example/a/b"
    assert F.USER_AGENT == "generic-client" and F.MIN_INTERVAL_S >= 1.0
    assert {"api.fda.gov", "download.open.fda.gov", "www.fda.gov", "purl.obolibrary.org"} <= set(F.ALLOWED_HOSTS)
    code = (SAFETY / "fetch_v5.py").read_text(encoding="utf-8")
    assert "params=" not in code and "cookies" not in code.replace("no cookie", "")


# ---------------------------------------------------------------------------------------------
# the offline rebuild
# ---------------------------------------------------------------------------------------------
def make_cache(work: Path) -> Path:
    """A work folder with small synthetic sources that have the shape of the real ones, registered as if they had been downloaded."""
    cache = work / "cache"
    stamp = "2026-01-02T03:04:05Z"
    records = [
        make_record("jardiance", ["EMPAGLIFLOZIN"], ["EMPAGLIFLOZIN"], ["Jardiance"], effective="20250101", epc=["Sodium-Glucose Cotransporter 2 Inhibitor [EPC]"],
                    warnings_and_cautions="Acute kidney injury has been reported.", pediatric_use="Safety and effectiveness in pediatric patients have not been established."),
        make_record("synjardy", ["EMPAGLIFLOZIN", "METFORMIN HYDROCHLORIDE"], ["EMPAGLIFLOZIN AND METFORMIN HYDROCHLORIDE"], ["Synjardy"], effective="20260101",
                    boxed_warning="WARNING: LACTIC ACIDOSIS Postmarketing cases of metformin-associated lactic acidosis have resulted in death."),
        make_record("m1", ["METFORMIN HYDROCHLORIDE"], ["METFORMIN HYDROCHLORIDE"], effective="20240101", boxed_warning="WARNING: LACTIC ACIDOSIS can occur."),
        make_record("m2", ["METFORMIN HYDROCHLORIDE"], ["METFORMIN HYDROCHLORIDE"], effective="20250601", version="2", warnings="Hepatotoxicity has been reported."),
        make_record("m3", ["METFORMIN HYDROCHLORIDE"], ["METFORMIN HYDROCHLORIDE"], effective="20261001", prescription=False),
        make_record("dab", ["DABIGATRAN ETEXILATE MESYLATE"], ["DABIGATRAN ETEXILATE"], effective="20250301",
                    boxed_warning="WARNING: PREMATURE DISCONTINUATION INCREASES THE RISK OF THROMBOTIC EVENTS and SPINAL/EPIDURAL HEMATOMA", warnings_and_cautions="Bleeding can be serious."),
        {"set_id": "no_openfda", "effective_time": "20260401", "version": "1", "openfda": {}},
    ]
    part = zip_of(records, cache / "labels" / "drug-label-0001-of-0001.json.zip")
    index = {"meta": {}, "results": {"drug": {"label": {"export_date": "2026-01-01", "total_records": len(records), "partitions": [
        {"display_name": "part 1", "file": "https://download.open.fda.gov/drug/label/drug-label-0001-of-0001.json.zip", "records": len(records), "size_mb": "0.01"}]}}}}
    (cache / "labels" / "download.json").write_text(json.dumps(index), encoding="utf-8")
    F.configure(root=cache, offline=True)
    F.register_file("labels/download.json", F.LABEL_INDEX_URL, fetched_at_utc=stamp)
    F.register_file("labels/" + part.name, "https://download.open.fda.gov/drug/label/" + part.name, fetched_at_utc=stamp, extra={"records": len(records), "size_mb": "0.01"})
    (cache / "dilirank").mkdir(parents=True, exist_ok=True)
    (cache / "dilirank" / "page.html").write_text('<a href="/media/113052/download?attachment"><strong>Download Complete List</strong></a>', encoding="utf-8")
    F.register_file("dilirank/page.html", F.DILI_PAGE_URL, fetched_at_utc=stamp)
    make_dili_workbook(cache / "dilirank" / "dilirank.xlsx")
    F.register_file("dilirank/dilirank.xlsx", "https://www.fda.gov/media/113052/download?attachment", fetched_at_utc=stamp, last_modified="Fri, 29 Aug 2025 14:05:07 GMT")
    (cache / "hpo").mkdir(parents=True, exist_ok=True)
    (cache / "hpo" / "genes_to_phenotype.txt").write_text(GENES_TO_PHENOTYPE, encoding="utf-8")
    (cache / "hpo" / "hp.obo").write_text(HP_OBO, encoding="utf-8")
    chain = ["https://purl.obolibrary.org/obo/hp.obo", "https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-01-01/hp.obo"]
    F.register_file("hpo/genes_to_phenotype.txt", F.HPO_FILES["genes_to_phenotype.txt"], fetched_at_utc=stamp, redirect_chain=chain)
    F.register_file("hpo/hp.obo", F.HPO_FILES["hp.obo"], fetched_at_utc=stamp, redirect_chain=chain)
    return cache


def mini_inputs() -> dict:
    inputs = B.default_inputs()
    drugs = inputs["drug_library"]
    names = ["EMPAGLIFLOZIN", "metformin hydrochloride", "METFORMIN", "DABIGATRAN ETEXILATE", "ETHINYL ESTRADIOL", "EPALRESTAT", "CLODRONIC ACID", "cyclophosphamide", "warfarin sodium"]
    inputs["drug_library"] = drugs[drugs["name"].isin(names)].reset_index(drop=True)
    assert set(inputs["drug_library"]["name"]) == set(names)
    nutrients = inputs["nutrient_library"]
    keep = ["thiamine", "manganese(II) chloride", "zinc atom", "5-formyl-THF", "nickel atom", "magnesium(2+)", "iodide", "lactose", "vitamin D3", "folate", "nicotinate", "acetate"]
    inputs["nutrient_library"] = nutrients[nutrients["name"].isin(keep)].reset_index(drop=True)
    inputs["forms"], inputs["universe"] = mini_forms()
    return inputs


def test_the_offline_rebuild_from_the_work_folder_is_byte_identical(work, fetch_state):
    cache = make_cache(work)
    inputs = mini_inputs()
    first, second = work / "out1", work / "out2"
    for out in (first, second):
        report = B.build(out, cache_root=cache, offline=True, inputs=inputs, say=lambda *_: None)
    names = sorted(p.name for p in first.iterdir())
    assert names == sorted([*TABLE_FILES, "sources_v5.json", "build_report_v5.json"]) == sorted(p.name for p in second.iterdir())
    for name in names:
        assert (first / name).read_bytes() == (second / name).read_bytes(), f"{name} differs between two builds from the same sources"
    # the content is what the sources say
    drugs = pd.read_csv(first / "drug_safety_v5.csv.gz", dtype=str, keep_default_na=False).set_index("name")
    assert drugs.loc["EMPAGLIFLOZIN", "label_set_id"] == "jardiance" and drugs.loc["EMPAGLIFLOZIN", "label_flags"] == "LABEL_ORGAN_KIDNEY;NOTE_PEDIATRIC_NOT_ESTABLISHED"
    assert drugs.loc["EMPAGLIFLOZIN", "chembl_boxed"] == "no" and drugs.loc["EMPAGLIFLOZIN", "dili_class"] == "less" and drugs.loc["EMPAGLIFLOZIN", "classes"] == "GLUCOSE_LOWERING"
    assert drugs.loc["metformin hydrochloride", "label_set_id"] == "m2" and drugs.loc["metformin hydrochloride", "label_n_single"] == "3"
    assert drugs.loc["metformin hydrochloride", "boxed_other_label"] == "yes" and drugs.loc["metformin hydrochloride", "dili_class"] == "most"
    assert drugs.loc["DABIGATRAN ETEXILATE", "label_level"] == "salt_free" and "BOXED_WARNING_LABEL" in drugs.loc["DABIGATRAN ETEXILATE", "label_flags"]
    assert drugs.loc["DABIGATRAN ETEXILATE", "classes"] == "ANTITHROMBOTIC"
    for name in ("EPALRESTAT", "CLODRONIC ACID", "ETHINYL ESTRADIOL"):
        assert drugs.loc[name, "label_state"] == "none"
    assert (drugs.loc["cyclophosphamide", "excluded_reasons"] == "EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT").all()
    quotes = pd.read_csv(first / "label_quotes_v5.csv.gz", dtype=str, keep_default_na=False)
    assert set(quotes.loc[quotes["flag_id"] == "BOXED_WARNING_OTHER_LABEL", "set_id"]) == {"m1"} and quotes["quote"].map(L.word_count).max() <= 25
    assert not (quotes["set_id"] == "synjardy").any(), "no quote comes from the combination product"
    organs = pd.read_csv(first / "organ_flags_v5.csv", dtype=str, keep_default_na=False).set_index("form")
    assert organs.loc["AAA1-CDG", "blood_clotting"] == "1" and organs.loc["CCC3-CDG(ar)", "hypoglycemia"] == "1" and organs.loc["DDD4-CDG", "found"] == "no"
    assert report["organs"]["release"] == "hp/releases/2026-01-01" and report["labels"]["records"] == 7 and report["labels"]["groups_with_a_label"] == 3
    record = json.loads((first / "sources_v5.json").read_text(encoding="utf-8"))
    assert record["sources"]["hpo"]["hp.obo"]["release_tag"] == "v2026-01-01" and set(record["tables"]) == set(TABLE_FILES)
    # the grade works on the rebuilt tables, and the examples hold there too
    tables = G.load_tables(first)
    tid = drugs.loc["DABIGATRAN ETEXILATE", "therapeutic_id"]
    out = G.grade(tid, "AAA1", "AAA1-CDG", 3, "predicted", track="drug", tables=tables)
    assert out.grade == "S3" and "CLASS_ANTITHROMBOTIC_CLOTTING" in out.reasons and not out.main_list


def test_the_build_stops_when_a_source_is_missing_from_the_work_folder_in_offline_mode(work, fetch_state):
    cache = make_cache(work)
    (cache / "hpo" / "hp.obo").unlink()
    with pytest.raises(F.NotCached):
        B.build(work / "out", cache_root=cache, offline=True, inputs=mini_inputs(), say=lambda *_: None)
    assert not (work / "out" / "sources_v5.json").exists()
