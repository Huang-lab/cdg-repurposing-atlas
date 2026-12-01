"""The explorer page of version 5: it renders from the synthetic fixture, the renderer holds the data to the contract of `TABLES_SPEC_V5.md`, nothing is loaded from outside, and the page keeps its promises.

No network and no browser are needed. The layout, the links of every view and the theme switch are checked in a browser by `atlas_v5/qa/check_pages_v5.mjs`.
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import ast
import csv
import io
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
ATLAS = V5 / "atlas_v5"
sys.path.insert(0, str(ATLAS))
import make_fixture_v5 as MF  # noqa: E402
import ordering_v5 as ordering  # noqa: E402
import render_explorer_v5 as R  # noqa: E402

SPEC = ATLAS / "TABLES_SPEC_V5.md"
PROTOCOL = V5 / "benchmark" / "PROTOCOL_V5.md"
RULES = V5 / "benchmark" / "stack_v5" / "rules_v5.json"
TEMPLATE = ATLAS / "explorer_v5_template.html"
QA = ATLAS / "qa" / "check_pages_v5.mjs"
EM_DASH = chr(0x2014)
OUTPUT = R.OUTPUT_NAME

# the lists of words that no page of this project may show; the first three are those of repurposing_v4/tests/test_v4_public_pages.py, the last is of this explorer
JARGON_LANDING = ("MRR", "Mann-Whitney", "sealed_C", "dev_v4", "v3_B_regression", "blockB", "G2 ", "G5 ", "pChEMBL", "ordinal stack")
JARGON_EXPLORER = ("Mann-Whitney", "Separates harmful pairs", "Unsafe", "validated on held-out Block B", "recall@", "Recall@")
JARGON_CAVEATS = ("contraindication prior", "overall_priority_score", "CNS MPO", "LINCS/GEO", "substrate of the missing step", "perturbation hypothesis", "peripheral feasibility")
JARGON_V5 = ("sealed_D", "K1_without", "ENGINE__", "stack_v5", "PROTOCOL_FROZEN", "cdg_198_", "library_v4")
# the template names the raw block ids only as the keys of the map that turns them into plain words, so the block ids are checked in the text that a reader sees
TEMPLATE_JARGON = tuple(w for w in JARGON_LANDING if w not in ("dev_v4", "v3_B_regression")) + JARGON_EXPLORER + JARGON_CAVEATS + ("sealed_D",)


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def visible_text(html: str) -> str:
    """The words a reader sees without the script: scripts, styles and tags removed."""
    html = re.sub(r"<(script|style)\b.*?</\1>", " ", html, flags=re.S | re.I)
    html = re.sub(r"<[^>]+>", " ", html)
    return re.sub(r"\s+", " ", html)


def csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def write_rows(path: Path, header: list[str], rows: list[dict[str, str]]) -> None:
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(header)
    for row in rows:
        writer.writerow([row.get(c, "") for c in header])
    path.write_bytes(buffer.getvalue().encode("utf-8"))


def data_of(html: str) -> dict:
    m = re.search(r'<script id="v5data" type="application/json">(.*?)</script>', html, re.S)
    assert m, "the page carries no data block"
    return json.loads(m.group(1))


def section(text: str, start: str, end: str) -> str:
    """The part of the template between two markers, which must both be there."""
    assert text.count(start) == 1 and text.count(end) == 1, (start, end)
    return text[text.index(start):text.index(end)]


@pytest.fixture(scope="module")
def tables():
    return R.load_tables(R.FIXTURES)


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    out = tmp_path_factory.mktemp("explorer")
    assert R.main(["--out", str(out)]) == 0
    return out


@pytest.fixture(scope="module")
def html(built):
    return read(built / OUTPUT)


@pytest.fixture()
def folder(tmp_path):
    """A copy of the fixture folder that a test may damage."""
    target = tmp_path / "tables"
    shutil.copytree(R.FIXTURES, target)
    return target


def damage(folder: Path, key: str, change) -> str:
    """Apply `change(header, rows)` to a table of the copy, return the message of the contract error that the renderer then raises (a test fails if it raises none), and put the table back."""
    path = folder / R.FILES[key]
    original = path.read_bytes()
    try:
        header, rows = csv_rows(path)
        changed = change(header, rows)
        if isinstance(changed, tuple):                       # a change may return a new header and new rows
            header, rows = changed
        write_rows(path, header, rows)
        with pytest.raises(R.ContractError) as err:
            R.load_tables(folder)
        return str(err.value)
    finally:
        path.write_bytes(original)


def pick(rows: list[dict[str, str]], **conditions: str) -> dict[str, str]:
    return next(r for r in rows if all(r[k] == v for k, v in conditions.items()))


def spec_tables() -> dict[str, list[tuple[list[str], str]]]:
    """File name -> one entry per row of its table in the spec: the column names of the first cell and the text of the meaning."""
    out: dict[str, list[tuple[list[str], str]]] = {}
    current = None
    for line in read(SPEC).splitlines():
        heading = re.match(r"^## `([^`]+\.csv)`", line)
        if heading:
            current = heading.group(1)
            out[current] = []
        elif line.startswith("## "):
            current = None
        elif current and line.startswith("|") and not line.startswith(("| ---", "| Column")):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            out[current].append((re.findall(r"`([^`]+)`", cells[0]), " | ".join(cells[1:])))
    return out


# ------------------------------------------------------------------------------------------------------------------------------------------------ the contract

def test_the_columns_of_the_renderer_are_the_columns_of_the_spec():
    spec = spec_tables()
    assert sorted(spec) == sorted(R.FILES.values())
    for key, name in R.FILES.items():
        assert [c for columns, _ in spec[name] for c in columns] == R.COLUMNS[key], name
    assert len(R.COLUMNS["lists"]) == 36 and len(R.COLUMNS["genes"]) == 12


def test_the_words_of_the_renderer_are_the_words_of_the_spec():
    spec = spec_tables()
    exact = {("lists", c) for c in ("inheritance", "intervention_kind", "approval_status", "study_design", "direction", "outcome_kind", "scope", "evidence_basis", "rule_family", "rule_tested", "safety_grade")}
    exact |= {("avoid", "reason_type"), ("scorecard", "track"), ("scorecard", "block_role"), ("scorecard", "power_class"), ("sources", "record_type"), ("sources", "check_result")}
    partial = {("lists", "evidence_level"): {"E0", "E5"}, ("lists", "conflicting_evidence"): {"True"}}      # the spec names the ends of a range, or one of two words
    for key, column in sorted(exact | set(partial)):
        meaning = next(m for columns, m in spec[R.FILES[key]] if column in columns)
        words = set(re.findall(r"`([^`]+)`", meaning))
        allowed = set(R.ENUMS[key][column])
        if (key, column) in partial:
            assert words == partial[(key, column)] and words <= allowed, (key, column)
        else:
            assert words == allowed, (key, column, words ^ allowed)
    assert R.HYPOTHESIS in read(SPEC) and R.NON_COMMERCIAL in read(SPEC)


def test_the_ninth_study_design_is_a_registered_trial_without_results():
    """A registered interventional trial with no reported results is E4 in the rubric; in strength it sits between a small series and patient cells."""
    designs = list(ordering.DESIGN_STRENGTH)
    assert len(designs) == 9 and tuple(R.ENUMS["lists"]["study_design"]) == tuple(designs)
    assert designs.index("case report or small series") + 1 == designs.index("trial without results") == designs.index("patient cells or disease model") - 1
    assert "`trial without results`" in read(SPEC) and "E4 in the rubric" in read(SPEC)
    template = read(TEMPLATE)
    assert "Registered trial, no results reported" in template and "a registered trial, no results reported" in template
    rows = [{"group": 4, "evidence_level": 4, "design": d, "k1_score": 0.0, "name": d} for d in ("patient cells or disease model", "trial without results", "case report or small series")]
    assert [r["name"] for r in ordering.order_list(rows)] == ["case report or small series", "trial without results", "patient cells or disease model"]


def test_a_row_with_the_ninth_study_design_is_accepted_and_a_misspelled_one_is_not(folder, tables):
    registered = [r for r in tables["lists"].rows if r["study_design"] == "trial without results"]
    assert registered, "the fixture holds the word"
    for r in registered:
        assert r["group"] == "4" and r["evidence_level"] == "E4" and r["direction"] == "not stated" and r["outcome_kind"] == "none" and r["number_treated"] == ""
    message = damage(folder, "lists", lambda h, rs: pick(rs, study_design="trial without results").update(study_design="trial without result"))
    assert "'trial without result' is not one of: guideline or consensus, trial with results, cohort of 5 or more, case report or small series, trial without results, patient cells" in message


def test_the_renderer_refuses_a_registered_trial_that_is_ranked_before_a_small_series_of_the_same_level(folder):
    """In one group and at one evidence level, a small series comes first and a registered trial after it; the opposite order breaks the rule of the spec and the same order passes."""
    header, rows = csv_rows(folder / R.FILES["lists"])
    form = pick(rows, group="4", study_design="trial without results")
    mine = [r for r in rows if (r["gene"], r["disease_form"], r["group"]) == (form["gene"], form["disease_form"], "4")]
    assert len(mine) == 2, "the form that carries the showcase has two rows in the symptom block"
    trial = next(r for r in mine if r["study_design"] == "trial without results")
    other = next(r for r in mine if r is not trial)

    def make(first_is_series: bool):
        def apply(h, rs):
            for r in rs:
                if (r["gene"], r["disease_form"], r["intervention"]) == (other["gene"], other["disease_form"], other["intervention"]):
                    r.update(evidence_level="E4", study_design="case report or small series", direction="benefit", outcome_kind="clinical", number_treated="2", rank_in_group="1" if first_is_series else "2")
                elif (r["gene"], r["disease_form"], r["intervention"]) == (trial["gene"], trial["disease_form"], trial["intervention"]):
                    r["rank_in_group"] = "2" if first_is_series else "1"
        return apply
    assert "breaks the rule of the spec" in damage(folder, "lists", make(first_is_series=False))
    path = folder / R.FILES["lists"]
    header, rows = csv_rows(path)
    make(first_is_series=True)(header, rows)
    write_rows(path, header, rows)
    assert R.load_tables(folder).tables["lists"].rows, "a small series first and a registered trial second is the order of the spec"


# ------------------------------------------------------------------------------------------------------------------------------------------------ the fixture

def test_the_committed_fixture_is_what_the_generator_writes():
    files = MF.build()
    on_disk = sorted(str(p.relative_to(R.FIXTURES)) for p in R.FIXTURES.rglob("*") if p.is_file())
    assert on_disk == sorted(files), "the fixture folder holds a file that the generator does not write, or lacks one"
    for name, data in files.items():
        assert (R.FIXTURES / name).read_bytes() == data, f"{name}: run repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/make_fixture_v5.py"
    assert sum(len(d) for d in files.values()) < 1_200_000 and max(len(d) for d in files.values()) < 4_800_000, "the fixture must stay small"


def test_the_fixture_holds_all_genes_and_forms_of_version_3_in_the_exact_schemas(tables):
    with open(REPO / "repurposing_v3" / "shared" / "cdg_gene_universe_v2.csv", encoding="utf-8", newline="") as handle:
        universe = {r["gene"] for r in csv.DictReader(handle)}
    with open(REPO / "repurposing_v3" / "shared" / "cdg_gene_rescue_map.csv", encoding="utf-8", newline="") as handle:
        forms = {(r["gene"], r["mechanism_label"]) for r in csv.DictReader(handle)}
    summary = tables["genes"].rows
    assert len(universe) == 198 and len(forms) == 209
    assert {r["gene"] for r in summary} == universe and len(summary) == 198
    assert {(r["gene"], f) for r in summary for f in r["disease_forms"].split(";")} == forms
    for key, name in R.FILES.items():
        header, _ = csv_rows(R.FIXTURES / name)
        assert header == R.COLUMNS[key], name


def test_the_fixture_covers_every_state_of_the_page(tables):
    lists, avoid, genes, sources = tables["lists"].rows, tables["avoid"].rows, tables["genes"].rows, tables["sources"].rows
    by_form: dict[tuple[str, str], Counter] = {}
    for r in lists:
        by_form.setdefault((r["gene"], r["disease_form"]), Counter())[r["group"]] += 1
    assert set(Counter(r["group"] for r in lists)) == {"1", "2", "3", "4"}
    assert any(set(c) == {"1", "2", "3", "4"} for c in by_form.values()), "a form with all four groups"
    assert any(c and "3" not in c for c in by_form.values()), "a form with evidence but no lead that meets the bar"
    empty = [r for r in genes if r["n_group1"] == r["n_group2"] == r["n_group3"] == r["n_symptom"] == "0"]
    assert empty and len(empty) < len(genes), "genes with no row at all, and genes with rows"
    assert any(r["status_statement"] == "no lead meets the bar yet" for r in genes)
    assert {r["reason_type"] for r in avoid} == set(R.ENUMS["avoid"]["reason_type"])
    assert {r["safety_grade"] for r in lists} == {"S1", "S2", "S3", "S4"} and {r["group"] for r in lists if r["safety_grade"] == "S4"} == {"3"}
    assert any(R.leaves_main_list(r) for r in lists), "a predicted row that left the main list"
    assert any(r["rule_tested"] == "untested" and r["rule_family"] != "donor loading" for r in lists), "an untested rule"
    assert any(r["rule_family"] == "donor loading" for r in lists), "donor loading"
    assert any(r["conflicting_evidence"] == "True" for r in lists), "conflicting evidence"
    assert any(r["rule"] and R.rule_words(r["rule"]) is None for r in lists), "a rule that the page has no words for"
    assert any(r["group"] == "1" and "EXCLUDED_CLASS_EVIDENCE" in r["safety_reasons"] and r["safety_grade"] == "S3" for r in lists), "an evidence row of an excluded class is kept"
    assert any(r["negative_note"] for r in lists) and any(len(r["intervention"]) > 90 for r in lists) and any(len(r["evidence_quote"].split()) == 25 for r in lists)
    assert any(len(r["evidence_records"].split(";")) >= 7 for r in lists), "a row with many sources"
    assert {r["check_result"] for r in sources} == set(R.ENUMS["sources"]["check_result"])
    assert {r["inheritance"] for r in lists} == set(R.ENUMS["lists"]["inheritance"]) and any(len(r["disease_forms"].split(";")) == 2 for r in genes)
    assert any(r["study_design"] == "trial without results" for r in lists)
    # every word of the spec that a row of a list can carry occurs; the words that no group of the protocol takes in are named here on purpose
    absent = {"evidence_level": {"E0", "E1", "E2"}, "direction": {"harm"}, "study_design": {"mechanism only", "review or hypothesis"}, "scope": {"general care"}}
    for column, words in R.ENUMS["lists"].items():
        if column not in ("group", "conflicting_evidence"):
            assert set(words) - {r[column] for r in lists} == absent.get(column, set()), column


def test_the_fixture_scorecards_cover_block_d_passed_failed_inconclusive_not_built_and_not_scored():
    def block_d(name: str | None):
        t = R.load_tables(R.FIXTURES, None if name is None else R.FIXTURES / "scorecards" / f"block_d_{name}.csv")
        return [r for r in t["scorecard"].rows if r["block_role"] == "blind"]
    mixed = block_d(None)
    assert {r["registered_test_passed"] for r in mixed} == {"True", "False", ""} and any(r["verdict"] == "inconclusive (power)" for r in mixed)
    assert {r["power_class"] for r in mixed} == set(R.ENUMS["scorecard"]["power_class"])
    assert {r["registered_test_passed"] for r in block_d("passed") if r["model"] == "P1"} == {"True"}
    assert {r["registered_test_passed"] for r in block_d("failed") if r["model"] == "P1"} == {"False"}
    assert {r["verdict"] for r in block_d("inconclusive")} == {"inconclusive (power)"}
    assert {r["verdict"] for r in block_d("could_not_be_built")} == {R.COULD_NOT_BE_BUILT} and all(not r["covered"] for r in block_d("could_not_be_built"))
    assert block_d("not_scored") == []
    assert R.load_tables(R.FIXTURES, R.FIXTURES / "scorecards" / "no_rows.csv")["scorecard"].rows == [], "a scorecard with its header and no row"
    assert {r["block_role"] for r in R.load_tables(R.FIXTURES)["scorecard"].rows} == set(R.ENUMS["scorecard"]["block_role"])


def test_nothing_in_the_fixture_is_a_claim_about_a_real_gene_and_a_real_treatment(tables):
    for r in tables["lists"].rows:
        assert re.match(r"^Fixture[ -]", r["intervention"]), r["intervention"]
        assert r["library_id"].startswith("FX:")
        assert all(re.fullmatch(r"(PMID|NCT):FX[0-9]{6}", t) for t in R.split_list(r["evidence_records"]))
        assert not r["evidence_quote"] or r["evidence_quote"].startswith("Fixture quote")
    for r in tables["avoid"].rows:
        assert r["intervention"].startswith("Fixture") and r["note"].startswith("Fixture note") and r["evidence_quote"].startswith("Fixture quote")
    for r in tables["sources"].rows:
        assert r["title"].startswith("Fixture record") and r["record_id"].startswith("FX")
    text = "".join(read(p) for p in R.FIXTURES.rglob("*.csv"))
    assert not re.search(r"PMID:\d|NCT:?\d|NCT:NCT|doi\.org|10\.\d{4}/", text), "a real-looking identifier"
    assert json.loads(read(R.FIXTURES / R.FIXTURE_MARKER))["synthetic"] is True
    # the numbers of the rule records are the patterns of the generator (11 of 111 and the like), not results
    patterns = set(MF.RECORDS.values())
    for r in tables["lists"].rows:
        if r["rule_track_record"]:
            n, total = map(int, re.search(r" (\d+) of (\d+) leads", r["rule_track_record"]).groups())
            assert (n, total) in patterns


# ------------------------------------------------------------------------------------------------------------------------------------------------ rendering

def test_the_page_renders_from_the_fixture_and_the_tables_are_copied_next_to_it(built, html):
    data = data_of(html)
    assert data["meta"]["fixture"] is True and len(data["genes"]) == 198 and data["facts"]["n_forms"] == 209
    for key, name in R.FILES.items():
        assert (built / name).read_bytes() == (R.FIXTURES / name).read_bytes(), name
        assert data["meta"]["files"][key]["file"] == name and data["meta"]["files"][key]["columns"] == R.COLUMNS[key]
    assert "<title>CDG Treatment Hypothesis Explorer (v5) - fixture data</title>" in html and "Fixture data." in html


def test_the_page_is_under_two_megabytes_and_its_data_are_plain_ascii(html):
    assert len(html.encode("utf-8")) < 2_000_000
    block = re.search(r'<script id="v5data" type="application/json">(.*?)</script>', html, re.S).group(1)
    assert block.isascii() and "<" not in block and "&" not in block


def test_the_sentences_that_rows_share_are_written_once_and_put_back_exactly(tables, html):
    data = data_of(html)
    strings = data["strings"]
    assert len(strings) == len(set(strings)) and all(len(text) >= R.COMPACT_MIN_LENGTH for text in strings)
    assert data["meta"]["compact_columns"] == list(R.COMPACT_COLUMNS)
    original = {(r["gene"], r["disease_form"], r["group"], r["rank_in_group"]): r for r in tables["lists"].rows}
    assert len(original) == len(data["rows"])
    shared = 0
    for row in data["rows"]:
        source = original[(row["gene"], row["disease_form"], str(row["group"]), str(row["rank_in_group"]))]
        for column in R.COMPACT_COLUMNS:
            value = row[column]
            if isinstance(value, int):
                shared += 1
                value = strings[value]
            assert value == source[column], column
    assert shared > len(data["rows"]), "the sentences of the rule records and of the safety grades are shared by many rows"


def test_a_page_with_six_times_the_rows_stays_far_under_the_size_that_a_tracked_file_may_have(tmp_path, monkeypatch):
    plan = MF.plan_for

    def bigger(index, gene, form):
        p = plan(index, gene, form)
        if not p["special"]:
            p.update(g1=max(p["g1"], 1 + index % 3), g2=max(p["g2"], 2 + index % 4), g3=max(p["g3"], 6 + index % 8), g4=max(p["g4"], index % 3), avoid=max(p["avoid"], index % 4))
        return p
    monkeypatch.setattr(MF, "plan_for", bigger)
    folder = tmp_path / "big"
    for name, data in MF.build().items():
        target = folder / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    tables = R.load_tables(folder)
    assert len(tables["lists"].rows) > 2500
    page = R.render_page(tables).encode("utf-8")
    assert len(page) < 3_500_000, "a page of this size is still far from the 5 MB that the hygiene check allows"


def test_the_bytes_are_deterministic_and_honour_source_date_epoch(tmp_path, monkeypatch):
    monkeypatch.delenv("SOURCE_DATE_EPOCH", raising=False)
    first, second = tmp_path / "a", tmp_path / "b"
    assert R.main(["--out", str(first)]) == 0 and R.main(["--out", str(second)]) == 0
    assert (first / OUTPUT).read_bytes() == (second / OUTPUT).read_bytes()
    assert data_of(read(first / OUTPUT))["meta"]["built"] is None
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1795824000")
    third = tmp_path / "c"
    assert R.main(["--out", str(third)]) == 0
    assert data_of(read(third / OUTPUT))["meta"]["built"] == "2026-11-28"
    # the page does not depend on the hash seed of the interpreter
    outputs = []
    for seed in ("1", "2"):
        out = tmp_path / f"seed{seed}"
        env = {**os.environ, "PYTHONHASHSEED": seed, "SOURCE_DATE_EPOCH": "1795824000"}
        done = subprocess.run([sys.executable, "-s", str(ATLAS / "render_explorer_v5.py"), "--out", str(out)], env=env, capture_output=True, text=True, cwd=tmp_path)
        assert done.returncode == 0, done.stderr[-800:]
        outputs.append((out / OUTPUT).read_bytes())
    assert outputs[0] == outputs[1] == (third / OUTPUT).read_bytes()


def test_the_default_output_is_the_work_folder_and_never_the_public_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    assert R.main([]) == 0
    assert (tmp_path / "work" / "explorer_v5" / OUTPUT).exists()
    # no string of the renderer's code (a docstring or a comment is not code) names the public folder
    tree = ast.parse(read(ATLAS / "render_explorer_v5.py"))
    docstrings = {id(node.body[0].value) for node in ast.walk(tree) if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef)) and node.body and isinstance(node.body[0], ast.Expr)}
    strings = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in docstrings]
    assert not [s for s in strings if "standalone_reports" in s]


def test_the_page_carries_the_site_links_only_when_asked(tmp_path):
    plain, linked = tmp_path / "plain", tmp_path / "linked"
    assert R.main(["--out", str(plain)]) == 0 and R.main(["--out", str(linked), "--site-links"]) == 0
    assert 'href="index.html"' not in read(plain / OUTPUT)
    assert 'href="index.html"' in read(linked / OUTPUT) and 'href="CDG_progression.html"' in read(linked / OUTPUT)


def test_the_template_holds_each_placeholder_once_and_its_scripts_are_valid_javascript(html, tmp_path):
    template = read(TEMPLATE)
    for mark in ("/*FONTS*/", "__DATA__", "__TITLE__", "__FIXTURE_BANNER__", "__SITE_LINKS__"):
        assert template.count(mark) == 1, mark
        assert mark not in html, f"{mark} was not replaced"
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node is not installed: the browser run of the QA script checks the syntax of the script")
    script = tmp_path / "page_script.js"
    script.write_text(re.findall(r"<script>(.*?)</script>", html, re.S)[-1], encoding="utf-8")
    for path in (script, QA):
        done = subprocess.run([node, "--check", str(path)], capture_output=True, text=True)
        assert done.returncode == 0, done.stderr


# ------------------------------------------------------------------------------------------------------------------------------------------------ the contract is enforced

def test_a_missing_column_is_named(folder):
    message = damage(folder, "lists", lambda h, rs: ([c for c in h if c != "inheritance"], rs))
    assert "cdg_198_treatment_hypotheses_v5.csv: missing column(s) inheritance" in message


def test_an_unknown_column_is_named(folder):
    message = damage(folder, "avoid", lambda h, rs: (h + ["colour"], rs))
    assert "cdg_198_tried_or_avoid_v5.csv: unknown column(s) colour" in message


def test_an_invalid_enumerated_value_is_named_with_its_place_and_the_words_that_are_allowed(folder):
    cases = (("inheritance", "AR", "recessive, dominant, somatic, X-linked, not resolved"), ("safety_grade", "S5", "S1, S2, S3, S4"), ("group", "5", "1, 2, 3, 4"),
             ("approval_status", "approved", "approved for humans (ChEMBL phase 4), approved somewhere, not confirmed"), ("intervention_kind", "pill", "approved drug, investigational, nutrient"),
             ("conflicting_evidence", "yes", "True, False"), ("direction", "worse", "benefit, no benefit, harm, mixed, not stated"))
    for column, value, allowed in cases:
        message = damage(folder, "lists", lambda h, rs, c=column, v=value: rs[3].update({c: v}))
        assert f"line 5, column '{column}': '{value}' is not one of: {allowed}" in message, message
    assert "is not one of: harm, futility in a controlled trial" in damage(folder, "avoid", lambda h, rs: rs[0].update(reason_type="unsafe"))
    assert "is not one of: checked, title mismatch, not found, retracted, not yet checked" in damage(folder, "sources", lambda h, rs: rs[0].update(check_result="ok"))
    assert "is not one of: validated, validated on the secondary endpoint" in damage(folder, "scorecard", lambda h, rs: rs[0].update(verdict="great"))
    assert "is not one of: training, used before, blind" in damage(folder, "scorecard", lambda h, rs: rs[0].update(block_role="test"))


def test_the_contract_stops_on_text_that_breaks_a_rule_of_the_spec(folder):
    cases = [
        ("a quote of more than 25 words", lambda rs: pick(rs, group="1").update(evidence_quote=" ".join(["word"] * 26)), "26 words, at most 25"),
        ("an em dash", lambda rs: rs[0].update(caveats="one " + EM_DASH + " two"), "the text holds an em dash"),
        ("a changed hypothesis sentence", lambda rs: rs[0].update(hypothesis_statement="A recommendation."), "must be the constant sentence"),
        ("an evidence level on a predicted row", lambda rs: next(r for r in rs if r["group"] == "3" and r["rule_family"] != "donor loading").update(evidence_level="E3"), "empty for group 3"),
        ("a record sentence without its limit", lambda rs: next(r for r in rs if r["group"] == "3" and r["rule_family"] != "donor loading").update(rule_track_record="Past record."),
         "not the chance that this lead works in CDG"),
        ("a donor loading row without its note", lambda rs: next(r for r in rs if r["rule_family"] == "donor loading").update(donor_loading_note="Gives the precursor."), "needs some working protein"),
        ("a caution without a reason", lambda rs: pick(rs, group="1", safety_grade="S1").update(safety_grade="S3", safety_reasons="", safety_sentences=""), "must name its reasons"),
        ("S4 on an evidence row", lambda rs: pick(rs, group="1", safety_grade="S1").update(safety_grade="S4", safety_reasons="EXCLUDED_CLASS", safety_sentences="x"), "S4 applies to predicted rows"),
        ("a symptom row in group 1", lambda rs: pick(rs, group="1").update(scope="aimed at a symptom in genotyped patients"), "belongs in the separate block"),
        ("a leading space in a gene", lambda rs: rs[0].update(gene=" " + rs[0]["gene"]), "leading or trailing space"),
    ]
    for label, change, expected in cases:
        message = damage(folder, "lists", lambda h, rs, f=change: f(rs))
        assert expected in message, (label, message[:400])


def test_the_tables_must_agree_with_each_other(folder):
    assert "column 'n_group1': 5 but" in damage(folder, "genes", lambda h, rs: pick(rs, n_group1="0").update(n_group1="5"))
    message = damage(folder, "genes", lambda h, rs: rs[0].update(n_avoid="9"))
    assert "column 'n_avoid': 9 but" in message
    assert "is not one of the genes of cdg_198_per_gene_summary_v5.csv" in damage(folder, "avoid", lambda h, rs: rs[0].update(gene="NOTAGENE"))
    def rename_form(h, rs):                      # every row of one form gets a name that the summary does not know, so that each table is valid by itself
        first = (rs[0]["gene"], rs[0]["disease_form"])
        for r in rs:
            if (r["gene"], r["disease_form"]) == first:
                r["disease_form"] = "NO-SUCH-FORM"
    assert "is not among the disease forms of" in damage(folder, "lists", rename_form)
    assert "is listed twice" in damage(folder, "lists", lambda h, rs: rs.append(dict(rs[0])))
    assert "(198 rows)" in damage(folder, "genes", lambda h, rs: rs.pop())
    assert "is cited in the lists but is not in the table of sources" in damage(folder, "sources", lambda h, rs: rs.pop(0))
    assert "rows_citing" in damage(folder, "sources", lambda h, rs: rs[0].update(rows_citing="99"))
    assert "has the ranks" in damage(folder, "lists", lambda h, rs: pick(rs, group="3", rank_in_group="2").update(rank_in_group="7"))
    assert "the registered test is run on the blind block only" in damage(folder, "scorecard", lambda h, rs: pick(rs, block_role="training").update(registered_test_passed="True"))
    assert "can only describe the blind block" in damage(folder, "scorecard", lambda h, rs: pick(rs, block_role="training").update(verdict=R.COULD_NOT_BE_BUILT))
    assert "more top-10 hits" in damage(folder, "scorecard", lambda h, rs: pick(rs, block_role="training").update(top10_hits="9999"))


def test_counts_that_a_table_writer_turned_into_floats_are_still_whole_numbers(folder, tmp_path):
    """pandas writes 12.0 for a whole number in a column with gaps; the renderer reads it as 12 and shows 12."""
    def floaty(key, columns):
        path = folder / R.FILES[key]
        header, rows = csv_rows(path)
        for r in rows:
            for column in columns:
                if re.fullmatch(r"[0-9]+", r[column]):
                    r[column] = r[column] + ".0"
        write_rows(path, header, rows)
    floaty("lists", ("number_treated", "rank_in_group"))
    floaty("genes", ("n_group1", "n_group2", "n_group3", "n_symptom", "n_avoid"))
    floaty("sources", ("year", "rows_citing"))
    floaty("scorecard", ("covered", "top10_hits"))
    assert R.load_tables(folder).fixture is True
    out = tmp_path / "floats"
    assert R.main(["--tables", str(folder), "--out", str(out)]) == 0
    data = data_of(read(out / OUTPUT))
    assert all(isinstance(r["rank_in_group"], int) for r in data["rows"]) and any(isinstance(r["number_treated"], int) for r in data["rows"])
    assert all(isinstance(s["rows_citing"], int) for s in data["sources"]) and all(isinstance(g["n_group1"], int) for g in data["genes"])
    assert "'1.5' is not a whole number" in damage(folder, "lists", lambda h, rs: pick(rs, group="1").update(number_treated="1.5"))


def test_a_scorecard_with_its_header_and_no_row_is_accepted_and_the_page_then_says_that_block_d_is_not_scored(folder, tmp_path):
    """Before a scoring run of block D exists the file holds its header and no row (the spec says so); the explorer must then load it, copy it and carry an empty scorecard."""
    path = folder / R.FILES["scorecard"]
    header, rows = csv_rows(path)
    assert header == R.COLUMNS["scorecard"] and rows, "the fixture scorecard has rows"
    write_rows(path, header, [])
    assert path.read_bytes() == (",".join(R.COLUMNS["scorecard"]) + "\n").encode("utf-8")
    assert R.load_tables(folder)["scorecard"].rows == []
    out = tmp_path / "no_rows"
    assert R.main(["--tables", str(folder), "--out", str(out)]) == 0
    page = read(out / OUTPUT)
    data = data_of(page)
    assert data["scorecard"] == [] and data["meta"]["files"]["scorecard"]["columns"] == R.COLUMNS["scorecard"]
    assert (out / R.FILES["scorecard"]).read_bytes() == path.read_bytes()
    # the page reads "no row of the blind block" as "not scored", in the one sentence the home page and the methods page share and in the card of the tests page
    assert "block D has not been scored yet" in page and 'data-state="none"' in page and "Block D has not been scored" in page
    # a file with no header at all is still refused: the header is the contract
    path.write_bytes(b"")
    with pytest.raises(R.ContractError) as err:
        R.load_tables(folder)
    assert "the file is empty" in str(err.value)


def test_a_scorecard_row_without_a_rank_figure_is_shown_as_not_given_and_a_wrong_figure_is_refused(folder, tmp_path):
    path = folder / R.FILES["scorecard"]
    header, rows = csv_rows(path)
    target = next(r for r in rows if r["block_role"] == "blind" and r["verdict"] == "inconclusive (power)")
    target.update(covered="0", top10_hits="0", mean_percentile_rank="", reciprocal_rank="")
    write_rows(path, header, rows)
    out = tmp_path / "gaps"
    assert R.main(["--tables", str(folder), "--out", str(out)]) == 0
    shown = [r for r in data_of(read(out / OUTPUT))["scorecard"] if r["covered"] == 0 and r["verdict"] == "inconclusive (power)"]
    assert shown and shown[0]["mean_percentile_rank"] is None and shown[0]["reciprocal_rank"] is None
    assert "is not a number from 0 to 1" in damage(folder, "scorecard", lambda h, rs: pick(rs, block_role="training", model="P1", track="drug", block="dev_v4").update(mean_percentile_rank="1.5"))


def test_the_order_of_a_group_must_follow_the_evidence_level_or_the_safety_grade(folder):
    header, rows = csv_rows(folder / R.FILES["lists"])
    by_form: dict[tuple[str, str], list[dict]] = {}
    for r in rows:
        if r["group"] == "3" and r["safety_grade"] in ("S1", "S2"):
            by_form.setdefault((r["gene"], r["disease_form"]), []).append(r)
    mixed = next(v for v in by_form.values() if len({r["safety_grade"] for r in v}) > 1)
    ranked = sorted(mixed, key=lambda r: int(r["rank_in_group"]))
    best, worst = ranked[0], ranked[-1]
    assert best["safety_grade"] == "S1" and worst["safety_grade"] == "S2"

    def swap(h, rs):
        for r in rs:
            if (r["gene"], r["disease_form"], r["intervention"]) == (best["gene"], best["disease_form"], best["intervention"]):
                r["rank_in_group"] = worst["rank_in_group"]
            elif (r["gene"], r["disease_form"], r["intervention"]) == (worst["gene"], worst["disease_form"], worst["intervention"]):
                r["rank_in_group"] = best["rank_in_group"]
    assert "breaks the rule of the spec" in damage(folder, "lists", swap)
    # and an evidence group: a lower evidence level ranked before a higher one
    evidence = [r for r in rows if r["group"] == "1" and r["evidence_level"] in ("E4", "E5")]
    forms: dict[tuple[str, str], list[dict]] = {}
    for r in evidence:
        forms.setdefault((r["gene"], r["disease_form"]), []).append(r)
    two = next(v for v in forms.values() if len({r["evidence_level"] for r in v}) == 2)
    top, low = sorted(two, key=lambda r: int(r["rank_in_group"]))[0], sorted(two, key=lambda r: int(r["rank_in_group"]))[-1]
    assert top["evidence_level"] == "E5" and low["evidence_level"] == "E4"

    def swap_evidence(h, rs):
        for r in rs:
            if (r["gene"], r["disease_form"], r["intervention"]) == (top["gene"], top["disease_form"], top["intervention"]):
                r["rank_in_group"] = low["rank_in_group"]
            elif (r["gene"], r["disease_form"], r["intervention"]) == (low["gene"], low["disease_form"], low["intervention"]):
                r["rank_in_group"] = top["rank_in_group"]
    assert "breaks the rule of the spec" in damage(folder, "lists", swap_evidence)


def test_data_without_the_fixture_marker_must_not_hold_fixture_rows(folder):
    (folder / R.FIXTURE_MARKER).unlink()
    with pytest.raises(R.ContractError) as err:
        R.load_tables(folder)
    assert "this row is fixture data but the folder has no fixture_v5.json" in str(err.value)


def test_the_fixture_folder_is_recognised_by_its_marker(tables):
    assert tables.fixture is True and (R.FIXTURES / R.FIXTURE_MARKER).exists()


def test_the_renderer_names_a_missing_table_and_writes_nothing(tmp_path):
    with pytest.raises(R.ContractError) as err:
        R.load_tables(tmp_path)
    assert "cdg_198_treatment_hypotheses_v5.csv: the file is missing" in str(err.value) and len(err.value.problems) == 5
    assert R.main(["--tables", str(tmp_path), "--out", str(tmp_path / "out")]) == 1 and not (tmp_path / "out").exists()


def real_looking_copy(folder: Path) -> None:
    """Turn the fixture into tables with no fixture marker and no fixture word: only the shape stays, and the identifiers have the pattern of real records (none of them is one)."""
    (folder / R.FIXTURE_MARKER).unlink()

    def token(old: str) -> str:
        kind, _, ident = old.partition(":")
        number = int(ident[2:])
        return f"PMID:9990{number:05d}" if kind == "PMID" else f"NCT:NCT9990{number:04d}"
    for key in ("lists", "avoid"):
        header, rows = csv_rows(folder / R.FILES[key])
        for r in rows:
            r["intervention"] = r["intervention"].replace("Fixture", "Item")
            r["library_id"] = r["library_id"].replace("FX:", "LIB:")
            r["evidence_records"] = ";".join(token(t) for t in R.split_list(r["evidence_records"]))
        write_rows(folder / R.FILES[key], header, rows)
    header, rows = csv_rows(folder / R.FILES["genes"])
    for r in rows:
        for column in ("first_group1", "first_group2", "first_group3"):
            r[column] = r[column].replace("Fixture", "Item")
    write_rows(folder / R.FILES["genes"], header, rows)
    header, rows = csv_rows(folder / R.FILES["sources"])
    for r in rows:
        number = int(r["record_id"][2:])
        r["record_id"] = f"9990{number:05d}" if r["record_type"] == "PMID" else f"NCT9990{number:04d}"
    write_rows(folder / R.FILES["sources"], header, rows)


def test_real_tables_link_only_to_the_allowlist_and_never_to_the_fixture_host(folder, tmp_path):
    real_looking_copy(folder)
    assert R.load_tables(folder).fixture is False
    out = tmp_path / "real"
    assert R.main(["--tables", str(folder), "--out", str(out)]) == 0
    page = read(out / OUTPUT)
    data = data_of(page)
    assert data["meta"]["fixture"] is False and data["meta"]["fixture_host"] == "" and "Fixture data." not in page and R.FIXTURE_HOST not in page
    assert data["refs"] and {re.match(r"https://([^/]+)/", ref["url"]).group(1) for ref in data["refs"].values()} == {"pubmed.ncbi.nlm.nih.gov", "clinicaltrials.gov"}
    assert all(ref["url"].startswith(("https://pubmed.ncbi.nlm.nih.gov/", "https://clinicaltrials.gov/study/NCT")) for ref in data["refs"].values())


# ------------------------------------------------------------------------------------------------------------------------------------------------ links

def test_the_allowlist_links_only_records_and_shows_every_other_identifier_as_text():
    assert R.link_for("PMID:12345678") == "https://pubmed.ncbi.nlm.nih.gov/12345678/"
    assert R.link_for(" PMID: 7 ") == "https://pubmed.ncbi.nlm.nih.gov/7/" and R.link_for("pmid:123") == "https://pubmed.ncbi.nlm.nih.gov/123/"
    assert R.link_for("NCT:NCT01234567") == R.link_for("NCT01234567") == R.link_for("NCT:01234567") == "https://clinicaltrials.gov/study/NCT01234567"
    assert R.link_for("DOI:10.1000/xyz-123_(a)") == "https://doi.org/10.1000/xyz-123_(a)"
    for text in ("PMID:00000001", "PMID:0", "PMID:", "PMID:abc", "PMID:1234567890", "PMID:12 34", "NCT:1234", "NCT:NCT1234567", "NCT:12345678901", "DOI:11.1000/x", "DOI:10.1000/<script>",
                 "DOI:10.1000/a b", "ISRCTN:12345678", "javascript:alert(1)", "https://pubmed.ncbi.nlm.nih.gov/1/", "PMID:FX000017", "NCT:FX000017", "", "12345678", "pmid"):
        assert R.link_for(text) is None, text
    assert R.parse_identifier("PMID:00000001", fixture=True) is None, "leading zeros are never a link, not even in fixture mode"


def test_the_reserved_fake_pattern_is_a_link_in_fixture_mode_only_and_to_a_host_that_cannot_resolve():
    assert R.link_for("PMID:FX000017") is None and R.link_for("NCT:FX000009") is None
    assert R.link_for("PMID:FX000017", fixture=True) == f"https://{R.FIXTURE_HOST}/pmid/FX000017"
    assert R.link_for("NCT:FX000009", fixture=True) == f"https://{R.FIXTURE_HOST}/nct/FX000009"
    assert R.FIXTURE_HOST.endswith(".invalid") and R.link_for("PMID:FX12", fixture=True) is None
    assert not any(h.endswith(".invalid") for h in R.ALLOWED_HOSTS) and set(R.ALLOWED_HOSTS) == {"pubmed.ncbi.nlm.nih.gov", "doi.org", "clinicaltrials.gov"}


def test_every_address_in_the_page_is_on_the_allowlist(html):
    data = data_of(html)
    allowed = set(R.ALLOWED_HOSTS) | {R.FIXTURE_HOST}
    for ref in data["refs"].values():
        assert re.match(r"https://([^/]+)/", ref["url"]).group(1) in allowed
    hosts = set(re.findall(r"https?://([^/\s\"'\\<>)]+)", html))
    assert hosts <= allowed, hosts - allowed
    cited = {t for r in data["rows"] + data["avoid"] for t in r["evidence_records"]}
    assert cited <= set(data["refs"]) and all(data["refs"][t]["key"] for t in cited)


def test_no_external_script_font_image_or_style_sheet_is_loaded_and_nothing_is_fetched(html):
    template = read(TEMPLATE)
    markup = re.sub(r"<(script|style)\b.*?</\1>", "", html, flags=re.S)           # the markup without its scripts and styles
    for tag in ("<link", "<img", "<iframe", "<object", "<embed", "<video", "<audio", "<source", "<base", "<form", "<svg"):
        assert tag not in markup.lower(), tag
    assert not re.search(r"<script[^>]+src=", html)
    assert not re.search(r"@import|image-set\(|expression\(", html)
    assert all(m.startswith("data:") for m in re.findall(r"url\(\s*['\"]?([^'\")]+)", html)), "a url() that is not a data address"
    for forbidden in ("fetch(", "XMLHttpRequest", "WebSocket", "sendBeacon", "EventSource", "importScripts", "eval(", "new Function", "document.write", "navigator.serviceWorker", "window.open"):
        assert forbidden not in template, forbidden
    files = set(R.FILES.values())
    for value in re.findall(r"""(?:src|href|action)=["']([^"']*)["']""", markup):
        assert value.startswith("#") or value in files or value in ("index.html", "CDG_progression.html"), value
    # in the script, an address is an anchor inside the page, a table next to the page (`t.file` is the name of a table of the spec), or an address that the renderer allowed (`ref.url`)
    dynamic = set()
    for value in re.findall(r'href="([^"]*)"', template):
        if value.startswith("' + "):
            dynamic.add(value[len("' + "):].split(" + '")[0].strip())
        else:
            assert value.startswith("#") or value in files or value in ("index.html", "CDG_progression.html"), value
    assert dynamic == {"esc(ref.url)", "esc(t.file)", "href"}, dynamic
    assert "var href = '#/gene/'" in template
    policy = re.search(r'http-equiv="Content-Security-Policy" content="([^"]+)"', html).group(1)
    assert "default-src 'none'" in policy and "connect-src" not in policy and "script-src 'unsafe-inline'" in policy and "form-action 'none'" in policy
    assert 'name="referrer" content="no-referrer"' in html and 'name="robots" content="noindex, nofollow"' in html
    assert 'target="_blank" rel="noopener noreferrer"' in template and "urlAllowed(" in template and "META.allowed_hosts" in template


def test_the_page_uses_storage_only_for_the_theme_and_never_fails_without_it():
    template = read(TEMPLATE)
    assert template.count("localStorage") == 2 and "cdg-v5-theme" in template
    for m in re.finditer("localStorage", template):
        assert "try {" in template[max(0, m.start() - 120):m.start()], "every use of storage is inside a try block"


# ------------------------------------------------------------------------------------------------------------------------------------------------ words

def test_no_em_dash_anywhere_in_what_this_module_writes(html, built):
    for path in (TEMPLATE, ATLAS / "render_explorer_v5.py", ATLAS / "make_fixture_v5.py", QA, Path(__file__), *R.FIXTURES.rglob("*")):
        if path.is_file():
            assert EM_DASH not in read(path), path.name
    assert EM_DASH not in html and "\\u2014" not in html
    for name in R.FILES.values():
        assert EM_DASH not in read(built / name)


def test_the_plain_word_lists_of_version_4_are_still_the_lists_that_are_checked_here():
    version4 = read(REPO / "repurposing_v4" / "tests" / "test_v4_public_pages.py")
    for term in JARGON_LANDING + JARGON_EXPLORER + JARGON_CAVEATS:
        assert f'"{term}"' in version4, f"{term!r} is no longer in the version 4 tests: update the lists of this module"


def test_the_template_and_the_text_a_reader_sees_use_plain_words(html):
    template = read(TEMPLATE)
    for word in TEMPLATE_JARGON:
        assert word not in template, word
    text = visible_text(html)
    for word in JARGON_LANDING + JARGON_EXPLORER + JARGON_CAVEATS + JARGON_V5:
        assert word not in text, word
    # the scorer's words are shown as given, from the data, each with a plain reading beside it; the template names the verdict by its start
    assert "validated on the secondary endpoint" in template and "MRR" not in template


def test_the_caveats_and_safety_sentences_of_the_tables_use_plain_words(tables):
    for r in tables["lists"].rows:
        for word in JARGON_CAVEATS + JARGON_V5:
            assert word not in r["caveats"] and word not in r["safety_sentences"], word


def test_every_enumerated_word_has_a_plain_reading_in_the_template():
    template = read(TEMPLATE)
    for column in ("study_design", "direction", "outcome_kind", "scope", "evidence_basis", "intervention_kind", "approval_status", "rule_family", "inheritance"):
        for word in R.ENUMS["lists"][column]:
            assert f"'{word}'" in template, (column, word)
    for level in R.ENUMS["lists"]["evidence_level"]:
        assert re.search(rf"\b{level}: \[", template), level
    for grade in R.ENUMS["lists"]["safety_grade"]:
        assert re.search(rf"\b{grade}: \[", template), grade
    for word in (*R.ENUMS["avoid"]["reason_type"], *R.ENUMS["scorecard"]["power_class"], *R.ENUMS["sources"]["check_result"], *R.ENUMS["scorecard"]["track"], *R.ENUMS["scorecard"]["block_role"]):
        assert f"'{word}'" in template, word
    for verdict in R.VERDICTS:
        assert verdict.split(" (")[0] in template, verdict


def test_only_a_checked_record_gets_the_ok_mark_and_every_other_result_is_shown_flagged_next_to_its_record():
    template = read(TEMPLATE)
    block = section(template, "var CHECK = {", "var BLOCK_NAME")
    marks = dict(re.findall(r"'([a-z ]+)': \['(ok|bad|caution)'", block))
    assert marks == {"checked": "ok", "title mismatch": "bad", "not found": "bad", "retracted": "bad", "not yet checked": "caution"}, "the ok mark belongs to the result checked alone"
    chips = section(template, "function sourceChips(tokens) {", "/* ---------- pieces of a row ---------- */")
    assert "!== 'checked'" not in chips and "CHECK[src.check_result]" in chips, "every cited record carries the mark of its own result, so none stands unmarked as if it were checked"
    assert "<h5>Checked sources</h5>" not in template and template.count("<h5>Cited sources</h5>") == 2, "a list of cited records is not called checked: some of them are flagged or not yet checked"
    assert "name neither the gene nor a name of its disorder" in block and "so it is not shown as checked" in block, "the glosses say what a flagged record and a record that nothing checked mean"


def test_the_non_commercial_statement_and_the_hypothesis_sentence_are_where_a_reader_starts_and_ends(html):
    assert visible_text(html).count(R.NON_COMMERCIAL) >= 2, "the strip at the top of every page, and the footer"
    template = read(TEMPLATE)
    start = section(template, "function viewStart()", "function wireStart()")
    assert "META.non_commercial" in start and "HYP" in start, "the first page states the terms and the hypothesis sentence"
    assert "This work is for non-commercial research use only." in section(template, '<footer class="foot">', "</footer>")
    data = data_of(html)
    assert data["meta"]["non_commercial"] == R.NON_COMMERCIAL and data["meta"]["hypothesis_statement"] == R.HYPOTHESIS == "A hypothesis for laboratory testing, not a recommendation."
    assert "HYP" in section(template, "function itemCard(", "function avoidCard(") and "HYP" in section(template, "function avoidCard(", "/* ---------- the blind test, read from the scorecard")
    for needle in ("not medical advice", "not clinical advice", "never a recommendation"):
        assert needle in template.lower()


def test_the_page_says_what_it_is_not_and_what_limits_each_number():
    template = read(TEMPLATE)
    for needle in ("What this page is not", "Nothing was tested at the bench by this project", "no glycosylation biochemist has reviewed", "titles and abstracts", "model graders",
                   "Before you use a lead", "Limit:", "None found.", "No lead meets the bar yet"):
        assert needle in template, needle
    start = section(template, "function viewStart()", "function wireStart()")
    assert start.count("kpi(") == 6 and "The numbers, each with what limits it" in start
    # a number that the first page quotes is counted from the data; the only figure that it types is the base of "in 100"
    for literal in re.findall(r"'((?:[^'\\]|\\.)*)'", start):
        assert not [n for n in re.findall(r"\b\d{2,}\b", literal) if n != "100"], literal


def test_the_note_of_group_two_says_what_limits_a_laboratory_result_and_who_read_the_aim():
    template = read(TEMPLATE)
    notes = section(template, "var GROUP_ORDER_NOTE", "function groupSection(")
    group_two = re.search(r"\n\s*2: '((?:[^'\\]|\\.)*)'", notes).group(1)
    for needle in ("does not show that the compound works in patients", "act downstream of the defect", "the reading of the model that graded the record"):
        assert needle in group_two, needle


def test_the_plain_sentences_for_a_block_d_that_is_missing_are_in_the_template_and_the_blocks_come_in_order():
    template = read(TEMPLATE)
    view = section(template, "function viewTests()", "/* ---------- how safety grades are made")
    for sentence in ("Block D has not been scored", "Block D could not be built", "not tested on unseen diseases", "Inconclusive for power", "did not pass the registered test", "passed the registered test",
                     "metabolic diseases only"):
        assert sentence in template, sentence
    positions = [view.index(x) for x in ("Block D: the blind test", "Block C: used before, not blind", "Development blocks: training data, not a test")]
    assert positions == sorted(positions), "block D first, then block C as used and not blind, then the development blocks as training data"


# ------------------------------------------------------------------------------------------------------------------------------------------------ what the page shows

def test_every_column_of_every_table_is_shown_on_a_page_or_offered_as_a_download(html, built):
    template = read(TEMPLATE)
    data = data_of(html)
    constant = {"group_label": "group_labels", "hypothesis_statement": "hypothesis_statement"}      # the two columns that hold one value for the whole table are read from the meta block
    for key, name in R.FILES.items():
        assert (built / name).exists() and data["meta"]["files"][key]["columns"] == R.COLUMNS[key], name
        for column in R.COLUMNS[key]:
            assert re.search(rf"\.{constant.get(column, column)}\b", template), f"{name}: the column {column} is not shown on any page"
    assert " download>Download CSV</a>" in template and "esc(t.file)" in template, "the downloads are plain links to the served tables"
    assert set(data["rows"][0]) == (set(R.COLUMNS["lists"]) - set(constant)) | {"left_out"}


def test_the_groups_appear_in_the_order_of_the_spec_and_the_tried_or_avoid_entries_are_kept_apart():
    template = read(TEMPLATE)
    assert "var GROUP_ORDER = [1, 2, 3, 4];" in template
    view = section(template, "function geneView(", "function wireGene()")
    assert view.index("GROUP_ORDER.forEach(function (n) { h += groupSection(") < view.index('id="group-avoid"'), "the groups, then the tried-or-avoid entries"
    assert view.index('<div class="jump">') < view.index("GROUP_ORDER.forEach(function (n) { h += groupSection(")
    group = section(template, "function groupSection(", "function geneView(")
    assert "None found." in group and "No lead meets the bar yet" in group and "left the main list for safety reasons" in group
    assert not re.search(r"\bavoid\b|\bAVOID\b", group), "a group never shows a tried-or-avoid entry"
    spec = read(SPEC)
    assert spec.index("Group 1:") < spec.index("Group 2:") < spec.index("Group 3:") < spec.index("Block 4:")


def test_the_rows_of_every_list_are_in_the_order_of_ordering_v5(tables, html):
    keyed: dict[tuple, list[dict]] = {}
    for r in tables["lists"].rows:
        keyed.setdefault((r["gene"], r["disease_form"]), []).append(r)
    for rows in keyed.values():
        as_rows = [{"group": int(r["group"]), "evidence_level": int((r["evidence_level"] or "E0")[1:]), "design": r["study_design"], "k1_score": float(r["k1_score"] or 0), "name": r["intervention"],
                    "safety_grade": r["safety_grade"], "boxed_warning": False, "organ_match": False, "rank": int(r["rank_in_group"])} for r in rows]
        expected = [x["name"] for x in ordering.order_list(as_rows)]
        shown = [x["name"] for x in sorted(as_rows, key=lambda x: (x["group"], x["rank"]))]
        assert shown == expected
    keys = [(r["gene"], r["disease_form"], r["group"], r["rank_in_group"]) for r in data_of(html)["rows"]]
    assert keys == sorted(keys)


def test_the_numbers_of_the_first_page_are_counted_from_the_tables(tables, html):
    facts = data_of(html)["facts"]
    lists, avoid, genes, sources = tables["lists"].rows, tables["avoid"].rows, tables["genes"].rows, tables["sources"].rows
    main = [r for r in lists if not R.leaves_main_list(r)]
    per_gene: dict[str, set[str]] = {r["gene"]: set() for r in genes}
    for r in main:
        per_gene[r["gene"]].add(r["group"])
    assert facts["n_genes"] == 198 and facts["n_forms"] == sum(len(r["disease_forms"].split(";")) for r in genes) == 209
    assert facts["genes_group1"] == sum(1 for g in per_gene.values() if "1" in g)
    assert facts["genes_group2_only"] == sum(1 for g in per_gene.values() if "2" in g and "1" not in g)
    assert facts["genes_group3"] == sum(1 for g in per_gene.values() if "3" in g) and facts["genes_no_group3"] == 198 - facts["genes_group3"]
    assert facts["genes_no_row"] == sum(1 for g in per_gene.values() if not g)
    assert facts["rows_by_group"] == {k: sum(1 for r in main if r["group"] == k) for k in "1234"} and facts["rows_left_out"] == len(lists) - len(main)
    assert facts["group1_patient_reports"] == sum(1 for r in main if r["group"] == "1" and r["evidence_level"] == "E4")
    assert facts["avoid_pairs"] == len(avoid) and facts["avoid_by_reason"] == dict(Counter(r["reason_type"] for r in avoid))
    assert facts["sources_total"] == len(sources) and facts["sources_by_check"] == dict(Counter(r["check_result"] for r in sources))
    assert facts["grades"] == dict(Counter(r["safety_grade"] for r in lists))


def test_the_rule_words_cover_every_rule_of_the_rule_table_that_can_make_a_lead():
    table = json.loads(read(RULES))
    for rule in table["rules"]:
        if rule["family"] != "negative":
            assert R.rule_words(rule["id"]), rule["id"]
            assert rule["family"] in R.ENUMS["lists"]["rule_family"]
    assert R.rule_words("donor loading of a transporter") and R.rule_words("an unknown rule") is None
    assert "metal or trace element" in R.rule_words("CFK_cofactor_comment_metal") and "organic item" in R.rule_words("CFC_pathway_organic")
    assert (R.PROTOCOL_FACTS["tested_min_pairs"], R.PROTOCOL_FACTS["tested_min_clusters"], R.PROTOCOL_FACTS["shrinkage"]) == (table["tested_min_pairs"], table["tested_min_clusters"], table["shrinkage_pseudo_count"])


def test_the_numbers_that_the_text_quotes_from_the_protocol_are_in_the_protocol():
    text = read(PROTOCOL)
    f = R.PROTOCOL_FACTS
    for needle in (f"at least {f['tested_min_pairs']} scored pairs in at least {f['tested_min_clusters']} clusters", f"(h_r + {f['shrinkage']} q_f)", f"at least {f['bar']}",
                   f"more than {f['generic_breadth']} genes of the {f['universe_genes']:,}-gene universe", f"At least {f['confirmatory_covered']} covered positives in at least {f['confirmatory_clusters']} clusters",
                   f"From {f['low_power_covered']} to {f['confirmatory_covered'] - 1} covered positives", f"Fewer than {f['low_power_covered']} is", f"at least {f['registered_min_covered']} pairs are covered",
                   f"below {f['registered_shuffle_p']}", f"below {f['registered_popularity_p']}", f"at least {f['family_min_pairs']} scored pairs on block D", f"at most {f['quote_words']} words",
                   f"at least {f['title_similarity']}", f"below {f['bar']}"):
        assert needle in text, needle


def test_the_page_explains_the_grades_and_says_that_a_grade_is_not_clinical_advice():
    template = read(TEMPLATE)
    view = section(template, "function viewSafety()", "/* ---------- methods and sources").lower()
    for needle in ("S1", "S2", "S3", "S4", "human-use basis", "single-substance US label", "A missing source is a caution", "predicted rows only", "leaves the main list", "never deletes an evidence row",
                   "orders group 3 only", "not clinical advice", "never says that something is safe", "No safety sentence is written by a model", "implies no dose"):
        assert needle.lower() in view, needle
    protocol = read(PROTOCOL)
    assert "S1 is a nutrient with a human-use basis and no hazard" in protocol and "S4 is an excluded class and applies to predicted rows only" in protocol


def test_the_methods_view_lists_the_sources_the_limits_and_the_downloads():
    template = read(TEMPLATE)
    view = section(template, "function viewMethods()", "function wireMethods()")
    for needle in ("How a list is built", "What the track record of a rule means", "What the tables hold, and the downloads", "Cited sources and the result of the automatic check", "The limits that remain",
                   "Nothing is tested at the bench by this project", "titles, abstracts and trial records read by model graders under a fixed rubric", "No glycosylation biochemist has reviewed the lists",
                   "not the chance that a lead works in CDG", "sha256"):
        assert needle in view, needle


def test_a_predicted_row_that_left_the_main_list_is_never_a_lead_and_an_evidence_row_never_leaves(html):
    rows = data_of(html)["rows"]
    left = [r for r in rows if r["left_out"]]
    assert left and all(r["group"] == 3 and (r["safety_grade"] == "S4" or "LEAVES_MAIN_LIST" in r["safety_reasons"]) for r in left)
    assert any(r["group"] == 1 and r["safety_grade"] == "S3" and "EXCLUDED_CLASS_EVIDENCE" in r["safety_reasons"] and not r["left_out"] for r in rows)


# ------------------------------------------------------------------------------------------------------------------------------------------------ the side analyses of block D on the tests page
def good_findings() -> dict:
    track = {"known": 20, "listed": 4, "listed_above_bar": 2, "leads": 50, "lead_hits": 3, "chance": 0.001, "above_leads": 10, "above_hits": 2, "shown_leads": 6, "shown_hits": 1,
             "generic_leads": 4, "generic_hits": 1, "covered": 18, "clusters": 9, "mean_position": 0.4, "mean_position_low": 0.3, "mean_position_high": 0.5, "p_shuffle": 0.0001, "p_cluster": 0.01}
    return {"block": "D", "tracks": {"drug": dict(track), "nutrient": dict(track)}, "families": {"judged": 5, "leaving": 0, "min_pairs": 30, "largest_pairs": 40},
            "version_4": [{"track": "drug", "with_popularity_term": False, "difference": 0.01, "low": -0.02, "high": 0.04}],
            "safety": {"drug": {"auc": 0.6, "low": 0.55, "high": 0.65, "true_treatments": 100, "contraindicated": 30}, "nutrient": {"auc": 0.6, "low": 0.5, "high": 0.7, "true_treatments": 80, "contraindicated": 20}}}


def test_the_findings_of_block_d_are_checked_before_they_reach_the_page(tmp_path):
    assert R.check_findings(good_findings()) == []
    for mutate, needle in (
        (lambda f: f["tracks"]["drug"].update(lead_hits=51), "cannot be true together"),
        (lambda f: f["tracks"]["drug"].update(shown_leads=7), "shown leads plus the generic ones"),
        (lambda f: f["tracks"]["nutrient"].update(listed=21), "cannot be true together"),
        (lambda f: f["tracks"]["drug"].update(p_cluster=1.5), "out of range"),
        (lambda f: f["tracks"]["drug"].update(mean_position_low=0.6), "out of range"),
        (lambda f: f["tracks"]["drug"].pop("chance"), "chance must be a number"),
        (lambda f: f["tracks"]["drug"].update(known=2.5), "whole number"),
        (lambda f: f["safety"]["nutrient"].update(low=0.8), "safety interval"),
        (lambda f: f["families"].update(min_pairs=10), "does not follow the protocol"),
        (lambda f: f["families"].update(leaving=9), "does not follow the protocol"),
        (lambda f: f.pop("version_4"), "version_4 is missing"),
        (lambda f: f.update(block="C"), "must be an object for block D"),
        (lambda f: f["version_4"][0].update(note="a " + EM_DASH + " b"), "em dash"),
    ):
        findings = good_findings()
        mutate(findings)
        problems = R.check_findings(findings)
        assert any(needle in p for p in problems), (needle, problems)
    bad = tmp_path / "findings.json"
    bad.write_text(json.dumps({"block": "D"}), encoding="utf-8")
    with pytest.raises(R.ContractError):
        R.load_findings(bad)
    assert R.main(["--tables", str(R.FIXTURES), "--findings", str(bad), "--out", str(tmp_path / "out")]) == 1 and not (tmp_path / "out").exists()


def test_the_page_carries_the_findings_when_they_are_given_and_the_fixture_never_picks_up_the_real_ones(tmp_path):
    good = tmp_path / "findings.json"
    good.write_text(json.dumps(good_findings()), encoding="utf-8")
    given, plain = tmp_path / "given", tmp_path / "plain"
    assert R.main(["--tables", str(R.FIXTURES), "--findings", str(good), "--out", str(given)]) == 0
    assert data_of(read(given / OUTPUT))["findings"] == good_findings()
    assert R.main(["--tables", str(R.FIXTURES), "--out", str(plain)]) == 0
    assert data_of(read(plain / OUTPUT))["findings"] is None, "a fixture page must not show the numbers of the real block D"


def test_real_tables_pick_up_the_committed_findings_by_default(folder, tmp_path):
    if not R.FINDINGS_FILE.exists():
        pytest.skip("block D has not been scored")
    real_looking_copy(folder)
    out = tmp_path / "real"
    assert R.main(["--tables", str(folder), "--out", str(out)]) == 0
    assert data_of(read(out / OUTPUT))["findings"] == json.loads(read(R.FINDINGS_FILE))


def test_the_committed_findings_are_consistent_and_the_page_data_equal_the_file(tmp_path):
    if not R.FINDINGS_FILE.exists():
        pytest.skip("block D has not been scored")
    findings = json.loads(read(R.FINDINGS_FILE))
    assert R.check_findings(findings) == []
    out = tmp_path / "committed"
    assert R.main(["--tables", str(ATLAS), "--out", str(out)]) == 0
    assert data_of(read(out / OUTPUT))["findings"] == findings
    card = {(r["track"], r["model"], r["block"]): r for r in csv_rows(ATLAS / R.FILES["scorecard"])[1]}
    for track, f in findings["tracks"].items():
        assert f["covered"] == int(card[(track, "P1", "D")]["covered"]) and f["mean_position"] == pytest.approx(float(card[(track, "P1", "D")]["mean_percentile_rank"]), abs=1e-4)
        assert f["p_shuffle"] == pytest.approx(float(card[(track, "P1", "D")]["gene_shuffle_p"]), rel=1e-6)


def test_the_findings_block_sits_inside_the_block_d_card_in_plain_words_and_with_its_limit():
    template = read(TEMPLATE)
    assert "What else block D showed" in template and "proves nothing" in template and "Limit: block D is small and holds metabolic diseases only" in template
    start = template.index("function findingsBlock()")
    block = template[start:template.index("function literatureCard()", start)]      # the function of the findings ends where the function of the literature card begins
    for word in TEMPLATE_JARGON + JARGON_V5 + ("MRR", "mpr", "cluster null", "AUC"):
        assert word not in block, f"{word!r} in the findings block"
    assert "<h2" not in block, "the block is part of the block D card, so the order of the cards of the page does not change"
    assert re.search(r"if \(!d\.none && !d\.notBuilt\) h \+= findingsBlock\(\);", template), "shown only when block D was scored"
    assert "state-grid" not in block and "class=\"state " not in block, "the QA counts the states of block D by the class state"
    # every number in the block comes from the findings or from the protocol facts, none is typed
    literals = [re.sub(r"<[^>]*>", " ", lit) for lit in re.findall(r"'((?:[^'\\]|\\.)*)'", block)]   # the words a reader sees, without the tags
    typed = [n for lit in literals for n in re.findall(r"(?<![\w.])\d+(?:\.\d+)?(?![\w.])", lit)]
    # the level of the interval, the chance level, the 1 of "1 in 20" (the 20 is computed from the bar of the protocol) and the names of versions 4 and 5; every result is read from the findings
    assert set(typed) <= {"95", "50", "0.5", "1", "4", "5"}, typed


# ---------------------------------------------------------------------------------------------------------------------------------- the test on the CDG literature
def good_literature():
    fam = lambda name, a, b, c, d, rd, lo, hi, p: {"family": name, "leads": b, "leads_with_evidence": a, "controls": d, "controls_with_evidence": c, "risk_difference": rd, "interval_low": lo, "interval_high": hi, "p": p, "verdict": "not confirmed"}  # noqa: E731
    return {"families": [fam("supply", 1, 140, 6, 8595, 0.0064, -0.0012, 0.0243, 0.107), fam("reduce", 0, 202, 5, 13286, -0.0004, -0.0008, -0.0001, 1.0),
                         fam("direct", 0, 35, 1, 2053, -0.0005, -0.0015, 0.0, 1.0), fam("indirect", 1, 156, 2, 3642, 0.0059, -0.0011, 0.0211, 0.118)],
            "bar": {"risk_difference": 0.10, "p": 0.05}, "evidence_pairs": {"qualifying": 282, "genes": 99, "with_library_id": 85, "leads": 2},
            "retrodiction": {"items": 22, "in_library": 19, "leads": 10, "above_bar": 3, "shown": 3, "shown_donor_only": 2, "shown_of": 3}, "left_out": {"changed_items": 2},
            "stability": {"resampled": 36, "steady": 12, "least_item": "haloprogin", "least_gene": "GALE", "least_share": 83.3, "draws": 1000}}


def test_the_literature_numbers_are_checked_before_they_reach_the_page(tmp_path):
    assert R.check_literature(good_literature()) == []
    cases = {
        "families must be": lambda d: d["families"].reverse(),
        "a part is larger": lambda d: d["families"][0].update(leads_with_evidence=999),
        "verdict does not follow": lambda d: d["families"][1].update(verdict="confirmed"),
        "p value or an interval": lambda d: d["families"][2].update(p=1.5),
        "cannot be true together": lambda d: d["retrodiction"].update(above_bar=11),
        "pairs of evidence": lambda d: d["evidence_pairs"].update(leads=86),
        "stability cannot": lambda d: d["stability"].update(steady=99),
        "em dash": lambda d: d["stability"].update(least_item="a" + chr(0x2014) + "b"),
    }
    for needle, change in cases.items():
        data = good_literature()
        change(data)
        problems = R.check_literature(data)
        assert any(needle in p for p in problems), (needle, problems)
    assert R.check_literature("not an object") == ["literature: the numbers must be an object"]
    confirmed = good_literature()
    confirmed["families"][0].update(risk_difference=0.2, p=0.01, verdict="confirmed")
    assert R.check_literature(confirmed) == [], "a family that meets the bar may be called confirmed"


def test_the_committed_literature_numbers_are_those_of_its_tables_and_report_and_reach_the_page(tmp_path):
    if not (R.LITERATURE_DIR / "family_test_v5.csv").exists():
        pytest.skip("the literature test has not been run")
    data = R.load_literature()
    assert R.check_literature(data) == []
    table = {r["family"]: r for r in csv_rows(R.LITERATURE_DIR / "family_test_v5.csv")[1]}
    for f in data["families"]:
        row = table[f["family"]]
        assert (f["leads"], f["leads_with_evidence"], f["controls"], f["controls_with_evidence"]) == (int(row["leads"]), int(row["leads_with_evidence"]), int(row["controls"]), int(row["controls_with_evidence"]))
        assert f["verdict"] == row["verdict"] == "not confirmed"
    report = " ".join(read(R.LITERATURE_REPORT).split())
    r, e, st = data["retrodiction"], data["evidence_pairs"], data["stability"]
    assert f"Of the {r['items']} items of the curated positive treatments, {r['in_library']} are in a library of a track, {r['leads']} are leads, {r['above_bar']} are above the bar and {r['shown']} are shown." in report
    assert f"holds {e['qualifying']} pairs" in report and f"Only {e['with_library_id']} of those pairs" in report and f"{e['leads']} of the matchable pairs are a lead of some family" in report
    assert f"{st['steady']} of the {st['resampled']} leads have a best rule" in report and f"above the bar in {st['least_share']} percent" in report
    out = tmp_path / "committed"
    assert R.main(["--tables", str(ATLAS), "--out", str(out)]) == 0
    assert data_of(read(out / OUTPUT))["literature"] == data


def test_the_fixture_never_picks_up_the_real_literature_numbers_and_a_broken_report_stops_the_build(tmp_path):
    plain = tmp_path / "plain"
    assert R.main(["--tables", str(R.FIXTURES), "--out", str(plain)]) == 0
    assert data_of(read(plain / OUTPUT))["literature"] is None, "a fixture page must not show the numbers of the real literature test"
    if not R.LITERATURE_REPORT.exists():
        pytest.skip("the literature test has not been run")
    broken = tmp_path / "report.md"
    broken.write_text(read(R.LITERATURE_REPORT).replace("are above the bar and", "are over the bar and"), encoding="utf-8")
    with pytest.raises(SystemExit, match="no longer says the retrodiction"):
        R.load_literature(R.LITERATURE_DIR, broken)


def test_the_literature_card_is_plain_words_with_its_limit_and_sits_after_the_development_blocks():
    template = read(TEMPLATE)
    start = template.index("function literatureCard()")
    block = template[start:template.index("function viewTests()", start)]
    for word in TEMPLATE_JARGON + JARGON_V5 + ("MRR", "mpr", "Fisher", "bootstrap", "risk difference", "ChEMBL parent"):
        assert word not in block, f"{word!r} in the literature card"
    assert "a description, not a blind test" in block and "never a blind test" in block and "almost nothing to compare" in block
    assert re.search(r"h \+= literatureCard\(\);\s+h \+= '<div class=\"card\"><h2>What the verdict words mean", template), "after the development blocks and before the words of the verdicts"
    literals = [re.sub(r"<[^>]*>", " ", lit) for lit in re.findall(r"'((?:[^'\\]|\\.)*)'", block)]
    typed = [n for lit in literals for n in re.findall(r"(?<![\w.])\d+(?:\.\d+)?(?![\w.])", lit)]
    assert set(typed) <= {"21", "95", "0"}, typed       # the 21 curated positive treatments and the level of the resampling; every other number is read from the numbers of the test
    assert "Trial, cohort or guideline" in template and "'Established'" not in template, "the level E5 names the kind of study and not its strength"
