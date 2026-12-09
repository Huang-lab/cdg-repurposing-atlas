"""Whether a trained TxGNN model can be had, and whether the README says what was found.

Nothing is fetched here: no test reaches a network. The script that asks is given a session that is made up, the record it wrote on the day it asked is read as it is, and each figure the README quotes about the model
is held to the file of the earlier stage that it comes from, so that a figure typed in a sentence cannot drift from the table. The script and three files of the earlier stage live beside the packages and not in this one
(the repository tracks those three files and no others of that folder, and the last test here holds it to that), so these checks are skipped where they are not (a copy of this package on its own).
"""
from __future__ import annotations

import csv
import datetime
import importlib.util
import json
import os
import re
import subprocess
import sys
import types

import pytest

from rp8 import paths

ARCHIVES = paths.PACKAGE.parent
REQUIRED = os.environ.get("CDG_REQUIRE_ARCHIVES") == "1"
THE_SCRIPT = ARCHIVES / "scripts" / "check_txgnn_access.py"
THE_RECORD = ARCHIVES / "scripts" / "v8_txgnn_access.json"
THE_STAGE = ARCHIVES / "archive" / "3_stage4_txgnn_and_model_extension_2026-11-17"
# The three files of that stage that the checks below read. `.gitignore` hides the rest of the folder and lets these through, so that a checkout has them.
THE_ACCESS_OF_THE_STAGE = THE_STAGE / "cdg_txgnn_fresh_access_v2.json"
THE_METRICS = THE_STAGE / "txgnn_cdg_complete_fit_v1" / "evaluation" / "heldout_macro_metrics.csv"
THE_REPORT = THE_STAGE / "txgnn_cdg_complete_fit_v1" / "report_txgnn_cdg_complete_fit_v1.md"
pytestmark = pytest.mark.skipif(
    not REQUIRED and not (THE_SCRIPT.is_file() and THE_STAGE.is_dir()),
    reason="the script that asks and the archive of the stage that tried the model live beside the packages and are not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check",
)


@pytest.fixture
def script():
    """The script, loaded as a module so that a test can give it a session that is made up and a record of its own."""
    spec = importlib.util.spec_from_file_location("check_txgnn_access", THE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Answer:
    """What `session.get` gives: a status, the address the answer finally came from, a content type, the text, the bytes in pieces, and the `with` of a streamed response."""

    def __init__(self, status: int = 200, text: str = "", url: str = "https://made.up/", content_type: str = "text/html; charset=utf-8", body: bytes | None = None):
        self.status_code, self.text, self.url, self.headers = status, text, url, {"content-type": content_type}
        self.body = text.encode("utf-8") if body is None else body

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        return False

    def iter_content(self, size):
        for start in range(0, len(self.body), size):
            yield self.body[start:start + size]


class Session:
    """Answers each address from what it was given, and remembers what it was asked and what it said it was."""

    def __init__(self, answers: dict[str, Answer]):
        self.answers, self.asked, self.headers = answers, [], {}

    def get(self, url, stream=False, timeout=None):
        self.asked.append(url)
        return self.answers[url]


FIRST, SECOND = "A" * 33, "B" * 33
FIRST_README = f"An example model is [here](https://drive.google.com/file/d/{FIRST}/view)."
SECOND_README = f"Model checkpoint here: https://drive.google.com/file/d/{SECOND}/view?usp=sharing and the first again https://drive.google.com/file/d/{FIRST}/view"
ISSUE = {"html_url": "https://github.com/made/up/issues/29", "title": "checkpoints reproduce at 0.032 vs 0.437", "state": "open", "created_at": "2026-04-02T03:17:22Z",
         "user": {"login": "a-private-name"}, "body": "a long text that is not kept"}


def world(script, model: bool = False, assets: int = 0, readme_status: int = 200, releases_status: int = 200, issue_status: int = 200) -> Session:
    """The places the script asks, made up: a README that links to one file, a README that links to that file and another, the two files, the releases and the report of others."""
    def sign_in() -> Answer:
        return Answer(url="https://accounts.google.com/v3/signin/identifier?continue=x", body=b"<!doctype html><html><body>Sign in")

    archive = Answer(url="https://drive.usercontent.google.com/download?id=x", content_type="application/octet-stream", body=b"PK\x03\x04" + b"0" * 5000)
    return Session({
        f"{script.RAW}/README.md": Answer(status=readme_status, text=FIRST_README),
        f"{script.RAW}/reproduce/README.md": Answer(text=SECOND_README),
        script.DRIVE_DOWNLOAD.format(FIRST): sign_in(),
        script.DRIVE_DOWNLOAD.format(SECOND): archive if model else sign_in(),
        f"{script.API}/releases": Answer(status=releases_status, text=json.dumps([{"name": "v1", "assets": [{"name": "model.zip"}]}] if assets else [])),
        f"{script.API}/issues/{script.REPORT_ISSUE}": Answer(status=issue_status, text=json.dumps(ISSUE)),
    })


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The script
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_an_answer_is_a_model_where_it_begins_as_one_and_a_sign_in_page_where_it_comes_from_the_sign_in_host(script):
    assert script.what_came(b"PK\x03\x04rest", "application/zip", "drive.usercontent.google.com") == "a zip archive"
    assert script.what_came(b"\x1f\x8b\x08", "application/octet-stream", "example.org") == "a gzip file"
    assert script.what_came(b"\x80\x04\x95", "application/octet-stream", "example.org") == "a pickle" and script.what_came(b"\x80\x05\x95", "", "example.org") == "a pickle"
    assert script.what_came(b"<!doctype html><html>", "text/html", "accounts.google.com") == "a sign-in page"
    assert script.what_came(b"<!DOCTYPE html>", "text/html", "drive.google.com") == "a web page"
    assert script.what_came(b"  <html lang=en>", "", "drive.google.com") == "a web page", "a page is known by how it begins as well as by what it says it is"
    assert script.what_came(b"abc", "application/octet-stream", "example.org") == "something else" and script.what_came(b"", "", "example.org") == "something else"
    assert script.what_came(b"PK\x03\x04", "text/html", "accounts.google.com") == "a zip archive", "what a file begins with settles it, wherever it came from"


def test_the_drive_files_a_page_links_to_are_found_in_the_order_they_appear_once_each(script):
    text = ("[here](https://drive.google.com/file/d/AAA_1-b/view) and https://drive.google.com/file/d/BBB/view?usp=sharing, again https://drive.google.com/file/d/AAA_1-b/view, "
            "a folder https://drive.google.com/drive/folders/CCC, and another site https://example.org/file/d/DDD")
    assert script.drive_ids(text) == ["AAA_1-b", "BBB"] and script.drive_ids("no link") == []


def test_the_record_of_a_made_up_run_says_what_each_place_answered_and_keeps_no_name(script):
    session = world(script)
    record = script.check_access(session, "2026-12-08")
    assert record["asked_on"] == "2026-12-08" and record["client"] == script.CLIENT and "@" not in script.CLIENT
    assert [(r["file"], r["status"], r["sha256"], r["drive_files_linked"]) for r in record["readmes"]] == [
        ("README.md", 200, script.sha256_bytes(FIRST_README.encode("utf-8")), [FIRST]), ("reproduce/README.md", 200, script.sha256_bytes(SECOND_README.encode("utf-8")), [SECOND, FIRST])]
    assert [(d["id"], d["status"], d["answered_by"], d["content_type"], d["kind"]) for d in record["drive_files"]] == [
        (FIRST, 200, "accounts.google.com", "text/html", "a sign-in page"), (SECOND, 200, "accounts.google.com", "text/html", "a sign-in page")]
    assert [d["asked"] for d in record["drive_files"]] == [script.DRIVE_DOWNLOAD.format(FIRST), script.DRIVE_DOWNLOAD.format(SECOND)]
    assert record["releases"] == {"status": 200, "count": 0, "assets": 0}
    assert record["report_of_others"] == {"status": 200, "url": ISSUE["html_url"], "title": ISSUE["title"], "state": "open", "opened": "2026-04-02"}
    assert "a-private-name" not in json.dumps(record) and "a long text" not in json.dumps(record), "the title, the state and the day are kept, and not who wrote it or what it says"
    assert script.verdict(record) == (script.CANNOT, [])
    assert session.asked.count(script.DRIVE_DOWNLOAD.format(FIRST)) == 1, "a file that two pages link to is asked for once"


def test_a_trained_model_can_be_had_where_a_drive_file_is_an_archive_and_cannot_where_every_place_answered_and_every_answer_is_a_refusal(script):
    assert script.verdict(script.check_access(world(script), "2026-12-08")) == (script.CANNOT, [])
    one = script.check_access(world(script, model=True), "2026-12-08")
    assert script.verdict(one) == (script.CAN, []) and [d["kind"] for d in one["drive_files"]] == ["a sign-in page", "a zip archive"]


def scan_warning() -> Answer:
    """What Drive gives for a large file: a page that asks for a confirmation, and behind it the file."""
    return Answer(url="https://drive.usercontent.google.com/download?id=x", body=b"<!DOCTYPE html><html><head><title>Google Drive - Virus scan warning</title>")


@pytest.mark.parametrize("what, why", [
    ("a release holds a file", ["the releases hold files (1) that this script cannot tell from a model"]),
    ("a README does not answer", ["README.md answered 404"]),
    ("the list of releases does not answer", ["the list of releases answered 403"]),
    ("neither README links to a file", ["no README gave a link to follow"]),
    ("a Drive file asks for a confirmation", [f"Drive file {SECOND} answered 200 with a web page"]),
    ("a Drive file answers with an error", [f"Drive file {SECOND} answered 503 with a web page"]),
])
def test_a_place_that_did_not_answer_or_an_answer_that_is_not_a_refusal_decides_nothing(script, what, why):
    """An answer that is not a refusal is not evidence that there is no model: a large file is given behind a page that asks for a confirmation, and a place that is down says nothing about what it holds."""
    session = world(script, assets=1 if what == "a release holds a file" else 0, readme_status=404 if what == "a README does not answer" else 200,
                    releases_status=403 if what == "the list of releases does not answer" else 200)
    if what == "neither README links to a file":
        session.answers[f"{script.RAW}/README.md"] = Answer(text="no link here")
        session.answers[f"{script.RAW}/reproduce/README.md"] = Answer(text="none here either")
    if what == "a Drive file asks for a confirmation":
        session.answers[script.DRIVE_DOWNLOAD.format(SECOND)] = scan_warning()
    if what == "a Drive file answers with an error":
        session.answers[script.DRIVE_DOWNLOAD.format(SECOND)] = Answer(status=503, url="https://drive.google.com/uc", body=b"")
    assert script.verdict(script.check_access(session, "2026-12-08")) == (script.UNDECIDED, why)


def test_only_the_first_kilobyte_of_an_answer_is_read(script):
    read = []

    class Big(Answer):
        def iter_content(self, size):
            for _start in range(0, 10 * 1024 * 1024, size):
                read.append(size)
                yield b"PK\x03\x04" + b"0" * (size - 4)

    got = script.ask(Session({"https://x": Big(url="https://drive.usercontent.google.com/x", content_type="application/zip")}), "https://x")
    assert got["kind"] == "a zip archive" and read == [script.PEEK] == [1024]


def test_a_place_that_cannot_be_read_is_kept_with_its_status_and_the_run_goes_on(script):
    record = script.check_access(world(script, readme_status=404, releases_status=403, issue_status=404), "2026-12-08")
    assert [(r["file"], r["status"], r["drive_files_linked"]) for r in record["readmes"]] == [("README.md", 404, []), ("reproduce/README.md", 200, [SECOND, FIRST])]
    assert [d["id"] for d in record["drive_files"]] == [SECOND, FIRST], "the links of the page that could not be read are not guessed"
    assert record["releases"] == {"status": 403, "count": 0, "assets": 0}
    assert record["report_of_others"] == {"status": 404, "url": "", "title": "", "state": "", "opened": ""}
    assert script.verdict(record) == (script.UNDECIDED, ["README.md answered 404", "the list of releases answered 403"]), "what it could not read decides nothing"


def test_the_command_line_writes_the_record_and_check_reads_it_without_asking(script, monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(script, "RECORD", tmp_path / "record.json")
    assert script.main(["--check"]) == 1 and "no record" in capsys.readouterr().out
    session = world(script)
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(Session=lambda: session))
    assert script.main([]) == 0
    assert session.headers["User-Agent"] == script.CLIENT
    text = (tmp_path / "record.json").read_text(encoding="utf-8")
    assert json.loads(text)["asked_on"] == datetime.date.today().isoformat() and text.endswith("\n") and text == json.dumps(json.loads(text), indent=2, sort_keys=True) + "\n"
    asked = len(session.asked)
    capsys.readouterr()
    assert script.main(["--check"]) == 0 and len(session.asked) == asked, "nothing was asked"
    out = capsys.readouterr().out
    assert "2 Drive files (a sign-in page)" in out and "0 releases" in out and "a trained model cannot be had" in out


def test_a_record_is_not_written_where_nothing_could_be_told_and_the_record_that_is_kept_is_left_as_it_is(script, monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(script, "RECORD", tmp_path / "record.json")
    (tmp_path / "record.json").write_text("kept\n", encoding="utf-8")
    session = world(script, releases_status=403)
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(Session=lambda: session))
    assert script.main([]) == 1
    assert (tmp_path / "record.json").read_text(encoding="utf-8") == "kept\n"
    out = capsys.readouterr().out
    assert "not written" in out and "the list of releases answered 403" in out and "it cannot be told whether a trained model can be had" in out


def test_a_record_is_written_where_a_model_can_be_had_and_says_that_the_decision_has_to_be_taken_again(script, monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(script, "RECORD", tmp_path / "record.json")
    session = world(script, model=True)
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(Session=lambda: session))
    assert script.main([]) == 0
    out = capsys.readouterr().out
    assert "a trained model can be had" in out and "the decision in repurposing_v8/README.md has to be taken again" in out
    assert json.loads((tmp_path / "record.json").read_text(encoding="utf-8"))["drive_files"][1]["kind"] == "a zip archive"


def test_check_fails_where_the_record_says_a_model_can_be_had_or_that_nothing_could_be_told_because_the_decision_in_the_readme_rests_on_neither(script, monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(script, "RECORD", tmp_path / "record.json")
    for session, said in ((world(script, model=True), "a trained model can be had"), (world(script, releases_status=403), "it cannot be told whether a trained model can be had")):
        (tmp_path / "record.json").write_text(json.dumps(script.check_access(session, "2026-12-08")), encoding="utf-8")
        assert script.main(["--check"]) == 1
        out = capsys.readouterr().out
        assert said in out and "the decision in repurposing_v8/README.md rests on a record that says a model cannot be had: take it again" in out
    (tmp_path / "record.json").write_text(json.dumps(script.check_access(world(script), "2026-12-08")), encoding="utf-8")
    assert script.main(["--check"]) == 0 and "a trained model cannot be had" in capsys.readouterr().out


def test_a_record_is_held_to_its_shape_so_that_a_hand_edit_or_a_record_of_another_kind_is_found(script, monkeypatch, tmp_path, capsys):
    good = script.check_access(world(script), "2026-12-08")
    assert script.problems_with(good) == []
    without = lambda name: {key: value for key, value in good.items() if key != name}      # noqa: E731
    for broken, said in (({**good, "asked_on": "8 December"}, "asked_on"), (without("releases"), "releases"), (without("report_of_others"), "report_of_others"), ({**good, "readmes": []}, "readmes"),
                         ({**good, "drive_files": [{"id": "x"}]}, "drive_files has an entry without asked, status, answered_by, content_type, kind"), ({**good, "releases": {"status": 200}}, "releases has no count, assets")):
        assert any(said in problem for problem in script.problems_with(broken)), (said, script.problems_with(broken))
    assert script.problems_with({}) and script.problems_with({"asked_on": 3})
    assert script.problems_with([]) == ["the record is not an object"] == script.problems_with("a record")
    monkeypatch.setattr(script, "RECORD", tmp_path / "record.json")
    (tmp_path / "record.json").write_text(json.dumps({"asked_on": "not a day"}), encoding="utf-8")
    assert script.main(["--check"]) == 1 and "asked_on" in capsys.readouterr().out


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What was found, and what the README says of it
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_record_that_was_made_says_that_neither_link_gives_a_model_and_the_repository_has_no_release(script):
    record = json.loads(THE_RECORD.read_text(encoding="utf-8"))
    assert record["client"] == script.CLIENT and record["repository"] == f"https://github.com/{script.REPOSITORY}"
    assert [d["kind"] for d in record["drive_files"]] == ["a sign-in page"] * 2 and {d["answered_by"] for d in record["drive_files"]} == {"accounts.google.com"}
    assert record["releases"] == {"status": 200, "count": 0, "assets": 0} and script.verdict(record) == (script.CANNOT, []), "if this changes, the decision in the README has to be taken again"
    assert all(r["status"] == 200 and len(r["drive_files_linked"]) == 1 for r in record["readmes"]), "each README links to one file"
    assert [d["id"] for d in record["drive_files"]] == [i for r in record["readmes"] for i in r["drive_files_linked"]], "and the files that were asked for are the files the READMEs link to"
    assert datetime.date.fromisoformat(record["asked_on"]) >= datetime.date(2026, 12, 8)
    assert "user" not in json.dumps(record) and record["report_of_others"]["opened"] == "2026-04-02"


def test_the_two_files_asked_for_are_the_two_the_earlier_stage_asked_for_and_it_was_given_the_same_answer(script):
    earlier = json.loads(THE_ACCESS_OF_THE_STAGE.read_text(encoding="utf-8"))
    record = json.loads(THE_RECORD.read_text(encoding="utf-8"))
    ids = [re.search(r"id=([A-Za-z0-9_-]+)", item["requested_url"]).group(1) for item in earlier["checkpoint_access"]]
    assert sorted(ids) == sorted(d["id"] for d in record["drive_files"])
    assert all(item["state"] == "no_usable_checkpoint_returned" and "accounts.google.com" in item["final_url"] for item in earlier["checkpoint_access"])
    assert earlier["official_release_check"]["releases"] == 0 == record["releases"]["count"] and earlier["fresh_model_inference_executed"] is False


def test_the_readme_quotes_what_the_record_and_the_earlier_stage_found(script):
    text = (paths.PACKAGE / "README.md").read_text(encoding="utf-8")
    readme = " ".join(text.split())
    record = json.loads(THE_RECORD.read_text(encoding="utf-8"))
    earlier = json.loads(THE_ACCESS_OF_THE_STAGE.read_text(encoding="utf-8"))

    def said(day: str) -> str:
        date = datetime.date.fromisoformat(day)
        return f"{date.day} {date.strftime('%B')} {date.year}"

    assert f"asked on {said(record['asked_on'])}" in readme and f"asked on {said(earlier['checkpoint_access'][0]['checked_at_utc'][:10])}" in readme
    assert f"opened on {said(record['report_of_others']['opened'])}" in readme and f"number {script.REPORT_ISSUE}" in readme and "an open issue" in readme and record["report_of_others"]["state"] == "open"
    title = record["report_of_others"]["title"]
    assert "0.032" in title and "0.437" in title and "mean average precision of 0.032 where the paper reports 0.437" in readme
    with open(THE_METRICS, newline="", encoding="utf-8") as handle:
        rows = {(row["relation"], row["method"]): row for row in csv.DictReader(handle)}
    own, chance, common = (rows[("indication", method)] for method in ("TxGNN_seed1", "seeded_random", "train_popularity"))
    assert f"average precision was {float(own['average_precision']):.4f}, against {float(chance['average_precision']):.4f} for a random order and {float(common['average_precision']):.3f} for ranking drugs" in readme
    assert float(own["average_precision"]) < float(chance["average_precision"]) < float(common["average_precision"]), "no better than a random order"
    assert f"above a random drug was {float(own['auroc']):.3f}, where 0.5 is a coin toss" in readme and float(own["auroc"]) < 0.5
    assert float(own["recall20"]) == 0.0 and "none of the known indications in the first twenty places" in readme
    report = THE_REPORT.read_text(encoding="utf-8")
    assert "**69 mapped native disease contexts**" in report and "scored for 69 diseases of the CDG catalogue" in readme
    assert "scripts/check_txgnn_access.py" in readme and f"scripts/{THE_RECORD.name}" in readme
    cited = re.findall(r"`(archive/[^`]+)`", text)
    assert len(cited) == 2 and all((ARCHIVES / path).exists() for path in cited), cited


def test_a_checkout_has_the_three_files_of_the_earlier_stage_that_these_checks_read():
    """The folder of the earlier stages is not in the repository, apart from these three files, which `.gitignore` lets through.

    If the line that lets them through were lost, the files would still be on the author's disk and every check above would pass, and the first run anywhere else would fail: that is how the job of this version first failed on GitHub.
    So this asks git and not the disk: a file that is ignored or never added is not in a checkout.
    """
    try:
        inside = subprocess.run(["git", "rev-parse", "--is-inside-work-tree"], cwd=ARCHIVES, capture_output=True, text=True)
    except FileNotFoundError:
        pytest.skip("git is not installed, so it cannot be asked what a checkout holds")
    if inside.returncode != 0:
        pytest.skip("this is not a checkout of the repository, so there is nothing for git to say about what is in it")
    named = [path.relative_to(ARCHIVES).as_posix() for path in (THE_ACCESS_OF_THE_STAGE, THE_METRICS, THE_REPORT)]
    kept = subprocess.run(["git", "ls-files", "--", *named], cwd=ARCHIVES, capture_output=True, text=True, check=True).stdout.split()
    assert sorted(kept) == sorted(named), f"not in the repository: {sorted(set(named) - set(kept))}; add a line for each to the end of the archive rules of .gitignore"
    stray = subprocess.run(["git", "ls-files", "--", "archive"], cwd=ARCHIVES, capture_output=True, text=True, check=True).stdout.split()
    assert sorted(stray) == sorted(named), f"the repository holds more of the folder of the earlier stages than the three files it is meant to: {sorted(set(stray) - set(named))}"
