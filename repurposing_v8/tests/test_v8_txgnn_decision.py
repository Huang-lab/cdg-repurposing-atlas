"""Whether a trained TxGNN model can be had, and whether the README says what was found.

Nothing is fetched here: no test reaches a network. The script that asks is given a session that is made up, the record it wrote on the day it asked is read as it is, and each figure the README quotes about the model
is held to the file of the earlier stage that it comes from, so that a figure typed in a sentence cannot drift from the table. The script and the archive live beside the packages and not in this one, so these checks
are skipped where they are not (a copy of this package on its own).
"""
from __future__ import annotations

import csv
import datetime
import importlib.util
import json
import os
import re
import sys
import types

import pytest

from rp8 import paths

ARCHIVES = paths.PACKAGE.parent
REQUIRED = os.environ.get("CDG_REQUIRE_ARCHIVES") == "1"
THE_SCRIPT = ARCHIVES / "scripts" / "check_txgnn_access.py"
THE_RECORD = ARCHIVES / "scripts" / "v8_txgnn_access.json"
THE_STAGE = ARCHIVES / "archive" / "3_stage4_txgnn_and_model_extension_2026-11-17"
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
    assert not script.can_be_had(record)
    assert session.asked.count(script.DRIVE_DOWNLOAD.format(FIRST)) == 1, "a file that two pages link to is asked for once"


def test_a_trained_model_can_be_had_if_a_drive_file_is_an_archive_or_a_release_has_a_file(script):
    assert not script.can_be_had(script.check_access(world(script), "2026-12-08"))
    one = script.check_access(world(script, model=True), "2026-12-08")
    assert script.can_be_had(one) and [d["kind"] for d in one["drive_files"]] == ["a sign-in page", "a zip archive"]
    assert script.can_be_had(script.check_access(world(script, assets=1), "2026-12-08"))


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


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What was found, and what the README says of it
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_record_that_was_made_says_that_neither_link_gives_a_model_and_the_repository_has_no_release(script):
    record = json.loads(THE_RECORD.read_text(encoding="utf-8"))
    assert record["client"] == script.CLIENT and record["repository"] == f"https://github.com/{script.REPOSITORY}"
    assert [d["kind"] for d in record["drive_files"]] == ["a sign-in page"] * 2 and {d["answered_by"] for d in record["drive_files"]} == {"accounts.google.com"}
    assert record["releases"] == {"status": 200, "count": 0, "assets": 0} and not script.can_be_had(record), "if this changes, the decision in the README has to be taken again"
    assert all(r["status"] == 200 and len(r["drive_files_linked"]) == 1 for r in record["readmes"]), "each README links to one file"
    assert [d["id"] for d in record["drive_files"]] == [i for r in record["readmes"] for i in r["drive_files_linked"]], "and the files that were asked for are the files the READMEs link to"
    assert datetime.date.fromisoformat(record["asked_on"]) >= datetime.date(2026, 12, 8)
    assert "user" not in json.dumps(record) and record["report_of_others"]["opened"] == "2026-04-02"


def test_the_two_files_asked_for_are_the_two_the_earlier_stage_asked_for_and_it_was_given_the_same_answer(script):
    earlier = json.loads((THE_STAGE / "cdg_txgnn_fresh_access_v2.json").read_text(encoding="utf-8"))
    record = json.loads(THE_RECORD.read_text(encoding="utf-8"))
    ids = [re.search(r"id=([A-Za-z0-9_-]+)", item["requested_url"]).group(1) for item in earlier["checkpoint_access"]]
    assert sorted(ids) == sorted(d["id"] for d in record["drive_files"])
    assert all(item["state"] == "no_usable_checkpoint_returned" and "accounts.google.com" in item["final_url"] for item in earlier["checkpoint_access"])
    assert earlier["official_release_check"]["releases"] == 0 == record["releases"]["count"] and earlier["fresh_model_inference_executed"] is False


def test_the_readme_quotes_what_the_record_and_the_earlier_stage_found(script):
    text = (paths.PACKAGE / "README.md").read_text(encoding="utf-8")
    readme = " ".join(text.split())
    record = json.loads(THE_RECORD.read_text(encoding="utf-8"))
    earlier = json.loads((THE_STAGE / "cdg_txgnn_fresh_access_v2.json").read_text(encoding="utf-8"))

    def said(day: str) -> str:
        date = datetime.date.fromisoformat(day)
        return f"{date.day} {date.strftime('%B')} {date.year}"

    assert f"asked on {said(record['asked_on'])}" in readme and f"asked on {said(earlier['checkpoint_access'][0]['checked_at_utc'][:10])}" in readme
    assert f"opened on {said(record['report_of_others']['opened'])}" in readme and f"number {script.REPORT_ISSUE}" in readme and "an open issue" in readme and record["report_of_others"]["state"] == "open"
    title = record["report_of_others"]["title"]
    assert "0.032" in title and "0.437" in title and "mean average precision of 0.032 where the paper reports 0.437" in readme
    with open(THE_STAGE / "txgnn_cdg_complete_fit_v1" / "evaluation" / "heldout_macro_metrics.csv", newline="", encoding="utf-8") as handle:
        rows = {(row["relation"], row["method"]): row for row in csv.DictReader(handle)}
    own, chance, common = (rows[("indication", method)] for method in ("TxGNN_seed1", "seeded_random", "train_popularity"))
    assert f"average precision was {float(own['average_precision']):.4f}, against {float(chance['average_precision']):.4f} for a random order and {float(common['average_precision']):.3f} for ranking drugs" in readme
    assert float(own["average_precision"]) < float(chance["average_precision"]) < float(common["average_precision"]), "no better than a random order"
    assert f"above a random drug was {float(own['auroc']):.3f}, where 0.5 is a coin toss" in readme and float(own["auroc"]) < 0.5
    assert float(own["recall20"]) == 0.0 and "none of the known indications in the first twenty places" in readme
    report = (THE_STAGE / "txgnn_cdg_complete_fit_v1" / "report_txgnn_cdg_complete_fit_v1.md").read_text(encoding="utf-8")
    assert "**69 mapped native disease contexts**" in report and "scored for 69 diseases of the CDG catalogue" in readme
    assert "scripts/check_txgnn_access.py" in readme and f"scripts/{THE_RECORD.name}" in readme
    cited = re.findall(r"`(archive/[^`]+)`", text)
    assert len(cited) == 2 and all((ARCHIVES / path).exists() for path in cited), cited
