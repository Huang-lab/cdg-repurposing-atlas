"""The script that fetched the structure keys, and the records that say what it asked for.

Nothing is fetched here: no test reaches a network. The script is given a made-up session that answers as PubChem does (a CSV of what it knows, an empty answer for what it does not, a refusal when it is busy),
and what it asks for is compared with what the inputs of this package hold now, so that a catalogue or a model that has changed since the keys were fetched shows up here and not as a gap in the look-alikes.
The script lives beside the packages and not in this one, so these checks are skipped where it is not (a copy of this package on its own).
"""
from __future__ import annotations

import csv
import gzip
import importlib.util
import io
import json
import os
import shutil

import pytest

from rp8 import paths

ARCHIVES = paths.PACKAGE.parent
REQUIRED = os.environ.get("CDG_REQUIRE_ARCHIVES") == "1"
THE_SCRIPT = ARCHIVES / "scripts" / "fetch_v8_inputs.py"
pytestmark = pytest.mark.skipif(
    not REQUIRED and not THE_SCRIPT.is_file(),
    reason="the script that fetches the inputs lives beside the packages and is not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check",
)


@pytest.fixture
def script():
    """The script, loaded as a module so that a test can point it at folders of its own and at a session that is made up."""
    spec = importlib.util.spec_from_file_location("fetch_v8_inputs", THE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Reply:
    def __init__(self, status: int, text: str = ""):
        self.status_code, self.text = status, text


class Session:
    """Answers in the order it was given, and remembers what it was asked."""

    def __init__(self, *replies: Reply):
        self.replies, self.asked = list(replies), []

    def get(self, url, timeout=None):
        self.asked.append(("get", url, None))
        return self.replies.pop(0)

    def post(self, url, data=None, timeout=None):
        self.asked.append(("post", url, data))
        return self.replies.pop(0)


def csv_of(header: list[str], rows: list[list[str]]) -> str:
    out = io.StringIO()
    writer = csv.writer(out, quoting=csv.QUOTE_NONNUMERIC)
    writer.writerow(header)
    writer.writerows(rows)
    return out.getvalue()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it writes and how it asks
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_table_is_written_with_the_same_bytes_every_time_and_with_no_time_or_name_in_it(script):
    one = script.table(["a", "b"], [["1", "x"], ["2", "y"]])
    assert one == script.table(["a", "b"], [["1", "x"], ["2", "y"]])
    assert one[4:8] == b"\0\0\0\0", "the time in the header of a gzip file is zero"
    assert gzip.decompress(one).decode("utf-8") == "a,b\n1,x\n2,y\n"


def test_a_list_is_asked_in_pieces_in_order(script):
    pieces = list(script.batches([str(n) for n in range(250)], 100))
    assert [len(p) for p in pieces] == [100, 100, 50] and pieces[0][0] == "0" and pieces[2][-1] == "249"


def test_a_compound_the_service_does_not_know_is_an_empty_answer_and_a_busy_service_is_asked_again(script, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    assert script.ask(Session(Reply(404)), "https://x/y") == ""
    session = Session(Reply(503), Reply(503), Reply(200, "answer"))
    assert script.ask(session, "https://x/y") == "answer" and len(session.asked) == 3
    assert script.ask(Session(Reply(200, "a")), "https://x/y", data={"k": "v"}) == "a"


def test_a_service_that_stays_busy_stops_the_run_and_says_what_it_said(script, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    with pytest.raises(SystemExit) as stopped:
        script.ask(Session(*[Reply(500, "busy")] * 6), "https://x/y")
    assert "500" in str(stopped.value) and "busy" in str(stopped.value)


def test_what_is_answered_is_kept_in_order_and_what_is_not_is_left_out(script, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    header = ["CID", "Fingerprint2D", "InChIKey"]
    session = Session(Reply(200, csv_of(header, [["22", "fp-b", "BBBB"], ["11", "fp-a", "AAAA"]])))
    assert script.fetch_catalogue(session, ["AAAA", "BBBB", "CCCC"]) == [["AAAA", "11", "fp-a"], ["BBBB", "22", "fp-b"]], "CCCC was not known and is not in the answer"
    assert session.asked[0][2] == {"inchikey": "AAAA,BBBB,CCCC"}, "the keys go in the body, which has no limit on its length"
    session = Session(Reply(200, csv_of(["CID", "Fingerprint2D"], [["30", "fp-30"], ["4", "fp-4"], ["999", ""]])))
    assert script.fetch_metabolites(session, ["4", "30", "999"]) == [["4", "fp-4"], ["30", "fp-30"], ["999", ""]], "numeric order, and an empty record is kept as the empty record it is"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it asked for, and the records
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_it_asked_for_exactly_what_the_inputs_now_hold(script):
    """If the catalogue or the model changes, the keys have to be fetched again. This is where that shows."""
    records = {entry["path"]: entry for entry in script.read_records()}
    assert len(script.inchikeys_of_the_catalogue()) == records[script.CATALOGUE_FILE]["origin"]["asked_for"]
    cids = script.compounds_of_the_model()
    assert len(cids) == records[script.METABOLITE_FILE]["origin"]["asked_for"] and cids == sorted(cids, key=int) and len(set(cids)) == len(cids)


def test_the_records_say_what_was_fetched_from_where_and_how_much_came_back(script):
    for entry in script.read_records():
        origin = entry["origin"]
        assert entry["kind"] == "fetched" and origin["script"] == "scripts/fetch_v8_inputs.py"
        assert origin["url"].startswith("https://pubchem.ncbi.nlm.nih.gov/") and origin["retrieved"] and origin["release"]
        assert 0 < origin["answered"] <= origin["asked_for"]
        assert entry["upstream"]["source"] == "PubChem, 2D structure keys"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The check
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def folders_of_its_own(script, tmp_path, monkeypatch):
    """The two fetched files, their records and the manifest of the inputs, copied where a test may change them, and the script pointed there."""
    inputs = tmp_path / "inputs"
    for name in (script.CATALOGUE_FILE, script.METABOLITE_FILE):
        (inputs / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(paths.INPUTS / name, inputs / name)
    shutil.copy(paths.INPUTS_MANIFEST, inputs / "INPUTS_MANIFEST.json")
    shutil.copy(script.RECORDS, tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "INPUTS", inputs)
    monkeypatch.setattr(script, "RECORDS", tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "MANIFEST", inputs / "INPUTS_MANIFEST.json")
    return inputs


def test_the_check_passes_on_the_files_this_package_holds(script, capsys):
    assert script.check_structures() == 0
    assert "are the files recorded" in capsys.readouterr().out


@pytest.mark.parametrize("what, says", [
    ("a byte changed", "not the file that was fetched"),
    ("a file removed", "missing"),
    ("a record removed", "has no record"),
    ("the size recorded is not the size", "not the file that was fetched"),
    ("the manifest has another hash", "does not agree"),
    ("the manifest has another size", "does not agree"),
    ("the manifest does not list it", "does not agree"),
])
def test_the_check_says_when_the_files_the_records_and_the_manifest_do_not_agree(script, folders_of_its_own, capsys, what, says):
    path = folders_of_its_own / script.METABOLITE_FILE
    records = json.loads(script.RECORDS.read_text(encoding="utf-8"))
    manifest = json.loads(script.MANIFEST.read_text(encoding="utf-8"))
    mine = next(entry for entry in manifest["files"] if entry["path"] == script.METABOLITE_FILE)
    if what == "a byte changed":
        data = bytearray(path.read_bytes())
        data[-5] ^= 1
        path.write_bytes(bytes(data))
    elif what == "a file removed":
        path.unlink()
    elif what == "a record removed":
        records = [entry for entry in records if entry["path"] != script.METABOLITE_FILE]
    elif what == "the size recorded is not the size":
        next(entry for entry in records if entry["path"] == script.METABOLITE_FILE)["bytes"] += 1
    elif what == "the manifest has another hash":
        mine["sha256"] = "0" * 64
    elif what == "the manifest has another size":
        mine["bytes"] += 1
    else:
        manifest["files"] = [entry for entry in manifest["files"] if entry is not mine]
    script.RECORDS.write_text(json.dumps(records), encoding="utf-8")
    script.MANIFEST.write_text(json.dumps(manifest), encoding="utf-8")
    assert script.check_structures() == 1
    assert says in capsys.readouterr().out
