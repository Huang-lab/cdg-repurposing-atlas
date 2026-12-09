"""Every input is the file it says it is, and every copy is the file it came from.

Two questions, asked separately on purpose.

The first can be asked anywhere, with nothing but this package: does `inputs/` hold exactly what `inputs/INPUTS_MANIFEST.json` records?
That is what makes the package portable, and it is the question `run.py inputs` asks before any stage runs.

The second needs the release before this one: is each copy byte for byte the file of version 7 it was copied from?
Where that file is present it is asked and must pass; where it is not it is skipped, unless `CDG_REQUIRE_ARCHIVES=1` says this is the whole repository, where a skipped check would hide a drifted copy.
The chain behind it, from the file of version 7 back to the archived file version 7 copied, is recorded in the manifest and is checked by the tests of version 7.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from rp8 import inputs, io, paths

ARCHIVES = paths.PACKAGE.parent
REQUIRED = os.environ.get("CDG_REQUIRE_ARCHIVES") == "1"
MANIFEST = inputs.manifest()
FILES = MANIFEST["files"]
# Where a copy came from is read from the manifest and never written here, so this file names no folder outside the package either.
ORIGINS_PRESENT = all((ARCHIVES / e["origin"]["path"]).is_file() for e in FILES if e["kind"] == "copied")
needs_archives = pytest.mark.skipif(
    not REQUIRED and not ORIGINS_PRESENT,
    reason="the files these copies came from are not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check",
)


THE_SCRIPT = ARCHIVES / "scripts" / "vendor_v8_inputs.py"
needs_the_script = pytest.mark.skipif(
    not REQUIRED and not THE_SCRIPT.is_file(),
    reason="the script that copies the inputs lives beside the packages and is not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check",
)


def test_inputs_hold_exactly_what_the_manifest_records():
    assert not inputs.differences(), "run: python3 -I scripts/vendor_v8_inputs.py"


def test_the_problems_are_the_differences_and_there_are_none_in_the_package_as_it_is():
    assert inputs.problems() == inputs.differences() == []


@pytest.mark.parametrize("written", ["", "{", "[]", "{}", '{"files": "x"}', '{"files": null}'])
def test_a_manifest_that_cannot_be_read_or_lists_no_files_is_a_problem_with_the_inputs_and_not_a_crash(tmp_path, monkeypatch, written):
    """The scorer and the freeze ask for the problems, and a manifest that is broken is the worst of them: nothing can then be said about what the package reads."""
    manifest = tmp_path / "INPUTS_MANIFEST.json"
    manifest.write_text(written, encoding="utf-8")
    monkeypatch.setattr(paths, "INPUTS", tmp_path)
    monkeypatch.setattr(paths, "INPUTS_MANIFEST", manifest)
    found = inputs.problems()
    assert len(found) == 1 and "INPUTS_MANIFEST.json" in found[0], found
    with pytest.raises(inputs.InputChanged, match="INPUTS_MANIFEST.json"):
        inputs.manifest()


def test_a_manifest_that_is_not_there_is_a_problem_with_the_inputs_and_says_how_to_make_one(tmp_path, monkeypatch):
    monkeypatch.setattr(paths, "INPUTS", tmp_path)
    monkeypatch.setattr(paths, "INPUTS_MANIFEST", tmp_path / "INPUTS_MANIFEST.json")
    found = inputs.problems()
    assert len(found) == 1 and "is missing" in found[0] and "vendor_v8_inputs.py" in found[0]


def test_every_input_says_what_it_is_for_and_where_it_came_from():
    seen = set()
    for entry in FILES:
        path = entry["path"]
        assert path not in seen, f"{path} is listed twice"
        seen.add(path)
        assert entry["kind"] in ("copied", "fetched"), path
        assert len(entry["role"]) > 20, f"{path} does not say what it is for"
        assert len(entry["sha256"]) == 64 and entry["bytes"] > 0, path
        upstream = entry["upstream"]
        assert upstream["source"], f"{path} does not say what resource it came from"
        if entry["kind"] == "copied":
            assert entry["origin"]["path"] and entry["origin"]["sha256"] == entry["sha256"], f"{path} does not record the file it was copied from"
            earlier = entry["earlier_origin"]
            assert earlier["recorded_by"] and earlier["kind_in_version_7"] in ("copied", "derived"), f"{path} does not carry what version 7 recorded about it"
            assert earlier["kind_in_version_7"] == "copied" or earlier["derivation"], f"{path} was derived in version 7 and its recipe is not carried"
        else:
            for field in ("url", "retrieved", "release"):
                assert entry["origin"].get(field), f"{path} was fetched and does not record its {field}"


def test_no_input_is_near_the_size_a_tracked_file_may_be():
    for entry in FILES:
        assert entry["bytes"] < io.MAX_COMMITTED_BYTES, f"{entry['path']} is {entry['bytes']:,} bytes"


def test_the_whole_of_what_version_8_reads_is_small_enough_to_keep():
    total = sum(entry["bytes"] for entry in FILES)
    assert total < 25_000_000, f"the inputs are {total:,} bytes; a package anyone can clone should stay well under that"


@needs_archives
def test_every_copy_is_byte_for_byte_the_file_it_came_from():
    """The claim that version 8 reads the same data as version 7, checked rather than asserted."""
    missing, differing = [], []
    for entry in FILES:
        if entry["kind"] != "copied":
            continue
        origin = ARCHIVES / entry["origin"]["path"]
        if not origin.is_file():
            missing.append(entry["origin"]["path"])
        elif io.sha256_file(origin) != entry["sha256"]:
            differing.append(entry["origin"]["path"])
    assert not missing, f"the file a copy came from is gone: {missing}"
    assert not differing, f"a copy no longer matches the file it came from: {differing}"


@needs_archives
def test_the_script_that_copied_the_inputs_agrees_with_the_manifest():
    """The one script that touches both version 7 and this package says so too: every copy, the list of files in the manifest, and the record of what the carried methods wrote."""
    done = subprocess.run([sys.executable, "-I", str(THE_SCRIPT), "--check"], capture_output=True, text=True, cwd=ARCHIVES)
    assert done.returncode == 0, done.stdout + done.stderr


def vendor_script():
    """The script that copies the inputs, loaded as a module so that a test can point it at a changed manifest and at a git that says no. It is read from where the repository keeps it."""
    spec = importlib.util.spec_from_file_location("vendor_v8_inputs", THE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def changed_manifest(tmp_path, change) -> Path:
    record = json.loads(paths.INPUTS_MANIFEST.read_text(encoding="utf-8"))
    change(record)
    target = tmp_path / "INPUTS_MANIFEST.json"
    target.write_text(json.dumps(record, indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    return target


@needs_archives
@pytest.mark.parametrize("what", ["role", "bytes", "upstream", "earlier_origin", "origin_commit", "note", "order"])
def test_the_check_finds_a_change_anywhere_in_the_manifest_and_not_only_in_a_hash(tmp_path, monkeypatch, capsys, what):
    """The version before compared the list of paths and the hashes, so a changed role, size or origin passed. The whole manifest is rebuilt from what version 7 holds and compared byte for byte."""
    def change(record):
        first = record["files"][0]
        if what == "role":
            first["role"] += " (edited)"
        elif what == "bytes":
            first["bytes"] += 1
        elif what == "upstream":
            first["upstream"]["source"] += " (edited)"
        elif what == "earlier_origin":
            first["earlier_origin"]["recorded_by"] = "someone else"
        elif what == "origin_commit":
            first["origin"]["commit"] = "0" * 40
        elif what == "note":
            record["note"] += " (edited)"
        else:
            record["files"].reverse()

    module = vendor_script()
    assert module.check() == 0, "the manifest as committed is what the script writes"
    monkeypatch.setattr(module, "MANIFEST", changed_manifest(tmp_path, change))
    capsys.readouterr()
    assert module.check() == 1
    assert "is not what this script writes" in capsys.readouterr().out


@needs_archives
def test_a_manifest_that_names_no_commit_is_refused(tmp_path, monkeypatch, capsys):
    module = vendor_script()
    monkeypatch.setattr(module, "MANIFEST", changed_manifest(tmp_path, lambda record: record.update(taken_from_commit="")))
    assert module.check() == 1
    assert "names no commit" in capsys.readouterr().out


@needs_archives
def test_the_check_works_from_the_commit_the_manifest_records_and_not_from_what_git_says_now(monkeypatch):
    """A shallow clone, which is what the continuous check gets, cannot say which commit last changed version 7's inputs. The check must not ask."""
    module = vendor_script()
    monkeypatch.setattr(module, "commit_of_version_7_inputs", lambda: (_ for _ in ()).throw(AssertionError("the check asked git which commit last changed the inputs")))
    monkeypatch.setattr(module, "commit_is_here", lambda commit: None)
    assert module.check() == 0


@needs_archives
def test_the_check_says_when_the_commit_it_is_told_is_not_in_the_history(monkeypatch, capsys):
    module = vendor_script()
    monkeypatch.setattr(module, "commit_is_here", lambda commit: False)
    assert module.check() == 1
    assert "is not in this repository" in capsys.readouterr().out


@needs_archives
def test_the_check_says_when_the_files_at_the_recorded_commit_are_not_the_files_that_were_copied(monkeypatch, capsys):
    module = vendor_script()
    monkeypatch.setattr(module, "commit_is_here", lambda commit: True)
    monkeypatch.setattr(module, "file_at_commit", lambda commit, path: b"not the file")
    assert module.check() == 1
    assert "is not the file that was copied" in capsys.readouterr().out


@needs_the_script
def test_a_shallow_clone_or_a_missing_git_cannot_say_whether_the_commit_is_here(monkeypatch):
    module = vendor_script()
    def answer(out, code=0):
        return lambda *args: subprocess.CompletedProcess([], code, stdout=out, stderr="")

    monkeypatch.setattr(module, "git", answer("true\n"))
    assert module.commit_is_here("a" * 40) is None
    monkeypatch.setattr(module, "git", answer("", 128))
    assert module.commit_is_here("a" * 40) is None

    def no_git(*args):
        raise FileNotFoundError("git")

    monkeypatch.setattr(module, "git", no_git)
    assert module.commit_is_here("a" * 40) is None


@needs_the_script
@pytest.mark.parametrize("failure", ["no git", "git fails", "no commit", "uncommitted changes"])
def test_copying_refuses_to_record_a_commit_it_cannot_name(monkeypatch, failure):
    """A manifest with an empty commit passes every later check and says nothing, so copying stops instead of writing one."""
    module = vendor_script()

    def git(*args):
        if failure == "no git":
            raise FileNotFoundError("git")
        if args[0] == "log":
            return subprocess.CompletedProcess([], 128 if failure == "git fails" else 0, stdout="" if failure != "uncommitted changes" else "a" * 40 + "\n", stderr="fatal: not a git repository")
        return subprocess.CompletedProcess([], 0, stdout=" M the/folder/x.csv\n" if failure == "uncommitted changes" else "", stderr="")

    monkeypatch.setattr(module, "git", git)
    with pytest.raises(SystemExit) as stopped:
        module.commit_of_version_7_inputs()
    assert str(stopped.value), "it says why"


def test_what_version_7_derived_is_copied_and_says_so():
    """The one table version 7 derived from three archived tables is copied here and not made again, and the manifest keeps the recipe so that nobody has to guess where it came from."""
    derived = [e for e in FILES if e["kind"] == "copied" and e["earlier_origin"]["kind_in_version_7"] == "derived"]
    assert [e["path"] for e in derived] == ["cdg_catalog/gene_catalog.csv"]
    assert "atlas.json" in derived[0]["earlier_origin"]["derivation"]


# The tables that the answer list built after the freeze is made from, and the notice that one of its sources asks to be shipped with them.
BLOCK_E_FETCHED = [f"block_e_sources/{name}" for name in ("MEDIC_NOTICE.md", "drugcentral_drugs.csv.gz", "drugcentral_indications.csv.gz", "hgnc.csv.gz", "medic_drugs.csv.gz", "medic_edges.csv.gz",
                                                          "mondo_terms.csv.gz", "orphanet_genes.csv.gz", "orphanet_matches.csv.gz", "orphanet_metabolic.csv.gz")]


def test_what_was_fetched_is_the_structure_keys_the_genetic_rescue_table_the_matrix_tables_the_phenotype_tables_and_the_tables_of_the_new_answer_list_and_the_manifest_says_who_asked_for_what_and_how_much_came_back():
    """A file that version 7 did not hold is fetched by a script that is kept, and the manifest says what it asked for, what answered, and where the script is."""
    fetched = {e["path"]: e for e in FILES if e["kind"] == "fetched"}
    assert sorted(fetched) == sorted(["library/catalogue_structure_keys.csv.gz", "model/metabolite_structure_keys.csv.gz", "networks/genetic_rescue.csv.gz",
                                      "networks/matrix_drug_entries.csv.gz", "networks/matrix_gene_disease.csv.gz", "networks/matrix_scores.csv.gz", "networks/phenotype_gene_terms.csv.gz",
                                      "networks/phenotype_terms.csv.gz", *BLOCK_E_FETCHED])
    for path, entry in fetched.items():
        origin = entry["origin"]
        assert origin["script"] == "scripts/fetch_v8_inputs.py", path
        assert (ARCHIVES / origin["script"]).is_file() or not THE_SCRIPT.is_file(), f"{path}: the script that fetched it is not where the manifest says"
        assert 0 < origin["answered"] <= origin["asked_for"], f"{path}: asked for {origin['asked_for']}, answered {origin['answered']}"
        assert origin["retrieved"][:2] == "20", path
        if path.endswith("structure_keys.csv.gz"):
            assert origin["url"].startswith("https://pubchem.ncbi.nlm.nih.gov/"), path
            assert origin["answered"] / origin["asked_for"] > 0.9, f"{path}: PubChem answered for fewer than nine in ten"
        elif "genetic_rescue" in path:
            # What was asked is the rows of the Alliance's file that say one gene rescues another, and what answered is the rows of them that stand for genes of this package: a share that says how much of
            # the model organisms' findings reaches a human gene here, not how well a service answered, so no share is required.
            assert origin["url"].startswith("https://download.alliancegenome.org/"), path
            assert [item["url"].split("/")[4] for item in origin["read"]] == ["INTERACTION-GEN", "ORTHOLOGY-ALLIANCE"], f"{path}: the two files it was made from are recorded"
            assert all(item["bytes"] > 0 and len(item["sha256"]) == 64 for item in origin["read"]), path
        elif path.startswith("networks/phenotype_"):
            # Both are made of the two files of one release of the Human Phenotype Ontology, which are pinned by their size and their hash, and the record names the licence the files are kept under.
            assert origin["url"].startswith("https://github.com/obophenotype/human-phenotype-ontology/releases/download/v"), path
            assert [item["url"].rsplit("/", 1)[1] for item in origin["read"]] == ["hp.obo", "genes_to_phenotype.txt"] and origin["licence"].startswith("the licence of the HPO"), path
            assert all(item["bytes"] > 0 and len(item["sha256"]) == 64 for item in origin["read"]), path
        elif path in BLOCK_E_FETCHED:
            # Each is made of a dump, a release or an archive that is named by its address, its release and its licence, and each record names every file it was made of, with its size and its hash.
            assert origin["licence"] and origin["release"] and origin["url"].startswith("https://"), path
            assert origin["read"] and all(item["bytes"] > 0 and len(item["sha256"]) == 64 and item["url"].startswith("https://") for item in origin["read"]), path
        else:
            # The three tables of MATRIX are made of files that are pinned by commit or release, and each record names every file it was made of, with its size and its hash.
            assert path.startswith("networks/matrix_") and all(item["bytes"] > 0 and len(item["sha256"]) == 64 and item["url"].startswith("https://") for item in origin["read"]), path


def test_the_gene_catalog_covers_every_cdg_gene():
    with open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 198, f"the catalog holds {len(rows)} genes"
    assert len({r["gene"] for r in rows}) == 198
    for column in ("gene", "disorder", "default_direction"):
        assert all(r[column] for r in rows), f"a gene has no {column}"
    assert {r["default_direction"] for r in rows} <= {"LoF", "GoF", "mixed", "unresolved"}


def test_the_answer_keys_that_were_opened_are_kept_apart_from_the_rest():
    """Blocks C and D sit in their own folder, so the rule about who may read them is a rule about one folder and not about four file names."""
    opened = sorted(p.name for p in paths.USED_BLOCKS.iterdir() if p.is_file())
    assert opened == ["block_c.csv", "block_c_hashes.txt", "block_d.csv", "block_d_hashes.txt"]
    unopened = sorted(p.name for p in paths.TRUTH.iterdir() if p.is_file())
    assert unopened == ["block_b.csv", "development.csv"]


def test_the_manifest_records_the_release_the_copies_were_taken_from():
    commit = MANIFEST["taken_from_commit"]
    assert len(commit) == 40 and all(c in "0123456789abcdef" for c in commit), "the manifest records the commit the copies were taken from"
    assert "reads nothing outside its own folder" in MANIFEST["note"]


def test_the_manifest_is_the_only_file_in_inputs_that_is_not_an_input():
    recorded = {Path(entry["path"]) for entry in FILES}
    found = {p.relative_to(paths.INPUTS) for p in paths.INPUTS.rglob("*") if p.is_file()}
    assert found - recorded == {Path("INPUTS_MANIFEST.json")}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the pages say the answers were made from
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A reader asked what the lists are based on, if not on CDG genes. The pages answer by naming the sources, so the names are held here to the files, in both directions:
# every kind of source a family's files hold is named, and no kind is named that they do not hold. The check is here because only the tests of the inputs may name the lists that were opened.

# How a row of an answer list names its source, in the order it is looked for: the published table is a paper too, and is told from the others by its number.
KIND_OF_SOURCE = (
    ("GeneReviews", "GeneReviews"), ("FDA", "FDA"), ("EMA", "EMA"), ("CPIC", "CPIC"), ("ChEMBL", "ChEMBL"), ("DDIEM", "DDIEM"),
    ("PMID:33845862", "table"), ("PMID:", "papers"),
)
OLDER_LISTS = {
    "development": (paths.TRUTH / "development.csv",),
    "seen_before": (paths.TRUTH / "block_b.csv", paths.USED_BLOCKS / "block_c.csv", paths.USED_BLOCKS / "block_d.csv"),
}
WEAK_EVIDENCE = ("4", "5", "4 to 5")     # a case series or an expert's opinion: the grades below a trial


def rows_of(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def kind_of_source(source: str) -> str:
    for start, kind in KIND_OF_SOURCE:
        if source.strip().startswith(start):
            return kind
    raise AssertionError(f"a source that the pages have no word for: {source[:40]!r}")


@pytest.mark.parametrize("family", sorted(OLDER_LISTS))
def test_the_pages_name_every_kind_of_source_an_older_list_was_made_from_and_no_kind_it_was_not(family):
    from rp8.pages import parts
    found = {kind_of_source(row["source"]) for path in OLDER_LISTS[family] for row in rows_of(path)}
    assert set(parts.SOURCES_OF[family]) == found, (family, sorted(found), sorted(parts.SOURCES_OF[family]))


def test_the_pages_name_the_two_tables_the_first_look_was_made_from_and_no_other():
    from rp8.pages import parts
    report = json.loads((paths.BENCHMARK_OUTPUTS / "block_e_report.json").read_text(encoding="utf-8"))
    found = {name.strip() for said in report["answers_by_source"] for name in said.split("+")}
    assert set(parts.SOURCES_OF["first_look"]) == found, (sorted(found), sorted(parts.SOURCES_OF["first_look"]))


def test_every_kind_of_source_the_pages_name_has_words_and_the_words_are_in_the_line_of_its_list():
    from rp8.pages import parts
    assert set(parts.SOURCE_NAMES) == {kind for _start, kind in KIND_OF_SOURCE} | {"DrugCentral", "MeDIC"}
    for family, kinds in parts.SOURCES_OF.items():
        line = parts.sources_line(family)
        assert all(parts.SOURCE_NAMES[kind] in line for kind in kinds), family
        assert not any(parts.SOURCE_NAMES[kind] in line for kind in parts.SOURCE_NAMES if kind not in kinds), f"{family} names a source it was not made from: {line}"


def test_most_answers_on_the_older_lists_rest_on_expert_opinion_and_case_reports_as_the_pages_say():
    """A statement of the limit of the older lists, held to the grades the rows carry. It is read of both families together and of each, so that neither can be the one that carries the sentence."""
    from rp8.pages import parts
    assert "expert opinion and case reports" in parts.HOW_THE_OLDER_LISTS_WERE_MADE
    for family, files in OLDER_LISTS.items():
        rows = [row for path in files for row in rows_of(path)]
        weak = sum(1 for row in rows if row["evidence_level"].strip() in WEAK_EVIDENCE)
        assert weak * 2 > len(rows), f"{family}: {weak} of {len(rows)} rows rest on opinion or a case series, which is not most"


def test_most_of_the_diseases_of_the_first_look_are_not_metabolic_as_the_pages_say():
    from rp8.pages import parts
    report = json.loads((paths.BENCHMARK_OUTPUTS / "block_e_report.json").read_text(encoding="utf-8"))
    together = report["together"]
    assert together["kept, of them an inborn error of metabolism"] * 2 < together["kept"], together
    assert "not metabolic" in parts.ABOUT_THE_DISEASES["first_look"]
