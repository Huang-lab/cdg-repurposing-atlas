"""Tests of the live public site: what `standalone_reports/` holds, how `vercel.json` serves it, and what the documents at the root of the repository say about it.

Run from the repository root: python -I -m pytest -q site/tests

This is the one place that knows what is published today.
`site/latest.json` names the folder of finished pages that `site/publish.py` copies into `standalone_reports/`, and every test here reads that folder, never a version package.
A version's own pages are checked by that version's tests; the pages of version 7 are kept in `repurposing_v7/public/` and checked by its tests.
The pages of version 6 and of the versions before it were removed from the repository, and `site/earlier_addresses.json` keeps the addresses they answered (`JOURNEY.md` says where the pages went).

Three of these tests carry on what the tests of earlier packages, since removed, used to ask of the live site, and say so where they do:
`test_the_served_folder_is_the_folder_of_pages_that_latest_names` and `test_every_address_of_vercel_json_opens_a_file_that_is_served` carry on the route and configuration checks of
the tests of the site of version 6 and of version 5, and `test_the_documents_at_the_root_describe_the_site_that_is_served` carries on what the tests of
versions 4 and 5 asked of `README.md` and `AGENTS.md`.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

SITE_DIR = Path(__file__).resolve().parents[1]
REPO = SITE_DIR.parent
SERVED = REPO / "standalone_reports"
EM_DASH = chr(0x2014)
ROOT_DOCUMENTS = ("README.md", "AGENTS.md", "ARCHIVES.md", "JOURNEY.md")

sys.path.insert(0, str(SITE_DIR))
import publish  # noqa: E402


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def vercel() -> dict:
    return json.loads(read(REPO / "vercel.json"))


def test_the_served_folder_is_the_folder_of_pages_that_latest_names():
    """Nothing is built or edited in the served folder: it is a copy of one folder of finished pages, and `site/latest.json` names that folder."""
    source = publish.source_dir()
    assert not publish.differences(source), "run: python3 -I site/publish.py"


def test_publishing_is_the_only_way_a_file_reaches_the_served_folder():
    """The check mode of the publisher is what the previous test relies on, so it must notice a served file that the source folder does not hold."""
    result = subprocess.run([sys.executable, "-I", str(SITE_DIR / "publish.py"), "--check"], capture_output=True, text=True, cwd=REPO)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "standalone_reports/ is" in result.stdout


def test_vercel_serves_the_folder_that_is_published_and_asks_crawlers_to_stay_away():
    v = vercel()
    assert REPO / v["outputDirectory"] == SERVED, "vercel.json serves standalone_reports/"
    assert v.get("framework") is None and v.get("buildCommand") is None, "the site is a folder of finished pages and is not built by Vercel"
    headers = {h["key"]: h["value"] for block in v["headers"] for h in block["headers"]}
    assert headers["X-Robots-Tag"] == "noindex, nofollow" and headers["X-Content-Type-Options"] == "nosniff"
    assert "Referrer-Policy" in headers and "X-Frame-Options" in headers
    assert "Disallow: /" in read(SERVED / "robots.txt")


def test_a_deploy_from_the_command_line_uploads_the_served_folder_and_its_configuration_and_nothing_else():
    """The repository is mostly the packages and their inputs, which no page needs, so a deploy that uploaded all of it would be slow and could be refused for its size.

    `git ls-files --ignored` is asked about every file the repository tracks. It reads the patterns the way git reads them, which is how the Vercel documentation says its own file is read ("works similarly to a
    .gitignore"), and the tool's own matcher is not run here: the first upload of a deploy says how many megabytes it sends, and that is about thirteen, where hundreds would mean the file was read differently.
    """
    if not (REPO / ".git").exists():
        pytest.skip("this is not a clone of the repository, so there is no list of tracked files to ask")
    listed = lambda *flags: {name for name in subprocess.run(["git", "ls-files", "-z", *flags], cwd=REPO, capture_output=True, text=True, check=True).stdout.split("\0") if name}  # noqa: E731
    tracked, ignored = listed(), listed("--cached", "--ignored", "--exclude-from=.vercelignore")
    uploaded = tracked - ignored
    assert uploaded == {name for name in tracked if name == "vercel.json" or name.startswith("standalone_reports/")}, sorted(uploaded)[:8]
    assert {"vercel.json", "standalone_reports/index.html", "standalone_reports/tables/gene_summary.csv"} <= uploaded


def test_every_address_of_vercel_json_opens_a_file_that_is_served():
    """An address that opens nothing is a broken link for everyone who kept it, so every rewrite ends at a served file and every redirect ends at a served file or at another address."""
    v = vercel()
    served = {("/" + str(p.relative_to(SERVED))) for p in SERVED.rglob("*") if p.is_file()}
    sources = [r["source"] for r in v.get("rewrites", []) + v.get("redirects", [])]
    assert len(sources) == len(set(sources)), "an address is answered twice"
    for r in v.get("rewrites", []):
        assert r["destination"] in served, f"{r['source']} opens {r['destination']}, which is not served"
    rewrite_sources = {r["source"] for r in v.get("rewrites", [])}
    for r in v.get("redirects", []):
        assert r["destination"] in served or r["destination"] in rewrite_sources or r["destination"] == "/", f"{r['source']} sends a reader to {r['destination']}, which opens nothing"
        assert r["source"] not in served, f"{r['source']} is both a served file and a redirect"


def test_every_address_an_earlier_version_published_still_leads_somewhere():
    """A link somebody kept, or a bookmark, or a citation in a paper, must not become a dead end because a new version was published.

    Every file the site of version 6 served, and every short address it answered, is either served again under the same name or redirected to the page that replaces it.
    The pages of that site are no longer in the repository, so what they answered is read from `site/earlier_addresses.json`, which was written from the folder they were kept in before it was removed.
    """
    served = {("/" + str(p.relative_to(SERVED))) for p in SERVED.rglob("*") if p.is_file()}
    answered = served | {r["source"] for r in vercel().get("rewrites", [])} | {r["source"] for r in vercel().get("redirects", [])}
    earlier = json.loads(read(SITE_DIR / "earlier_addresses.json"))
    files, short = earlier["files_the_site_of_version_6_served"], earlier["short_addresses_that_were_published"]
    assert len(files) >= 20 and len(short) >= 10, "the list of earlier addresses has been emptied, which would let any link die"
    missing = [name for name in files if "/" + name not in answered]
    assert not missing, f"these files were served before and now lead nowhere: {missing}"
    for address in short:
        assert address in answered, f"{address} was published once and now leads nowhere"


def test_every_file_the_site_of_version_7_served_is_served_again_under_the_same_name_or_redirected():
    """The same promise for version 7, whose pages and tables are kept whole in `repurposing_v7/public/`.

    Version 8 writes the table of approved-medicine leads in two parts, because one file would be too large, so the address that version 7 served for it is redirected to the start page, which lists every table.
    """
    served = {("/" + str(p.relative_to(SERVED))) for p in SERVED.rglob("*") if p.is_file()}
    answered = served | {r["source"] for r in vercel().get("rewrites", [])} | {r["source"] for r in vercel().get("redirects", [])}
    old_site = REPO / "repurposing_v7" / "public"
    assert (old_site / "index.html").is_file(), "the pages of version 7 are kept where this test reads them"
    gone = [address for address in ("/" + str(p.relative_to(old_site)) for p in sorted(old_site.rglob("*")) if p.is_file()) if address not in answered]
    assert not gone, f"these files were served by version 7 and now lead nowhere: {gone}"


def test_the_documents_at_the_root_describe_the_site_that_is_served():
    """What the review tests of versions 4 and 5 (since removed) asked of the root documents, asked here where the live site is known."""
    for name in ROOT_DOCUMENTS:
        text = read(REPO / name)
        assert EM_DASH not in text, f"{name} uses an em dash"
        for path in ("/" + "Users/", "/" + "home/"):
            assert path not in text, f"{name} names a folder of somebody's machine"
        for target in re.findall(r"\]\(([^)#:]+)\)", text):
            assert (REPO / target).exists(), f"{name} links to {target}, which does not exist"
    readme = read(REPO / "README.md")
    assert "non-commercial research use only" in readme.lower(), "the README states the terms of use"
    assert "not blind" in readme, "the README says that the benchmark blocks are not blind"
    assert "never a clinical recommendation" in readme, "the README says what a lead is not"


def test_every_sentence_with_a_figure_in_what_came_out_is_a_line_of_the_results_word_for_word_or_is_made_from_the_facts():
    """The README is written by hand, so what keeps a typed figure from drifting from the one the pages show is that none is typed freely.

    A sentence with a figure in it is either a line of `RESULTS.md`, which the package generates and tests against the facts, or one of the three below, which are made here from the facts file that every page is made from.
    """
    package = publish.source_dir().parent
    facts = json.loads(read(package / "outputs" / "facts" / "facts.json"))
    results = set(read(package / "RESULTS.md").splitlines())
    genes, leads, safeguards = facts["genes"], facts["leads"], facts["safeguards"]
    from_the_facts = {
        f"Every one of the {genes['all']} genes has a lead, and {genes['with_a_published_record']} have something already published for them.",
        f"{leads['shown_first']:,} of the {leads['all']:,} leads are shown first, and a cap governs what is seen first and never what exists.",
        f"{safeguards['pairs']} gene and intervention pairs across {safeguards['genes']} genes are never proposed, because somebody has recorded them as tried without benefit, harmful, or to be avoided.",
    }
    assert genes["with_anything"] == genes["all"], "every gene has a lead, which is what the first sentence says"
    readme = read(REPO / "README.md")
    assert "\n## What came out\n" in readme, "the README has the section this test reads, under that heading"
    section = readme.split("\n## What came out\n")[1].split("\n## ")[0]
    quoted, made = 0, set()
    for line in section.splitlines():
        text = re.sub(r"^\s*(?:\d+\.\s+)?", "", line).replace("**", "").strip()
        # What a reader meets is the words of a link and never its address, and the name of a file or a command is not a figure, so the digit of `repurposing_v8` is not one.
        met = re.sub(r"`[^`]*`", "", re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text))
        if not re.search(r"\d", met):
            continue
        if text in results:
            quoted += 1
        else:
            assert text in from_the_facts, f"a figure in the README that is neither a line of the results nor made from the facts: {text[:110]}"
            made.add(text)
    assert quoted >= 6 and made == from_the_facts, "the README quotes the results and says each of the three that come from the facts"


def test_the_documents_at_the_root_put_each_sentence_on_its_own_line():
    """What the public-pages test of version 6 (since removed) asked of the first two documents, asked here, where documents that describe the live site belong, and now of every root document."""
    for name in ROOT_DOCUMENTS:
        in_code = False
        for line in read(REPO / name).splitlines():
            if line.lstrip().startswith("```"):
                in_code = not in_code
                continue
            if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
                continue
            body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
            body = re.sub(r"`[^`]*`", "x", body)
            assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"{name}: two sentences on one line: {line[:110]}"


ARCHIVE_TEST_FOLDERS = (Path("repurposing_v7") / "tests",)
READS = (".read_bytes()", ".read_text()", ".exists()", ".is_file()", ".iterdir()", ".glob(", "read(")


def test_no_test_of_an_archived_package_reads_the_folder_that_is_served():
    """An archived package is checked against its own files, never against the live site, so that publishing a new version cannot break it.

    A test of an archived package may still name `standalone_reports/` to say that its code must never write there; what it may not do is read what is served.
    """
    for folder in ARCHIVE_TEST_FOLDERS:
        for path in sorted((REPO / folder).glob("test_*.py")):
            for number, line in enumerate(read(path).splitlines(), 1):
                if "standalone_reports" not in line or line.lstrip().startswith("#"):
                    continue
                assert not any(call in line for call in READS), f"{folder / path.name}:{number} reads the folder that is served: {line.strip()[:100]}"


def test_the_terms_of_use_are_on_every_page_a_visitor_opens():
    pages = sorted(p for p in SERVED.rglob("*.html"))
    assert pages, "the site serves at least one page"
    for page in pages:
        assert "non-commercial research use only" in read(page).lower(), page.name
