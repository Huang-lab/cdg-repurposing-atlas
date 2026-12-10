"""The four pages and the files beside them: the start page, the report page, the gene browser and the slides.

What a reader sees is checked here as the reader sees it, with the figures taken from the report card and the facts and never from the page's own code.
The pages are plain words, with no name of a file, a column, a score or a block in front of the reader. Every figure beside a dot is a figure of the score.
A range that crosses chance is never drawn as a win. The licence of the Human Phenotype Ontology is kept where it asks to be. Every link goes to a file that is served.
The gene browser keeps every published record and every reason, and puts the reasons back exactly as the table has them.
And the pages are what the facts build now and the same whatever the hash seed, so that a page nobody rebuilt cannot be served.

The pages are read as text nodes, the way a reader meets them, so that a sentence cannot be cut by the tag beside it and a list of words cannot be mistaken for a sentence.
The real browser checks (sizes, contrast, tap targets, overflow, both themes) are the script of the repository that opens each page in Chrome, and not a unit test.
"""
from __future__ import annotations

import ast
import copy
import html
import json
import os
import re
import subprocess
import sys
from html.parser import HTMLParser

import pytest

from rp8 import paths
from rp8.benchmark import report_card
from rp8.pages import deck, diagrams, explorer, figures, parts, render, shell, slides, verdict
from rp8.tables import build as tables, trail, trail_graph, trail_map, trail_sources

PAGES = ("index.html", "benchmark.html", "explorer.html", "deck.html")
STATIC = ("index.html", "benchmark.html", "deck.html")     # the gene browser is drawn by its own script from the data it carries, and is read through that data

needs_the_pages = pytest.mark.skipif(
    not paths.FACTS_FILE.is_file() or not paths.SCORED_MARKER.is_file() or not (paths.PUBLIC / "tables" / "gene_summary.csv").is_file() or not (paths.BENCHMARK_OUTPUTS / "report_card.json").is_file(),
    reason="the benchmark has not been scored and shown in this tree",
)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Reading a page
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

class TextNodes(HTMLParser):
    """The pieces of text a reader meets, one for each stretch between two tags, outside the script and the style. The title and the description are read too, because a reader meets those first."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.nodes: list[str] = []
        self._skip = 0
        self._in_title = False

    def handle_starttag(self, tag, attrs):
        if tag in ("script", "style"):
            self._skip += 1
        elif tag == "title":
            self._in_title = True
        elif tag == "meta" and dict(attrs).get("name") == "description":
            self.nodes.append(dict(attrs).get("content") or "")

    def handle_endtag(self, tag):
        if tag in ("script", "style"):
            self._skip -= 1
        elif tag == "title":
            self._in_title = False

    def handle_data(self, data):
        text = re.sub(r"\s+", " ", data).strip()
        if text and (self._in_title or not self._skip):
            self.nodes.append(text)


def text_nodes(page: str) -> list[str]:
    reader = TextNodes()
    reader.feed(page)
    return reader.nodes


def flat_text(page: str) -> str:
    return " ".join(text_nodes(page))


def strings_of(value, skip: frozenset = frozenset()):
    """Every string in a structure of lists and dicts, except what sits under a key that is named to be skipped (an identifier the page looks a thing up by, and never prints)."""
    if isinstance(value, str):
        yield value
    elif isinstance(value, list):
        for item in value:
            yield from strings_of(item, skip)
    elif isinstance(value, dict):
        for key, item in value.items():
            if key not in skip:
                yield from strings_of(item, skip)


def data_of(page: str) -> dict:
    found = re.search(r'<script id="data" type="application/json">(.*?)</script>', page, re.S)
    assert found, "the gene browser carries its data in the page"
    return json.loads(found.group(1))


@pytest.fixture(scope="module")
def facts() -> dict:
    return render._facts()


@pytest.fixture(scope="module")
def built(facts) -> dict:
    """The four pages, built now from the facts and kept in memory only."""
    return {"index.html": render.landing(facts), "benchmark.html": render.benchmark(facts), "explorer.html": explorer.build(facts), "deck.html": deck.build(facts)}


@pytest.fixture(scope="module")
def card() -> dict:
    return json.loads((paths.BENCHMARK_OUTPUTS / "report_card.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The pages are what the facts build now
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_pages
@pytest.mark.parametrize("name", PAGES)
def test_the_page_that_is_served_is_the_page_the_facts_build_now(built, name):
    served = (paths.PUBLIC / name).read_text(encoding="utf-8")
    assert served == built[name], f"{name} is not what the facts build: run the pages stage again"


@needs_the_pages
def test_the_two_small_files_a_served_folder_needs_are_there_and_say_what_they_should(facts):
    assert (paths.PUBLIC / "robots.txt").read_text(encoding="utf-8").splitlines() == ["User-agent: *", "Disallow: /"]
    release = json.loads((paths.PUBLIC / "release.json").read_text(encoding="utf-8"))
    assert release == {"name": facts["release"]["name"], "version": facts["release"]["version"], "terms": facts["release"]["terms"],
                       "benchmark_frozen": facts["when"]["frozen_on"], "benchmark_scored": facts["when"]["scored_on"]}
    assert "non-commercial research use only" in release["terms"].lower()


@needs_the_pages
def test_the_pages_are_the_same_whatever_the_hash_seed():
    program = (
        "import hashlib, sys; sys.path.insert(0, 'repurposing_v8');"
        "from rp8.pages import deck, explorer, render;"
        "facts = render._facts();"
        "h = lambda text: hashlib.sha256(text.encode()).hexdigest();"
        "print(hash('x') != 0);"
        "print(h(render.landing(facts)), h(render.benchmark(facts)), h(explorer.build(facts)), h(deck.build(facts)))"
    )
    seen = {}
    for seed in ("0", "1"):
        done = subprocess.run([sys.executable, "-c", program], capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": seed}, cwd=paths.PACKAGE.parent)
        assert done.returncode == 0, done.stdout + done.stderr
        seen[seed] = done.stdout.split("\n")[1]
    assert seen["0"] == seen["1"], "a page depends on the hash seed"
    assert len(seen["0"].split()) == 4


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plain words
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

# What a reader must never have to translate: the name of a file, a code from the benchmark, a code of the ontology, a name from the package, a machine path, a dash that is not a hyphen.
# Names are put together here, and not written out, so that this file does not itself name what the rest of the package must not.
THE_CITATION_OF_THE_ONTOLOGY = "Nucleic Acids Res. 2024;52(D1):D1333-D1346. doi:10.1093/nar/gkad1005."
NOT_IN_FRONT_OF_A_READER = {
    "the name of a file": r"\b[\w-]+\.(?:csv|json|py|md|html|txt|yaml|toml)\b",
    "a code of the Human Phenotype Ontology": r"\bHP:\d+",
    "a score code": r"\b[A-Z]\d\b",
    "a kind of lead by its key": r"\b[a-z]+/[A-Z]\d\b",
    "a block of answers": r"\bBlock [A-E]\b|" + "used" + r"[_ ]blocks|block[_ ][a-e]\b(?!\w)",
    "a name from the package": r"\b[a-z]+_[a-z_]+\b|\brp\d\b|\bstage \d\b|PROTOCOL|\bMANIFEST\b",
    "a machine path": r"/(?:Users|home|tmp|private|var)/\w|\b[A-Z]:\\",
    "a dash that is not a hyphen": "\u2014",
    "a value the code forgot to fill": r"\bnan\b|\bNaN\b|\bundefined\b|\{\{|\}\}|\bNone\b(?! of\b)|\[object|%s|\{[a-z_]+\}",
}


def broken_rules_in(nodes: list[str], leave_out: tuple[str, ...] = ()) -> list[str]:
    found = []
    for node in nodes:
        node = node.replace(THE_CITATION_OF_THE_ONTOLOGY, "")
        for what, pattern in NOT_IN_FRONT_OF_A_READER.items():
            if what in leave_out:
                continue
            match = re.search(pattern, node)
            if match:
                found.append(f"{what}: {match.group(0)!r} in {node[:100]!r}")
    return found


@needs_the_pages
@pytest.mark.parametrize("name", STATIC)
def test_a_page_says_nothing_a_reader_would_have_to_translate(built, name):
    assert broken_rules_in(text_nodes(built[name])) == [], f"{name} says what a reader would have to translate"


@needs_the_pages
def test_the_gene_browser_says_nothing_a_reader_would_have_to_translate_either(built):
    """The gene browser draws its words from the data it carries. The names of things (a medicine, a quotation of a paper) are the sources' own words and are left alone."""
    page = built["explorer.html"]
    assert broken_rules_in(text_nodes(page)) == []
    data = data_of(page)
    own_words = ("kinds", "words", "rules", "methods", "standing_in", "tables", "tracks", "hpo", "facts")
    lookups = frozenset({"key", "kinds", "grade", "files", "name"})        # what a page looks a thing up by: the key of a method, the kinds it proposes, the grade of a backup, the name and the files of a table
    said = [text for key in own_words if key != "words" for text in strings_of(data[key], lookups)]
    for gene in data["genes"].values():
        for found in gene["t"].values():
            for lead in found["main"] + [lead for _, shown, _ in found["expl"] for lead in shown]:
                said.extend(lead.get("k", []) + ([lead["l"]] if "l" in lead else []))
    # the words are made of the names of things as well, and a name such as vitamin B6 is not a code of the score: a kind of lead by its key is what is looked for in them
    assert broken_rules_in(said, leave_out=("a score code",)) == []
    assert broken_rules_in(data["words"], leave_out=("a score code",)) == []
    # the script itself, which is the other place a page keeps words, holds none of what the package keeps to itself either
    script = "\n".join(re.findall(r"<script>(.*?)</script>", page, re.S))
    assert not re.search(r"HP:\d|" + "used" + "_blocks|\u2014", script)


@needs_the_pages
@pytest.mark.parametrize("name", STATIC)
def test_a_sentence_never_starts_in_lower_case_after_a_full_stop_and_never_counts_one_of_anything_in_the_plural(built, name):
    nodes = text_nodes(built[name])
    lower = [node for node in nodes if re.search(r"[a-z)%]\. [a-z]", node)]
    assert lower == [], "a sentence was joined to the next one in lower case"
    plural_of_one = [node for node in nodes if re.search(r"(?<![\d.,/-])1 (?:leads|genes|groups|methods|rules|pairs|records|answers|treatments|times|kinds)\b", node)]
    assert plural_of_one == [], "1 of anything is said in the singular"
    doubled = [node for node in nodes if re.search(r"\b(\w+) \1\b", node, re.I) and not re.search(r"\b(?:that that|had had)\b", node)]
    assert doubled == [], "a word is said twice in a row"


@needs_the_pages
def test_no_figure_is_typed_into_the_code_of_a_page():
    """A figure on a page comes from the facts. A string of the code that says '8 times' or 'twelve leads' is a figure that would stay when the facts moved.

    The docstrings are not read, because they are not on a page. Counts of steps that are the same whatever the data says ('Four steps, in order') are not figures of the data, and are not flagged.
    """
    noun = r"(?:genes?|leads?|groups?|methods?|rules?|pairs?|records?|answers?|treatments?|nutrients?|medicines?|slides?|times|points|lists?)"
    number_words = r"(?:ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|seventy|eighty|ninety|hundred|thousand|million)"
    typed = [re.compile(rf"(?<![\w.#%-])\d[\d,]*(?:\.\d+)?\s+{noun}\b"), re.compile(r"(?<![\w.#%-])\d[\d,]*\s+of\s+(?:the\s+)?\d"), re.compile(rf"\b{number_words}\s+(?:of\s+)?{noun}\b", re.I),
             re.compile(rf"\b{number_words}\s+(?:of|from)\s+(?:the|each|every|its|these|those)\b", re.I), re.compile(r"(?<![\w.#-])\d+(?:\.\d+)?%(?![\w;)])")]
    found = []
    for path in sorted(paths.CODE.glob("pages/*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        docstrings = {id(node.body[0].value) for node in ast.walk(tree) if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
                      and node.body and isinstance(node.body[0], ast.Expr) and isinstance(node.body[0].value, ast.Constant) and isinstance(node.body[0].value.value, str)}
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings:
                if re.search(r"[{;]\s*[\w-]+\s*:", node.value) and "px" in node.value or re.search(r"\b(?:left|right|width|top|height|background-size|margin|padding)\s*:", node.value):
                    continue                       # the styles of a page are not words
                if node.value in ("0%",):
                    continue                       # the formatter of a share says that nothing is nothing
                for pattern in typed:
                    for match in pattern.finditer(node.value):
                        if match.group(0) == "1 lead" and "1 lead in" in node.value:
                            continue               # "about 1 lead in 110" is how a rate is said, and the 110 is not typed
                        found.append(f"{path.name}:{node.lineno}: {match.group(0)!r}")
    assert found == [], "figures typed into the code of a page: " + "; ".join(found[:12])


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the pages say is what the score says
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def figures_of_the_score(value, out: set) -> set:
    """Every pair of (known treatments, leads) that the card or the facts hold."""
    if isinstance(value, dict):
        if isinstance(value.get("hits"), int) and isinstance(value.get("leads"), int):
            out.add((value["hits"], value["leads"]))
        for item in value.values():
            figures_of_the_score(item, out)
    elif isinstance(value, list):
        for item in value:
            figures_of_the_score(item, out)
    return out


@needs_the_pages
@pytest.mark.parametrize("name", ("benchmark.html", "deck.html", "index.html"))
def test_every_count_of_leads_on_a_page_is_a_count_of_the_score(built, facts, card, name):
    """'12 of 45 leads' is on a page only if the score counted 12 known treatments among 45 leads, somewhere: a page cannot say a count the score never made."""
    known = figures_of_the_score(card, set()) | figures_of_the_score(facts, set())
    seen = set()
    for node in text_nodes(built[name]):
        for hits, leads in re.findall(r"(\d[\d,]*) of (?:its |the )?(\d[\d,]*) leads?\b(?! shown first)", node):
            pair = (int(hits.replace(",", "")), int(leads.replace(",", "")))
            seen.add(pair)
            assert pair in known, f"{pair[0]} of {pair[1]} leads is on {name} and is no count of the score"
    assert seen, f"{name} shows no count of leads at all"


def rows_of_the_plots(page: str) -> list[dict]:
    """Every row of every dot plot: its tag, the end points of its line, where its chance mark sits, and whether it draws a dot."""
    rows = []
    for row in re.split(r'<div class="plot-row">', page)[1:]:
        row = row.split("</div>", 1)[0] if "</span></div>" not in row else row.split("</span></div>", 1)[0]
        tag = re.search(r'<span class="tag [^"]*">([^<]*)</span>', row)
        whisk = re.search(r'class="plot-whisk" style="left:([\d.]+)%;width:([\d.]+)%"', row)
        chance = re.search(r'class="plot-chance" style="left:([\d.]+)%"', row)
        rows.append({"tag": html.unescape(tag.group(1)) if tag else "", "dot": 'class="plot-dot"' in row, "chance": float(chance.group(1)) if chance else None,
                     "left": float(whisk.group(1)) if whisk else None, "right": float(whisk.group(1)) + float(whisk.group(2)) if whisk else None,
                     "says": html.unescape(re.sub(r"<[^>]+>", " ", row))})
    return rows


@needs_the_pages
def test_a_range_that_crosses_chance_is_never_drawn_as_a_win_and_a_figure_that_cannot_be_told_draws_no_dot(built):
    seen = {"better than guessing": 0, "not distinguishable from guessing": 0, "worse than guessing": 0}
    for name in ("benchmark.html", "deck.html"):
        for row in rows_of_the_plots(built[name]):
            tag = re.sub(r"^\w+: ", "", row["tag"])
            if "gained a known treatment" in row["says"]:
                continue                                    # a row of the other picture, which has no tag: how many genes gained a treatment, and its own range
            if not row["dot"]:
                assert tag in ("", "too few to tell", "cannot be tested"), f"a row tagged {tag!r} on {name} draws no dot"
                continue
            assert row["chance"] is not None and row["left"] is not None, "a dot is drawn with the range around it and the line of chance beside it"
            if tag == "better than guessing":
                assert row["left"] > row["chance"], f"{name}: a range that reaches chance is tagged as better than guessing"
                seen[tag] += 1
            elif tag == "not distinguishable from guessing":
                assert row["left"] <= row["chance"] <= row["right"] + 0.01, f"{name}: a range that does not reach chance is tagged as not distinguishable from it"
                seen[tag] += 1
            elif tag == "worse than guessing":
                assert row["right"] < row["chance"], f"{name}: a range that reaches chance is tagged as worse than guessing"
                seen[tag] += 1
            else:
                raise AssertionError(f"{name}: a dot is drawn for a row tagged {tag!r}")
    assert seen["better than guessing"] and seen["not distinguishable from guessing"], seen


@needs_the_pages
def test_every_sentence_of_the_verdict_is_said_on_the_start_page_and_the_report_says_the_ones_that_belong_to_it(built, facts):
    said = verdict.lines(facts)
    squeeze = lambda text: re.sub(r"\s+", " ", text)  # noqa: E731
    start, report = (squeeze(flat_text(built[name])) for name in ("index.html", "benchmark.html"))
    for key, value in said.items():
        for sentence in strings_of(value):
            if key == "plain_comparison":
                assert squeeze(sentence) in report, f"the report does not say: {sentence[:90]!r}"       # the comparison of version 7 is context, and belongs beside its table
            else:
                assert squeeze(sentence) in start, f"the start page does not say: {sentence[:90]!r}"
    assert squeeze(said["standard"]) in report and squeeze(said["published_records"]) in report
    for track in said["too_small"]:
        assert squeeze(said["too_small"][track]) in report


def slide_texts(facts: dict) -> dict[str, str]:
    """What a reader meets on each slide, by the slide's name."""
    return {slide_id: flat_text(markup) for slide_id, _, markup in slides.build_slides(facts).slides}


@needs_the_pages
def test_the_slides_say_what_the_verdict_says_in_the_figures_and_in_the_words_that_name_the_result(facts):
    """A slide is short, so it does not carry the sentences of the verdict. It carries the figures they are made of, and the words that name each result are chosen by the same rule."""
    said, texts, head, constants = verdict.lines(facts), slide_texts(facts), facts["benchmark"]["headline"], facts["benchmark"]["constants"]
    for track in said["together"]:
        found = head["first_look"][track]["together"]
        one = texts[f"question-one-{track}"]
        assert parts.times(found["lift"]) in one and f"{found['hits']:,} of {found['leads']:,} leads" in one
        assert parts.times_range(found["lift_low"], found["lift_high"]) in one
        swap, particular = found["slot_swap"], found["particular"]
        stands = verdict.how_it_stands(swap)
        two = texts[f"question-two-swap-{track}"]
        assert {"ahead": "a clear gain", "none": "no clear gain", "behind": "a loss"}[stands] in two
        assert figures.SWAP_TAGS[stands][1] in two and parts.swap_counts(swap).capitalize() in two
        assert parts.signed_share(swap["net_share"], exact=True) in two and parts.points(swap["smallest_gap_detectable"]) in two
        opening = {"ahead": "They also added", "behind": "They fell behind", "none": "They did not clearly add"}[stands]
        assert said["adds_to_the_common_list"][track].startswith(opening), "the sentence and the slide name the swap by one rule"
        found_some = verdict.particular_stands(particular)
        assert figures.PARTICULAR_TAGS[found_some][1] in texts[f"question-two-particular-{track}"]
        assert f"{particular['found']:,} of {particular['genes']:,} genes" in texts[f"question-two-particular-{track}"]
        assert (f"for {particular['found']:,} of them" in said["adds_to_the_common_list"][track]) and ("which a list of common treatments cannot do" in said["adds_to_the_common_list"][track]) == (found_some == "found")
        plain = found["against_the_common_list"]
        assert parts.signed_share(plain["difference"], exact=True) in texts[f"plain-comparison-{track}"], "the comparison of version 7 is kept as context"
        assert "context" in texts[f"plain-comparison-{track}"]
        assert parts.signed_share(swap["net_share"], exact=True) in said["adds_to_the_common_list"][track]
        assert parts.signed_range(swap["low"], swap["high"]) in said["adds_to_the_common_list"][track]
    assert constants["slot_swap_k"] >= 1
    for track in said["too_small"]:
        floor = head["first_look"][track]["floor"]
        assert f"{floor['genes']:,} of the {floor['needs_genes']:,} needed" in texts[f"too-small-{track}"]
    if said["standout"]:
        found = facts["methods"]["standing"]["first_look"][next(iter(said["standout"]))]
        assert f"{found['hits']:,} of {found['leads']:,}" in texts["highest-figure"] and parts.times(found["lift"]) in texts["highest-figure"]
        if found["method"] in facts["methods"]["that_speak_for_no_cdg_gene"]:
            assert "The method with the highest figure is one of them." in texts["highest-figure"], "a highest figure that belongs to a method with nothing for the CDG genes says so"


@needs_the_pages
def test_the_picture_of_the_result_has_the_tag_of_every_question_for_every_track_and_says_which_list_it_rests_on(facts):
    text = slide_texts(facts)["verdict"]
    for track in report_card.TRACKS:
        held = head_for(facts, track)
        swap, particular = held["together"]["slot_swap"], held["together"]["particular"]
        assert figures.SWAP_TAGS[verdict.how_it_stands(swap)][1] in text and figures.PARTICULAR_TAGS[verdict.particular_stands(particular)][1] in text
        assert parts.swap_counts(swap) in text
    blind = verdict.blind_tracks(facts)
    assert text.count("blind") >= len(blind) * 3 and "an upper limit" in text, "each answer says whether it is blind or an upper limit"


def head_for(facts: dict, track: str) -> dict:
    """The figures the picture of the result takes for a track: the first look where it can be called blind, and otherwise the lists seen before."""
    head = facts["benchmark"]["headline"]
    return head["first_look"][track] if head["first_look"][track]["can_be_called_blind"] else head["seen_before"][track]


@needs_the_pages
def test_the_verdict_is_made_of_the_facts_and_of_nothing_else(facts):
    said = verdict.lines(facts)
    head = facts["benchmark"]["headline"]
    for track, found in said["together"].items():
        together = head["first_look"][track]["together"]
        assert f"{together['hits']:,} of {together['leads']:,}" in found.replace(" medicine leads", "").replace(" nutrient leads", "") or f"{together['hits']:,}" in found
        assert f"{together['leads']:,}" in found
    for track, found in said["adds_to_the_common_list"].items():
        swap = head["first_look"][track]["together"]["slot_swap"]
        clear = "ahead" if swap["low"] > 0 else "behind" if swap["high"] < 0 else "none"
        wanted = {"ahead": "They also added", "behind": "They fell behind", "none": "They did not clearly add"}[clear]
        assert found.startswith(wanted), "the opening says what the range of the swap says and nothing else"
        assert f"first {facts['benchmark']['constants']['top']} places" in found and f"{swap['genes']:,}" in found
        assert (f"could only have seen a gap of about {parts.points(swap['smallest_gap_detectable'])}" in found) == (clear == "none"), "the smallest gap is said where a result is not clear"
    for track, found in said["plain_comparison"].items():
        against = head["first_look"][track]["together"]["against_the_common_list"]
        assert found.startswith("For context, the comparison that version 7 made") and parts.signed_share(against["difference"], exact=True) in found
    for track in said["too_small"]:
        assert not head["first_look"][track]["can_be_called_blind"], "only a list that is too small to call blind is said to be"
    for track in said["together"]:
        assert head["first_look"][track]["can_be_called_blind"], "only a list that can be called blind is said to be"


@needs_the_pages
def test_the_start_page_counts_are_the_facts(built, facts):
    start = flat_text(built["index.html"])
    for text in (f"{facts['genes']['all']:,}", f"{facts['genes']['with_anything']:,}", f"{facts['leads']['shown_first']:,}", f"{facts['leads']['all']:,}",
                 f"{facts['leads']['removed_by_a_rule']:,}", f"{facts['safeguards']['pairs']:,}" if "pairs" in facts["safeguards"] else f"{facts['genes']['all']:,}"):
        assert text in start, f"{text} is not on the start page"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the licences ask for
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_pages
def test_the_acknowledgement_of_the_ontology_has_its_statement_its_release_and_its_citation_where_the_licence_asks(built, facts):
    statement, citation = facts["credits"]["hpo"]["statement"], facts["credits"]["hpo"]["citation"]
    manifest = json.loads(paths.INPUTS_MANIFEST.read_text(encoding="utf-8"))
    releases = {entry["origin"]["release"] for entry in manifest["files"] if "Human Phenotype Ontology" in entry["origin"].get("release", "")}
    assert len(releases) == 1, "one release of the ontology is read, and the pages say which"
    release = re.search(r"release (v[\d-]+)", releases.pop()).group(1)
    assert f"(release {release})" in statement and statement.startswith("This product uses the Human Phenotype Ontology")
    assert "human-phenotype-ontology.org" in statement and "Gargano" in citation and "Nucleic Acids Res" in citation
    benchmark, slides = flat_text(built["benchmark.html"]), flat_text(built["deck.html"])
    assert statement in benchmark and citation in benchmark
    card_of_phenotype = re.search(r'<section class="card meth" id="method-phenotype".*?</section>', built["benchmark.html"], re.S)
    assert card_of_phenotype, "the method that reads the ontology has a card"
    assert statement in flat_text(card_of_phenotype.group(0)), "the card of the method that reads the ontology carries the statement"
    assert citation in flat_text(card_of_phenotype.group(0)), "the card of the method that reads the ontology carries the citation"
    sources = re.search(r"<section[^>]*>(?:(?!</section>).)*Sources, and what their licences ask to be shown.*?</section>", built["deck.html"], re.S)
    assert sources and statement in flat_text(sources.group(0)) and citation in flat_text(sources.group(0)), "the slide of sources carries the statement and the citation"
    assert statement in slides
    credits = re.search(r'<section class="card"[^>]*id="credits".*?</section>', built["benchmark.html"], re.S)
    assert credits and statement in flat_text(credits.group(0)) and citation in flat_text(credits.group(0)), "the credits of the report carry the statement and the citation"
    for name in PAGES:
        footer = re.search(r'<footer class="foot".*?</footer>', built[name], re.S)
        if name != "deck.html":
            assert footer and statement not in flat_text(footer.group(0)), f"the foot of {name} does not carry the statement: it is given where it is most relevant, and not on every page"
    assert statement not in flat_text(built["index.html"]), "the start page does not carry the acknowledgement of the ontology"
    data = data_of(built["explorer.html"])
    assert data["hpo"] == {"statement": statement, "citation": citation}
    assert "DATA.hpo.statement" in built["explorer.html"] and "DATA.hpo.citation" in built["explorer.html"], "the gene browser prints them on the card of that method"
    assert statement in html.unescape(data["credits"]) and 'id="credits"' in built["explorer.html"], "and in the credits of its Methods tab"


@needs_the_pages
def test_every_licence_the_manifest_records_for_what_is_shown_is_stated_and_only_those(built, facts):
    stated = flat_text(built["deck.html"]) + " " + flat_text(built["benchmark.html"])
    for entry in facts["credits"].values():
        if isinstance(entry, dict) and entry.get("licence"):
            assert entry["licence"].lower() in stated.lower(), f"the licence {entry['licence']!r} is not stated"     # a licence that starts a sentence starts with a capital
    for licence in re.findall(r"CC BY(?:-SA)? [\d.]+", stated):
        assert any(licence in str(entry) for entry in facts["credits"].values()), f"{licence} is stated and the manifest does not record it"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Links and what loads
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_pages
@pytest.mark.parametrize("name", PAGES)
def test_every_link_goes_to_a_file_that_is_served_or_to_a_place_on_the_page_and_nothing_is_loaded_from_elsewhere(built, name):
    page = built[name]
    for target in re.findall(r'href="([^"]+)"', page):
        if target.startswith(("http://", "https://", "mailto:")) or "' +" in target or "+ '" in target:
            continue
        if target.startswith("#"):
            if not target.startswith("#/") and not target[1:].isdigit():
                assert f'id="{target[1:]}"' in page, f"{name}: {target} points to nothing on the page"
            continue
        assert (paths.PUBLIC / target.split("#")[0]).is_file(), f"{name} links to {target}, which is not served"
    assert "Content-Security-Policy" in page and "default-src 'none'" in page
    assert not re.search(r"<(?:script|img|iframe|link|source|video|audio)\b[^>]*\b(?:src|href)\s*=\s*[\"']?(?:https?:)?//", page, re.I), "nothing is loaded from another site"
    assert 'name="robots" content="noindex' in page or "noindex" in page


@needs_the_pages
def test_every_file_the_gene_browser_links_to_is_served_and_is_the_file_that_holds_the_gene(built):
    data = data_of(built["explorer.html"])
    for entry in data["tables"]:
        for name in entry["files"]:
            assert (paths.PUBLIC / "tables" / name).is_file(), f"{name} is not served"
    holds = {}
    for name in ("approved_drug_leads", "nutrient_leads"):
        for path in tables.table_files(name):
            for row in tables.read_file(path):
                holds.setdefault((name, row["gene"]), path.name)
    for gene, found in data["genes"].items():
        for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")):
            if found["t"][track]["file"]:
                assert holds[(name, gene)] == found["t"][track]["file"], f"{gene}: the link to the rest of its leads goes to a file that does not hold them"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The gene browser keeps every record and every reason
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_pages
def test_the_gene_browser_holds_every_published_record_and_every_report_of_symptom_relief_of_every_gene(built):
    data = data_of(built["explorer.html"])
    summary = {row["gene"]: row for row in tables.read_rows("gene_summary")}
    assert sorted(data["genes"]) == sorted(summary), "every gene has a page, and nothing else does"
    for gene, row in summary.items():
        records = data["genes"][gene]["rec"]
        assert sum(1 for record in records if not record["s"]) == int(row["published_records"]), f"{gene}: published records"
        assert sum(1 for record in records if record["s"]) == int(row["symptom_reports"]), f"{gene}: reports of symptom relief"
    outside = tables.read_rows("other_published_records")
    kept = {(gene, record["n"], record["w"]) for gene, found in data["genes"].items() for record in found["rec"]}
    for row in outside:
        assert (row["gene"], row["name"], row["why"]) in kept, f"{row['gene']}: {row['name']} is published and is not on its page"


@needs_the_pages
def test_the_gene_browser_puts_every_reason_back_exactly_as_the_table_has_it(built):
    """The reasons are carried as lists of phrases that are said once. Putting them back must give the sentence of the table, for every lead the page carries."""
    data = data_of(built["explorer.html"])
    words = data["words"]
    put_back = lambda ids: "".join(words[i] for i in ids)  # noqa: E731
    checked = 0
    carried_in_all = sum(len(found["main"]) + sum(len(shown) for _, shown, _ in found["expl"]) for gene in data["genes"].values() for found in gene["t"].values())
    for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")):
        rows = [row for row in tables.read_rows(name) if row["what_this_is"] == "lead"]
        by_gene: dict[str, list[dict]] = {}
        for row in rows:
            by_gene.setdefault(row["gene"], []).append(row)
        for gene, mine in by_gene.items():
            main = [row for row in mine if row["section"] == tables.MAIN]
            carried = data["genes"][gene]["t"][track]
            assert [put_back(lead["w"]) for lead in carried["main"]] == [parts.plainly(row["why"]) for row in main], f"{gene}: reasons of the main list, {track}"
            checked += len(main)
            for method, shown, rest in carried["expl"]:
                theirs = [row for row in mine if row["section"] == tables.EXPLORATORY and row["method"] == method]
                assert len(shown) + rest == len(theirs), f"{gene}: leads of {method}, {track}"
                assert [put_back(lead["w"]) for lead in shown] == [parts.plainly(row["why"]) for row in theirs if row["shown_first"] == "yes"], f"{gene}: reasons of {method}, {track}"
                checked += len(shown)
            assert carried["n"] == len(mine) and carried["nm"] == len(main)
    assert checked == carried_in_all > 1_000, "the check ran over every lead the page carries"


@needs_the_pages
def test_the_gene_browser_puts_every_step_of_every_trail_back_as_the_table_has_it(built):
    """Where a lead comes from is carried as numbers into lists of strings that are said once. Putting the steps back must give the rows of the table, for every lead the page carries.

    What the page leaves out is the identifier of a record that has no page of its own (the table has it), and any identifier that the plain words would say otherwise.
    """
    data = data_of(built["explorer.html"])
    pools, words = data["trail"], data["words"]
    put_back = lambda ids: "".join(words[i] for i in ids)  # noqa: E731
    has_a_page = {source.name for source in trail_sources.SOURCES.values() if source.has_a_page_for_each_record}
    steps_of: dict[tuple, dict[int, list[dict]]] = {}
    for row in tables.read_rows("lead_trails"):
        steps_of.setdefault((row["gene"], row["track"], row["item"]), {}).setdefault(int(row["reason"]), []).append(row)
    carried_in_all = sum(len(found["main"]) + sum(len(shown) for _, shown, _ in found["expl"]) for gene in data["genes"].values() for found in gene["t"].values())
    leads = steps = left_out = said_twice = 0
    for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")):
        by_gene: dict[str, list[dict]] = {}
        for row in tables.read_rows(name):
            if row["what_this_is"] == "lead":
                by_gene.setdefault(row["gene"], []).append(row)
        for gene, mine in by_gene.items():
            carried = data["genes"][gene]["t"][track]
            pairs = list(zip(carried["main"], [row for row in mine if row["section"] == tables.MAIN]))
            for method, shown, _ in carried["expl"]:
                pairs += list(zip(shown, [row for row in mine if row["section"] == tables.EXPLORATORY and row["method"] == method and row["shown_first"] == "yes"]))
            for lead, row in pairs:
                expected = steps_of[(gene, track, row["item"])]
                assert [reason[0] for reason in lead["tr"]] == [expected[number][0]["method"] for number in sorted(expected)], f"{gene}: the reasons of {row['name']}"
                assert all(reason[0] in {method["key"] for method in data["methods"]} for reason in lead["tr"]), f"{gene}: a reason of {row['name']} names a method the page does not know, which would blank the gene's page"
                leads += 1
                for (_, found, *_), number in zip(lead["tr"], sorted(expected)):
                    assert len(found) == len(expected[number]), f"{gene}: the steps of {row['name']}"
                    for step, theirs in zip(found, expected[number]):
                        branch, source, start, says, end, record, address, note = step
                        own, unlinked = theirs["is_a"] == trail.THE_METHODS_OWN, theirs["is_a"] == trail.AN_UNLINKED_RECORD
                        assert branch == int(theirs["branch"])
                        assert [pools["s"][start], pools["s"][says], pools["s"][end]] == [parts.plainly(theirs[key]) for key in ("from", "says", "to")], f"{gene}: {row['name']}"
                        assert (source == 0) == own and (source < 0) == unlinked and (address == 0) == (own or unlinked)
                        if not (own or unlinked):
                            assert pools["src"][source - 1] == theirs["source"] and pools["adr"][address - 1] == theirs["address"]
                        shown_record = (theirs["is_a"] == trail.A_RECORD and theirs["source"] in has_a_page and parts.plainly(theirs["record"]) == theirs["record"] and not explorer.A_CODE_NO_READER_READS.search(theirs["record"])
                                        and theirs["record"] not in (theirs["from"], theirs["to"]))
                        said_twice += 0 if own or theirs["record"] not in (theirs["from"], theirs["to"]) else 1
                        assert not (shown_record and pools["s"][record - 1] in (pools["s"][start], pools["s"][end])), f"{gene}: a record that repeats the words of its step, in {row['name']}"
                        assert (pools["s"][record - 1] == theirs["record"]) if shown_record else record == 0, f"{gene}: the record of a step of {row['name']}"
                        left_out += 0 if shown_record or own or unlinked else 1
                        assert put_back(note) == parts.plainly(theirs["note"]), f"{gene}: the note of a step of {row['name']}"
                        steps += 1
    assert leads == carried_in_all > 1_000 and steps > 10_000, "the check ran over every lead the page carries"
    assert left_out > 0, "some records are left out of the page, and the table holds them"
    assert said_twice > 1_000, "the clinical features are cited by their names in the table, and the page does not say a name twice"


@needs_the_pages
def test_the_trail_the_gene_browser_carries_says_nothing_a_reader_would_have_to_translate(built):
    """The names of things in a step (a medicine, a protein, a disease) are the sources' own words, so a name such as complement C3 is not a code of the score; everything else is held to the rules of the page."""
    data = data_of(built["explorer.html"])
    said = list(strings_of(data["trail"], frozenset({"adr"})))      # an address is what a link opens and is never printed, and the code of a clinical feature is in the ones that open its page
    assert len(said) > 10_000
    assert broken_rules_in(said, leave_out=("a score code",)) == []
    assert data["trail"]["heading"] == parts.TRAIL_HEADING and data["trail"]["legend"] == parts.TRAIL_LEGEND
    assert set(data["trail"]["src"]) <= {source.name for source in trail_sources.SOURCES.values()}
    assert all(re.fullmatch(r"https://[A-Za-z0-9./:#!?&=%_@-]+", address) for address in data["trail"]["adr"])
    assert len(data["trail"]["src"]) == len(set(data["trail"]["src"])) and len(data["trail"]["s"]) == len(set(data["trail"]["s"])), "each string is carried once"
    for text in (data["trail"]["links"], data["trail"]["links_heading"]):
        assert "a possible connection" in data["trail"]["links"] and text.strip() == text


@needs_the_pages
def test_a_lead_that_has_possible_links_in_the_graph_says_they_are_not_what_the_model_used_and_has_no_code_beside_them(built):
    data = data_of(built["explorer.html"])
    assert "not what the model used" in data["trail"]["links"]
    with_links = 0
    for gene in data["genes"].values():
        for found in gene["t"].values():
            for lead in found["main"] + [lead for _, shown, _ in found["expl"] for lead in shown]:
                for method, steps, *_ in lead["tr"]:
                    on_a_branch = [step for step in steps if step[0] > 0]
                    with_links += bool(on_a_branch)
                    assert not on_a_branch or method == "matrix", "only a reason of MATRIX has possible links beside it"
                    assert all(step[5] == 0 for step in on_a_branch), "the page names the source of a record of the graph and links to the graph, and does not print a pair of identifiers"
    assert with_links > 500


def leads_with_their_rows(data: dict):
    """Every lead the gene browser carries, beside the row of the table it was made from: (gene, list, lead, row)."""
    for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")):
        by_gene: dict[str, list[dict]] = {}
        for row in tables.read_rows(name):
            if row["what_this_is"] == "lead":
                by_gene.setdefault(row["gene"], []).append(row)
        for gene, mine in by_gene.items():
            carried = data["genes"][gene]["t"][track]
            pairs = list(zip(carried["main"], [row for row in mine if row["section"] == tables.MAIN]))
            for method, shown, _ in carried["expl"]:
                pairs += list(zip(shown, [row for row in mine if row["section"] == tables.EXPLORATORY and row["method"] == method and row["shown_first"] == "yes"]))
            for lead, row in pairs:
                yield gene, track, lead, row


@needs_the_pages
def test_the_picture_of_the_possible_links_can_be_drawn_from_the_steps_exactly_as_the_page_reads_them(built):
    """The picture is made from the steps of a link: a link of one or two steps, the drug at one end of the first, and the second joined to the first at the box between them. A word is on every arrow."""
    data = data_of(built["explorer.html"])
    pools = data["trail"]
    said = lambda index: pools["s"][index]  # noqa: E731
    assert set(pools["short"].values()) == set(trail_graph.PICTURE_SAYS.values()) and pools["warn"] in pools["short"]
    assert all(2 <= len(short) <= 26 for short in pools["short"].values()), "a word on an arrow is short, or it does not fit between two boxes"
    assert pools["columns"] == list(trail_graph.PICTURE_COLUMNS) and len(pools["columns"]) == 3
    drawn = arrows = 0
    for _, _, lead, _ in leads_with_their_rows(data):
        for _, steps, *_ in lead["tr"]:
            chains: dict[int, list[list]] = {}
            for step in steps:
                if step[0] > 0:
                    chains.setdefault(step[0], []).append(step)
            drawn += bool(chains)
            for chain in chains.values():
                assert len(chain) in (1, 2), f"{lead['n']}: a link has one step or two"
                first = {said(chain[0][2]), said(chain[0][4])}
                assert lead["n"] in first, f"{lead['n']}: the drug is at one end of the first step"
                if len(chain) == 2:
                    middle = first - {lead["n"]}
                    assert len(middle) == 1 and middle <= {said(chain[1][2]), said(chain[1][4])}, f"{lead['n']}: the second step starts from the box the first one reaches"
                for step in chain:
                    assert said(step[3]) in pools["short"], f"{lead['n']}: no short word for {said(step[3])!r}"
                    arrows += 1
    assert drawn > 500 and arrows > 1_000


@needs_the_pages
def test_every_map_of_the_chemistry_the_page_carries_draws_what_the_table_of_maps_says_and_every_reason_points_at_its_own(built):
    """A map is carried once, as numbers into the list of strings, and a reason that walks through the metabolic model points at its map by its place in the list. Putting a map back must give the rows of the table,
    and the map a reason points at must be the map that the table names on its steps."""
    data = data_of(built["explorer.html"])
    pools = data["trail"]
    said = lambda index: pools["s"][index]  # noqa: E731
    rows: dict[str, list[dict]] = {}
    for row in tables.read_rows("metabolic_maps"):
        rows.setdefault(row["map"], []).append(row)
    drawn = {name: trail_map.Map.from_rows(found) for name, found in rows.items()}

    def as_carried(picture: trail_map.Map) -> list:
        plain = parts.plainly
        return [0 if picture.side == trail_map.LEFT else 1, [explorer.ARROW_CLASS[picture.joins.kind], plain(picture.joins.text)],
                [[explorer.BOX_CLASS[box.kind], plain(box.text), plain(box.note) if box.note else None] for box in picture.boxes],
                [[explorer.ARROW_CLASS[arrow.kind], plain(arrow.text), 0 if arrow.points == trail_map.RIGHT else 1] for arrow in picture.arrows]]

    def put_back(carried: list) -> list:
        side, joins, boxes, arrows = carried
        return [side, [said(joins[0]), said(joins[1])], [[said(kind), said(name), said(note) if note >= 0 else None] for kind, name, note in boxes], [[said(kind), said(words), direction] for kind, words, direction in arrows]]

    assert len(pools["maps"]) == len(drawn) > 100 and [put_back(carried) for carried in pools["maps"]] == [as_carried(drawn[name]) for name in sorted(drawn)], "the maps are carried in the order of their names, as the table has them"
    assert pools["chem"] == {"heading": trail_map.HEADING, "about": trail_map.ABOUT, "stopped": trail_map.STOPPED_WORDS, "records": trail_map.RECORDS_HEADING, "label": trail_map.LABEL, "item": trail_map.THE_ITEM}
    named = {(row["gene"], row["track"], row["item"], int(row["reason"])): row["map"] for row in tables.read_rows("lead_trails")}
    pointed = reasons = 0
    for gene, track, lead, row in leads_with_their_rows(data):
        for number, reason in enumerate(lead["tr"], 1):
            expected = named[(gene, track, row["item"], number)]
            reasons += 1
            assert (len(reason) == 3) == bool(expected), f"{gene}: the reason {number} of {row['name']} points at a map exactly where the table names one"
            if expected:
                pointed += 1
                assert put_back(pools["maps"][reason[2]]) == as_carried(drawn[expected]), f"{gene}: the map of the reason {number} of {row['name']}"
    assert reasons > 8_000 and pointed > 1_000, "the check ran over every lead the page carries, and a good many of them walk through the model"
    assert all(len(carried[2]) >= 2 and len(carried[3]) == len(carried[2]) - 1 for carried in pools["maps"]), "a lane has an arrow between every two of its boxes"


@needs_the_pages
def test_a_medicine_can_be_looked_up_by_its_name_and_by_its_chembl_record_when_it_has_one_and_a_nutrient_is_not_offered_the_look_up(built):
    data = data_of(built["explorer.html"])
    lookup = data["lookup"]
    assert lookup["heading"] == parts.LOOKUP_HEADING and lookup["note"] == parts.LOOKUP_NOTE and lookup["links"] == [list(pair) for pair in parts.LOOKUP_LINKS]
    assert "advice for a patient" in lookup["note"]
    for label, address in lookup["links"]:
        assert address.startswith("https://") and set(re.findall(r"\{(\w+)\}", address)) in ({"name"}, {"id"}), address
        assert label.strip() == label and 3 <= len(label) <= 40
    assert [set(re.findall(r"\{(\w+)\}", address)) for _, address in lookup["links"]].count({"id"}) == 1, "one link is by the ChEMBL record and the rest are by name"
    with_a_record = without = 0
    for _, track, lead, row in leads_with_their_rows(data):
        asked = re.match(r"CHEMBL([0-9]+)(?:::|$)", row["item"]) if track == "drug" else None
        assert lead.get("i") == (int(asked.group(1)) if asked else None), f"{row['name']}: the ChEMBL number of {row['item']}"
        with_a_record += bool(asked)
        without += track == "drug" and not asked
    assert with_a_record > 1_000 and without > 0, "most medicines have a ChEMBL record and a few are named by a code of the lists' own"


@needs_the_pages
def test_what_the_gene_browser_says_of_a_kind_of_lead_is_what_the_card_says(built, card):
    data = data_of(built["explorer.html"])
    by_name = {kind["kind"]: (method["method"], kind) for method in card["cards"] for kind in method["kinds_of_lead"]}
    assert sorted(data["kind_names"]) == sorted(by_name) or len(data["kind_names"]) == len(by_name)
    for method in data["methods"]:
        found = next(c for c in card["cards"] if c["method"] == method["key"])
        assert method["t"] == found["title"] and method["of"] == found["of_cdg_genes"] and method["g"] == found["speaks_for_cdg_genes"]
        assert method["test"] == found["can_be_tested"]
        for track in report_card.TRACKS:
            assert method["head"][track]["blind"] == (found["headline"][track]["family"] == "first_look")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Every method and resource has words, and the slides can be moved through
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_pages
def test_every_input_and_every_overlap_a_card_names_has_plain_words(card):
    for found in card["cards"]:
        for name in found["inputs"]:
            assert "_" not in parts.input_name(name) and parts.input_name(name), f"{found['method']}: input {name}"
        for track in report_card.TRACKS:
            for family in report_card.FAMILIES:
                for entry in found["by_list"][family][track]["leakage"]:
                    said = parts.leakage_words(entry)
                    assert said.endswith(".") and not broken_rules_in([said]), f"{found['method']}: {said[:90]}"


@needs_the_pages
def test_the_slides_can_be_moved_through_the_way_the_earlier_slides_could(built):
    page = built["deck.html"]
    sections = re.findall(r"<section class=\"(?:dark|light)\"", page)
    assert len(sections) >= 20
    for needed in ("ArrowRight", "ArrowLeft", "requestFullscreen", "@media print", 'id="gridbtn"', 'id="next"', 'id="count"', "window.__show", "window.__n"):
        assert needed in page, f"the slides lack {needed}"
    numbers = re.findall(r'<p class="pg" data-n="(\d+)"></p>', page)
    assert [int(n) for n in numbers] == list(range(1, len(sections) + 1)), "every slide carries its own number, in order"
    assert flat_text(page).count("For non-commercial research use only") >= 2


@needs_the_pages
def test_the_start_page_and_the_report_say_non_commercial_research_use_only_and_never_a_clinical_recommendation(built):
    for name in PAGES:
        text = flat_text(built[name]).lower()
        assert "non-commercial research use only" in text, name
        assert "clinical recommendation" in text or "medical advice" in text, name


CREDIT_LINK = '<a href="http://precisionomics.org/" target="_blank" rel="noopener noreferrer">http://precisionomics.org/</a>'


def test_the_credit_names_the_developer_and_the_address_exactly_as_the_author_gave_them():
    assert shell.CREDIT_NAME == "Kuan-lin Huang"
    assert shell.CREDIT_ADDRESS == "http://precisionomics.org/"
    assert shell.credit() == f"Developed by Kuan-lin Huang at {CREDIT_LINK}"


@needs_the_pages
@pytest.mark.parametrize("name", ("index.html", "benchmark.html", "explorer.html"))
def test_a_reading_page_ends_with_who_developed_it_in_the_footer_and_nothing_visible_follows(built, name):
    page = built[name]
    footer = re.search(r'<footer class="foot">(.*?)</footer>(.*)', page, re.S)
    assert footer, f"{name} has no footer"
    inside, after = footer.groups()
    assert page.count(CREDIT_LINK) == 1, f"{name} must carry the credit once"
    assert re.search(r'<span class="credit">Developed by Kuan-lin Huang at ' + re.escape(CREDIT_LINK) + r"</span>\s*$", inside), f"{name}: the credit is not the last line of the footer"
    # What follows the footer is the data and the scripts, which a reader never sees.
    assert not re.search(r"<(?:p|div|span|a|h[1-6]|li|footer)\b", re.sub(r"<script\b.*?</script>", "", after, flags=re.S)), f"{name}: something visible follows the footer"


@needs_the_pages
def test_the_slides_name_the_developer_on_the_cover_and_on_the_slide_that_closes_the_story_and_on_no_other(built):
    page = built["deck.html"]
    assert page.count(CREDIT_LINK) == 2
    holders = [slide_id for slide_id, _, markup in slides.build_slides(render._facts()).slides if CREDIT_LINK in markup]
    assert holders == ["cover", "at-the-bench"]
    assert "Developed by Kuan-lin Huang at http://precisionomics.org/" in flat_text(page)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The slides: a picture, a few words, and one rule for what a result is called
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_gap_that_rounds_to_nothing_carries_no_sign_and_a_range_says_its_unit_once():
    assert parts.signed_share(0.0004, exact=True) == "0.0 points" and parts.signed_share(-0.0004, exact=True) == "0.0 points" and parts.signed_share(0.0004) == "0.0 points"
    assert parts.signed_share(0.176471, exact=True) == "+17.6 points" and parts.signed_share(-0.037037, exact=True) == "-3.7 points"
    assert parts.signed_share(0.388889) == "+39 points" and parts.signed_share(0.0301) == "+3.0 points"
    assert parts.signed_range(-0.037037, 0.317073) == "-3.7 to +31.7 points" and parts.signed_range(0.0, 0.388889) == "0.0 to +38.9 points"
    assert parts.times_range(4.2, 14.18) == "4.2 to 14", "the unit is said once, by the words beside the range"


def test_what_the_swap_did_is_said_in_genes_and_never_says_that_none_lost_one_as_a_number():
    assert parts.swap_counts({"gained": 5, "lost": 1, "genes": 34}) == "5 genes gained a known treatment and 1 lost one, of 34"
    assert parts.swap_counts({"gained": 13, "lost": 0, "genes": 66}) == "13 genes gained a known treatment and none lost one, of 66"
    assert parts.swap_counts({"gained": 0, "lost": 2, "genes": 10}) == "no gene gained a known treatment and 2 lost one, of 10"
    assert parts.swap_counts({"gained": 1, "lost": 0, "genes": 3}) == "1 gene gained a known treatment and none lost one, of 3"


def test_two_kinds_of_mark_never_share_a_square_and_are_spread_from_end_to_end():
    for total, first, second in ((34, 5, 1), (66, 13, 0), (61, 9, 1), (10, 0, 3), (7, 3, 4), (40, 20, 20), (5, 0, 0)):
        gained, lost = diagrams.marks_of_two(total, first, second)
        assert len(gained) == first and len(lost) == second and not gained & lost, (total, first, second)
        assert all(0 <= place < total for place in gained | lost)
    marks = set().union(*diagrams.marks_of_two(34, 5, 1))
    assert min(marks) < 34 / 5 and max(marks) >= 34 - 34 / 5 - 1, "the marks are spread from end to end, so that where one sits means nothing"
    assert diagrams.spread(10, 0) == set() and diagrams.spread(10, 10) == set(range(10)) and diagrams.spread(10, 99) == set(range(10))
    markup = diagrams.squares_two(34, 5, 1)
    assert markup.count("sq gain") == 5 and markup.count("sq lost") == 1 and markup.count('<i class="sq') == 34
    row = diagrams.squares_row(55, 44, tone="stop")
    assert row.count("sq on stop") == 44 and row.count('<i class="sq') == 55


def test_a_row_of_squares_fills_the_width_it_is_given_and_never_more():
    for total in (12, 22, 28, 34, 55, 66):
        size = diagrams.fitted(total, 1696, 8)
        assert size * total + 8 * (total - 1) <= 1696 and size <= 64, total
        if size < 64:
            assert (size + 1) * total + 8 * (total - 1) > 1696, f"{total} squares are as wide as the width allows"


def test_the_short_form_of_each_limit_keeps_what_the_full_sentence_is_about(facts):
    full = facts["benchmark"]["limits"]
    assert len(slides.SHORT_LIMITS) == len(full) + 1, "the limits of the report, and the one that this package adds itself"
    for anchor, sentence in zip(slides.LIMIT_ANCHORS, full, strict=True):
        assert anchor in sentence, f"{anchor!r} is not in the full limit {sentence[:60]!r}"
    for (_glyph, short), anchor in zip(slides.SHORT_LIMITS, slides.LIMIT_ANCHORS, strict=False):
        assert anchor in short, f"the short limit {short!r} has lost its subject, {anchor!r}"
    assert all(glyph in diagrams.ICONS for glyph, _ in slides.SHORT_LIMITS)


@needs_the_pages
def test_the_slides_are_named_and_in_order_and_the_last_section_is_for_the_reader_who_wants_the_counting(facts):
    made = slides.build_slides(facts)
    names = [slide_id for slide_id, _, _ in made.slides]
    assert len(names) == len(set(names)), "each slide has its own name"
    starts = [index for index, _ in made.sections]
    assert starts == sorted(starts) and starts[0] == 0 and len(set(starts)) == len(starts)
    assert [name for _, name in made.sections][-1] == "For experts"
    for slide_id, title, markup in made.slides:
        assert title and re.search(r"<h[12]\b", markup), slide_id
    expert = names[starts[-1]:]
    assert {"how-counted", "how-asked"} <= set(expert), "how a figure is counted, and how question two is asked, are said once, at the end"
    assert not {"how-counted", "how-asked"} & set(names[:starts[-1]])


@needs_the_pages
def test_no_slide_is_a_wall_of_words(facts):
    """The slides were too heavy with text, so each carries a picture and a few words. A table of tags and a plot with its counts are the two kinds that may carry more."""
    made = slides.build_slides(facts)
    starts = [index for index, _ in made.sections]
    tables_and_plots = {"methods", "question-two-lists-drug", "question-two-lists-nutrient"}
    for index, (slide_id, _title, markup) in enumerate(made.slides):
        words = len(flat_text(markup).split())
        ceiling = 290 if slide_id in tables_and_plots else 200
        assert words <= ceiling, f"slide {index + 1} ({slide_id}) has {words} words"
    assert starts, "there are sections"


@needs_the_pages
def test_a_slide_names_the_three_kinds_of_list_as_the_report_does(facts):
    texts = slide_texts(facts)
    for slide_id, text in texts.items():
        lowered = text.lower()
        assert "unopened" not in lowered and "list built after the freeze" not in lowered, f"{slide_id} gives the first look another name"
    kinds = texts["measured-against"]
    assert "First look" in kinds and "Seen before" in kinds and "Built on" in kinds
    assert "never opened before" in kinds and "Only the first look can be blind" in kinds


@needs_the_pages
def test_the_slides_hold_to_the_rules_for_plain_words_that_the_pages_hold_to(facts):
    for slide_id, text in slide_texts(facts).items():
        assert not re.search(r"\bp\s*[=<]\s*0|\bCI\b|\bAUROC\b|\bSE\b", text), f"{slide_id} has a statistic's symbol in front of a reader"
        assert not re.search(r"\b[a-z_]+\.(?:csv|json|py|gz)\b", text), f"{slide_id} names a file"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the review of the pages found
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_this_package_writes_no_long_dash_of_its_own_in_a_file_of_tests_or_pages():
    """A long dash in a test is how a long dash is found in a page, and the rule of this repository is the plain dash. A test that has to name one writes its code point."""
    for path in [*(paths.PACKAGE / "tests").glob("test_v8_pages.py"), *(paths.PACKAGE / "rp8" / "pages").glob("*.py")]:
        assert "\u2014" not in path.read_text(encoding="utf-8").replace("\\u2014", ""), f"{path.name} writes a long dash"


def test_data_written_into_a_script_cannot_end_the_script_or_open_a_comment():
    nasty = {"quote": "a </script><script>x()</script> and <!-- and ]]> and & and \u2028 and \u2029", "more": ["</SCRIPT>", {"k": "<b>bold</b>"}]}
    text = shell.safe_json(nasty)
    assert not any(mark in text for mark in "<>&"), "no mark that a parser of html reads can be left in the data"
    assert json.loads(text) == nasty, "the escapes read back as the same data"
    assert "\\u003c/script\\u003e" in text


@needs_the_pages
def test_the_data_block_of_the_gene_browser_holds_no_angle_bracket_and_still_reads_back(built):
    block = re.search(r'<script id="data" type="application/json">(.*?)</script>', built["explorer.html"], re.S).group(1)
    assert not any(mark in block for mark in "<>&")
    assert data_of(built["explorer.html"])["hpo"]["statement"].startswith("This product uses the Human Phenotype Ontology")


def test_the_slides_write_what_they_put_in_a_script_the_same_safe_way():
    source = (paths.PACKAGE / "rp8" / "pages" / "deck.py").read_text(encoding="utf-8")
    assert "json.dumps" not in source and "safe_json(" in source


def test_the_gene_browser_and_the_start_page_find_a_symbol_without_regard_to_case_and_name_the_gene_as_the_data_does(built):
    """The one symbol with a lower case letter in it is the reason: whatever is typed or linked is put in capitals to be looked up, and so cannot be found in the data as it is written."""
    page = built["explorer.html"]
    assert "var UPPER = {}" in page and "UPPER[typed.toUpperCase()]" in page and "UPPER[asked.toUpperCase()]" in page
    assert "GENES[g]" not in page.split("function open()")[1].split("box.addEventListener")[0], "the gene a reader typed is not looked up as typed"
    start = built["index.html"]
    assert "known[o.value.toUpperCase()] = o.value" in start and "function real()" in start
    assert ".trim().toUpperCase(); }" not in start, "what is typed is not changed to capitals before it is used in an address"


def test_an_address_that_names_a_gene_shows_that_gene_and_one_that_names_none_says_so(built):
    page = built["explorer.html"]
    block = page.split("function fromHash()")[1].split("window.addEventListener('hashchange'")[0]
    assert "try { asked = decodeURIComponent(gene[1]); } catch" in block, "an address that is badly escaped does not stop the page"
    assert "matching().indexOf(name) < 0" in block and "state.q = ''; state.only = ''" in block, "a search left over does not hide the gene that was asked for"
    assert "state.q = asked" in block, "an address that names no gene is shown as a search that finds nothing"


def test_reports_of_symptom_relief_are_listed_whether_or_not_a_method_proposed_a_lead(built):
    detail = built["explorer.html"].split("function geneDetail()")[1].split("function matching()")[0]
    assert detail.count("reportsHtml") == 3, "defined once, and listed both when there are leads and when there are none"
    assert "No method proposed anything for" in detail.split("reportsHtml;")[0] or "+ reportsHtml;" in detail


@needs_the_pages
def test_a_blind_track_whose_methods_together_cannot_be_told_gets_a_slide_that_says_so_and_claims_no_lift(facts):
    track = verdict.blind_tracks(facts)[0]
    made = copy.deepcopy(facts)
    made["benchmark"]["headline"]["first_look"][track]["together"].update({"enough_to_tell": False, "label": "too few to tell", "lift": None, "lift_low": None, "lift_high": None})
    text = slide_texts(made)[f"question-one-{track}"]
    assert "too few to tell" in text and "times as often" not in text and "better than" not in text
    assert "too few to tell" in verdict.lines(made)["together"][track]
    assert "too few leads to tell" in slide_texts(made)["verdict"], "and so does the picture of the whole result"


@needs_the_pages
def test_a_blind_track_where_the_methods_were_worse_than_guessing_is_named_by_its_label_and_a_rate_of_none_is_not_divided(facts):
    track = verdict.blind_tracks(facts)[0]
    made = copy.deepcopy(facts)
    made["benchmark"]["headline"]["first_look"][track]["together"].update({"hits": 0, "rate": 0.0, "low": 0.0, "high": 0.01, "lift": 0.0, "lift_low": 0.0, "lift_high": 3.0, "label": "worse than guessing"})
    text = slide_texts(made)[f"question-one-{track}"]
    assert "worse than guessing" in text and "of the leads was a known treatment" not in text and "better than guessing" not in text
    assert verdict.lines(made)["together"][track].endswith("That is worse than guessing.")


@needs_the_pages
def test_a_blind_track_where_the_methods_could_not_be_told_from_guessing_does_not_headline_a_lift(facts):
    track = verdict.blind_tracks(facts)[0]
    made = copy.deepcopy(facts)
    made["benchmark"]["headline"]["first_look"][track]["together"].update({"label": "not distinguishable from guessing"})
    text = slide_texts(made)[f"question-one-{track}"]
    assert "not distinguishable from guessing" in text and "as often as picking at random" not in text.split("the range the counts allow")[0].replace("times as often as picking at random: ", "")


@needs_the_pages
def test_every_overlap_a_sentence_names_is_on_the_slide_whichever_track_it_is_on(facts):
    said = verdict.flagged(facts)
    shown = verdict.overlaps(facts)
    assert len(said) == len(shown) and shown, "a sentence for each method and track, made from one list"
    text = slide_texts(facts)["overlap"]
    for card, track, entries in shown:
        assert card["title"] in text and parts.TRACK_WORDS[track] in text, f"{card['method']} on {track} is not on the slide"
        for entry in entries:
            assert f"{entry['answers_from_it']:,} of {entry['answers']:,}" in text
    assert any(track not in verdict.blind_tracks(facts) for _card, track, _entries in shown), "the data has an overlap on a track that is not blind, which the slide used to leave out"


@needs_the_pages
def test_an_overlap_on_a_track_that_is_not_blind_is_on_the_slide_when_it_is_the_only_one(facts):
    made = copy.deepcopy(facts)
    blind = verdict.blind_tracks(made)
    for card in made["report"]["cards"]:
        for track in blind:
            card["by_list"]["first_look"][track]["leakage"] = []
    assert verdict.flagged(made), "an overlap is still named"
    text = slide_texts(made)["overlap"]
    assert "Some answers come from sources a method reads" in text and "EMA assessment reports" in text


@needs_the_pages
def test_a_list_with_no_answers_divides_nothing_where_an_overlap_is_put_in_words(facts):
    entry = next(entry for card in facts["report"]["cards"] for found in card["by_list"]["first_look"].values() for entry in found["leakage"])
    empty = {**entry, "answers": 0, "answers_from_it": 0}
    assert parts.share_of_answers(empty) == 0.0 and parts.share_of_answers(entry) == entry["answers_from_it"] / entry["answers"]
    assert "0 of the 0" in parts.leakage_words(empty)
    made = copy.deepcopy(facts)
    for card in made["report"]["cards"]:
        for found in card["by_list"]["first_look"].values():
            found["leakage"] = [{**e, "answers": 0, "answers_from_it": 0} for e in found["leakage"]]
    assert verdict.flagged(made) and slide_texts(made)["overlap"]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A figure that may be partly what its method was given says so wherever it is read
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def overlaps_in_the_card(found: dict, track: str, family) -> list:
    """What the card file holds for a method on a list and a track, read as the file has it and not through the code that draws a page. A figure counted on no list has none."""
    return found["by_list"][family][track]["leakage"] if family else []


def slide_markups(facts: dict) -> dict[str, str]:
    return {slide_id: markup for slide_id, _, markup in slides.build_slides(facts).slides}


def a_figure(**more) -> dict:
    return {"leads": 40, "hits": 4, "groups": 9, "enough_to_tell": True, "label": "better than guessing", "rate": 0.1, "low": 0.04, "high": 0.2, "chance_rate": 0.001,
            "lift": 100.0, "lift_low": 40.0, "lift_high": 200.0, **more}


CAUTION = 'class="tag tag-flag"'


def test_the_caution_beside_a_figure_is_one_tag_and_one_sentence_under_the_plot_and_neither_where_no_row_has_it():
    marked, plain = figures.lift_row("One", "first look", a_figure(), caution=True), figures.lift_row("Two", "first look", a_figure())
    assert marked["caution"] == parts.OVERLAP_TAG and plain["caution"] == "", "a row is plain unless it is said to carry the caution"
    one = parts.lift_plot([marked, plain], scale=(0.1, 1000.0))
    assert one.count(CAUTION) == 1 and html.unescape(one).count(parts.OVERLAP_NOTE) == 1
    both = parts.lift_plot([marked, figures.lift_row("Three", "first look", a_figure(), caution=True)], scale=(0.1, 1000.0))
    assert both.count(CAUTION) == 2 and html.unescape(both).count(parts.OVERLAP_NOTE) == 1, "two marked rows are two tags and still one sentence"
    nothing = parts.lift_plot([plain, plain], scale=(0.1, 1000.0))
    assert CAUTION not in nothing and parts.OVERLAP_NOTE not in html.unescape(nothing)
    quiet = parts.lift_plot([marked], scale=(0.1, 1000.0), note="")
    assert quiet.count(CAUTION) == 1 and parts.OVERLAP_NOTE not in html.unescape(quiet), "a page that says it in its own place turns the sentence off"
    assert f'title="{html.escape(parts.OVERLAP_TITLE)}"' in one, "the tag says in a hover what it means, for a reader who has not read the sentence"


def test_the_caution_is_said_in_words_a_reader_who_has_never_seen_this_page_can_follow():
    for said in (parts.OVERLAP_TAG, parts.OVERLAP_TITLE, parts.OVERLAP_NOTE):
        assert said and "\u2014" not in said and not broken_rules_in([said]), said
    assert parts.OVERLAP_NOTE.startswith("Possible overlap") and parts.OVERLAP_TAG in parts.OVERLAP_NOTE.lower(), "the sentence begins with the words of the tag, so that the two are read together"
    assert parts.OVERLAP_NOTE.endswith("."), "a sentence"


@needs_the_pages
def test_a_method_of_the_report_chart_carries_the_caution_exactly_where_the_list_its_figure_was_counted_on_overlaps_what_it_reads(facts, card):
    by_title = {found["title"]: found for found in card["cards"]}
    marked = dict.fromkeys(report_card.TRACKS, 0)
    for track in report_card.TRACKS:
        for row in figures.method_rows(facts, track):
            found = by_title[row["name"]]
            expected = bool(overlaps_in_the_card(found, track, found["headline"][track]["counted_on"]))
            assert bool(row["caution"]) == expected and row["caution"] in ("", parts.OVERLAP_TAG), (track, row["name"])
            marked[track] += expected
        for family, rows in figures.method_groups(facts, track).items():
            for row in rows:
                found = by_title[row["name"]]
                assert found["headline"][track]["counted_on"] == family, "a method sits in the group of the list its figure was counted on"
                assert bool(row["caution"]) == bool(overlaps_in_the_card(found, track, family)), (track, family, row["name"])
    assert all(marked.values()), f"a method is marked on each track, or this checks nothing: {marked}"


@needs_the_pages
def test_the_report_marks_its_chart_rows_and_the_rows_of_the_card_of_each_method_and_says_what_the_mark_means_once_before_the_charts(built, facts, card):
    page = built["benchmark.html"]
    chart = re.search(r'<section class="card" id="one".*?</section>', page, re.S).group(0)
    expected = sum(1 for track in report_card.TRACKS for row in figures.together_rows(facts, track) + figures.method_rows(facts, track) if row["caution"])
    assert expected and chart.count(CAUTION) == expected, "the rows of every method together carry it as the rows of one method do"
    said = html.unescape(chart).count(parts.OVERLAP_NOTE)
    assert said == 1, "the sentence is said once for both tracks, and before the first chart that has the mark"
    assert chart.index(parts.OVERLAP_NOTE) < chart.index(CAUTION), "and it comes before a reader meets the first mark"
    for found in card["cards"]:
        section = re.search(rf'<section class="card meth" id="method-{found["method"]}".*?</section>', page, re.S).group(0)
        rows = sum(1 for track in report_card.TRACKS for family in report_card.FAMILIES if found["by_list"][family][track]["leads"] and found["by_list"][family][track]["leakage"])
        anywhere = any(found["by_list"][family][track]["leakage"] for track in report_card.TRACKS for family in report_card.FAMILIES)
        plot_marks = section.count(CAUTION) - (1 if anywhere else 0)
        assert (plot_marks if found["can_be_tested"] else 0) == (rows if found["can_be_tested"] else 0), found["method"]
        assert (f">{parts.OVERLAP_TAG}</span>" in section) == anywhere, f"{found['method']}: the card carries the tag exactly when something overlaps"
        assert parts.OVERLAP_NOTE not in html.unescape(section), "a card says it in its own sentence, and not twice"


@needs_the_pages
def test_a_slide_of_the_methods_carries_the_caution_on_the_rows_it_applies_to_and_one_sentence_and_a_slide_with_no_such_row_says_nothing_of_it(facts):
    markups, texts = slide_markups(facts), slide_texts(facts)
    marked_slides = 0
    for track in verdict.blind_tracks(facts):        # a track too small to be called blind has no slide of its methods, and says why on a slide of its own
        for family, rows in figures.method_groups(facts, track).items():
            slide_id = f"methods-{track}-{family.replace('_', '-')}"
            marked = sum(1 for row in rows if row["caution"])
            assert markups[slide_id].count(CAUTION) == marked, slide_id
            assert texts[slide_id].count(parts.OVERLAP_NOTE) == (1 if marked else 0), slide_id
            marked_slides += bool(marked)
    assert marked_slides >= 2, "the real data has marked rows on more than one slide, or this checks little"


@needs_the_pages
def test_the_gene_browser_marks_each_lead_whose_figure_may_be_partly_what_its_method_was_given_and_names_the_source_in_the_words_of_the_report(built, card):
    page = built["explorer.html"]
    data = data_of(page)
    assert data["overlap"] == {"tag": parts.OVERLAP_TAG, "title": parts.OVERLAP_TITLE}
    kinds = {kind["kind"]: kind for found in card["cards"] for kind in found["kinds_of_lead"]}
    by_method = {found["method"]: found for found in card["cards"]}
    marked = dict.fromkeys(report_card.TRACKS, 0)
    for track in report_card.TRACKS:
        for name, found in data["kinds"][track].items():
            family = kinds[name]["headline"][track]["counted_on"]
            expected = [parts.leakage_words(entry) for entry in overlaps_in_the_card(by_method[found["m"]], track, family)]
            assert found["leak"] == expected, (track, name)
            marked[track] += bool(expected)
    assert all(marked.values()), f"a kind of lead is marked on each track, or this checks nothing: {marked}"
    drawing = page.split("function leadCard(")[1].split("/* ---------- the gene page")[0]
    for needed in ("OVERLAP.tag", "OVERLAP.title", "k.leak", "Possible overlap, counted on"):
        assert needed in drawing, f"a lead is not drawn with {needed}"
    assert "A lead marked possible overlap" in page, "the page that says how to read a gene says what the mark means"


@needs_the_pages
def test_slc35a2_is_an_example_gene_under_both_search_bars_and_one_list_of_genes_of_the_data_serves_both(built):
    """The gene browser drops an example that is not in its data without saying so, so the list is held to the data here, and one list serves both bars so that they cannot drift apart as they had."""
    data = data_of(built["explorer.html"])
    under_the_start_page_bar = built["index.html"].split('<span class="muted">For example:</span>')[1].split("</p>")[0]
    on_the_start_page = re.findall(r'<a class="chip" href="explorer\.html#/gene/([^"]+)">\1</a>', under_the_start_page_bar)
    assert on_the_start_page == list(parts.EXAMPLE_GENES) == data["examples"], "the start page and the overview of the gene browser show the same genes in the same order"
    assert "SLC35A2" in on_the_start_page and len(set(on_the_start_page)) == len(on_the_start_page), on_the_start_page
    assert set(on_the_start_page) <= set(data["genes"]), sorted(set(on_the_start_page) - set(data["genes"]))
    assert on_the_start_page.index("SLC35A2") < len(on_the_start_page) - 1, "it is not left to the end of a line that wraps"
    assert re.search(r"var examples = DATA\.examples\.filter", built["explorer.html"]), "the overview of the gene browser reads that list and does not type its own"


@needs_the_pages
def test_the_six_numbers_of_the_start_page_are_in_rows_of_three_or_two_or_one_so_that_no_row_is_left_part_empty(built):
    page = built["index.html"]
    block = re.search(r'<div class="kpis sixfold">(.*?)</section>', page, re.S)
    assert block and block.group(1).count('<div class="kpi">') == 6
    columns = [int(n) for n in re.findall(r"\.kpis\.sixfold \{ grid-template-columns: repeat\((\d+), minmax\(0, 1fr\)\);", shell.STYLE)]
    assert columns == [3, 2], "three across, then two across when the screen narrows, then one across below that"
    assert all(6 % n == 0 for n in columns)
    assert re.search(r"\.kpis\.sixfold \{ grid-template-columns: minmax\(0, 1fr\); \}", shell.STYLE), "and one across on a phone"


@needs_the_pages
def test_the_six_numbers_of_the_overview_of_the_gene_browser_are_laid_out_as_those_of_the_start_page_are(built):
    page = built["explorer.html"]
    grid = re.search(r"""'<div class="kpis( sixfold)?">' \+(.*?)'</div>' \+""", page, re.S)
    assert grid and grid.group(2).count("kpi(") == 6, "the six numbers of the overview"
    assert grid.group(1) == " sixfold", "six cards in a grid that fits as many as it can leave the last row part empty at some width, as the overview did at 1440 px"
    assert re.search(r"\.kpis\.sixfold \{ grid-template-columns: repeat\(3, minmax\(0, 1fr\)\);", page), "and the page carries the rule that sets it"


@needs_the_pages
def test_the_links_of_the_start_page_are_three_cards_across_and_the_tables_are_one_wide_card_under_them_with_their_files_in_two_columns(built):
    page = built["index.html"]
    grid = re.search(r'<div class="cols3">(.*?)</section>', page, re.S).group(1)
    assert grid.count('<article class="card">') == 3 and grid.count('<article class="card wide">') == 1
    assert grid.index('<article class="card wide">') > grid.rindex('<article class="card">'), "the wide card is the last, under the three"
    assert re.search(r"\.cols3 \{ display: grid; grid-template-columns: repeat\(3, minmax\(0, 1fr\)\);", shell.STYLE)
    assert re.search(r"\.cols3 > \.wide \{ grid-column: 1 / -1; \}", shell.STYLE) and re.search(r"\.wide \.dl-list \{ display: block; column-count: 2;", shell.STYLE), "a list of links runs down two columns, which only a block does and a grid does not"
    assert 'class="cols2"' not in page.split('id="go-h"')[1], "the links no longer use the grid that left one card alone beside empty space"


@needs_the_pages
def test_every_kind_of_tag_a_page_uses_has_a_style_in_that_page_or_it_would_be_printed_as_plain_words(built):
    """The slides have a sheet of their own, so a tag that was added to the others and not to it is a word with no pill around it. That is what a reader of the slides saw before this was checked."""
    for name in PAGES:
        page = built[name]
        style = "".join(re.findall(r"<style[^>]*>(.*?)</style>", page, re.S))
        used = set(re.findall(r"\btag-[a-z]+\b", re.sub(r"<style[^>]*>.*?</style>", "", page, flags=re.S)))
        defined = set(re.findall(r"\.(tag-[a-z]+)\b", style))
        assert used <= defined, f"{name}: {sorted(used - defined)} have no style in the page"
        assert used or name == "index.html", f"{name} draws tags, or this checks nothing"


@needs_the_pages
def test_a_row_of_every_method_together_carries_the_caution_when_a_method_that_made_a_lead_on_that_list_overlaps_its_answers(facts, card):
    flagged = 0
    for track in report_card.TRACKS:
        rows = figures.together_rows(facts, track)
        assert len(rows) == len(report_card.FAMILIES)
        for family, row in zip(report_card.FAMILIES, rows, strict=True):
            expected = any(found["by_list"][family][track]["leads"] and found["by_list"][family][track]["leakage"] for found in card["cards"])
            assert bool(row["caution"]) == expected and row["caution"] in ("", parts.OVERLAP_TAG), (track, family)
            flagged += expected
    assert flagged >= 4, "the real data has the caution on the rows of every method together, or this checks little"


@needs_the_pages
def test_the_headline_slide_and_the_slide_on_the_small_track_say_possible_overlap_where_the_methods_together_may_have_been_given_part_of_the_answers(facts):
    markups, texts = slide_markups(facts), slide_texts(facts)
    blind = verdict.blind_tracks(facts)
    for track in blind:
        slide = f"question-one-{track}"
        flagged = bool(figures.together_rows(facts, track)[0]["caution"])
        assert ('class="chip flag"' in markups[slide]) == flagged, slide
        assert texts[slide].count(parts.OVERLAP_NOTE) == (1 if flagged else 0), slide
    assert any(figures.together_rows(facts, track)[0]["caution"] for track in blind), "the first look of the real data is flagged on a blind track, or this checks little"
    for track in report_card.TRACKS:
        if track in blind:
            continue
        flagged = any(row["caution"] for row in figures.together_rows(facts, track))
        slide = f"too-small-{track}"
        assert texts[slide].count(parts.OVERLAP_NOTE) == (1 if flagged else 0), f"{slide}: said once, in the caption, and not twice by the plot as well"
        assert markups[slide].count(CAUTION) == sum(1 for row in figures.together_rows(facts, track) if row["caution"]), slide


@needs_the_pages
def test_every_tone_of_chip_a_slide_uses_has_a_style_in_the_slides(built):
    page = built["deck.html"]
    style = "".join(re.findall(r"<style[^>]*>(.*?)</style>", page, re.S))
    used = set(re.findall(r'class="chip ([a-z]+)"', re.sub(r"<style[^>]*>.*?</style>", "", page, flags=re.S)))
    assert used and used <= set(re.findall(r"\.chip\.([a-z]+)", style)), f"a chip with no style is plain words: {sorted(used - set(re.findall(r'.chip.([a-z]+)', style)))}"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the lists of answers are made of, said where a reader meets the lists
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A reader asked what the lists are based on, if they hold no CDG gene. Every page that shows the lists now says what an answer is, why no CDG gene is one, and what each list was made from.
# The sources are named in `parts` and held to the files of the answers by `tests/test_v8_inputs.py`, which is the only place that may name the lists that were opened.

@needs_the_pages
def test_the_report_says_what_an_answer_is_why_no_cdg_gene_is_one_and_what_each_list_was_made_from(built):
    section = built["benchmark.html"].split('id="lists-h"')[1].split("</section>")[0]
    text = flat_text(section)
    for said in (parts.WHAT_AN_ANSWER_IS, parts.WHAT_A_DISEASE_GROUP_IS, parts.WHY_NO_CDG_GENE, parts.HOW_THE_OLDER_LISTS_WERE_MADE):
        assert said in text, f"the section does not say: {said[:60]}"
    rows = re.findall(r"<tr>(.*?)</tr>", section, re.S)
    for family in report_card.FAMILIES:
        mine = [row for row in rows if f"<b>{html.escape(render._capital(parts.FAMILY_WORDS[family]))}</b>" in row]
        assert len(mine) == 1, family
        assert parts.made_from(family) in flat_text(mine[0]), f"the row of {family} does not say what it was made from"


@needs_the_pages
def test_what_an_answer_is_is_said_before_the_lists_are_shown_and_in_the_words_of_the_question_that_was_asked(built):
    """`what is the list of genes based on, if it is not CDG` has its answer in the first lines of the section, where the lists are named, and not in a limit at the end."""
    section = built["benchmark.html"].split('id="lists-h"')[1].split("</section>")[0]
    text = flat_text(section)
    assert text.index(parts.WHAT_AN_ANSWER_IS) < text.index(parts.WHY_NO_CDG_GENE) < text.index("The list What it is")
    said = parts.WHAT_AN_ANSWER_IS
    assert "other than CDG" in said and "published source" in said and "never the treatment" in said
    assert "No CDG gene is on any list" in parts.WHY_NO_CDG_GENE and "not blind" in parts.WHY_NO_CDG_GENE
    assert "protein complex" in parts.WHAT_A_DISEASE_GROUP_IS


def test_the_words_about_the_sources_hold_no_figure_and_no_long_dash():
    said = [parts.WHAT_AN_ANSWER_IS, parts.WHAT_A_DISEASE_GROUP_IS, parts.WHY_NO_CDG_GENE, parts.HOW_THE_OLDER_LISTS_WERE_MADE, *parts.ABOUT_THE_DISEASES.values(), *parts.SOURCE_NAMES.values()]
    for sentence in said:
        assert not re.search(r"\d", sentence), f"a figure typed into the words about the sources: {sentence[:60]}"
        assert "\u2014" not in sentence and "\u2013" not in sentence


@needs_the_pages
def test_the_deck_says_what_an_answer_is_in_a_picture_before_it_shows_the_lists_and_each_card_names_its_sources(facts):
    made = slides.build_slides(facts)
    names = [slide_id for slide_id, _, _ in made.slides]
    assert names.index("what-an-answer-is") + 1 == names.index("measured-against"), "the picture of an answer comes just before the lists"
    picture = made.slides[names.index("what-an-answer-is")][2]
    assert 'class="flow"' in picture and picture.count('class="node') >= 4, "it is a picture of boxes and arrows, and not a paragraph"
    texts = slide_texts(facts)
    said = texts["what-an-answer-is"]
    assert "never a CDG gene" in said and "never the treatment" in said and "does not say how often it is right for CDG" in said
    lists = texts["measured-against"]
    for family in report_card.FAMILIES:
        assert parts.sources_line(family) in lists, f"the card of {family} does not name its sources"
    assert parts.WHAT_A_DISEASE_GROUP_IS in lists


@needs_the_pages
def test_the_start_page_and_the_first_limit_say_what_the_other_diseases_are(built):
    assert "where they come from" in flat_text(built["index.html"]), "the card that leads to the report says that it says where the answers come from"
    first = report_card.LIMITS[0]
    assert "about CDG" in first and "published source" in first, "the limit names what the other genetic diseases are, and is still about CDG"
    assert first in flat_text(built["index.html"]) and first in flat_text(built["benchmark.html"])
