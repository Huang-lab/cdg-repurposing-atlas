"""Put the package of version 8 on the import path, so its tests import `rp8` the way `run.py` does, and hand the tests the one script that lives beside the packages.

Every test file here is named `test_v8_*.py` and every module of the package lives under `rp8`, so neither can collide with a file of another package when pytest runs them all in one session.

The independent recount is a script of the repository, not a module of the package, on purpose: it must share no code with what it checks. A test that needs it asks for the `recount` fixture,
which loads it from where the repository keeps it, and which skips when this package is run on its own and the script is not beside it. Set `CDG_REQUIRE_ARCHIVES=1` in the whole repository
and a missing script is an error and not a skip, because a skipped check would hide a recount that no longer agrees.
"""
import contextlib
import functools
import importlib.util
import os
import sys
from pathlib import Path

import pytest

PACKAGE = Path(__file__).resolve().parents[1]
if str(PACKAGE) not in sys.path:
    sys.path.insert(0, str(PACKAGE))

RECOUNT_SCRIPT = PACKAGE.parent / "scripts" / "recount_rates.py"


@pytest.fixture(scope="session")
def recount():
    """The independent recount, loaded as a module so that a test can point it at a folder of its own."""
    if not RECOUNT_SCRIPT.is_file() and os.environ.get("CDG_REQUIRE_ARCHIVES") != "1":
        pytest.skip("the recount script lives beside the packages and is not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check")
    spec = importlib.util.spec_from_file_location("recount_rates", RECOUNT_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class MadeUpPharmacology:
    """What the methods that reason from drugs and proteins read, replaced by a world small enough to work out on paper.

    Fill it in a test and the methods see it: `drug(gene, item, action)` records a drug acting on a protein, `edge(source, target, sign)` a curated signed edge, `binds(one, other, score)` an interaction
    seen in experiments, `complex(*genes)` and `family(*genes)` what `relations` says about them, `hub(gene)` a protein with too many partners to say anything in particular.
    """

    def __init__(self) -> None:
        from rp8 import library

        self.items = sorted(library.items(library.DRUG))[:80]
        self.records: dict[str, list] = {}
        self.targets: dict[str, dict[str, float]] = {}
        self.directions: dict[str, str] = {}
        self.acts_on: dict[str, list] = {}
        self.acted_on_by: dict[str, list] = {}
        self.bound: dict[str, dict[str, int]] = {}
        self.hubs: set[str] = set()
        self.complexes: dict[str, frozenset] = {}
        self.families: dict[str, frozenset] = {}
        self.how_many_targets: dict[str, int] = {}

    def drug(self, gene: str, item: str, action: str, specificity: float = 1.0) -> None:
        from rp8 import pharmacology as pharm

        raises, lowers = action in pharm.RAISES, action in pharm.LOWERS
        if raises or lowers:
            self.records.setdefault(gene, []).append(pharm.Record(item, action, raises, lowers, specificity, f"{action.lower()} of {gene}"))
        self.targets.setdefault(gene, {})[item] = specificity

    def edge(self, source: str, target: str, sign: int, effort: int = 5) -> None:
        self.acts_on.setdefault(source, []).append((target, sign, effort))
        self.acted_on_by.setdefault(target, []).append((source, sign, effort))

    def binds(self, one: str, other: str, score: int) -> None:
        self.bound.setdefault(one, {})[other] = score
        self.bound.setdefault(other, {})[one] = score

    def complex(self, *genes: str) -> None:
        for gene in genes:
            self.complexes[gene] = self.complexes.get(gene, frozenset()) | (frozenset(genes) - {gene})

    def family(self, *genes: str) -> None:
        for gene in genes:
            self.families[gene] = self.families.get(gene, frozenset()) | (frozenset(genes) - {gene})


@pytest.fixture
def made_up(monkeypatch):
    """A made-up world for the methods that reason from drugs and proteins. Every function that reads the real records is replaced, and `relations` is told only what the test says."""
    from rp8 import pharmacology as pharm
    from rp8 import relations

    world = MadeUpPharmacology()
    monkeypatch.setattr(pharm, "records", lambda: {gene: tuple(sorted(found, key=lambda r: (r.item, r.action))) for gene, found in sorted(world.records.items())})
    monkeypatch.setattr(pharm, "targets", lambda: {gene: tuple(sorted(found.items())) for gene, found in sorted(world.targets.items())})
    monkeypatch.setattr(pharm, "targets_of_each_drug", lambda: dict(world.how_many_targets) or {item: 1 for item in world.items})
    monkeypatch.setattr(pharm, "directions", lambda: dict(world.directions))
    monkeypatch.setattr(pharm, "signed_edges", lambda: ({g: tuple(sorted(e)) for g, e in sorted(world.acts_on.items())}, {g: tuple(sorted(e)) for g, e in sorted(world.acted_on_by.items())}))
    monkeypatch.setattr(pharm, "bound", lambda: {gene: tuple(sorted(found.items())) for gene, found in sorted(world.bound.items())})
    monkeypatch.setattr(pharm, "is_a_hub_of_the_network", lambda gene: gene in world.hubs)
    monkeypatch.setattr(pharm, "is_a_hub", lambda gene: len(world.acts_on.get(gene, ())) > pharm.MAX_DEGREE or len(world.acted_on_by.get(gene, ())) > pharm.MAX_DEGREE)
    monkeypatch.setattr(relations, "_complex_partners", lambda: dict(world.complexes))
    monkeypatch.setattr(relations, "_family_pairs", lambda: dict(world.families))
    monkeypatch.setattr(relations, "backups_for", lambda gene: [])
    return world


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Version 7's matching of drug items to nutrient items, for the tests that hold a result to version 7's
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def the_matching_of_version_7() -> dict[str, str]:
    """Which nutrient item version 7 matched each drug item to: the last of the nutrient items that share its base name, in the order of their keys.

    Version 8 matches a drug item to the nutrient item that is its parent compound instead (`library.same_item_across_tracks`), and that moves a few drug items. A test that holds a result of version 8 to a result of
    version 7 has to give the same matching to both, or it measures the matching and not what it was written to measure, so this is the matching it is given. It is kept in this one place, and the source of the function
    is what a fresh process is given when the test has to run in one.
    """
    from rp8 import library

    nutrient_by_base = {library.base_name(item.name): key for key, item in library.items(library.NUTRIENT).items()}
    return {key: nutrient_by_base[library.base_name(item.name)] for key, item in library.items(library.DRUG).items() if library.base_name(item.name) in nutrient_by_base}


def forget_what_was_worked_out_from_the_matching() -> None:
    """Empty every cache of the package, because any of them may hold something that was worked out from which drug items are also things that can be eaten, and has to be worked out again."""
    for module in list(sys.modules.values()):
        if getattr(module, "__name__", "").startswith("rp8"):
            for value in list(vars(module).values()):
                clear = getattr(value, "cache_clear", None)
                if callable(clear):
                    clear()


@contextlib.contextmanager
def with_the_matching_of_version_7():
    """For the length of the block the package matches drug items to nutrient items as version 7 did, and everything it had worked out from the other matching is forgotten on the way in and on the way out."""
    from rp8 import library

    real = library.same_item_across_tracks
    forget_what_was_worked_out_from_the_matching()
    library.same_item_across_tracks = functools.lru_cache(maxsize=1)(the_matching_of_version_7)
    try:
        yield
    finally:
        library.same_item_across_tracks = real
        forget_what_was_worked_out_from_the_matching()


@pytest.fixture(scope="session")
def version_7_matching():
    """The function that says what version 7 matched, for a test that compares it with what version 8 matches or hands its source to a process of its own."""
    return the_matching_of_version_7


@pytest.fixture(scope="session")
def with_version_7_matching():
    """The block in which the package matches drug items to nutrient items as version 7 did, for a test that needs both matchings in one body."""
    return with_the_matching_of_version_7


@pytest.fixture(scope="module")
def the_matching_of_version_7_in_place():
    with with_the_matching_of_version_7():
        yield
