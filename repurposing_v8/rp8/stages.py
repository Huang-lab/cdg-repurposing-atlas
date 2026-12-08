#!/usr/bin/env python3
"""The stages of version 8, in the order they depend on each other.

One list, in one place, so that what the package does is readable without following imports, and so `run.py status` can say what has been built and what has not.
A stage is a function that takes nothing and returns a short report; `run.py` is what calls it.

Three stages run once and refuse a second time, in this order. `freeze` writes down the hash of everything the benchmark will be scored on,
`block_e` builds the answer list that no earlier version opened, from rules that the freeze has already fixed, and `score` scores everything.
Scoring once is what keeps a benchmark honest: a score that can be run again until it looks good measures the person running it.
Building the new answer list after the freeze is what keeps it unopened: nothing that was frozen could have been chosen knowing what is in it.
"""
from __future__ import annotations

import importlib
from dataclasses import dataclass, field

from . import paths


@dataclass(frozen=True)
class Stage:
    name: str
    does: str
    module: str
    function: str = "run"
    once: bool = False
    needs: tuple[str, ...] = field(default_factory=tuple)

    @property
    def built(self) -> bool:
        """Whether the code of this stage exists yet.

        Only a missing stage module, or a missing package that holds it, counts as "not built". Anything else the import raises, such as a library that is not installed
        or a module the stage imports that does not exist, is let through: a stage that is written but cannot be imported is a fault to report and not a stage to skip quietly.
        Version 7 counted only the stage module itself, which was enough while a stage and its package were added together, and failed the moment a package was missing.
        """
        try:
            module = importlib.import_module(self.module)
        except ModuleNotFoundError as missing:
            if missing.name and (self.module == missing.name or self.module.startswith(missing.name + ".")):
                return False
            raise
        return callable(getattr(module, self.function, None))

    @property
    def is_done(self) -> bool:
        """Whether a stage that runs once has already left its mark. A stage that may be run again is never done, because running it again is allowed."""
        return self.once and paths.has_run(self.name)

    def all_needs(self) -> tuple[str, ...]:
        """Everything this stage depends on, directly or through another stage, so that a stage is not run on a result that was never taken."""
        found: list[str] = []
        pending = list(self.needs)
        while pending:
            name = pending.pop(0)
            if name not in found:
                found.append(name)
                pending.extend(BY_NAME[name].needs)
        return tuple(found)

    def call(self):
        module = importlib.import_module(self.module)
        return getattr(module, self.function)()


STAGES: tuple[Stage, ...] = (
    Stage("inputs", "check that every copied input is the file the manifest records", "rp8.inputs"),
    Stage("universe", "the genes and the two candidate libraries, as the methods see them", "rp8.universe", needs=("inputs",)),
    Stage("engines", "every method proposes candidates for every gene", "rp8.engines", needs=("universe",)),
    Stage("nominate", "apply the rule register, grade what is kept, record what is not", "rp8.nominate", needs=("engines",)),
    Stage("development", "measure every method on the development list alone and fix the order of the kinds of lead from it", "rp8.benchmark.score", function="run_development", needs=("nominate",)),
    Stage("freeze", "write down the hash of everything the benchmark will be scored on", "rp8.benchmark.freeze", once=True, needs=("nominate", "development")),
    Stage("block_e", "build the answer list that no earlier version opened, by the rules the freeze fixed", "rp8.benchmark.block_e", once=True, needs=("freeze",)),
    Stage("score", "score the benchmark, once", "rp8.benchmark.score", once=True, needs=("freeze", "block_e")),
    Stage("reportcard", "what each method's track record is, in counts", "rp8.benchmark.report_card", needs=("score",)),
    Stage("tables", "the public tables", "rp8.tables.build", needs=("reportcard",)),
    Stage("facts", "every number a document, a page or a slide may show", "rp8.pages.facts", needs=("tables",)),
    Stage("pages", "the landing page, the explorer, the deck and the benchmark page", "rp8.pages.render", needs=("facts",)),
    Stage("docs", "fill the numbers into the documents", "rp8.docs.build_docs", needs=("facts",)),
)

BY_NAME = {stage.name: stage for stage in STAGES}
RUN_BY_NAME_ONLY = tuple(stage.name for stage in STAGES if stage.once)
