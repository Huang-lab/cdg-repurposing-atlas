#!/usr/bin/env python3
"""The stages of version 7, in the order they depend on each other.

One list, in one place, so that what the package does is readable without following imports, and so `run.py status` can say what has been built and what has not.
A stage is a function that takes nothing and returns a short report; `run.py` is what calls it.

Two stages run once and refuse a second time. `freeze` writes down the hash of everything the benchmark will be scored on, and `score` scores it.
Scoring once is what keeps a benchmark honest: a score that can be run again until it looks good measures the person running it.
"""
from __future__ import annotations

import importlib
from dataclasses import dataclass, field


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

        Only a missing stage module counts as "not built". Anything else the import raises, such as a package that is not installed, is let through:
        a stage that is written but cannot be imported is a fault to report and not a stage to skip quietly.
        """
        try:
            module = importlib.import_module(self.module)
        except ModuleNotFoundError as missing:
            if missing.name == self.module or (missing.name or "").startswith(self.module + "."):
                return False
            raise
        return callable(getattr(module, self.function, None))

    def call(self):
        module = importlib.import_module(self.module)
        return getattr(module, self.function)()


STAGES: tuple[Stage, ...] = (
    Stage("inputs", "check that every copied input is the file the manifest records", "rp7.inputs"),
    Stage("universe", "the genes and the two candidate libraries, as the methods see them", "rp7.universe", needs=("inputs",)),
    Stage("engines", "every method proposes candidates for every gene", "rp7.engines.run_all", needs=("universe",)),
    Stage("nominate", "apply the rule register, grade what is kept, record what is not", "rp7.rank.nominate", needs=("engines",)),
    Stage("freeze", "write down the hash of everything the benchmark will be scored on", "rp7.benchmark.freeze", once=True, needs=("nominate",)),
    Stage("score", "score the benchmark, once", "rp7.benchmark.score", once=True, needs=("freeze",)),
    Stage("reportcard", "what each method's track record is, in counts", "rp7.benchmark.report_card", needs=("score",)),
    Stage("tables", "the public tables", "rp7.tables.build", needs=("reportcard",)),
    Stage("facts", "every number a document, a page or a slide may show", "rp7.pages.facts", needs=("tables",)),
    Stage("pages", "the landing page, the explorer, the deck and the benchmark page", "rp7.pages.render", needs=("facts",)),
    Stage("docs", "fill the numbers into the documents", "rp7.docs.build_docs", needs=("facts",)),
)

BY_NAME = {stage.name: stage for stage in STAGES}
RUN_BY_NAME_ONLY = tuple(stage.name for stage in STAGES if stage.once)
