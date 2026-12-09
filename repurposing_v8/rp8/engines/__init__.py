"""The methods. Each one proposes candidates for any gene, grades its own leads from the most direct down, and says whether it can be put to the benchmark.

A method knows nothing about what may be nominated: it says what it found and why, and `rp8.rules` decides what becomes of it.
That separation is what lets a reader see a lead and the reason it was lowered side by side, instead of a list with holes in it.
"""
from __future__ import annotations

from pathlib import Path

from . import borrowed, bypass, donor, lookalike, matrix, phenotype, proximity, rescue, supply, suppressor, target, transcription, upstream

# The five methods of version 7, which version 8 carried over unchanged, and the methods version 8 added, in the order a reader meets them. This is the one list of methods: `nominate`, `universe` and the scorer read it.
CARRIED_FROM_VERSION_7 = (supply, bypass, donor, borrowed, transcription)
ADDED_IN_VERSION_8 = (target, suppressor, proximity, lookalike, rescue, matrix, upstream, phenotype)
ALL = CARRIED_FROM_VERSION_7 + ADDED_IN_VERSION_8
SWEEP = "candidates_every_gene.csv.gz"   # the file of the sweep over every gene, in the work folder; a record names it by this and never by where the work folder is


def run(methods: tuple | None = None, into: Path | None = None) -> dict:
    """Every method over every gene it can reach, written out so the result can be read without running anything.

    `methods` and `into` are for the check that the five methods of version 7 alone still write what version 7 wrote: that run is given those five and a folder of its own, and writes the sweep inside it.
    Left out, it is every method, written to the folders of this package.

    Two different things are wanted here and they are kept apart.

    What is **kept** is the candidates for the genes that are actually used: the 198 CDG genes, which the release is about, and the genes of the answer keys, which the benchmark is about.
    That is a few hundred genes and a table anyone can open.

    What is **counted** is the sweep over every gene any method reaches, which is how the claim that a method is not built around CDG is checked.
    That sweep is around nine hundred thousand candidates, almost all of them from the method with no measured record, and keeping it in the repository would be
    seventeen megabytes of a weak method's output. It goes to the work folder outside the repository, and the counts come back here.
    """
    import pandas as pd

    from .. import io, known, paths
    from ..universe import cdg_genes, scored_genes

    methods = tuple(ALL if methods is None else methods)
    engine_outputs = paths.ENGINE_OUTPUTS if into is None else into / "engines"
    sweep_folder = paths.work_dir() if into is None else into / "work"

    def rows_for(genes):
        rows = []
        for module in methods:
            for candidate in module.for_all(list(genes)):
                rows.append({
                    "gene": candidate.gene, "track": candidate.track, "item": candidate.item,
                    "method": candidate.method, "grade": candidate.grade, "strength": round(candidate.strength, 6),
                    "because": candidate.because, "via": candidate.via,
                })
        return rows

    used = sorted(set(cdg_genes()) | set(known.established_for_other_diseases()) | {row["gene"] for row in known._answer_keys()})
    kept = rows_for(used)
    io.write_table(engine_outputs / "candidates.csv.gz", pd.DataFrame(kept), sort_by=["gene", "method", "grade", "item"])

    everywhere = rows_for(scored_genes(methods))
    io.write_table(sweep_folder / SWEEP, pd.DataFrame(everywhere), sort_by=["gene", "method", "grade", "item"])
    coverage = {
        "genes_used": len(used),
        "candidates_for_the_genes_used": len(kept),
        "genes_swept": len(scored_genes(methods)),
        "candidates_everywhere": len(everywhere),
        "genes_with_a_candidate_everywhere": len({row["gene"] for row in everywhere}),
        "per_method_everywhere": {module.METHOD: sum(1 for row in everywhere if row["method"] == module.METHOD) for module in methods},
        "the_sweep_is_written_to": f"{SWEEP}, in the work folder outside the repository (CDG_V8_WORK)",
    }
    io.write_json(engine_outputs / "coverage.json", coverage)
    return {"candidates_kept": len(kept), "genes_kept": len({row["gene"] for row in kept}), "candidates_everywhere": len(everywhere)}
