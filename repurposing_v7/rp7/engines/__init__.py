"""The methods. Each one proposes candidates for any gene, grades its own leads from the most direct down, and says whether it can be put to the benchmark.

A method knows nothing about what may be nominated: it says what it found and why, and `rp7.rules` decides what becomes of it.
That separation is what lets a reader see a lead and the reason it was lowered side by side, instead of a list with holes in it.
"""
from __future__ import annotations

from .. import io, paths
from . import bypass, donor, supply

ALL = (supply, bypass, donor)


def run() -> dict:
    """Every method over every gene it can reach, written out so the result can be read without running anything."""
    from ..universe import scored_genes

    genes = list(scored_genes())
    rows = []
    for module in ALL:
        for candidate in module.for_all(genes):
            rows.append({
                "gene": candidate.gene, "track": candidate.track, "item": candidate.item,
                "method": candidate.method, "grade": candidate.grade, "strength": round(candidate.strength, 6),
                "because": candidate.because, "via": candidate.via,
            })
    rows.sort(key=lambda r: (r["gene"], r["method"], r["grade"], r["item"]))
    import pandas as pd

    io.write_table(paths.ENGINE_OUTPUTS / "candidates.csv.gz", pd.DataFrame(rows), sort_by=["gene", "method", "grade", "item"])
    return {
        "candidates": len(rows),
        "genes": len({r["gene"] for r in rows}),
        "per_method": {module.METHOD: sum(1 for r in rows if r["method"] == module.METHOD) for module in ALL},
    }
