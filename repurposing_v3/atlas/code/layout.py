"""Where the inputs of the atlas builder live, in the build tree or in the shipped package (atlas tool)."""
from __future__ import annotations

from pathlib import Path


class Layout:
    """Resolve input paths for either layout: the build tree (benchmark_v2, cofactors_v2, metabolic_v2 next to each other) or the package (benchmark, methods/...)."""

    def __init__(self, root: Path):
        self.root = Path(root)
        pkg = (self.root / "methods").is_dir()
        self.kind = "package" if pkg else "build"
        r = self.root
        self.shared = r / "shared"
        self.hits = (r / "benchmark" if pkg else r / "benchmark_v2") / "release" / "cdg_nutrient_hits_v3.csv"
        self.litpairs = (r / "benchmark" if pkg else r / "benchmark_v2") / "results" / "litcheck_v3_pairs.csv"
        self.cof = r / "methods" / "cofactors_v2" if pkg else r / "cofactors_v2"
        self.met = r / "methods" / "metabolic_v2" if pkg else r / "metabolic_v2"
        self.inputs = r / ("atlas" if pkg else "atlas_v3") / "inputs"
        self.library_map = self.inputs / "library_map.csv"
        self.gene_ids = self.met / "extension" / "gene_ids.tsv"
        gz = self.met / "model" / "Human-GEM_cdgx.xml.gz"
        self.model = gz if gz.exists() else self.met / "build" / "Human-GEM_cdgx.xml"
        self.flux_hits = self.met / "results" / "hits.csv"
        # the other methods of the "Other methods" tab
        self.bench = r / "benchmark" if pkg else r / "benchmark_v2"
        self.targets = r / "methods" / "targets_v2" if pkg else r / "baselines_v2" / "targets"
        self.matrix = r / "methods" / "matrix_v2" if pkg else r / "baselines_v2" / "matrix"
        self.accum = r / "methods" / "accumulation_v2" if pkg else r / "accumulation_v2"
        self.om_inputs = self.inputs / "other_methods"
        # sources: the gene universe (identifiers), the earlier shortlist (PMIDs and trial ids) and the reference tables
        self.universe = self.shared / "cdg_gene_universe_v2.csv"
        self.shortlist = r / "validation_package" / "inputs" / "shortlist.csv"
        self.sources = self.inputs / "sources"
