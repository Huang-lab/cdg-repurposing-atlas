# Inputs of the atlas builder that are not in the method folders

- `objectives.csv`: the 88 general objectives of the metabolic bypass screen (objective id, model species id, class), from `coverage_primary.pkl` of the metabolic_v2 build (a pickle that is not shipped).
- `objective_gene_ratio.csv`: for every gene of the screen and every objective whose maximum fell to at most half of wild type under a strict knockout, the remaining fraction (same source).
  The atlas calls an objective blocked when the fraction is at most 0.05, the threshold of the metabolic method.
- `library_map.csv`: nutrient library item to model exchange species (identical to `methods/metabolic_v2/model/library_map.csv`).
- `other_methods/`: compact copies of the first-program result tables behind the Other methods tab, with their own `README.md` and `SOURCES.tsv` (the hash of every original and of every copy).
- `benchmarks/`: `published_benchmarks.csv`, what the papers of the methods report as a benchmark (one row per result, each with its source and how much of it was read), behind the Confidence tab; its `README.md` lists the columns.
- `sources/`: the tables behind the Sources tab, the Sources slides, `REFERENCES.md` and `cdg_sources.csv` (not to be confused with `other_methods/SOURCES.tsv`, which records file hashes).
  `references.csv` lists the methods, databases, datasets and gene-list sources with the version used and what each was used for, `literature.csv` the papers and trials behind the leads, and `checks.csv` the result of the link and title checks.
  Its `README.md` says how they were made and how to refresh them.
