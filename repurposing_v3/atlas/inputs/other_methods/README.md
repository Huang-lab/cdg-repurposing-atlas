# Inputs of the Other methods tab

Compact copies of the first-program result tables that were kept only in the deleted folder `repurposing_v2`.
They are read by `atlas/code/build_other_methods.py` together with the v3 results of the target matcher, MATRIX, accumulation, flux model and the drug stacks.
`SOURCES.tsv` lists the original file, its sha256 and the sha256 of the copy.
`atlas/code/prepare_other_methods_inputs.py` made the copies (it needs the build tree, which is not part of the package).
