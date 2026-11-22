#!/usr/bin/env bash
# Rebuild the cdgx extension (Stage 1) and the Stage 2a screen from the pinned inputs.
# Usage: ./run_all.sh   (from metabolic_v2/; CPU only, at most 3 worker processes)
set -euo pipefail
cd "$(dirname "$0")"
export CDG_WORKERS=3 OMP_NUM_THREADS=1
UV="${UV:-$HOME/.local/bin/uv}"
if [ ! -d .venv ]; then
  "$UV" venv --python 3.12 .venv
  "$UV" pip install --python .venv/bin/python -r requirements.lock.txt
fi
PY=".venv/bin/python -I"
test -s data/humangem_v2.1.1/Human-GEM.xml || { echo "copy metabolic/data/humangem_v2.1.1 into data/ (pinned v2.1.1, sha256 in protocol.py)"; exit 1; }
bash code/fetch_uniprot.sh                                  # cached UniProt TSV (release 2026_04)
# Stage 1: model extension
test -s build/humangem_raw.pkl || $PY -c "import sys; sys.path.insert(0,'code'); import hgem_core as C; C.load_cobra_model()"
$PY extension/build_patch.py                                # extension/patch.tsv (curated + rule rows)
$PY extension/apply_patch.py                                # build/Human-GEM_cdgx*.xml and variants
$PY code/map_library.py primary
$PY -c "print('stage 2 gene list: build/stage2_genes_ensembl.txt (imd_gene or in_cdg198 in gene_universe.csv, mapped to the model)')"
$PY code/coverage_v2.py primary --genes build/stage2_genes_ensembl.txt   # knockout coverage (checkpointed)
$PY code/coverage_report.py primary
$PY code/qc_extension.py                                    # quality gates G1-G4
$PY -m unittest discover -s tests -v                        # parsers, schema, known answers
$PY extension/freeze_extension.py                           # extension/EXTENSION_FROZEN.json
# Stage 2a: screen of the frozen universe against L_nutr
$PY code/screen_v2.py primary                               # checkpointed; see COORDINATOR_NOTE_screen_stall.md for stalls
$PY code/tune_dev.py primary                                # leave-one-cluster-out report (default weights frozen)
$PY code/assemble_v2.py primary --genes-file build/stage2_genes_symbols.txt
bash code/score_dev.sh
