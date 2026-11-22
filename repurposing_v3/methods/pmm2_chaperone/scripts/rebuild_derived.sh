#!/usr/bin/env bash
# Rebuild every derived text and table from the cached downloads in data/raw (no network needed).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY=".venv/bin/python -I"
mkdir -p data/derived/text
$PY scripts/pdf_text.py data/raw/paper_segovia2022/segovia2022_humu24431_csic.pdf data/derived/text/segovia2022.txt
$PY scripts/pdf_text.py data/raw/paper_briso2022/briso2022_jimd12461_csic.pdf data/derived/text/briso2022.txt
$PY scripts/pdf_text.py data/raw/paper_vilas2020/vilas2020_bbadis_csic.pdf data/derived/text/vilas2020.txt
$PY scripts/pdf_text.py data/raw/paper_gamez2020/gamez2020_new_strategies_csic.pdf data/derived/text/gamez2020.txt
$PY scripts/pdf_text.py data/raw/paper_gamez2018/gamez2018_clingenet_csic.pdf data/derived/text/gamez2018.txt
$PY scripts/pdf_text.py data/raw/paper_biorxiv2025/biorxiv_2025_01_27_635082.pdf data/derived/text/biorxiv2025_flex.txt
python3 -I scripts/jats_text.py PMC6747070 PMC6899038 PMC13071126 PMC12195792 PMC10466741 PMC7014102 PMC3893156 PMC8461064 PMC9369176 PMC10976572 PMC8659197
python3 -I scripts/html_text.py data/raw/patent_EP3275863A1/EP3275863A1_google.html data/derived/text/EP3275863A1.txt
python3 -I scripts/dump_abstracts.py
for acc in P04062 P06280 P10253 P06865 P00439; do python3 -I scripts/rcsb_ligands.py "$acc"; done
