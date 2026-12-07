#!/usr/bin/env bash
#
# Build the public pages and tables of version 6 and copy them, byte for byte, into standalone_reports/, the folder that is served.
# One command from anywhere in the repository:   bash scripts/copy_v6_pages.sh
#
# 1. rebuilds the six CSV tables, the explorer HTML, the standalone slide deck, site_facts_v6.json and ATLAS_V6_MANIFEST.json in repurposing_v6/atlas_v6/;
# 2. copies the version 6 explorer, slide deck and six CSV tables byte for byte into standalone_reports/;
# 3. rebuilds standalone_reports/index.html and standalone_reports/CDG_progression.html via site/build_site.py.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

PY=repurposing_v6/.venv/bin/python
[ -x "$PY" ] || { echo "missing $PY: create or link repurposing_v6/.venv first (see repurposing_v6/README.md)" >&2; exit 1; }

SOURCE_DATE_EPOCH=1796169600 "$PY" -I repurposing_v6/atlas_v6/build_atlas_v6.py

cp repurposing_v6/atlas_v6/CDG_v6_drug_repurposing_explorer.html \
   repurposing_v6/atlas_v6/CDG_v6_results_deck.html \
   repurposing_v6/atlas_v6/cdg_198_approved_drug_hypotheses_v6.csv \
   repurposing_v6/atlas_v6/cdg_198_clean_nutrient_hypotheses_v6.csv \
   repurposing_v6/atlas_v6/cdg_198_tried_or_avoid_v6.csv \
   repurposing_v6/atlas_v6/cdg_198_per_gene_summary_v6.csv \
   repurposing_v6/atlas_v6/cdg_v6_method_scorecard.csv \
   repurposing_v6/atlas_v6/cdg_v6_evidence_sources.csv \
   standalone_reports/

python3 -I site/build_site.py
