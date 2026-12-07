#!/usr/bin/env bash
#
# Build the public pages and tables of version 6 and copy them, byte for byte, into site_v6/served/, the folder that holds the site of version 6.
# One command from anywhere in the repository:   bash site_v6/scripts/copy_v6_pages.sh
#
# The site of version 6 is no longer served; `site/publish.py` is what copies a folder of pages into standalone_reports/.
# Run this only for a documented correction to version 6.
#
# 1. rebuilds the six CSV tables, the explorer HTML, the standalone slide deck, site_facts_v6.json and ATLAS_V6_MANIFEST.json in repurposing_v6/atlas_v6/;
# 2. copies the version 6 explorer, slide deck and six CSV tables byte for byte into site_v6/served/;
# 3. rebuilds site_v6/served/index.html and site_v6/served/CDG_progression.html via site_v6/build_site.py.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."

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
   site_v6/served/

python3 -I site_v6/build_site.py
