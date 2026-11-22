#!/usr/bin/env bash
# Rebuild the atlas, the Other methods tab, the Sources tab, the pathway-map quality checks and the two standalone HTML files from the shipped inputs.
# usage: bash run_atlas.sh [root] [out dir]      root: the package folder or the build tree (default: the folder above this one); out: default dist/
# environment: PY (python of a venv made from requirements.lock.txt), SOURCE_DATE_EPOCH (build date, default 20 Nov 2026)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="${1:-$(cd "$HERE/.." && pwd)}"
OUT="${2:-$HERE/dist}"
PY="${PY:-$HERE/.venv/bin/python}"
export PYTHONHASHSEED=0
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1795132800}"
if [ -d "$ROOT/benchmark" ]; then LIT="$ROOT/benchmark/results/litcheck_v3_pairs.csv"; else LIT="$ROOT/benchmark_v2/results/litcheck_v3_pairs.csv"; fi
mkdir -p "$OUT" "$HERE/data"
echo "1/9 route finder against textbook routes"
"$PY" -I "$HERE/code/qa_routes.py" "$ROOT" "$HERE/qa/textbook_routes_spec.csv" "$HERE/qa/textbook_routes_result.csv" | head -1
"$PY" -I "$HERE/code/qa_routes.py" "$ROOT" "$HERE/qa/textbook_routes_heldout_spec.csv" "$HERE/qa/textbook_routes_heldout_result.csv" | head -1
echo "2/9 lead records (role, route and map of every hit-table row)"
"$PY" -I "$HERE/code/build_leads_all.py" "$ROOT" - "$HERE/data" | grep -E '"(rows|errors)"'
echo "3/9 atlas data"
"$PY" -I "$HERE/code/build_atlas_data.py" "$ROOT" - "$HERE/data/leads.json" "$LIT" "$HERE/data/atlas.json" | tail -1
echo "4/9 other methods: top results of the drug stacks, target matcher, MATRIX, accumulation, flux, L1000, OREVID and expression reversal"
"$PY" -I "$HERE/code/build_other_methods.py" "$ROOT" "$HERE/data/atlas.json" "$HERE/data/other_methods.json" "$OUT/cdg_other_methods_top_results.csv" | cut -c1-240
echo "5/9 sources: methods, databases, datasets and papers with checked links (references.json, cdg_sources.csv, REFERENCES.md)"
"$PY" -I "$HERE/code/build_references.py" "$HERE/inputs/sources" "$ROOT/validation_package/inputs/shortlist.csv" "$HERE/data/references.json" "$OUT/cdg_sources.csv" "$OUT/REFERENCES.md"
echo "6/9 confidence: the benchmark ladder of every method and the weighing of the compounds of every gene (confidence.json, cdg_method_confidence.csv, cdg_compound_weights.csv), then the standalone atlas page"
"$PY" -I "$HERE/code/build_confidence.py" "$ROOT" "$HERE/data/atlas.json" "$HERE/data/other_methods.json" "$HERE/data/references.json" "$HERE/data/confidence.json" "$OUT/cdg_method_confidence.csv" "$OUT/cdg_compound_weights.csv" | cut -c1-240
"$PY" -I "$HERE/code/make_atlas_html.py" "$HERE/data/atlas.json" "$HERE/assets/atlas_template.html" "$HERE/assets/fonts_embed.css" "$OUT/CDG_treatment_hypothesis_atlas.html" "$HERE/data/other_methods.json" "$HERE/data/references.json" "$HERE/data/confidence.json"
"$PY" -I "$HERE/code/export_leads_csv.py" "$HERE/data/atlas.json" "$OUT/cdg_nutrient_leads.csv"
echo "7/9 slides of the deck that are written from data: how it works, other methods, confidence, sources, contents"
"$PY" -I "$HERE/code/make_method_slides.py" "$HERE/data/atlas.json" "$HERE/data/leads.json" "$HERE/qa" "$HERE/deck/slides"
"$PY" -I "$HERE/code/make_other_slides.py" "$HERE/data/other_methods.json" "$HERE/deck/slides"
"$PY" -I "$HERE/code/make_confidence_slides.py" "$HERE/data/confidence.json" "$HERE/deck"
"$PY" -I "$HERE/code/make_sources_slides.py" "$HERE/data/references.json" "$HERE/deck"
"$PY" -I "$HERE/code/make_contents_slide.py" "$HERE/deck"
echo "8/9 standalone deck"
"$PY" -I "$HERE/code/make_deck_html.py" "$HERE/deck" "$HERE/assets/fonts_embed.css" "$OUT/CDG_results_review.html" "$HERE/data/references.json" "$HERE/deck/slide_sources.json"
echo "9/9 text-overflow check of every map and slide, and a layout check of every page of the atlas at 390 and 1280 px (needs Chrome; skipped when none is found)"
OVERFLOW_RC=0
"$PY" -I "$HERE/code/qa_overflow.py" "$HERE/data/atlas.json" "$HERE/assets/fonts_embed.css" "$OUT/CDG_results_review.html" "$HERE/qa/overflow_result.json" --atlas-page "$OUT/CDG_treatment_hypothesis_atlas.html" || OVERFLOW_RC=$?
shasum -a 256 "$OUT"/CDG_treatment_hypothesis_atlas.html "$OUT"/CDG_results_review.html "$OUT"/cdg_nutrient_leads.csv "$OUT"/cdg_other_methods_top_results.csv "$OUT"/cdg_sources.csv "$OUT"/cdg_method_confidence.csv "$OUT"/cdg_compound_weights.csv "$OUT"/REFERENCES.md "$HERE"/data/atlas.json "$HERE"/data/leads.json "$HERE"/data/other_methods.json "$HERE"/data/references.json "$HERE"/data/confidence.json
exit $OVERFLOW_RC
