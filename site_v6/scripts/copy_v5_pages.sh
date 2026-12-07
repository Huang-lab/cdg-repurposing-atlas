#!/usr/bin/env bash
#
# Build the public pages of version 5 and copy them, byte for byte, into site_v6/served/, the folder that holds the site of version 6 and its archived pages.
# One command from anywhere in the repository:   bash site_v6/scripts/copy_v5_pages.sh
#
# That folder is no longer served; `site/publish.py` is what copies a folder of pages into standalone_reports/.
# Run this only for a documented correction to version 5.
#
# 1. the facts of version 5 that the landing page and the progression page are built from (repurposing_v5/atlas_v5/site_facts_v5.json);
# 2. the explorer of version 5, with the links to the landing page and the progression page, and a byte-exact copy of the five tables next to it
#    (render_explorer_v5.py writes both; the build date shown on the page is the build date of the tables, from atlas_facts_v5.json);
# 3. the landing page and the progression page (site_v6/build_site.py, which needs only the standard library).
#
# Needs repurposing_v5/.venv (uv venv repurposing_v5/.venv --python 3.12 && uv pip install --python repurposing_v5/.venv/bin/python --require-hashes -r repurposing_v5/requirements.lock.txt).
# After it, run: python3 scripts/update_manifest.py (the manifest lists the facts file) and the tests of site_v6/, repurposing_v4/ and repurposing_v5/.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."

PY=repurposing_v5/.venv/bin/python
[ -x "$PY" ] || { echo "missing $PY: create the hash-locked environment of version 5 first (see repurposing_v5/README.md)" >&2; exit 1; }

"$PY" -I repurposing_v5/atlas_v5/write_site_facts_v5.py

# The page shows the build date of the tables; an empty value (tables built without a date) leaves the page without one.
SOURCE_DATE_EPOCH="$("$PY" -I -c '
import datetime as dt, json
built = json.load(open("repurposing_v5/atlas_v5/atlas_facts_v5.json"))["built_utc"]
print(int(dt.datetime.strptime(built, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=dt.timezone.utc).timestamp()) if built else "")
')"
export SOURCE_DATE_EPOCH
"$PY" -I repurposing_v5/atlas_v5/render_explorer_v5.py --tables repurposing_v5/atlas_v5 --out site_v6/served --site-links

python3 -I site_v6/build_site.py
