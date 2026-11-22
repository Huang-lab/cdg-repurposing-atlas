"""Write extension/EXTENSION_FROZEN.json: SHA-256 of the patch, the code and the output models."""
import datetime
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


files = ["extension/patch.tsv", "extension/curated.py", "extension/build_patch.py", "extension/apply_patch.py",
         "extension/gene_ids.tsv", "extension/unmodelable_genes.csv", "extension/MOTIVATED_BY_TRUTH.csv",
         "extension/apply_report.json", "extension/apply_report_cofactor.json", "extension/build_patch.py", "extension/rule_log.tsv", "build/Human-GEM_cdgx.xml", "build/Human-GEM_cdgx_cofactor.xml",
         "build/cdgx_primary.pkl", "build/cdgx_cofactor.pkl", "build/cdgx_primary_nogap.pkl", "build/cdgx_cofactor_nogap.pkl",
         "data/humangem_v2.1.1/Human-GEM.xml", "data/uniprot_human_reviewed/uniprot_human_reviewed.tsv.gz",
         "code/protocol.py", "code/protocol_v2.py", "code/hgem_core.py", "code/cdgx_core.py", "requirements.lock.txt"]
out = dict(extension="Human-GEM v2.1.1 cdgx", version="1.0", frozen_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
           primary_model="build/Human-GEM_cdgx.xml (groups a-d, gap-filled routes on)",
           switches={"cofactor_coupling": "build/Human-GEM_cdgx_cofactor.xml (group e)",
                     "no_gapfilled": "apply_patch.py --no-gapfilled (pickles cdgx_*_nogap.pkl)"},
           sha256={f: sha(ROOT / f) for f in files},
           regenerate="./run_all.sh (Stage 1 part) or: .venv/bin/python -I extension/build_patch.py && .venv/bin/python -I extension/apply_patch.py")
json.dump(out, open(ROOT / "extension" / "EXTENSION_FROZEN.json", "w"), indent=1)
print("frozen", len(files), "files")
