"""Write PROTOCOL_FROZEN.json (SPEC section 7)."""
import datetime, hashlib, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
code = sorted([str(p.relative_to(ROOT)) for p in (ROOT / "code").glob("*.py")] + [str(p.relative_to(ROOT)) for p in (ROOT / "code").glob("*.sh")]
              + [str(p.relative_to(ROOT)) for p in (ROOT / "extension").glob("*.py")] + ["run_all.sh", "tests/test_extension.py"])
other = ["extension/patch.tsv", "extension/EXTENSION_FROZEN.json", "requirements.lock.txt", "data/manifest.tsv",
         "build/library_map.csv", "build/stage2_genes_ensembl.txt", "build/stage2_genes_symbols.txt", "build/screen_primary.pkl",
         "build/coverage_primary.pkl", "build/cdgx_primary.pkl", "results/scores_long.csv.gz", "results/scope.json",
         "results/universe_genes.txt", "results/hits.csv", "results/tuning_loco.json", "COORDINATOR_NOTE_screen_stall.md"]
out = dict(method="metabolic_bypass_v2", version="2.0", frozen_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
           config=dict(model="build/cdgx_primary.pkl (Human-GEM v2.1.1 + cdgx groups a-d, gap-filled routes on)", knockout="strict",
                       blocked_threshold=0.05, supplement_cap="medium cap + 15 x objective flux", gap_weight=1.0, trivial_weight=1.0,
                       objectives="code/protocol_v2.py (88)", gene_set="gene_universe.csv imd_gene or in_cdg198, mapped to the model (723)"),
           sha256={f: sha(ROOT / f) for f in code + other},
           command=".venv/bin/python -I code/screen_v2.py primary && .venv/bin/python -I code/assemble_v2.py primary --genes-file build/stage2_genes_symbols.txt",
           seeds="deterministic LPs; scorer seed default", statement="FREEZE_STATEMENT.md")
json.dump(out, open(ROOT / "PROTOCOL_FROZEN.json", "w"), indent=1)
print(len(out["sha256"]), "files hashed")
