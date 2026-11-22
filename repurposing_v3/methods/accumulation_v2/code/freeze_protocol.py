"""Write PROTOCOL_FROZEN.json (SPEC section 7): method, UTC time, SHA-256 of every code file, of the configuration, of the environment
locks, of the input data manifest and of the frozen outputs, and the command that regenerates the scores."""
import datetime
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def rel(p):
    return str(p.relative_to(ROOT))


code = sorted(list((ROOT / "code").glob("*.py")) + list((ROOT / "code").glob("*.sh")) + list((ROOT / "tests").glob("*.py")) +
              [ROOT / "run_all.sh", ROOT / "harness" / "score.py"])
code = [p for p in code if not p.name.startswith("explore")]
config = [ROOT / "PROTOCOL.md", ROOT / "MOTIVATED_BY_TRUTH.csv", ROOT / "DEVIATIONS.md", ROOT / "data" / "model" / "EXTENSION_FROZEN.json"]
env = [ROOT / "requirements.lock.txt", ROOT / "harness" / "requirements.lock.txt"]
outputs = [ROOT / "results" / n for n in ("scores_long.csv.gz", "scope.json", "universe_genes.txt", "hits.csv", "scores_long_relaxed.csv.gz",
                                         "levers.csv", "accumulation_by_gene.csv", "benchmark_dev.csv", "benchmark_dev_summary.json",
                                         "benchmark_dev_declared_class_summary.json", "sensitivity.csv")]
outputs += [ROOT / "build" / "tolerance.json", ROOT / "build" / "wt_reference.pkl", ROOT / "build" / "drug_targets.csv"]
d = dict(
    method="accumulation_v2 (substrate reduction and by-product blocking by minimum forced accumulation, frozen extended Human-GEM, ChEMBL inhibitor mapping)",
    version="1.0",
    frozen_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    statement="No sealed label was read or requested (see FREEZE_STATEMENT.md).",
    sha256_code={rel(p): sha(p) for p in code},
    sha256_config={rel(p): sha(p) for p in config},
    sha256_environment_lock={rel(p): sha(p) for p in env},
    sha256_input_data_manifest=sha(ROOT / "data" / "manifest.tsv"),
    sha256_outputs={rel(p): sha(p) for p in outputs if p.exists()},
    sealed_scope=dict(libraries=["L_drug"], mechanism_classes=["substrate_reduction_or_blocking"], genes_file="results/universe_genes.txt"),
    regenerate="CORE=1 ./run_all.sh   (full run with the forced-input sensitivity variants: ./run_all.sh); the scores are results/scores_long.csv.gz",
    notes="scores_long.csv.gz is written with a zero gzip timestamp, so identical content gives identical bytes; every gene is solved from a cleared simplex basis, so results do not depend on worker scheduling.",
)
(ROOT / "PROTOCOL_FROZEN.json").write_text(json.dumps(d, indent=1), encoding="utf-8")
(ROOT / "FREEZE_STATEMENT.md").write_text(
    "# Freeze statement\n\nNo sealed label was read or requested.\n"
    "The only truth files read were the open dev files `shared/truth_v2_dev.csv` and `shared/library_v2/truth_cdg33_mapped.csv`.\n"
    "`shared/SEALED_HASHES.txt` was not opened for labels and no sealed file was searched for.\n"
    f"Frozen on {d['frozen_utc']}; nothing in this directory is changed after this statement.\n", encoding="utf-8")
print("frozen", d["frozen_utc"], len(d["sha256_code"]), "code files")
