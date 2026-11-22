"""Copy the small first-program result tables that the "Other methods" tab needs into atlas/inputs/other_methods (atlas tool, run once by the owner of the build tree).

usage: python -I prepare_other_methods_inputs.py <build tree root (the folder with l1000/, kg_controls/, transcriptomes/ ...)> <out dir> <folder with scoreboard.csv>

Why: the first program (L1000, OREVID, transcriptome and proteomic reversal, target coverage per gene) lived in the folder repurposing_v2, which was deleted on 20 Nov 2026.
The v3 package keeps the re-scored target matcher, MATRIX, accumulation and flux outputs, but not these tables, so the atlas builder reads compact copies of them from here.
Each copy keeps the rows of the original; only text columns that are boilerplate (caveats, sources) are dropped from the large tables, and large tables are gzipped (mtime 0, so the bytes are stable).
SOURCES.tsv lists the sha256 of every original and of every copy.
"""
import csv
import gzip
import hashlib
import io
import json
import sys
from pathlib import Path

import pandas as pd

root, out, score_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_gz(df: pd.DataFrame, path: Path) -> None:
    buf = io.StringIO()
    df.to_csv(buf, index=False, lineterminator="\n")
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
        gz.write(buf.getvalue().encode("utf-8"))


rows = []


def record(src: Path, dst: Path, what: str) -> None:
    try:
        shown = str(src.relative_to(root))
    except ValueError:
        shown = f"{src.parent.name}/{src.name}"
    rows.append([shown, src.stat().st_size, sha(src), dst.name, dst.stat().st_size, sha(dst), what])


# L1000: the extended hit table without the two long text columns
src = root / "l1000/results/hits_extended.csv"
df = pd.read_csv(src)
keep = ["gene", "mechanism_label", "intervention", "intervention_id", "max_clinical_stage", "direction_compatible", "rank_within_gene", "arm", "tier", "z", "n_sig", "n_cell", "tas_q75",
        "cytotoxic", "upr_inducer", "annotated", "class_supported", "replicate_q", "moa", "classes", "modalities", "own_gene_z", "hub_phase", "gene_promiscuity_fold"]
dst = out / "l1000_hits_extended.csv.gz"
write_gz(df[keep], dst)
record(src, dst, "all 3,722 rows; columns evidence_note, caveats, source and derived columns dropped")

# L1000: class-level results of arm A (compound class raises the transcript of the CDG gene), the rows that pass the frozen filter
src = root / "l1000/results/class_enrichment.csv"
ce = pd.read_csv(src)
sel = ce[(ce["arm"] == "A_transcript_effect_on_gene") & (ce["q_enriched_or_reversal"] < 0.05) & (ce["mean_z"] >= 2)]
dst = out / "l1000_class_hits_armA.csv"
sel[["arm", "cdg_gene", "modality", "class", "n_members", "mean_z", "q_enriched_or_reversal", "frac_members_z_ge2", "top_member_up"]].to_csv(dst, index=False, lineterminator="\n")
record(src, dst, "arm A rows with q below 0.05 and mean z at least 2 (the class hypotheses)")

for name, new, what in (("l1000/results/summary_numbers.json", "l1000_summary_numbers.json", "copied unchanged"), ("l1000/results/calibration_hdaci.csv", "l1000_calibration_hdaci.csv", "copied unchanged"),
                        ("targets/results/gene_coverage.csv", "targets_gene_coverage.csv", "copied unchanged (198 CDG genes: chemical matter and the reason for no agent)"),
                        ("transcriptomes/results/hits.csv", "transcriptome_reversal_hits.csv", "copied unchanged (50 hits of the NGLY1 contrast)"),
                        ("proteomics/results/hits.csv", "proteomic_reversal_hits.csv", "copied unchanged (50 hits of the PMM2 proteomic contrast)"),
                        ("kg_controls/results/by_method/hits_orevid.csv", "orevid_panel_hits.csv", "copied unchanged (96 rows of the shipped OREVID panel)"),
                        ("kg_controls/results/orevid_full/orevid_full_summary.md", "orevid_full_summary.md", "copied unchanged"),
                        (str(score_dir / "scoreboard.csv"), "scoreboard.csv", "copied unchanged (9 methods on the 33-row CDG truth set, first program)"),
                        (str(score_dir / "scoreboard_summary.json"), "scoreboard_summary.json", "copied unchanged")):
    s = root / name if not Path(name).is_absolute() else Path(name)
    d = out / new
    d.write_bytes(s.read_bytes())
    record(s, d, what)

src = root / "kg_controls/results/orevid_full/hits.csv"
of = pd.read_csv(src)
dst = out / "orevid_ablation_hits.csv.gz"
write_gz(of.drop(columns=["caveats", "source"]), dst)
record(src, dst, "all 1,340 rows of the ablated variant; columns caveats and source dropped")

with open(out / "SOURCES.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["original (relative to the build tree)", "original bytes", "original sha256", "copy", "copy bytes", "copy sha256", "what changed"])
    w.writerows(rows)
(out / "README.md").write_text(
    "# Inputs of the Other methods tab\n\n"
    "Compact copies of the first-program result tables that were kept only in the deleted folder `repurposing_v2`.\n"
    "They are read by `atlas/code/build_other_methods.py` together with the v3 results of the target matcher, MATRIX, accumulation, flux model and the drug stacks.\n"
    "`SOURCES.tsv` lists the original file, its sha256 and the sha256 of the copy.\n"
    "`atlas/code/prepare_other_methods_inputs.py` made the copies (it needs the build tree, which is not part of the package).\n", encoding="utf-8")
print(json.dumps({"files": len(rows), "bytes": sum(r[4] for r in rows)}))
