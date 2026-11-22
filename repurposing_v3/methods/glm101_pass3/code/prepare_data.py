# The only code that opens the PXD050018 abundance table (protocol v1.1, amendment C).
# It verifies the frozen protocol hashes first, writes the audit line, then applies the row selection of PROTOCOL_PASS2 section 2
# (protocol v1.0 section 3) and writes data/prepared.csv.gz (selected rows, 16 linear abundances, metadata) and data/sex_markers.csv.
import csv, datetime, gzip, hashlib, re, sys
from pathlib import Path
import numpy as np
import pandas as pd

G = Path(sys.argv[1]).resolve()
REPO = G.parent
TABLE = REPO / "proteomics/data/pass2/PXD050018/protein_table_raw.csv.gz"
TABLE_SHA = "d2befcecea1b970fd663f40a081c5b9ccec10a3b0ef10e2eb32d708a674f10ce"
HGNC = REPO / "proteomics/data/annotation/hgnc_complete_set.txt"
CHANNELS = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N", "132C", "133N", "133C", "134N"]
SEX_MARKERS = ["RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D", "UTY", "USP9Y", "ZFY", "NLGN4Y"]

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

# 1. protocol hashes must match the frozen record
rec = {}
for line in (G / "PROTOCOL_PASS3.sha256").read_text().splitlines():
    parts = line.split()
    if len(parts) == 2 and parts[1].endswith(".md"):
        rec[parts[1]] = parts[0]
for f in ["PROTOCOL_PASS3.md", "PROTOCOL_PASS3_ADDENDUM_v1.1.md"]:
    if rec.get(f) != sha(G / f):
        sys.exit(f"REFUSED: {f} does not match its frozen SHA-256")
if sha(TABLE) != TABLE_SHA:
    sys.exit("REFUSED: the abundance table does not match its recorded SHA-256")
log = G / "logs/abundance_first_opened.txt"
now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
line = f"{now}\tPROTOCOL_PASS3.md {rec['PROTOCOL_PASS3.md']}\tPROTOCOL_PASS3_ADDENDUM_v1.1.md {rec['PROTOCOL_PASS3_ADDENDUM_v1.1.md']}\ttable {TABLE_SHA}\n"
with open(log, "a") as fh:
    fh.write(("first_open\t" if log.stat().st_size == 0 else "rerun\t") + line if log.exists() else line)

# 2. read the table
d = pd.read_csv(TABLE, low_memory=False)
print("columns:", list(d.columns))
ab = [f"ab_{c}" for c in CHANNELS]
assert all(c in d.columns for c in ab), "channel columns missing"

hg = pd.read_csv(HGNC, sep="\t", dtype=str, keep_default_na=False)
hg = hg[hg["status"] == "Approved"]
APPROVED, LOC = set(hg["symbol"]), dict(zip(hg["symbol"], hg["location"]))
PREV, ALIAS = {}, {}
for s, p in zip(hg["symbol"], hg["prev_symbol"]):
    for x in p.split("|"):
        if x: PREV.setdefault(x, set()).add(s)
for s, a in zip(hg["symbol"], hg["alias_symbol"]):
    for x in a.split("|"):
        if x: ALIAS.setdefault(x, set()).add(s)
def map_symbol(sym):
    if not sym: return ""
    if sym in APPROVED: return sym
    if sym in PREV and len(PREV[sym]) == 1: return next(iter(PREV[sym]))
    if sym in ALIAS and len(ALIAS[sym]) == 1: return next(iter(ALIAS[sym]))
    return sym
d["gene_raw"] = d["description"].astype(str).map(lambda s: (re.search(r"GN=([^ ]+)", s) or [None, ""])[1])
d["symbol"] = d["gene_raw"].map(map_symbol)
d["location"] = d["symbol"].map(lambda s: LOC.get(s, ""))
d["n_peptides"] = pd.to_numeric(d["peptide_group_count"], errors="coerce")
d["n_psms"] = pd.to_numeric(d["psm_count"], errors="coerce")
uniq_col = next((c for c in d.columns if "unique" in c.lower()), None)
d["n_unique"] = pd.to_numeric(d[uniq_col], errors="coerce") if uniq_col else np.nan

base = (d["is_master_protein"] == 0) & (d["protein_fdr_confidence"] == 3) & (d["contaminant"].fillna(0).astype(int) == 0) & d["description"].astype(str).str.contains("OS=Homo sapiens")
# sex markers: before the chrY removal and the 2-peptide filter, at least one unique peptide (protocol v1.0 section 5.5)
sx = d[base & d["symbol"].isin(SEX_MARKERS) & (d["n_unique"] >= 1)].copy()
sx[["symbol", "accession", "n_peptides", "n_unique", "n_psms"] + ab].to_csv(G / "data/sex_markers.csv", index=False)
sel = d[base & (d["n_peptides"] >= 2) & ~d["location"].astype(str).str.startswith("Y")].copy()
sel = sel[sel["symbol"] != ""]
# one row per symbol: most PSMs, ties to the first row
sel["_ord"] = np.arange(len(sel))
sel = sel.sort_values(["symbol", "n_psms", "_ord"], ascending=[True, False, True]).drop_duplicates("symbol").sort_values("_ord")
out = sel[["accession", "symbol", "description", "n_peptides", "n_unique", "n_psms"] + ab].rename(columns=dict(zip(ab, CHANNELS)))
out.to_csv(G / "data/prepared.csv.gz", index=False)
print(f"rows in table {len(d)}; base-selected {int(base.sum())}; after >=2 peptides, chrY removal and one row per symbol {len(out)}; sex-marker rows {len(sx)}: {sorted(sx['symbol'])}")
