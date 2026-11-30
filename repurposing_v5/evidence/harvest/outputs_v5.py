"""The committed tables of the harvest, written from the unit files and the measurements of the work folder.

Committed (inside the package, every file under 4.8 MB, no abstract text, text from outside only in the .csv.gz files):
  queries_v5.csv              gene, form, source, the exact query text, total hit count, status (and the query id, the numbers returned and kept, a note)
  harvest_index_v5.csv.gz     one row per gene, form and record kept: identifiers, year, journal, title, publication types, query id, sha256 of the stored abstract text
  harvest_mentions_v5.csv.gz  the library names (drugs, nutrients) found in each retrieved record, by whole-word match (Amendment 2 of the protocol)
  harvest_summary_v5.csv      one row per gene and form: counts by source and status, the ambiguity call of the symbol
  ambiguous_symbols_v5.csv    the tokens (symbols, previous symbols, aliases) that the measurement called ambiguous or could not measure
  symbol_measurements_v5.csv  the measurement of every token
  term_tables_v5.csv          the term table of every gene and form, with the reason for every term that was not used
In the work folder (outside the repository): records_v5.jsonl.gz, every retrieved record once, with its abstract text.
Every table is a pure function of the unit files and the measurements, so a rerun from the cache gives the same bytes.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

HARVEST_DIR = Path(__file__).resolve().parent
CODE_DIR = HARVEST_DIR.parent / "litcheck" / "code"
for _folder in (HARVEST_DIR, CODE_DIR):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import harvest_v5  # noqa: E402
import mentions_v5  # noqa: E402
from common_v5 import work_harvest_dir  # noqa: E402

import io_v5  # noqa: E402
import paths_v5  # noqa: E402

OUT_DIR = HARVEST_DIR

QUERIES_COLUMNS = ["gene", "form", "source", "query", "total_hits", "status", "query_id", "n_returned", "n_kept", "note"]
INDEX_COLUMNS = ["gene", "form", "source", "record_id", "year", "journal", "title", "publication_types", "query_id", "abstract_sha256", "rank", "selected_by"]
MENTION_COLUMNS = ["source", "record_id", "matched_form", "libraries", "therapeutic_ids", "n_mentions", "in_title", "in_interventions"]
SUMMARY_COLUMNS = [
    "gene", "form", "form_inheritance", "symbol_ambiguous", "symbol_call", "symbol_records_with_context", "symbol_records_read",
    "n_gene_terms", "n_disease_terms",
    "pubmed_status", "pubmed_total_hits", "pubmed_candidates", "pubmed_kept", "pubmed_kept_top", "pubmed_kept_type_only", "pubmed_with_abstract",
    "clinicaltrials_status", "clinicaltrials_total_hits", "clinicaltrials_kept",
    "records_total", "zero_records", "records_with_drug_name", "records_with_nutrient_name",
]
MEASUREMENT_COLUMNS = ["gene", "token", "kind", "status", "n_records", "n_context", "share", "total_hits", "ambiguous", "used_as"]


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest() if text else ""


def load_units(forms: pd.DataFrame) -> tuple[list[dict], list[str]]:
    """The unit file of every gene and form, in the order of the form table, and the units that have none."""
    units, missing = [], []
    for _, row in forms.iterrows():
        path = harvest_v5.units_dir() / f"{harvest_v5.unit_id(row['gene'], row['form'])}.json"
        if path.exists():
            units.append(json.loads(path.read_text(encoding="utf-8")))
        else:
            missing.append(f"{row['gene']} {row['form']}")
    return units, missing


def _note_pubmed(pm: dict) -> str:
    parts = []
    not_found = sum(1 for w in pm.get("warnings", []) if w.startswith("quotedphrasesnotfound"))
    if not_found:
        parts.append(f"{not_found} phrases not in PubMed")
    if pm.get("n_fetch_failed"):
        parts.append(f"{pm['n_fetch_failed']} records not fetched")
    if pm.get("n_missing"):
        parts.append(f"{pm['n_missing']} ids not returned by efetch")
    if pm.get("message"):
        parts.append(pm["message"][:120])
    return "; ".join(parts)


def _note_ct(ct: dict) -> str:
    parts = []
    if ct.get("terms_dropped"):
        parts.append(f"{len(ct['terms_dropped'])} terms dropped after HTTP 400 too complicated")
    if ct.get("message"):
        parts.append(ct["message"][:120])
    return "; ".join(parts)


def queries_table(units: list[dict]) -> pd.DataFrame:
    rows = []
    for u in units:
        pm, ct = u["pubmed"], u["clinicaltrials"]
        rows.append({"gene": u["gene"], "form": u["form"], "source": "pubmed", "query": pm["query"], "total_hits": pm["total_hits"], "status": pm["status"],
                     "query_id": f"{u['unit_id']}:pubmed", "n_returned": pm["n_candidates"], "n_kept": len(pm["records"]), "note": _note_pubmed(pm)})
        rows.append({"gene": u["gene"], "form": u["form"], "source": "clinicaltrials", "query": ct.get("query", ""), "total_hits": ct["total_hits"],
                     "status": ct["status"], "query_id": f"{u['unit_id']}:ctgov", "n_returned": len(ct["records"]), "n_kept": len(ct["records"]), "note": _note_ct(ct)})
    return pd.DataFrame(rows, columns=QUERIES_COLUMNS).sort_values(["gene", "form", "source"], kind="stable").reset_index(drop=True)


def index_table(units: list[dict]) -> pd.DataFrame:
    rows = []
    for u in units:
        for rec in u["pubmed"]["records"]:
            rows.append({"gene": u["gene"], "form": u["form"], "source": "pubmed", "record_id": rec["id"], "year": rec["year"], "journal": rec["journal"],
                         "title": rec["title"], "publication_types": "|".join(rec["pub_types"]), "query_id": f"{u['unit_id']}:pubmed",
                         "abstract_sha256": sha256_text(rec["abstract"]), "rank": rec["rank"], "selected_by": rec["selected_by"]})
        for pos, rec in enumerate(u["clinicaltrials"]["records"], 1):
            rows.append({"gene": u["gene"], "form": u["form"], "source": "clinicaltrials", "record_id": rec["id"], "year": rec["year"], "journal": "ClinicalTrials.gov",
                         "title": rec["title"], "publication_types": "|".join([rec["study_type"]] + list(rec["phases"])), "query_id": f"{u['unit_id']}:ctgov",
                         "abstract_sha256": sha256_text(rec["abstract"]), "rank": pos, "selected_by": "first page"})
    frame = pd.DataFrame(rows, columns=INDEX_COLUMNS)
    return frame.sort_values(["gene", "form", "source", "rank"], kind="stable").reset_index(drop=True)


def unique_records(units: list[dict]) -> dict[tuple[str, str], dict]:
    """Every retrieved record once, keyed by (source, id), with its full text; a record that two units share is stored once."""
    records: dict[tuple[str, str], dict] = {}
    for u in units:
        for rec in u["pubmed"]["records"]:
            records.setdefault(("pubmed", rec["id"]), {k: v for k, v in rec.items() if k not in ("rank", "selected_by")})
        for rec in u["clinicaltrials"]["records"]:
            records.setdefault(("clinicaltrials", rec["id"]), rec)
    return records


def mentions_table(records: dict[tuple[str, str], dict], index: mentions_v5.NameIndex) -> pd.DataFrame:
    rows = []
    for key in sorted(records):
        rows += mentions_v5.mentions_of(index, records[key])
    return pd.DataFrame(rows, columns=MENTION_COLUMNS)


def measurement_table(measured: dict, units: list[dict]) -> pd.DataFrame:
    """One row per token of every gene: the measurement, and what became of the token in the queries."""
    used: dict[tuple[str, str], str] = {}
    for u in units:
        for t in u["terms"]:
            if t["origin"] in ("symbol", "symbol_phrase", "previous_symbol", "alias"):
                key = (u["gene"], t["text"] if t["origin"] in ("previous_symbol", "alias") else u["gene"])
                if t["origin"] == "symbol":
                    used[key] = "bare symbol"
                elif t["origin"] == "symbol_phrase":
                    used[key] = "phrases gene and deficiency"
                else:
                    used[key] = "kept" if t["used"] else f"dropped: {t['reason']}"
    rows = []
    for gene in sorted(measured["calls"]):
        for token, call in sorted(measured["calls"][gene].items(), key=lambda kv: (measured["kinds"][gene][kv[0]] != "symbol", kv[0].lower())):
            rows.append({"gene": gene, "token": token, "kind": measured["kinds"][gene][token], "status": call.status, "n_records": call.n_records,
                         "n_context": call.n_context, "share": "" if call.share is None else f"{call.share:.2f}", "total_hits": call.total_hits,
                         "ambiguous": call.ambiguous or call.status == "not_measured", "used_as": used.get((gene, token), "")})
    return pd.DataFrame(rows, columns=MEASUREMENT_COLUMNS)


def term_table(units: list[dict]) -> pd.DataFrame:
    rows = []
    for u in units:
        for t in u["terms"]:
            rows.append({"gene": u["gene"], "form": u["form"], "role": t["role"], "origin": t["origin"], "term": t["text"], "used": t["used"],
                         "reason": t["reason"], "pubmed_hits": t["hits"]})
    return pd.DataFrame(rows, columns=["gene", "form", "role", "origin", "term", "used", "reason", "pubmed_hits"])


def summary_table(units: list[dict], mention_rows: pd.DataFrame, measured: dict) -> pd.DataFrame:
    drug_records = set(map(tuple, mention_rows.loc[mention_rows["libraries"].str.contains("drug"), ["source", "record_id"]].to_numpy()))
    nutrient_records = set(map(tuple, mention_rows.loc[mention_rows["libraries"].str.contains("nutrient"), ["source", "record_id"]].to_numpy()))
    rows = []
    for u in units:
        pm, ct = u["pubmed"], u["clinicaltrials"]
        call = measured["calls"].get(u["gene"], {}).get(u["gene"])
        keys = [("pubmed", r["id"]) for r in pm["records"]] + [("clinicaltrials", r["id"]) for r in ct["records"]]
        rows.append({
            "gene": u["gene"], "form": u["form"], "form_inheritance": u["form_inheritance"], "symbol_ambiguous": u["symbol_ambiguous"],
            "symbol_call": u["symbol_status"] if call is None else ("ambiguous" if call.ambiguous else call.status if call.status != "measured" else "specific"),
            "symbol_records_with_context": "" if call is None else call.n_context, "symbol_records_read": "" if call is None else call.n_records,
            "n_gene_terms": sum(1 for t in u["terms"] if t["role"] == "gene" and t["used"]),
            "n_disease_terms": sum(1 for t in u["terms"] if t["role"] == "disease" and t["used"]),
            "pubmed_status": pm["status"], "pubmed_total_hits": pm["total_hits"], "pubmed_candidates": pm["n_candidates"], "pubmed_kept": len(pm["records"]),
            "pubmed_kept_top": sum(1 for r in pm["records"] if r["selected_by"] in ("top", "top+type")),
            "pubmed_kept_type_only": sum(1 for r in pm["records"] if r["selected_by"] == "type"),
            "pubmed_with_abstract": sum(1 for r in pm["records"] if r["has_abstract"]),
            "clinicaltrials_status": ct["status"], "clinicaltrials_total_hits": ct["total_hits"], "clinicaltrials_kept": len(ct["records"]),
            "records_total": len(keys), "zero_records": not keys,
            "records_with_drug_name": sum(1 for k in keys if k in drug_records), "records_with_nutrient_name": sum(1 for k in keys if k in nutrient_records),
        })
    return pd.DataFrame(rows, columns=SUMMARY_COLUMNS)


def write_records_jsonl(records: dict[tuple[str, str], dict], path: Path) -> Path:
    """Every retrieved record once, with its text, in the work folder (never in the package: it is text from outside)."""
    target = paths_v5.check_writable(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(target, mode="wb", mtime=0) as handle:
        for key in sorted(records):
            handle.write((json.dumps(records[key], ensure_ascii=False, sort_keys=True) + "\n").encode("utf-8"))
    return target


def write_all(universe: pd.DataFrame, forms: pd.DataFrame) -> dict:
    """Write every committed table and the records file of the work folder; returns the counts that were written."""
    measured = harvest_v5.load_measurements()
    units, missing = load_units(forms)
    if missing:
        raise RuntimeError(f"{len(missing)} gene and form units have no unit file, for example {missing[:3]}; run the retrieve phase first")
    queries = queries_table(units)
    index = index_table(units)
    records = unique_records(units)
    name_index = mentions_v5.NameIndex(mentions_v5.load_library_names())
    mentions = mentions_table(records, name_index)
    summary = summary_table(units, mentions, measured)
    measurements = measurement_table(measured, units)
    terms_frame = term_table(units)
    outputs = {
        "queries_v5.csv": queries, "harvest_index_v5.csv.gz": index, "harvest_mentions_v5.csv.gz": mentions, "harvest_summary_v5.csv": summary,
        "ambiguous_symbols_v5.csv": measurements[measurements["ambiguous"]].reset_index(drop=True), "symbol_measurements_v5.csv": measurements,
        "term_tables_v5.csv": terms_frame,
    }
    for name, frame in outputs.items():
        io_v5.write_csv(OUT_DIR / name, frame)
    write_records_jsonl(records, work_harvest_dir() / "records_v5.jsonl.gz")
    counts = {name: len(frame) for name, frame in outputs.items()}
    counts["unique_records"] = len(records)
    print(f"outputs: {counts}", flush=True)
    return counts
