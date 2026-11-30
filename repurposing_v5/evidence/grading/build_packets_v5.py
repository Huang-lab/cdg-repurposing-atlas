"""Packets for the blind grading of the harvested CDG literature (protocol sections 8.1 and 8.2).

What goes in: the committed tables of the harvest (index, library-name mentions, term tables, summary) and the stored texts of the harvested records
(`harvest/records_v5.jsonl.gz` of the work folder, written by the harvest from its cache; this step needs no network).
What comes out: the first-pass batches of records for the graders, as gzip-compressed JSON lines (`.jsonl.gz`, the canonical packet that the validator reads)
and as plain text (`.txt`, the same content as one grader reads it), in the work folder outside the repository, and two committed tables:
`packets_summary_v5.csv` (counts, approximate tokens and sha256 of every packet file) and `selection_summary_v5.csv` (what each selection rule keeps).

A grader sees the gene, the disease form with the names of its term table, and the records, and nothing else: no rank, no selection reason, no library name,
no identifier of a treatment.  The reason why a record was chosen stays in the selection table of the work folder.

Which (unit, record) pairs are graded (a unit is a gene and disease form), one fixed rule:
  1. the record names the gene or its disorder (one used term of the term table of the unit occurs as whole words in the record); a record that does not cannot give
     a row that passes the hard check of protocol section 8.2, so it is left ungraded;
  2. and at least one of: the record is a ClinicalTrials.gov trial; the record is a PubMed record of a treatment-study type (Case Reports, Clinical Trial and its narrower
     types, Randomized Controlled Trial, Practice Guideline, Consensus Statement, Clinical Trial Protocol, Observational Study); the record mentions a name of the version 4
     libraries (`harvest_mentions_v5.csv.gz`); the record is among the first 10 of the unit by relevance (PubMed rank);
  3. and a record that carried the version 3 grade of a calibration pair, when the harvest holds it and it passes 1, is always included.
The packets of the calibration pairs sit inside these batches; when the harvest does not hold the record of a pair, a separate batch is built from the records stored
in version 3 (see `calibration_gate_v5.py`), in the same format.

Usage (from the repository root)
  repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/build_packets_v5.py             build and write
  ... --dry-run                                                                                       counts only, nothing is written
  ... --check                                                                                         rebuild in memory and compare with the files and the committed table
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import math
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V5 = HERE.parents[1]
HARVEST = V5 / "evidence" / "harvest"
for _folder in (HERE, V5 / "shared"):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import calibration_gate_v5 as CAL  # noqa: E402
import io_v5  # noqa: E402
import paths_v5  # noqa: E402
import schema_v5 as S  # noqa: E402

BATCH_TOKENS = 30_000            # about 56 records of the real harvest: a batch that a model agent reads and grades in one session
TOP_RANK = 10
ORDER_SEED = "cdg-v5-grading-order"
CALIBRATION_SLOT_SEED = "cdg-v5-grading-calibration-slot"
PACKETS_SUMMARY = HERE / "packets_summary_v5.csv"
SELECTION_SUMMARY = HERE / "selection_summary_v5.csv"
TREATMENT_STUDY_TYPES = frozenset({
    "Case Reports", "Clinical Trial", "Clinical Trial, Phase I", "Clinical Trial, Phase II", "Clinical Trial, Phase III", "Clinical Trial, Phase IV",
    "Controlled Clinical Trial", "Pragmatic Clinical Trial", "Adaptive Clinical Trial", "Equivalence Trial", "Randomized Controlled Trial",
    "Practice Guideline", "Consensus Statement", "Clinical Trial Protocol", "Observational Study",
})
HIDDEN_TYPES = frozenset({"Journal Article", "English Abstract"})     # types that say nothing about the design are not shown
HIDDEN_TYPE_PREFIXES = ("Research Support",)
INHERITANCE_WORDS = {"ar": "autosomal recessive", "ad": "autosomal dominant"}
SKIPPED_INHERITANCE = ("Not individually resolved in this catalog", "Unknown")
SUMMARY_COLUMNS = ["batch_id", "pass", "n_units", "n_records", "n_chars", "approx_tokens", "bytes_jsonl_gz", "sha256_jsonl_gz", "sha256_txt"]
SELECTION_COLUMNS = ["step", "description", "n_rows", "n_records", "n_units", "n_genes", "approx_tokens"]


# ---------------------------------------------------------------------------------------------
# the work folder
# ---------------------------------------------------------------------------------------------
def work_root(work: Path | str | None = None) -> Path:
    return Path(work) if work else paths_v5.work_dir()


def grading_dir(work: Path | str | None = None) -> Path:
    return work_root(work) / "grading"


def packets_dir(pass_no: int, work: Path | str | None = None) -> Path:
    return grading_dir(work) / "packets" / f"pass{pass_no}"


def grades_dir(pass_no: int, work: Path | str | None = None) -> Path:
    return grading_dir(work) / "grades" / f"pass{pass_no}"


def validated_dir(work: Path | str | None = None) -> Path:
    return grading_dir(work) / "validated"


def assignments_dir(work: Path | str | None = None) -> Path:
    return grading_dir(work) / "assignments"


# ---------------------------------------------------------------------------------------------
# bytes of the files (the same input gives the same bytes)
# ---------------------------------------------------------------------------------------------
def gzip_lines(objs: list[dict]) -> bytes:
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0) as handle:
        for obj in objs:
            handle.write((json.dumps(obj, ensure_ascii=False, sort_keys=True) + "\n").encode("utf-8"))
    return buffer.getvalue()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def hash_key(*parts: str) -> str:
    return hashlib.sha256("|".join(parts).encode("utf-8")).hexdigest()


def write_bytes(path: Path, data: bytes) -> Path:
    target = paths_v5.check_writable(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    return target


# ---------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------
def read_table(name: str) -> pd.DataFrame:
    return pd.read_csv(HARVEST / name, dtype=str, keep_default_na=False)


def load_records(work: Path | str | None = None) -> dict[tuple[str, str], dict]:
    path = work_root(work) / "harvest" / "records_v5.jsonl.gz"
    if not path.exists():
        raise SystemExit(f"the stored records of the harvest are not in the work folder: {path.name} (run the harvest with --offline from its cache)")
    records: dict[tuple[str, str], dict] = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            rec = json.loads(line)
            records[(rec["source"], rec["id"])] = rec
    return records


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest() if text else ""


def check_records_against_index(index: pd.DataFrame, records: dict[tuple[str, str], dict]) -> None:
    """Every index row has its record in the work folder and the stored abstract hashes to the value of the committed index."""
    missing, wrong = [], []
    for row in index.itertuples():
        rec = records.get((row.source, row.record_id))
        if rec is None:
            missing.append(f"{row.source}:{row.record_id}")
        elif sha256_text(rec.get("abstract", "")) != row.abstract_sha256:
            wrong.append(f"{row.source}:{row.record_id}")
    if missing or wrong:
        raise SystemExit(f"records missing from the stored harvest: {len(missing)} (for example {missing[:5]}); records whose abstract does not match the committed index: {len(wrong)} (for example {wrong[:5]})")


def packet_record(rec: dict) -> dict:
    """A harvest record as a packet record: its fields in the order shown, with labels; no rank, no selection reason, no library name."""
    if rec["source"] == "clinicaltrials":
        status = [f"overall status: {rec['overall_status'] or 'not given'}", f"study type: {rec['study_type'] or 'not given'}"]
        if rec.get("phases"):
            status.append("phases: " + ", ".join(rec["phases"]))
        status += [f"start: {rec['start_date'] or 'not given'}", f"completion: {rec['completion_date'] or 'not given'}", "results posted: " + ("yes" if rec.get("has_results") else "no")]
        interventions = "; ".join(f"{i['type']}: {i['name']}" for i in rec.get("interventions") or [])
        fields = [["TITLE", rec["title"]], ["OFFICIAL TITLE", rec["official_title"]], ["REGISTRY STATUS", "; ".join(status)], ["WHY STOPPED", rec["why_stopped"]],
                  ["CONDITIONS", "; ".join(rec.get("conditions") or [])], ["INTERVENTIONS", interventions], ["SUMMARY", rec["abstract"]]]
        types = ([rec["study_type"]] if rec["study_type"] else []) + list(rec.get("phases") or [])
        return {"id": rec["nct_id"] or rec["id"], "source": "clinicaltrials", "year": rec["year"], "journal": "ClinicalTrials.gov", "types": types, "fields": [f for f in fields if f[1]]}
    types = [t for t in rec.get("pub_types") or [] if t not in HIDDEN_TYPES and not t.startswith(HIDDEN_TYPE_PREFIXES)]
    fields = [["TITLE", rec["title"]], ["ABSTRACT", rec["abstract"]]]
    return {"id": f"PMID:{rec['id']}", "source": "pubmed", "year": rec["year"], "journal": rec["journal"], "types": types, "fields": [f for f in fields if f[1]]}


def inheritance_text(raw: str) -> str:
    if raw in INHERITANCE_WORDS:
        return INHERITANCE_WORDS[raw]
    if raw in SKIPPED_INHERITANCE or not raw:
        return ""
    return raw.replace(" | ", "; ")


def load_units(terms: pd.DataFrame, summary: pd.DataFrame) -> dict[tuple[str, str], dict]:
    """The header of every unit (gene and disease form): the used terms of the term table, the inheritance of the form and a note for an ambiguous symbol."""
    used = terms[terms["used"] == "True"]
    names: dict[tuple[str, str], dict[str, list[str]]] = {}
    for row in used.itertuples():
        entry = names.setdefault((row.gene, row.form), {"gene": [], "disease": []})
        if row.term not in entry[row.role]:
            entry[row.role].append(row.term)
    units = {}
    for row in summary.itertuples():
        entry = names.get((row.gene, row.form), {"gene": [], "disease": []})
        note = f"The symbol {row.gene} is also used for other things; count a record only when it is about this gene or this disorder." if row.symbol_ambiguous == "True" else ""
        units[(row.gene, row.form)] = {"gene": row.gene, "form": row.form, "gene_names": entry["gene"], "disease_names": entry["disease"],
                                       "inheritance": inheritance_text(row.form_inheritance), "symbol_note": note, "records": []}
    return units


# ---------------------------------------------------------------------------------------------
# the selection rule
# ---------------------------------------------------------------------------------------------
def selection_table(index: pd.DataFrame, mentions: pd.DataFrame, records: dict[tuple[str, str], dict], units: dict[tuple[str, str], dict],
                    needed: set[tuple[str, str, str]]) -> pd.DataFrame:
    """One row per row of the harvest index with the flags of every rule, the decision and, for a record that is not graded, the reason.

    `needed` holds (gene, form, record id) of the records that carried the version 3 grade of a calibration pair.
    """
    mention_keys = set(map(tuple, mentions[["source", "record_id"]].to_numpy()))
    rows = []
    packet_cache: dict[tuple[str, str], dict] = {}
    for r in index.itertuples():
        key = (r.source, r.record_id)
        if key not in packet_cache:
            packet_cache[key] = packet_record(records[key])
        pr = packet_cache[key]
        unit = units[(r.gene, r.form)]
        names_ok = S.record_names_unit(pr, unit)
        is_trial = r.source == "clinicaltrials"
        is_type = r.source == "pubmed" and bool(TREATMENT_STUDY_TYPES & set(r.publication_types.split("|")))
        has_name = key in mention_keys
        in_top = r.source == "pubmed" and int(r.rank) <= TOP_RANK
        pid = pr["id"]
        forced = names_ok and (r.gene, r.form, pid) in needed and not (is_trial or is_type or has_name or in_top)
        selected = names_ok and (is_trial or is_type or has_name or in_top or forced)
        by = [name for name, flag in (("trial", is_trial), ("type", is_type), ("library_name", has_name), ("top10", in_top), ("calibration", forced)) if flag and names_ok]
        reason = "" if selected else ("the record does not name the gene or its disorder" if not names_ok else "no rule applies")
        rows.append({"gene": r.gene, "form": r.form, "source": r.source, "record_id": pid, "rank": int(r.rank), "names_unit": names_ok, "is_trial": is_trial,
                     "is_treatment_type": is_type, "has_library_name": has_name, "in_top10": in_top, "forced_for_calibration": forced, "selected": selected,
                     "selected_by": "+".join(by), "not_selected_reason": reason, "approx_tokens": S.approx_tokens(S.render_record(pr)), "origin": "harvest",
                     "in_calibration_batch": False})
    return pd.DataFrame(rows)


def count_row(step: str, description: str, frame: pd.DataFrame) -> dict:
    return {"step": step, "description": description, "n_rows": len(frame), "n_records": frame[["source", "record_id"]].drop_duplicates().shape[0],
            "n_units": frame[["gene", "form"]].drop_duplicates().shape[0], "n_genes": frame["gene"].nunique(), "approx_tokens": int(frame["approx_tokens"].sum())}


def selection_summary(sel: pd.DataFrame, n_calibration_units: int, n_calibration_records: int, n_overlap: int, selection_sha: str) -> pd.DataFrame:
    """The committed table of what each rule keeps (rows of the harvest index; records, units and genes are counted once; tokens as in `schema_v5.approx_tokens`)."""
    ok = sel[sel["names_unit"]]
    rows = [
        count_row("index_all", "every row (gene, form, record) of the harvest index", sel),
        count_row("names_fail", "ungraded: the record does not name the gene or its disorder (hard check of protocol section 8.2 could not pass)", sel[~sel["names_unit"]]),
        count_row("names_ok", "rows whose record names the gene or its disorder", ok),
        count_row("rule_trial", "of these, ClinicalTrials.gov trials", ok[ok["is_trial"]]),
        count_row("rule_type", "of these, PubMed records of a treatment-study type", ok[ok["is_treatment_type"]]),
        count_row("rule_library_name", "of these, records that mention a name of the version 4 libraries", ok[ok["has_library_name"]]),
        count_row("rule_top10", f"of these, PubMed records among the first {TOP_RANK} of the unit by relevance", ok[ok["in_top10"]]),
        count_row("selected", "graded in the first pass: names_ok and at least one rule, or forced for calibration", sel[sel["selected"]]),
        count_row("ungraded_no_rule", "ungraded: names the gene or its disorder but no rule applies", ok[~ok["selected"]]),
        count_row("forced_for_calibration", "included only because the record carried the version 3 grade of a calibration pair", sel[sel["forced_for_calibration"]]),
    ]
    frame = pd.DataFrame(rows, columns=SELECTION_COLUMNS)
    zero = {"n_records": 0, "n_units": 0, "n_genes": 0, "approx_tokens": 0}
    extra = pd.DataFrame([
        {"step": "calibration_batch", "description": "separate batch built from the records stored in version 3 (the harvest lacks the needed record of those pairs): records, and units in n_units",
         "n_rows": n_calibration_records, **{**zero, "n_records": n_calibration_records, "n_units": n_calibration_units, "n_genes": n_calibration_units}},
        {"step": "calibration_batch_overlap", "description": "of these, records that the harvest selection holds as well; each is graded once, in the separate batch", "n_rows": n_overlap, **zero},
        {"step": "selection_table_sha256", "description": selection_sha, "n_rows": len(sel), **zero},
    ], columns=SELECTION_COLUMNS)
    return pd.concat([frame, extra], ignore_index=True)


# ---------------------------------------------------------------------------------------------
# the calibration pairs inside the harvest, and the fallback from version 3
# ---------------------------------------------------------------------------------------------
def needed_records(pairs=None) -> set[tuple[str, str, str]]:
    pairs = CAL.CALIBRATION_PAIRS if pairs is None else pairs
    return {(p["gene"], p["form"], p["needed_record"]) for p in pairs if p["role"] == "positive" and p["needed_record"]}


def v3_fallback_units(sel: pd.DataFrame, units: dict[tuple[str, str], dict], pairs=None, v3_folder: Path | None = None) -> tuple[list[dict], list[dict]]:
    """For a positive pair whose needed record is not in the graded selection, a unit built from the records that version 3 stored for the pair.

    Returns (units, report rows).  Only records with a PubMed identifier that name the gene or its disorder go in, in the same format as a harvest record.
    """
    pairs = CAL.CALIBRATION_PAIRS if pairs is None else pairs
    folder = v3_folder or paths_v5.V3 / "litcheck" / "retrieval"
    graded = {(r.gene, r.form, r.record_id) for r in sel[sel["selected"]].itertuples()}
    by_unit: dict[tuple[str, str], dict[str, dict]] = {}
    report = []
    for pair in pairs:
        if pair["role"] != "positive":
            continue
        held = (pair["gene"], pair["form"], pair["needed_record"]) in graded
        report.append({"pair_id": pair["pair_id"], "gene": pair["gene"], "needed_record": pair["needed_record"], "held_and_graded": held})
        if held:
            continue
        path = folder / f"{pair['pair_id']}.json"
        stored = json.loads(path.read_text(encoding="utf-8"))
        unit = units[(pair["gene"], pair["form"])]
        bucket = by_unit.setdefault((pair["gene"], pair["form"]), {})
        for rec in stored["europepmc"]["records"]:
            pmid = str(rec.get("pmid") or "")
            if not pmid.isdigit():
                continue
            fields = [["TITLE", rec.get("title") or ""], ["ABSTRACT", rec.get("abstract") or ""]]
            types = [t for t in rec.get("pub_types") or [] if t[:1].isupper() and t not in HIDDEN_TYPES and not t.startswith(HIDDEN_TYPE_PREFIXES)]
            pr = {"id": f"PMID:{int(pmid)}", "source": "pubmed", "year": str(rec.get("year") or ""), "journal": rec.get("journal") or "", "types": types, "fields": [f for f in fields if f[1]]}
            if S.record_names_unit(pr, unit):
                bucket.setdefault(pr["id"], pr)
        if pair["needed_record"] not in bucket:
            raise SystemExit(f"the version 3 store of pair {pair['pair_id']} does not hold {pair['needed_record']} as a record that names {pair['gene']}")
    out = []
    for key in sorted(by_unit):
        unit = {k: v for k, v in units[key].items() if k != "records"}
        unit["records"] = sorted(by_unit[key].values(), key=lambda r: hash_key(ORDER_SEED, key[0], key[1], r["id"]))
        out.append(unit)
    return out, report


# ---------------------------------------------------------------------------------------------
# batches
# ---------------------------------------------------------------------------------------------
def stream_units(sel: pd.DataFrame, records: dict[tuple[str, str], dict], units: dict[tuple[str, str], dict]) -> list[dict]:
    """The graded records as units, in a fixed pseudo-random order of units and of records (no rank, no gene order, no hint of a rule)."""
    out = []
    graded = sel[sel["selected"] & ~sel["in_calibration_batch"]]
    for (gene, form), group in graded.groupby(["gene", "form"], sort=True):
        unit = {k: v for k, v in units[(gene, form)].items() if k != "records"}
        recs = []
        for r in group.itertuples():
            source_id = r.record_id.split(":", 1)[1] if r.source == "pubmed" else r.record_id
            recs.append(packet_record(records[(r.source, source_id)]))
        unit["records"] = sorted(recs, key=lambda rec: hash_key(ORDER_SEED, gene, form, rec["id"]))
        out.append(unit)
    return sorted(out, key=lambda u: hash_key(ORDER_SEED, u["gene"], u["form"]))


def pack_units(units: list[dict], budget: int = BATCH_TOKENS) -> list[list[dict]]:
    """Cut a stream of units into batches of about equal size.

    The number of batches is the least that keeps the mean size under the budget, and the cuts are made at the record boundaries that are the nearest to
    equal shares of the whole stream, so that every batch (the last one too) has about the mean size.  A unit that is cut has its header again in the next batch,
    which makes the whole a little larger than the stream, so the cuts are made again with the size that the first pass gave until it no longer changes.
    No record is dropped or repeated and the order of the stream is kept.
    """
    def header_cost(unit: dict) -> int:
        return S.approx_tokens(S.render_unit({**unit, "records": []}, 1, 1))

    def record_cost(rec: dict) -> int:
        return S.approx_tokens(S.render_record(rec)) + 2

    def cut(total: float, n_batches: int) -> tuple[list[list[dict]], float]:
        batches: list[list[dict]] = []
        current: list[dict] = []
        done = 0.0                       # tokens placed so far, headers included
        for unit in units:
            chunk = None
            for rec in unit["records"]:
                cost = record_cost(rec)
                ideal = (len(batches) + 1) * total / n_batches
                extra = header_cost(unit) if chunk is None else 0
                if len(batches) < n_batches - 1 and (current or chunk) and done + extra + cost > ideal and done + extra + cost - ideal > ideal - done:
                    if chunk is not None:                                   # the nearer cut is before this record
                        current.append(chunk)
                        chunk = None
                    batches.append(current)
                    current = []
                if chunk is None:
                    chunk = {k: v for k, v in unit.items() if k != "records"} | {"records": []}
                    done += header_cost(unit)
                chunk["records"].append(rec)
                done += cost
                if len(batches) < n_batches - 1 and done >= (len(batches) + 1) * total / n_batches:     # the nearer cut is after this record
                    current.append(chunk)
                    chunk = None
                    batches.append(current)
                    current = []
            if chunk is not None:
                current.append(chunk)
        if current:
            batches.append(current)
        return batches, done

    total = float(sum(header_cost(u) + sum(record_cost(r) for r in u["records"]) for u in units))
    n_batches = max(1, math.ceil(total / budget))
    batches, done = cut(total, n_batches)
    for _ in range(5):
        if abs(done - total) < 1:
            break
        total = done
        batches, done = cut(total, n_batches)
    return batches


def make_batch_files(batch_id: str, pass_no: int, units: list[dict]) -> tuple[dict, bytes, bytes]:
    """(header, bytes of the `.jsonl.gz`, bytes of the `.txt`) of one batch."""
    header = {"type": "batch", "schema": S.SCHEMA_VERSION, "batch_id": batch_id, "pass": pass_no, "n_units": len(units), "n_records": sum(len(u["records"]) for u in units), "approx_tokens": 0}
    text = S.render_batch(header, units)
    header["approx_tokens"] = S.approx_tokens(text)
    objs = [header] + [{"type": "unit", **u} for u in units]
    return header, gzip_lines(objs), text.encode("utf-8")


def calibration_slot(n_regular: int) -> int:
    """The place of the separate calibration batch among the others (a hash, so that it is not always the last)."""
    return int(hash_key(CALIBRATION_SLOT_SEED)[:8], 16) % (n_regular + 1)


class Build:
    """Everything that the step makes, in memory: the files with their bytes, and the tables."""

    def __init__(self) -> None:
        self.files: dict[str, bytes] = {}              # name relative to the packets folder of pass 1 -> bytes
        self.summary = pd.DataFrame(columns=SUMMARY_COLUMNS)
        self.selection = pd.DataFrame()
        self.selection_summary = pd.DataFrame(columns=SELECTION_COLUMNS)
        self.selection_bytes = b""
        self.calibration_report: list[dict] = []
        self.calibration_batches: list[str] = []       # the identifiers of the separate batch(es) built from version 3; nothing in a packet says which they are
        self.batches: list[tuple[dict, list[dict]]] = []


def build_all(work: Path | str | None = None, tables: dict[str, pd.DataFrame] | None = None, pairs=None, v3_folder: Path | None = None, budget: int = BATCH_TOKENS) -> Build:
    """Everything that the step makes.  `tables` (index, mentions, terms, summary), `pairs` and `v3_folder` default to the committed tables of the harvest,
    the 16 calibration pairs and the version 3 store, and `budget` to `BATCH_TOKENS`; a test gives others."""
    pairs = CAL.CALIBRATION_PAIRS if pairs is None else pairs
    tables = tables or {"index": read_table("harvest_index_v5.csv.gz"), "mentions": read_table("harvest_mentions_v5.csv.gz"), "terms": read_table("term_tables_v5.csv"),
                        "summary": read_table("harvest_summary_v5.csv")}
    index, mentions = tables["index"], tables["mentions"]
    records = load_records(work)
    check_records_against_index(index, records)
    units = load_units(tables["terms"], tables["summary"])
    harvest_sel = selection_table(index, mentions, records, units, needed_records(pairs))
    fallback, cal_report = v3_fallback_units(harvest_sel, units, pairs, v3_folder)
    # a record that the separate batch holds and that the harvest selection holds as well is graded once, in the separate batch
    fallback_keys = {(u["gene"], u["form"], rec["id"]) for u in fallback for rec in u["records"]}
    selected_keys = {(r.gene, r.form, r.record_id) for r in harvest_sel[harvest_sel["selected"]].itertuples()}
    overlap = fallback_keys & selected_keys
    harvest_sel["in_calibration_batch"] = [(r.gene, r.form, r.record_id) in overlap for r in harvest_sel.itertuples()]
    stored = [{"gene": u["gene"], "form": u["form"], "source": "pubmed", "record_id": rec["id"], "rank": 0, "names_unit": True, "is_trial": False, "is_treatment_type": False,
               "has_library_name": False, "in_top10": False, "forced_for_calibration": False, "selected": True, "selected_by": "version 3 store", "not_selected_reason": "",
               "approx_tokens": S.approx_tokens(S.render_record(rec)), "origin": "version 3 store", "in_calibration_batch": True}
              for u in fallback for rec in u["records"] if (u["gene"], u["form"], rec["id"]) not in overlap]
    sel = pd.concat([harvest_sel, pd.DataFrame(stored, columns=harvest_sel.columns)], ignore_index=True) if stored else harvest_sel
    regular = pack_units(stream_units(harvest_sel, records, units), budget)
    calibration = pack_units(sorted(fallback, key=lambda u: hash_key(ORDER_SEED, u["gene"], u["form"])), budget) if fallback else []
    slot = calibration_slot(len(regular))
    ordered = regular[:slot] + calibration + regular[slot:] if calibration else regular
    out = Build()
    out.calibration_batches = [f"P1-{slot + i + 1:04d}" for i in range(len(calibration))]
    rows = []
    for number, batch_units in enumerate(ordered, 1):
        batch_id = f"P1-{number:04d}"
        header, gz, txt = make_batch_files(batch_id, 1, batch_units)
        out.files[f"{batch_id}.jsonl.gz"] = gz
        out.files[f"{batch_id}.txt"] = txt
        out.batches.append((header, batch_units))
        rows.append({"batch_id": batch_id, "pass": 1, "n_units": header["n_units"], "n_records": header["n_records"], "n_chars": len(txt.decode("utf-8")), "approx_tokens": header["approx_tokens"],
                     "bytes_jsonl_gz": len(gz), "sha256_jsonl_gz": sha256_bytes(gz), "sha256_txt": sha256_bytes(txt)})
    out.summary = pd.DataFrame(rows, columns=SUMMARY_COLUMNS)
    sel_out = sel.sort_values(["gene", "form", "source", "record_id", "origin"], kind="stable").reset_index(drop=True)
    buffer = io.StringIO()
    sel_out.to_csv(buffer, index=False, lineterminator="\n")
    raw = buffer.getvalue().encode("utf-8")
    zbuf = io.BytesIO()
    with gzip.GzipFile(fileobj=zbuf, mode="wb", mtime=0) as handle:
        handle.write(raw)
    out.selection_bytes = zbuf.getvalue()
    out.selection = sel_out
    n_cal_records = sum(len(u["records"]) for u in fallback)
    out.selection_summary = selection_summary(harvest_sel, len(fallback), n_cal_records, len(overlap), sha256_bytes(out.selection_bytes))
    out.calibration_report = cal_report
    return out


def refuse_to_change_graded_packets(pass_no: int, files: dict[str, bytes], work: Path | str | None, force: bool) -> None:
    """Packets that a grader has started on are never rewritten with other content: the grades would no longer belong to the packets.

    A rebuild that gives the same bytes is always allowed.  `force` is for the owner who means to throw the grades of the pass away.
    """
    folder = packets_dir(pass_no, work)
    existing = {p.name: p.read_bytes() for p in folder.glob(f"P{pass_no}-*")} if folder.exists() else {}
    started = grades_dir(pass_no, work).exists() and any(grades_dir(pass_no, work).glob("grades_*.jsonl"))
    if existing and existing != files and started and not force:
        raise SystemExit(f"the grades of pass {pass_no} have been started and the packets would change: nothing was written (use --force only to throw those grades away)")


def write_all(build: Build, work: Path | str | None = None, out_dir: Path | None = None, force: bool = False) -> None:
    """Write the packets and the selection table to the work folder and the two summary tables to `out_dir` (this folder, where they are committed)."""
    out_dir = out_dir or HERE
    folder = packets_dir(1, work)
    refuse_to_change_graded_packets(1, build.files, work, force)
    folder.mkdir(parents=True, exist_ok=True)
    for old in list(folder.glob("P1-*.jsonl.gz")) + list(folder.glob("P1-*.txt")):
        if old.name not in build.files:
            paths_v5.check_writable(old).unlink()
    for name, data in build.files.items():
        write_bytes(folder / name, data)
    write_bytes(grading_dir(work) / "selection_v5.csv.gz", build.selection_bytes)
    io_v5.write_csv(out_dir / PACKETS_SUMMARY.name, build.summary)
    io_v5.write_csv(out_dir / SELECTION_SUMMARY.name, build.selection_summary)


def check_all(build: Build, work: Path | str | None = None, out_dir: Path | None = None) -> list[str]:
    """Differences between a fresh build and the files of the work folder and the committed tables (an empty list when everything agrees)."""
    out_dir = out_dir or HERE
    problems = []
    folder = packets_dir(1, work)
    for name, data in sorted(build.files.items()):
        path = folder / name
        if not path.exists():
            problems.append(f"missing file {name}")
        elif path.read_bytes() != data:
            problems.append(f"file {name} differs from a fresh build")
    extra = sorted(p.name for p in folder.glob("P1-*") if p.name not in build.files) if folder.exists() else []
    problems += [f"file {name} is not part of the build" for name in extra]
    summary_path, selection_path = out_dir / PACKETS_SUMMARY.name, out_dir / SELECTION_SUMMARY.name
    committed = pd.read_csv(summary_path, dtype=str, keep_default_na=False) if summary_path.exists() else pd.DataFrame()
    fresh = build.summary.astype(str)
    if committed.shape != fresh.shape or not committed.equals(fresh.reset_index(drop=True)):
        problems.append("packets_summary_v5.csv differs from a fresh build")
    committed_sel = pd.read_csv(selection_path, dtype=str, keep_default_na=False) if selection_path.exists() else pd.DataFrame()
    if committed_sel.shape != build.selection_summary.shape or not committed_sel.equals(build.selection_summary.astype(str).reset_index(drop=True)):
        problems.append("selection_summary_v5.csv differs from a fresh build")
    path = grading_dir(work) / "selection_v5.csv.gz"
    if not path.exists() or path.read_bytes() != build.selection_bytes:
        problems.append("selection_v5.csv.gz differs from a fresh build")
    return problems


def describe(build: Build) -> str:
    s = build.summary
    lines = [build.selection_summary.to_string(index=False), "",
             f"batches: {len(s)}; records per batch: min {s['n_records'].astype(int).min()}, median {int(s['n_records'].astype(int).median())}, max {s['n_records'].astype(int).max()}; "
             f"approximate tokens per batch: min {s['approx_tokens'].astype(int).min()}, median {int(s['approx_tokens'].astype(int).median())}, max {s['approx_tokens'].astype(int).max()}",
             "calibration pairs whose needed record is in the graded selection: " + ", ".join(f"{r['pair_id']}={'yes' if r['held_and_graded'] else 'no'}" for r in build.calibration_report),
             "separate batch built from the records stored in version 3: " + (", ".join(build.calibration_batches) or "none")]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, default=None, help="work folder (default: CDG_V5_WORK or ~/.cache/cdg_v5_work)")
    ap.add_argument("--dry-run", action="store_true", help="print the counts and write nothing")
    ap.add_argument("--check", action="store_true", help="rebuild in memory and compare with the files of the work folder and the committed tables")
    ap.add_argument("--force", action="store_true", help="write packets that differ from packets that graders have already started on (their grades are then void)")
    args = ap.parse_args(argv)
    build = build_all(args.work)
    print(describe(build))
    if args.check:
        problems = check_all(build, args.work)
        for problem in problems:
            print("DIFFERENT:", problem)
        print("check:", "all files and tables agree with a fresh build" if not problems else f"{len(problems)} differences")
        return 1 if problems else 0
    if not args.dry_run:
        write_all(build, args.work, force=args.force)
        print(f"written: {len(build.files) // 2} batches in {packets_dir(1, args.work)}, packets_summary_v5.csv and selection_summary_v5.csv in {HERE.name}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
