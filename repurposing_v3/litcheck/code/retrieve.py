"""Retrieval for every pair: Europe PMC (Q1, Q2) and ClinicalTrials.gov (T1).

One JSON file per pair: retrieval/<pair_id>.json.  The run is resumable: a pair that already has an
output file written by the same code and the same synonym tables is skipped; every HTTP response is
cached by a hash of the request, so a re-run costs no network for finished requests.

Usage
  python -I code/retrieve.py                       all pairs, up to 3 worker threads
  python -I code/retrieve.py --retry-unavailable   also redo pairs whose source was unavailable
  python -I code/retrieve.py --pairs Q0001,Q0002   chosen pairs only
  python -I code/retrieve.py --out-dir DIR --cache-dir DIR2   write elsewhere (quality re-runs)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import httpcache  # noqa: E402
import parse  # noqa: E402
import qbuild  # noqa: E402
from common import OUT_DIR, SYN_DIR, load_pairs  # noqa: E402
from synonyms import load_gene_synonyms, load_intervention_synonyms  # noqa: E402

MAX_WORKERS = 3
MAX_CT_REDUCTIONS = 12
CODE_DIR = Path(__file__).resolve().parent
PIPELINE_FILES = {"qbuild_sha256": CODE_DIR / "qbuild.py",
                  "parse_sha256": CODE_DIR / "parse.py",
                  "retrieve_sha256": CODE_DIR / "retrieve.py",
                  "synonyms_genes_sha256": SYN_DIR / "genes.json",
                  "synonyms_interventions_sha256": SYN_DIR / "interventions.json"}
UNAVAILABLE = ("source_unavailable", "partial")


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def builder_meta() -> dict:
    """Identity of the code and tables that produce the queries and the output files."""
    return {k: file_sha256(p) for k, p in PIPELINE_FILES.items()}


def utcnow() -> str:
    return httpcache.utcnow()


# ---------------------------------------------------------------------------------------------
# one request each
# ---------------------------------------------------------------------------------------------
def run_epmc_query(pair_id: str, label: str, query: str) -> tuple[dict, list[dict]]:
    params = qbuild.epmc_params(query)
    info = {"query": query, "status": "", "http_status": None, "total_count": None, "n_returned": 0,
            "message": "", "cache_key": httpcache.request_key("GET", qbuild.EPMC_URL, params),
            "fetched_at_utc": ""}
    try:
        r = httpcache.get(qbuild.EPMC_URL, params, phase="pair", pair_id=pair_id, label=label,
                          validate=parse.is_valid_epmc)
    except httpcache.SourceUnavailable as exc:
        info.update(status="source_unavailable", message=str(exc))
        return info, []
    info.update(http_status=r.status, fetched_at_utc=r.fetched_at)
    if r.status != 200:
        info.update(status="error", message=f"HTTP {r.status}")
        return info, []
    try:
        total, recs = parse.parse_epmc_response(r.text, returned_by=label)
    except parse.ParseError as exc:
        info.update(status="error", message=f"unexpected response: {exc}")
        return info, []
    info.update(status="ok", total_count=total, n_returned=len(recs))
    return info, recs


def run_ct_query(pair_id: str, cond_terms: list[str], iv_terms: list[str]) -> tuple[dict, list[dict]]:
    """T1.  The service rejects a query it finds 'too complicated' (a long phrase with many parts).
    Then, for every pair alike, the longest term of the field named in the error message is dropped
    and the query is sent again, until it is accepted or the field has one term left.  The terms
    dropped are recorded in the output."""
    cond, intr = list(cond_terms), list(iv_terms)
    dropped: list[dict] = []
    info: dict = {}
    for _ in range(MAX_CT_REDUCTIONS + 1):
        params = qbuild.ct_t1_params(cond, intr)
        info = {"endpoint": qbuild.CT_URL, "params": params, "status": "", "http_status": None,
                "total_count": None, "n_returned": 0, "message": "",
                "cache_key": httpcache.request_key("GET", qbuild.CT_URL, params),
                "fetched_at_utc": "", "terms_dropped": dropped}
        try:
            r = httpcache.get(qbuild.CT_URL, params, phase="pair", pair_id=pair_id, label="T1",
                              validate=parse.is_valid_ct)
        except httpcache.SourceUnavailable as exc:
            info.update(status="source_unavailable", message=str(exc))
            return info, []
        info.update(http_status=r.status, fetched_at_utc=r.fetched_at)
        if r.status == 400 and "Too complicated query" in r.text:
            field, lst = ("condition", cond) if "Conditions or disease" in r.text else (
                ("intervention", intr) if "Intervention / treatment" in r.text else ("", None))
            if lst is not None and len(lst) > 1:
                longest = max(lst, key=lambda t: (len(t), t))
                lst.remove(longest)
                dropped.append({"field": field, "term": longest,
                                "reason": "the service answered 'too complicated query'"})
                continue
        break
    if r.status != 200:
        info.update(status="error", message=f"HTTP {r.status}: {r.text[:200]}")
        return info, []
    try:
        total, studies = parse.parse_ct_response(r.text)
    except parse.ParseError as exc:
        info.update(status="error", message=f"unexpected response: {exc}")
        return info, []
    info.update(status="ok", total_count=total, n_returned=len(studies))
    return info, studies


def combine_records(q1_recs: list[dict], q2_recs: list[dict]) -> list[dict]:
    """Q1 records first (relevance order), then Q2 records not yet seen, up to the page size."""
    chosen: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for rec in q1_recs + q2_recs:
        key = (rec["source"], rec["id"])
        if key in seen:
            continue
        if len(chosen) >= qbuild.EPMC_PAGE:
            break
        seen.add(key)
        rec = dict(rec)
        rec["rank_in_query"] = rec["rank"]
        rec["rank"] = len(chosen) + 1
        chosen.append(rec)
    return chosen


# ---------------------------------------------------------------------------------------------
# one pair
# ---------------------------------------------------------------------------------------------
def process_pair(pair: dict, gene_syn: dict, iv_syn: dict, meta: dict | None = None) -> dict:
    pid, gene, iid = pair["pair_id"], pair["gene"], pair["intervention_id"]
    qs = qbuild.build_pair_queries(gene, iid, gene_syn, iv_syn)
    g, iv = gene_syn[gene], iv_syn[iid]

    q1_info, q1_recs = run_epmc_query(pid, "Q1", qs["epmc_q1"])
    q2_info, q2_recs = None, []
    if q1_info["status"] == "ok" and len(q1_recs) < qbuild.EPMC_PAGE:
        q2_info, q2_recs = run_epmc_query(pid, "Q2", qs["epmc_q2"])
    if q1_info["status"] != "ok":
        epmc_status = q1_info["status"]
    elif q2_info is not None and q2_info["status"] != "ok":
        epmc_status = "partial"
    else:
        epmc_status = "ok"
    records = combine_records(q1_recs, q2_recs)

    ct_info, studies = run_ct_query(pid, qs["condition_terms"], qs["intervention_terms"])

    return {
        "pair_id": pid,
        "gene": gene,
        "intervention_id": iid,
        "intervention_name": pair["intervention_name"],
        "library": pair["library"],
        "builder": meta if meta is not None else builder_meta(),
        "retrieved_at_utc": utcnow(),
        "gene_context": {
            "uniprot_accession": g["uniprot_accession"],
            "uniprot_match": g["uniprot_match"],
            "symbol_is_ambiguous_bare_symbol": g["symbol_ambiguous"],
            "protein_names": g["protein_names"],
            "gene_synonyms": g["gene_synonyms"],
            "uniprot_disorders": g["disorders"],
        },
        "intervention_context": {
            "chebi_id": iv["chebi_id"],
            "chebi_label": iv["chebi_label"],
            "equivalence_group": iv["equivalence_group"],
        },
        "terms": {
            "gene_terms": qs["gene_terms"],
            "intervention_terms": qs["intervention_terms"],
            "condition_terms": qs["condition_terms"],
        },
        "europepmc": {
            "status": epmc_status,
            "q1": q1_info,
            "q2": q2_info if q2_info is not None else {
                "status": "not_run",
                "message": ("Q1 failed" if q1_info["status"] != "ok"
                            else f"Q1 returned {len(q1_recs)} records, the full page of "
                                 f"{qbuild.EPMC_PAGE}")},
            "n_records": len(records),
            "records": records,
        },
        "clinicaltrials": {
            "status": ct_info["status"],
            "t1": ct_info,
            "n_studies": len(studies),
            "studies": studies,
        },
    }


def write_output(result: dict, out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{result['pair_id']}.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(path)
    return path


def existing_state(path: Path, meta: dict) -> str:
    """'missing', 'stale' (other code or tables), 'unavailable' (a source failed) or 'complete'."""
    if not path.exists():
        return "missing"
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return "stale"
    if d.get("builder") != meta:
        return "stale"
    if d["europepmc"]["status"] in UNAVAILABLE or d["clinicaltrials"]["status"] in UNAVAILABLE:
        return "unavailable"
    return "complete"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=MAX_WORKERS)
    ap.add_argument("--pairs", default="", help="comma separated pair ids (default: all)")
    ap.add_argument("--limit", type=int, default=0, help="process at most this many pairs")
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    ap.add_argument("--cache-dir", default="")
    ap.add_argument("--log-path", default="")
    ap.add_argument("--retry-unavailable", action="store_true",
                    help="redo pairs whose output records an unavailable source")
    ap.add_argument("--force", action="store_true", help="redo every selected pair")
    args = ap.parse_args(argv)
    workers = max(1, min(args.workers, MAX_WORKERS))
    httpcache.configure(cache_dir=args.cache_dir or None, log_path=args.log_path or None)
    out_dir = Path(args.out_dir)

    pairs = load_pairs()
    if args.pairs:
        want = set(args.pairs.split(","))
        pairs = [p for p in pairs if p["pair_id"] in want]
    gene_syn, iv_syn = load_gene_synonyms(), load_intervention_synonyms()
    meta = builder_meta()

    todo, skipped = [], 0
    for p in pairs:
        state = existing_state(out_dir / f"{p['pair_id']}.json", meta)
        if args.force or state in ("missing", "stale") or (state == "unavailable" and args.retry_unavailable):
            todo.append(p)
        else:
            skipped += 1
    if args.limit:
        todo = todo[:args.limit]
    print(f"pairs selected {len(pairs)}, to process {len(todo)}, skipped (already complete or "
          f"unavailable without --retry-unavailable) {skipped}", flush=True)

    lock = threading.Lock()
    done = [0]
    t_start = time.monotonic()

    def work(p: dict) -> dict:
        t0 = time.monotonic()
        try:
            res = process_pair(p, gene_syn, iv_syn, meta)
        except Exception as exc:  # never lose the whole run on one pair; record and go on
            print(f"!! {p['pair_id']}: unexpected {type(exc).__name__}: {exc}", flush=True)
            return {"pair_id": p["pair_id"], "failed": str(exc)}
        write_output(res, out_dir)
        with lock:
            done[0] += 1
            print(f"[{done[0]}/{len(todo)}] {p['pair_id']} epmc={res['europepmc']['status']}:"
                  f"{res['europepmc']['n_records']} ct={res['clinicaltrials']['status']}:"
                  f"{res['clinicaltrials']['n_studies']} {time.monotonic() - t0:.1f}s "
                  f"(elapsed {time.monotonic() - t_start:.0f}s)", flush=True)
        return res

    with ThreadPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(work, todo))
    failed = [r for r in results if "failed" in r]
    bad = [r for r in results if "failed" not in r
           and (r["europepmc"]["status"] != "ok" or r["clinicaltrials"]["status"] != "ok")]
    print(f"finished: processed {len(results)}, unexpected failures {len(failed)}, "
          f"pairs with a source not ok {len(bad)}", flush=True)
    for r in bad:
        print(f"   {r['pair_id']}: epmc={r['europepmc']['status']} ct={r['clinicaltrials']['status']}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
