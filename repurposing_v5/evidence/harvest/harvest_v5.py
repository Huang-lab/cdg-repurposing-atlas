"""The retrieval step of the CDG evidence layer (protocol section 8.1): records of ClinicalTrials.gov and PubMed per gene and disease form.

This step retrieves and caches records and nothing else.
It does not grade, extract interventions, rank or comment on any treatment, and it is blind to every computational lead:
its only inputs are the gene universe and the form labels (see `terms_v5.py`), and its queries hold gene symbols, protein and gene names, disease names and generic treatment words.

Phases (each reads the cache first, so a rerun needs no network for a finished request)
  measure   which bare symbols, previous symbols and aliases are ambiguous (first 50 PubMed records of the token, read for the gene's context),
            and how many PubMed records each disease name has (a name found in more than 2,000 records is too general to search alone)
  retrieve  per gene and form: one PubMed query (esearch, then efetch of the first 150 hits) and one ClinicalTrials.gov query
  outputs   the committed tables and the notes (see `outputs_v5.py`), written from the files of the work folder

Usage (from the repository root, with the environment of `repurposing_v5/.venv`)
  repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/harvest/harvest_v5.py                 all phases
  ... --phase measure|retrieve|outputs                                                             one phase
  ... --offline                                                                                    answer from the cache only, never the network
  ... --retry-unavailable                                                                          redo what a source did not answer
  ... --genes PMM2,ALG1 --workers 3 --limit 20                                                      a subset
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import threading
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HARVEST_DIR = Path(__file__).resolve().parent
CODE_DIR = HARVEST_DIR.parent / "litcheck" / "code"
for _folder in (HARVEST_DIR, CODE_DIR):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import httpcache_v5 as httpcache  # noqa: E402
import parse_v5 as parse  # noqa: E402
import qbuild_v5 as qbuild  # noqa: E402
import terms_v5 as terms  # noqa: E402
from common_v5 import slug, work_harvest_dir  # noqa: E402
from synonyms_v5 import AmbiguityCall, ambiguity_call  # noqa: E402

import paths_v5  # noqa: E402

MAX_WORKERS = 3
MAX_CT_REDUCTIONS = 12
PIPELINE_FILES = ("qbuild_v5.py", "parse_v5.py", "synonyms_v5.py", "terms_v5.py", "harvest_v5.py")
UNAVAILABLE = ("source_unavailable", "partial", "refused", "not_cached")
SCHEMA = 1


# ---------------------------------------------------------------------------------------------
# identity of the code, and the files of the work folder
# ---------------------------------------------------------------------------------------------
def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def builder_meta() -> dict:
    """Identity of the code that makes the queries and the unit files: a unit file written by other code is rebuilt (from the cache)."""
    folders = {"qbuild_v5.py": CODE_DIR, "parse_v5.py": CODE_DIR, "synonyms_v5.py": CODE_DIR, "terms_v5.py": HARVEST_DIR, "harvest_v5.py": HARVEST_DIR}
    return {name: file_sha256(folders[name] / name) for name in PIPELINE_FILES} | {"schema": SCHEMA}


def unit_id(gene: str, form: str) -> str:
    return f"{gene}__{slug(form)}"


def units_dir() -> Path:
    path = work_harvest_dir() / "units"
    path.mkdir(parents=True, exist_ok=True)
    return path


def measurements_path() -> Path:
    return work_harvest_dir() / "measurements_v5.json"


def write_work_json(path: Path, obj) -> Path:
    """Write a JSON file of the work folder atomically (only the work folder or the package may be written)."""
    target = paths_v5.check_writable(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_suffix(f".{threading.get_ident()}.tmp")
    tmp.write_text(json.dumps(obj, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(target)
    return target


# ---------------------------------------------------------------------------------------------
# requests (every one goes through the cache)
# ---------------------------------------------------------------------------------------------
class SourceProblem(Exception):
    """A source did not give a usable answer: status is source_unavailable, refused or error."""

    def __init__(self, status: str, message: str):
        super().__init__(message)
        self.status = status
        self.message = message


def _get(url: str, params: dict, *, phase: str, uid: str, label: str, validate, accept: str = "application/json", cache_errors=None) -> httpcache.Response:
    try:
        r = httpcache.get(url, params, phase=phase, unit_id=uid, label=label, validate=validate, accept=accept, cache_errors=cache_errors)
    except httpcache.SourceUnavailable as exc:
        raise SourceProblem("source_unavailable", str(exc)) from exc
    except httpcache.AccessRefused as exc:
        raise SourceProblem("refused", str(exc)) from exc
    except httpcache.NotCached as exc:
        raise SourceProblem("not_cached", str(exc)) from exc
    return r


def esearch(params: dict, *, phase: str, uid: str, label: str) -> tuple[parse.Esearch, httpcache.Response]:
    r = _get(qbuild.ESEARCH_URL, params, phase=phase, uid=uid, label=label, validate=parse.is_valid_esearch)
    if r.status != 200:
        raise SourceProblem("error", f"HTTP {r.status}: {r.text[:200]}")
    return parse.parse_esearch(r.text), r


def efetch(ids: list[str], *, phase: str, uid: str, label: str) -> list[dict]:
    r = _get(qbuild.EFETCH_URL, qbuild.pubmed_fetch_params(ids), phase=phase, uid=uid, label=label,
             validate=parse.is_valid_pubmed_xml, accept="application/xml")
    if r.status != 200:
        raise SourceProblem("error", f"HTTP {r.status}: {r.text[:200]}")
    return parse.parse_pubmed_xml(r.text)


# ---------------------------------------------------------------------------------------------
# phase 1: measurements
# ---------------------------------------------------------------------------------------------
def measure_token(gene: str, token: str, context: list[str]) -> tuple[AmbiguityCall, str]:
    """Read the first 50 PubMed records of the token in title or abstract and decide whether the token is ambiguous for this gene."""
    uid = f"{gene}:{token}"
    try:
        es, _ = esearch(qbuild.probe_search_params(token), phase="measure", uid=uid, label=f"probe:{token}")
        records: list[dict] = []
        for chunk in qbuild.chunks(es.ids[:qbuild.PROBE_RECORDS]):
            records += efetch(chunk, phase="measure", uid=uid, label=f"probe_fetch:{token}")
    except SourceProblem as exc:
        return AmbiguityCall(token=token, status="not_measured"), f"{exc.status}: {exc.message}"
    except Exception as exc:  # an unexpected failure of one token must not stop the phase: the token is recorded as not measured
        return AmbiguityCall(token=token, status="not_measured"), f"unexpected {type(exc).__name__}: {str(exc)[:200]}"
    return ambiguity_call(token, records, context, total_hits=es.count), ""


def count_term(term: str) -> tuple[int | None, str]:
    """The number of PubMed records that have the phrase in title or abstract."""
    try:
        es, _ = esearch(qbuild.count_search_params(term), phase="measure", uid=f"count:{term}", label=f"count:{term}")
    except SourceProblem as exc:
        return None, f"{exc.status}: {exc.message}"
    except Exception as exc:
        return None, f"unexpected {type(exc).__name__}: {str(exc)[:200]}"
    return es.count, ""


def run_measurements(universe, forms, workers: int, genes: set[str] | None = None) -> dict:
    """Measure every bare token of every gene and the PubMed count of every disease name; returns what the term tables need."""
    rows = universe if genes is None else universe[universe["gene"].isin(genes)]
    forms_of = {g: terms.gene_forms(forms, g) for g in rows["gene"]}
    jobs = []
    for _, row in rows.iterrows():
        context = terms.context_terms(row, forms_of[row["gene"]])
        jobs += [(row["gene"], token, kind, context) for token, kind in terms.bare_tokens(row)]
    print(f"measure: {len(jobs)} tokens of {len(rows)} genes", flush=True)
    t0 = time.monotonic()
    progress = [0]
    progress_lock = threading.Lock()

    def one(job):
        result = measure_token(job[0], job[1], job[3])
        with progress_lock:
            progress[0] += 1
            if progress[0] % 50 == 0:
                print(f"measure: {progress[0]}/{len(jobs)} tokens, {time.monotonic() - t0:.0f}s", flush=True)
        return result

    with ThreadPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(one, jobs))
    calls: dict[str, dict[str, AmbiguityCall]] = {}
    kinds: dict[str, dict[str, str]] = {}
    problems: list[dict] = []
    for (gene, token, kind, _), (call, problem) in zip(jobs, results, strict=True):
        calls.setdefault(gene, {})[token] = call
        kinds.setdefault(gene, {})[token] = kind
        if problem:
            problems.append({"what": f"token {gene}:{token}", "problem": problem})
    print(f"measure: tokens done in {time.monotonic() - t0:.0f}s, {len(problems)} not measured", flush=True)

    candidates = terms.count_candidates(universe, forms)
    print(f"measure: {len(candidates)} disease names to count", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        counted = list(ex.map(count_term, candidates))
    counts: dict[str, int] = {}
    for term, (n, problem) in zip(candidates, counted, strict=True):
        if n is None:
            problems.append({"what": f"count {term}", "problem": problem})
        else:
            counts[term.lower()] = n
    print(f"measure: counts done in {time.monotonic() - t0:.0f}s, {len(candidates) - len(counts)} not counted", flush=True)
    return {"calls": calls, "kinds": kinds, "counts": counts, "problems": problems}


def calls_to_json(measured: dict) -> dict:
    return {
        "calls": {g: {t: {"status": c.status, "n_records": c.n_records, "n_context": c.n_context, "total_hits": c.total_hits, "ambiguous": c.ambiguous,
                          "kind": measured["kinds"][g][t]} for t, c in toks.items()} for g, toks in measured["calls"].items()},
        "counts": measured["counts"],
        "problems": measured["problems"],
    }


def calls_from_json(obj: dict) -> dict:
    calls = {g: {t: AmbiguityCall(token=t, status=v["status"], n_records=v["n_records"], n_context=v["n_context"], total_hits=v["total_hits"],
                                  ambiguous=v["ambiguous"]) for t, v in toks.items()} for g, toks in obj["calls"].items()}
    kinds = {g: {t: v["kind"] for t, v in toks.items()} for g, toks in obj["calls"].items()}
    return {"calls": calls, "kinds": kinds, "counts": obj["counts"], "problems": obj.get("problems", [])}


def load_measurements() -> dict:
    return calls_from_json(json.loads(measurements_path().read_text(encoding="utf-8")))


# ---------------------------------------------------------------------------------------------
# phase 2: one gene and form
# ---------------------------------------------------------------------------------------------
def run_pubmed(uid: str, query: str) -> dict:
    """Main PubMed query: esearch (sorted by relevance, first 150 hits), efetch of the hits, and the selection of protocol section 8.1."""
    params = qbuild.pubmed_search_params(query)
    info = {"source": "pubmed", "query": query, "params": params, "status": "", "total_hits": None, "n_candidates": 0, "n_missing": 0, "n_fetch_failed": 0,
            "message": "", "warnings": [], "translation": "", "cache_key": httpcache.request_key("GET", qbuild.ESEARCH_URL, params), "records": []}
    try:
        es, resp = esearch(params, phase="retrieve", uid=uid, label="pubmed:esearch")
    except SourceProblem as exc:
        info.update(status=exc.status, message=exc.message)
        return info
    info.update(total_hits=es.count, warnings=es.warnings, translation=es.translation, fetched_at_utc=resp.fetched_at)
    if es.count == 0 or not es.ids:
        info["status"] = "zero_hits"
        return info
    by_id: dict[str, dict] = {}
    for chunk in qbuild.chunks(es.ids):
        try:
            for rec in efetch(chunk, phase="retrieve", uid=uid, label="pubmed:efetch"):
                by_id[rec["id"]] = rec
        except SourceProblem as exc:
            info["n_fetch_failed"] += len(chunk)
            info["message"] = f"{exc.status}: {exc.message}"
    candidates = [{**by_id[i], "rank": pos} for pos, i in enumerate(es.ids, 1) if i in by_id]
    info["n_candidates"] = len(candidates)
    info["n_missing"] = len(es.ids) - len(candidates)
    info["missing_ids"] = [i for i in es.ids if i not in by_id]
    info["candidates"] = [{"rank": c["rank"], "id": c["id"], "pub_types": c["pub_types"]} for c in candidates]
    info["records"] = qbuild.select_pubmed(candidates)
    info["status"] = "ok" if not info["n_missing"] else "partial"
    return info


def is_too_complicated(status: int, body: str) -> bool:
    """The one error answer that is a property of the query and is cached: ClinicalTrials.gov finds the query too complicated (HTTP 400)."""
    return status == 400 and "too complicated" in body.lower()


def run_clinicaltrials(uid: str, condition_terms: list[str]) -> dict:
    """ClinicalTrials.gov: all study types, first page of 50, with the total count.  A query answered with HTTP 400 'too complicated' is retried without its longest term."""
    cond = qbuild.dedupe(condition_terms)
    dropped: list[dict] = []
    info: dict = {"source": "clinicaltrials", "status": "", "total_hits": None, "message": "", "records": [], "terms_dropped": dropped, "conditions_sent": cond}
    for _ in range(MAX_CT_REDUCTIONS + 1):
        params = qbuild.ct_params(cond)
        info.update(query=params["query.cond"], params=params, conditions_sent=list(cond), cache_key=httpcache.request_key("GET", qbuild.CT_URL, params))
        try:
            r = _get(qbuild.CT_URL, params, phase="retrieve", uid=uid, label="ctgov", validate=parse.is_valid_ct, cache_errors=is_too_complicated)
        except SourceProblem as exc:
            info.update(status=exc.status, message=exc.message)
            return info
        info["fetched_at_utc"] = r.fetched_at
        if is_too_complicated(r.status, r.text) and len(cond) > 1:
            longest = max(cond, key=lambda t: (len(t), t))
            cond.remove(longest)
            dropped.append({"term": longest, "reason": "the service answered 'too complicated query'"})
            continue
        break
    if r.status != 200:
        info.update(status="error", message=f"HTTP {r.status}: {r.text[:200]}")
        return info
    try:
        total, studies = parse.parse_ct_response(r.text)
    except parse.ParseError as exc:
        info.update(status="error", message=f"unexpected response: {exc}")
        return info
    info.update(total_hits=total, records=studies, status="ok" if studies else "zero_hits")
    return info


def process_unit(unit: terms.UnitTerms, meta: dict) -> dict:
    uid = unit_id(unit.gene, unit.form)
    queries = qbuild.build_unit_queries(unit.gene_terms, unit.disease_terms, unit.condition_terms)
    pubmed = run_pubmed(uid, queries["pubmed_query"])
    ct = run_clinicaltrials(uid, unit.condition_terms)
    return {
        "unit_id": uid, "gene": unit.gene, "form": unit.form, "form_inheritance": unit.inheritance, "builder": meta,
        "symbol_ambiguous": unit.symbol_ambiguous, "symbol_status": unit.symbol_status,
        "terms": [{"text": t.text, "role": t.role, "origin": t.origin, "used": t.used, "reason": t.reason, "hits": t.hits} for t in unit.terms],
        "pubmed": pubmed, "clinicaltrials": ct,
    }


def unit_state(path: Path, meta: dict) -> str:
    """'missing', 'stale' (other code), 'unavailable' (a source did not answer) or 'complete'."""
    if not path.exists():
        return "missing"
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return "stale"
    if d.get("builder") != meta:
        return "stale"
    if d["pubmed"]["status"] in UNAVAILABLE or d["clinicaltrials"]["status"] in UNAVAILABLE or d["pubmed"]["status"] == "error" or d["clinicaltrials"]["status"] == "error":
        return "unavailable"
    return "complete"


def run_retrieval(units: list[terms.UnitTerms], workers: int, retry: bool, force: bool, limit: int) -> dict:
    meta = builder_meta()
    todo, skipped = [], 0
    for unit in units:
        state = unit_state(units_dir() / f"{unit_id(unit.gene, unit.form)}.json", meta)
        if force or state in ("missing", "stale") or (state == "unavailable" and retry):
            todo.append(unit)
        else:
            skipped += 1
    if limit:
        todo = todo[:limit]
    print(f"retrieve: {len(units)} units, to process {len(todo)}, skipped {skipped}", flush=True)
    lock = threading.Lock()
    done = [0]
    t0 = time.monotonic()

    def work(unit: terms.UnitTerms) -> dict:
        t1 = time.monotonic()
        try:
            res = process_unit(unit, meta)
        except Exception as exc:  # never lose the run on one unit: record it and go on
            print(f"!! {unit.gene} {unit.form}: unexpected {type(exc).__name__}: {exc}", flush=True)
            return {"unit_id": unit_id(unit.gene, unit.form), "failed": f"{type(exc).__name__}: {exc}"}
        write_work_json(units_dir() / f"{res['unit_id']}.json", res)
        with lock:
            done[0] += 1
            print(f"[{done[0]}/{len(todo)}] {unit.gene} {unit.form} pubmed={res['pubmed']['status']}:{len(res['pubmed']['records'])}/{res['pubmed']['total_hits']} "
                  f"ct={res['clinicaltrials']['status']}:{len(res['clinicaltrials']['records'])}/{res['clinicaltrials']['total_hits']} "
                  f"{time.monotonic() - t1:.1f}s (elapsed {time.monotonic() - t0:.0f}s)", flush=True)
        return res

    with ThreadPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(work, todo))
    failed = [r for r in results if "failed" in r]
    for r in results:
        if "failed" not in r and "not_cached" in (r["pubmed"]["status"], r["clinicaltrials"]["status"]):
            failed.append({"unit_id": r["unit_id"], "failed": "a request is not in the cache (offline mode)"})
    status = Counter()
    for r in results:
        if "failed" not in r:
            status[("pubmed", r["pubmed"]["status"])] += 1
            status[("clinicaltrials", r["clinicaltrials"]["status"])] += 1
    print(f"retrieve: processed {len(results)}, unexpected failures {len(failed)}, statuses {dict(status)}", flush=True)
    for r in failed:
        print(f"   FAILED {r['unit_id']}: {r['failed']}", flush=True)
    return {"processed": len(results), "failed": failed}


# ---------------------------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phase", choices=("all", "measure", "retrieve", "outputs"), default="all")
    ap.add_argument("--workers", type=int, default=MAX_WORKERS, help="threads, at most 3")
    ap.add_argument("--genes", default="", help="comma separated gene symbols (default: all)")
    ap.add_argument("--limit", type=int, default=0, help="process at most this many units")
    ap.add_argument("--offline", action="store_true", help="answer from the cache only; a request that is not cached is an error")
    ap.add_argument("--retry-unavailable", action="store_true", help="redo units whose source did not answer")
    ap.add_argument("--force", action="store_true", help="redo every selected unit")
    args = ap.parse_args(argv)
    workers = max(1, min(args.workers, MAX_WORKERS))
    httpcache.configure(offline=args.offline)

    universe, forms = terms.load_universe(), terms.load_forms()
    genes = set(args.genes.split(",")) if args.genes else None
    if genes:
        universe = universe[universe["gene"].isin(genes)].reset_index(drop=True)
        forms = forms[forms["gene"].isin(genes)].reset_index(drop=True)

    exit_code = 0
    if args.phase in ("all", "measure"):
        measured = run_measurements(universe, forms, workers)
        write_work_json(measurements_path(), calls_to_json(measured))
        if measured["problems"]:
            exit_code = 1
            for problem in measured["problems"][:20]:
                print(f"   NOT MEASURED {problem['what']}: {problem['problem']}", flush=True)
    if args.phase in ("all", "retrieve"):
        measured = load_measurements()
        units = terms.build_all_units(universe, forms, measured["calls"], measured["counts"])
        outcome = run_retrieval(units, workers, args.retry_unavailable, args.force, args.limit)
        if outcome["failed"]:
            return 1
    if args.phase in ("all", "outputs"):
        if genes:
            raise SystemExit("the committed tables need every gene and form: run the outputs phase without --genes")
        import outputs_v5
        outputs_v5.write_all(universe, forms)
    print(f"requests: {httpcache.stats()}", flush=True)
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
