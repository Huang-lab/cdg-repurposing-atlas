"""Build claim_traceability.csv from the drafts and the ledger.

For every statement line that carries a number, a design term or an outcome term,
the script records the cited ledger rows and, for each number in the sentence,
the ledger fields that contain that number.
Numbers that no cited field contains are flagged in the column number_check so
that a human can confirm them or mark them as assumptions.
Run: python3 -I scripts/build_traceability.py (from the slc35a2_review folder).
"""
import csv
import json
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
INP = ROOT / "inputs"

studies = {r["source_index"]: r for r in csv.DictReader(open(INP / "slc35a2_studies_v1.csv"))}
claims = {r["claim_id"]: r for r in csv.DictReader(open(INP / "slc35a2_claim_evidence_v1.csv"))}
receipt = json.load(open(INP / "slc35a2_review_receipt_v1.json"))
sel = list(csv.DictReader(open(INP / "slc35a2_search_selection_log_v1.csv")))
trials = [r for r in csv.DictReader(open(INP / "cdg_trial_checks.csv")) if "SLC35A2" in r["conditions"] or "MOGHE" in r["title"]]
evid = [r for r in csv.DictReader(open(INP / "cdg_evidence.csv")) if "SLC35A2" in r["genes"]]

# Derived counts from the logs, used for methods sentences.
derived = {
    "selection_log_rows": str(len(sel)),
    "selection_included": str(sum(r["decision"].startswith("included") for r in sel)),
    "selection_excluded": str(sum(r["decision"].startswith("excluded") for r in sel)),
    "provider_consensus": str(sum(r["provider"] == "consensus" for r in sel)),
    "provider_exa": str(sum(r["provider"] == "exa" for r in sel)),
}
depth_counts = {}
for r in studies.values():
    depth_counts[r["evidence_depth"]] = depth_counts.get(r["evidence_depth"], 0) + 1
for k, v in depth_counts.items():
    derived["depth:" + k] = str(v)
derived["not_full_text"] = str(len(studies) - depth_counts.get("full-text pivotal sections", 0))

DESIGN_OUTCOME = re.compile(
    r"open-label|randomi[sz]ed|placebo|uncontrolled|cohort|case report|case series|preprint|"
    r"improv|reduction|seizure-free|Engel|normal transferrin|rescu|no consistent|did not|"
    r"hypoactive|hypomyelination|composite|responder|not estimable|not estimated|crossover|n-of-1",
    re.I,
)
CITE = re.compile(r"\[@(\d+)\]")
CLAIM = re.compile(r"\bC(0[1-9]|1[0-8])\b")
NCT = re.compile(r"NCT\d{8}")


def strip_noise(s):
    s = CITE.sub(" ", s)
    s = CLAIM.sub(" ", s)
    s = NCT.sub(" ", s)
    s = re.sub(r"\bA\d{1,2}\b", " ", s)
    s = re.sub(r"10\.\d{4,5}/\S+", " ", s)
    s = re.sub(r"p\.Leu154Pro", " ", s)
    s = re.sub(r"\b(?:[Tt]able|[Ss]ection|sections|row) \d+(?:\.\d+)?", " ", s)
    s = re.sub(r"\bin \d\.\d\b", " ", s)
    s = s.replace("n-of-1", " ")
    s = re.sub(r"\b(?:S304[PY]|Olig2|Emx1|SLC35A[23]|Slc35a2|MnCl2|GM3|FCD[12]|O-GalNAc|apoCIII|z\(0\.975\)|z\(0\.80\))", " ", s)
    return s


def numbers(s):
    toks = re.findall(r"(?<![\d.])\.?\d+(?:\.\d+)?", strip_noise(s))
    return toks


WORDS = {"one": "1", "two": "2", "three": "3", "four": "4", "five": "5", "six": "6", "seven": "7", "eight": "8", "nine": "9", "ten": "10", "twelve": "12", "eighteen": "18"}


def normalise(v):
    return re.sub(r"\b(" + "|".join(WORDS) + r")\b", lambda m: WORDS[m.group(1).lower()], v, flags=re.I)


def field_hits(num, rows):
    hits = []
    pat = re.compile(r"(?<![\d.])" + re.escape(num) + r"(?![\d])")
    for label, row in rows:
        for k, v in row.items():
            if isinstance(v, str) and (pat.search(v) or pat.search(normalise(v))):
                hits.append(f"{label}.{k}")
    return hits


ALIASES = {"2020 pilot": "52", "constitutional pilot": "52", "2023 pilot": "258", "MOGHE pilot": "258", "2015 case": "282", "seven-year": "280"}


def sample_size_rows():
    from statistics import NormalDist
    z = NormalDist().inv_cdf
    k = z(0.975) + z(0.80)
    vals = {"alpha": "0.05", "power": "0.80", "dropout_example": "20"}
    for d in (2, 4.1, 6):
        for sd in (4, 6, 8):
            vals[f"n_D{d}_SD{sd}"] = f"D {d} SD {sd} n {math.ceil((k * sd / d) ** 2)}"
    for es in (0.5, 0.8, 1.0, 1.5):
        vals[f"n_es{es}"] = f"es {es} n {math.ceil((k / es) ** 2)}"
    vals["pilot_change"] = f"{round(28.7 - 24.6, 1)}"
    return [("computed", vals)]


def candidate_rows(line, section=""):
    rows = []
    m = re.match(r"(C\d\d)\.", section)
    if m:
        line = line + " " + m.group(1)
    for alias, idx in ALIASES.items():
        if alias in line:
            rows.append((f"S{idx}", studies[idx]))
    if section.startswith(("7.", "9.")) or "A6" in line or "A7" in line or "A8" in line or "A9" in line or "A10" in line or "assumption" in line.lower():
        rows += sample_size_rows()
    for idx in CITE.findall(line):
        if idx in studies:
            rows.append((f"S{idx}", studies[idx]))
    for c in CLAIM.findall(line):
        cid = "C" + c
        rows.append((cid, claims[cid]))
        for idx in claims[cid]["source_indices"].split(";"):
            if idx in studies:
                rows.append((f"S{idx}", studies[idx]))
    if "receipt" in line.lower() or "not estimable" in line or "response rate" in line:
        rows.append(("receipt", {k: str(v) for k, v in receipt.items()}))
    if "registry" in line.lower() or NCT.search(line):
        for t in trials:
            rows.append((t["record_id"], t))
    if "E026" in line or "cdg_evidence" in line:
        for e in evid:
            rows.append((e["evidence_id"], e))
    if any(w in line.lower() for w in ("selection log", "records", "queries", "providers", "full-text", "abstract", "38 studies", "of the 38")):
        rows.append(("derived", derived))
        rows.append(("receipt", {k: str(v) for k, v in receipt.items()}))
    return rows


def statements(path):
    section = ""
    in_refs = False
    for i, raw in enumerate(open(path), 1):
        line = raw.rstrip("\n")
        if line.startswith("#"):
            section = line.lstrip("# ").strip()
            in_refs = section.lower().startswith("references")
            continue
        if in_refs or not line.strip() or set(line.strip()) <= set("|-"):
            continue
        if line.startswith("|") and ("Key |" in line or "ID |" in line or "True difference" in line):
            continue
        text = line.strip()
        nums = numbers(text)
        if nums or DESIGN_OUTCOME.search(text):
            yield i, section, text, nums


def main():
    out = ROOT / "claim_traceability.csv"
    rows_out = []
    n = 0
    for doc in ("draft_review.md", "protocol_outline.md"):
        for lineno, section, text, nums in statements(ROOT / doc):
            n += 1
            cands = candidate_rows(text, section)
            src = sorted({lab for lab, _ in cands}, key=lambda x: (x[0], x))
            support = []
            unmatched = []
            for num in dict.fromkeys(nums):
                h = field_hits(num, cands)
                if h:
                    support.append(f"{num}->{'|'.join(sorted(set(h))[:4])}")
                else:
                    unmatched.append(num)
            assumption = bool(re.search(r"\bA\d{1,2}\b|assumption", text, re.I))
            not_in_ledger = "not in the ledger" in text
            if not nums:
                if src:
                    status = "design/outcome statement; fields: see sources"
                elif doc == "protocol_outline.md":
                    status = "design proposal, not a factual claim"
                else:
                    status = "no ledger source cited"
            elif not unmatched:
                status = "all numbers found in cited fields"
            else:
                status = "numbers not found verbatim: " + ";".join(unmatched)
                if assumption:
                    status += " (labelled assumption)"
                if not_in_ledger:
                    status += " (marked not in the ledger)"
            rows_out.append({
                "statement_id": f"T{n:03d}",
                "document": doc,
                "line": lineno,
                "section": section,
                "statement": text,
                "ledger_sources": ";".join(src),
                "supporting_fields": "; ".join(support),
                "number_check": status,
            })
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)
    flagged = [r for r in rows_out if r["number_check"].startswith("numbers not found")]
    nosrc = [r for r in rows_out if not r["ledger_sources"]]
    print(f"statements={len(rows_out)} flagged={len(flagged)} no_source={len(nosrc)}")
    if "--show" in sys.argv:
        for r in flagged:
            print("FLAG", r["statement_id"], r["document"], r["line"], r["number_check"], "|", r["statement"][:160])
        for r in nosrc:
            print("NOSRC", r["statement_id"], r["document"], r["line"], "|", r["statement"][:160])


if __name__ == "__main__":
    main()
