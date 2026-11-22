"""Grader packets from the retrieval JSON files (coordinator).

A European PMC record enters a packet if it was returned by the fielded query Q1 (title or abstract mention both sides at European PMC) or if its title or abstract mentions at least one intervention term AND at least one gene term or
condition term (case-insensitive, hyphens and spaces normalised). Records that mention only one side cannot be relevant under the rubric
("Records that mention only the gene or only the intervention are not relevant"), so they are not shown; their number is stated in the packet.
All registered trials returned are shown. The rule is the same for every pair and does not look at which pairs are hits or controls.
Usage: python3 -I make_packets.py <litcheck_dir>
"""
import csv
import html
import json
import re
import sys
from pathlib import Path

root = Path(sys.argv[1])
out = root / "packets"
out.mkdir(exist_ok=True)


def norm(s: str) -> str:
    s = html.unescape(re.sub(r"<[^>]+>", " ", s or ""))
    s = s.lower().replace("‐", "-").replace("‑", "-").replace("‒", "-").replace("–", "-").replace("−", "-")
    s = re.sub(r"[\s]+", " ", s)
    return s


def mentions(text: str, terms) -> bool:
    for t in terms:
        t = norm(t).strip()
        if not t:
            continue
        if len(t) <= 4 or re.fullmatch(r"[a-z0-9+\-]+", t) and len(t) <= 6:
            if re.search(r"(?<![a-z0-9])" + re.escape(t) + r"(?![a-z0-9])", text):
                return True
        elif t in text:
            return True
    return False


rows = []
for f in sorted((root / "retrieval").glob("Q*.json")):
    d = json.loads(f.read_text(encoding="utf-8"))
    terms = d["terms"]
    gene_like = list(terms["gene_terms"]) + list(terms.get("condition_terms", []))
    recs = d["europepmc"]["records"]
    shown = []
    for r in recs:
        text = norm((r.get("title") or "") + " " + (r.get("abstract") or ""))
        if r.get("returned_by") == "Q1" or (mentions(text, terms["intervention_terms"]) and mentions(text, gene_like)):
            shown.append(r)   # Q1 records matched gene and intervention terms in title or abstract at European PMC; Q2 fill-up records need the same on our side
    gc, ic = d["gene_context"], d["intervention_context"]
    lines = [f"PAIR {d['pair_id']}",
             f"GENE {d['gene']}; UniProt {gc.get('uniprot_accession')}; protein names: {gc.get('protein_names', {}).get('recommended', '')}"
             + (f"; disorders: {'; '.join(gc.get('uniprot_disorders', []))}" if gc.get("uniprot_disorders") else ""),
             f"INTERVENTION {d['intervention_name']}; ChEBI label: {ic.get('chebi_label')}; search terms: {'; '.join(terms['intervention_terms'])}",
             f"Records shown: {len(shown)} of {len(recs)} retrieved. The others mention only the gene (or disorder) or only the intervention in title and abstract, so they cannot be relevant and are not shown.",
             ""]
    for r in shown:
        lines += [f"[PMID {r.get('pmid') or r.get('id')} | {r.get('year')} | {r.get('journal')}]", f"TITLE: {r.get('title')}",
                  f"ABSTRACT: {r.get('abstract') or '(no abstract)'}", ""]
    studies = d["clinicaltrials"].get("studies", [])
    for s in studies:
        lines += ["[TRIAL " + str(s.get("nct_id") or s.get("nctId") or s.get("id")) + "] " + json.dumps(s, ensure_ascii=False)[:1500], ""]
    (out / f"{d['pair_id']}.txt").write_text("\n".join(lines), encoding="utf-8")
    rows.append((d["pair_id"], len(recs), len(shown), len(studies)))
with open(root / "packets_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["pair_id", "n_retrieved", "n_shown", "n_trials"])
    w.writerows(rows)
n0 = sum(1 for r in rows if r[2] == 0 and r[3] == 0)
import statistics
print(f"{len(rows)} packets; {n0} without any shown record or trial; shown per pair: mean {statistics.mean(r[2] for r in rows):.1f}, median {statistics.median(r[2] for r in rows)}, max {max(r[2] for r in rows)}")
