"""Stage 2: additive score for every (gene, L_nutr member) pair with evidence (PROTOCOL_V2.md section 9).

Usage:
    .venv/bin/python -I code/score_v2.py [--weights config/weights_default.json]

Writes results/scores_long.csv.gz, results/scope.json, results/universe_genes.txt, results/hits.csv and
results/score_components.csv.gz (one row per listed pair with every component).
No truth file is read here.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import vocab_v2 as V2  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import BUILD, DATA, RESULTS, ROOT, SHARED, write_csv  # noqa: E402
from layers import load_entries, load_universe, seen_chebi_ids  # noqa: E402
from resolver import ChemResolver  # noqa: E402

LIB = SHARED / "library_v2"
S1 = RESULTS / "stage1"
TIER_POINTS = {1: 7.0, 2: 6.0, 3: 5.0, 4: 4.0, 5: 3.0, 6: 2.0, 7: 1.0}
ROUTE_POINTS = {
    "pathway_comment": 3.0,
    "pathway_keyword": 3.0,
    "reaction_synthesis_or_release": 3.0,
    "reaction_activation": 3.0,
    "reaction_attachment": 3.0,
    "transport": 3.0,
    "reaction_synthesis_or_release_as_written": 2.0,
    "reaction_activation_as_written": 2.0,
    "reaction_attachment_as_written": 2.0,
    "function_text": 1.0,
}
PRODUCT_POINTS = {"left-to-right": 2.0, "right-to-left": 2.0, "both": 1.0, "as_written": 1.0}
DEFAULT_WEIGHTS = {"tier": 1.0, "km": 1.0, "pathway": 1.0, "keyword": 1.0, "product": 1.0, "substrate": 0.0,
                   "pathway_product": 0.0, "transported": 0.0, "pathway_substrate": 0.0}
COMPONENTS = ("tier", "km", "pathway", "keyword", "product", "substrate", "pathway_product", "transported", "pathway_substrate")
# components whose evidence argues against supplying the item (subtracted)
NEGATIVE = ("substrate", "pathway_substrate")


def route_points(route: str) -> float:
    if route.endswith("_secondary_link"):
        return 0.5 * ROUTE_POINTS.get(route[: -len("_secondary_link")], 1.0)
    return ROUTE_POINTS.get(route, 1.0)


def _gz_rows(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        yield from csv.DictReader(fh)


def _csv_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        yield from csv.DictReader(fh)


def load_library(resolver: ChemResolver, chebi: Chebi) -> list[dict]:
    items = []
    for r in _csv_rows(LIB / "L_nutr.csv"):
        cid = chebi.canonical(r["chebi_id"]) if r["chebi_id"] else ""
        closure = set(chebi.closure(cid)) if cid else set()
        fam = resolver.family_of(cid) if cid else None
        if fam is None and cid:
            # rule V2-2 name patterns applied to the library item's ChEBI name (for example 5-formyl-THF)
            nm = chebi.name.get(cid, "")
            for pat, key in V2.NAME_PATTERNS:
                if re.search(pat, nm, re.I):
                    fam = key
                    break
        el = V2.element_of(r["name"])  # rule V2-5: atoms and metal salts map to the ion forms
        if el:
            for ion in V2.ELEMENT_IONS[el]:
                closure |= chebi.closure(ion)
                fam = fam or resolver.family_of(ion)
        items.append({"id": r["intervention_id"], "name": r["name"], "chebi": cid, "closure": closure, "family": fam, "element": el or ""})
    return items


def gene_evidence(entries=None, a2g=None, chebi=None, resolver=None) -> dict[str, dict]:
    """gene -> evidence keyed by family or ChEBI id, from the Stage 1 layers (and, rule V2-6, from UniProt
    PATHWAY texts and transport reactions when entries are given)."""
    ev: dict[str, dict] = defaultdict(lambda: {c: {} for c in COMPONENTS})
    # first-program kinds: best tier per key; sign of the best-tier records
    best: dict[tuple, list] = {}
    for r in _gz_rows(S1 / "evidence_v1kinds_long.csv.gz"):
        if r["ubiquitous"] == "yes" and r["kind"] != "transported_substance":
            continue  # first-program rule: ubiquitous chemicals only count as transported substances
        key = r["family"] or r["chebi"]
        if not key:
            continue
        t = int(r["tier_v1"])
        sign = int(r["sign_if_supplied"]) if r["sign_if_supplied"] not in ("", "0") else (1 if r["sign_if_supplied"] == "" else 0)
        k = (r["gene"], key)
        cur = best.get(k)
        note = f"tier {t} {r['kind']} ({r['chemical_name']}; {r['strength']})"
        if cur is None or t < cur[0]:
            best[k] = [t, {sign}, note]
        elif t == cur[0]:
            cur[1].add(sign)
    for (g, key), (t, signs, note) in best.items():
        sign = signs.pop() if len(signs) == 1 else 0
        pts = TIER_POINTS[t] * (-1 if sign < 0 else 1)
        ev[g]["tier"][key] = (pts, note + ("; conflicting signs" if sign == 0 else ""), sign)
    # Km layer
    for r in _csv_rows(S1 / "km_binding.csv"):
        if r["structure"] and r["n_within_3d"] not in ("", "0"):
            p, n, k = float(r["p_3d"]), r["n_disease_missense"], r["n_within_3d"]
            how = "3-D within 6 A"
        elif r["n_in_window"] not in ("", "0"):
            p, n, k = float(r["p_window"]), r["n_disease_missense"], r["n_in_window"]
            how = "within 3 residues"
        else:
            continue
        val = min(4.0, -math.log10(max(p, 1e-300)))
        prev = ev[r["gene"]]["km"].get(r["family"])
        if prev is None or val > prev[0]:
            ev[r["gene"]]["km"][r["family"]] = (val, f"Km: {k}/{n} disease missense {how} of the {r['ligands']} site (p={p:.2g})", 1)
    # cofactor pathway
    for r in _csv_rows(S1 / "cofactor_pathway.csv"):
        val = route_points(r["route"])
        prev = ev[r["gene"]]["pathway"].get(r["family"])
        if prev is None or val > prev[0]:
            ev[r["gene"]]["pathway"][r["family"]] = (val, f"pathway: {r['route']} ({r['text'][:90]})", 1)
    for r in _csv_rows(S1 / "cofactor_keywords.csv"):
        ev[r["gene"]]["keyword"][r["family"]] = (1.0, f"keyword {r['keyword']}", 1)
    # product and substrate sides (ChEBI keys)
    for r in _gz_rows(S1 / "reaction_participants.csv.gz"):
        side = r["side"]
        val = PRODUCT_POINTS[r["direction_basis"]]
        note = f"{side} of {r['reaction'][:90]} [{r['direction_basis']}]"
        if side in ("product", "both"):
            prev = ev[r["gene"]]["product"].get(r["chebi"])
            if prev is None or val > prev[0]:
                ev[r["gene"]]["product"][r["chebi"]] = (val, note, 1)
        if side == "substrate" and r["direction_basis"] in ("left-to-right", "right-to-left"):
            ev[r["gene"]]["substrate"][r["chebi"]] = (1.0, note, -1)
    if entries is not None:
        add_pathway_text_and_transport(ev, entries, a2g, chebi, resolver)
    return ev


_PW_FROM = re.compile(r"^(?P<prod>.+?) from (?P<sub>.+?)(?:: step \d+/\d+)?$")
_PW_BIO = re.compile(r"^(?P<x>.+?) (?P<kind>biosynthesis|degradation)\b")


def _split_names(t: str) -> list[str]:
    return [x.strip() for x in re.split(r",\s*|\s+and\s+", t) if x.strip()]


def name_to_chebi(name: str, chebi: Chebi) -> list[str]:
    """Exact ChEBI name match, also with an L- prefix (UniProt writes L-serine, ChEBI may write serine)."""
    n = name.strip()
    out = chebi.by_name(n) or chebi.by_name("L-" + n) or chebi.by_name(re.sub(r"^L-", "", n))
    return [chebi.canonical(x) for x in out]


def add_pathway_text_and_transport(ev, entries, a2g, chebi, resolver) -> None:
    """Rule V2-6 (motivated by dev truth rows, see MOTIVATED_BY_TRUTH.csv).

    - pathway_product: in a UniProt PATHWAY comment 'A; B; P from S: step i/n', the chemicals P are end
      products of the gene's pathway; in 'A; X biosynthesis' X is an end product.
    - pathway_substrate: S in 'P from S' and X in 'A; X degradation' are pathway substrates (they accumulate
      upstream of a loss-of-function step).
    - transported: every non-ubiquitous ChEBI participant of a UniProt transport reaction.
    """
    import rules

    for acc, e in entries.items():
        genes = a2g.get(acc, [])
        if not genes:
            continue
        prods, subs, trans = {}, {}, {}
        for c in e.get("comments", []):
            if c["commentType"] == "PATHWAY":
                for t in c.get("texts", []):
                    parts = [p.strip() for p in t["value"].split(";")]
                    if len(parts) >= 3:
                        m = _PW_FROM.match(parts[2])
                        if m:
                            for nm in _split_names(m.group("prod")):
                                for x in name_to_chebi(nm, chebi):
                                    prods[x] = "pathway end product: " + t["value"][:120]
                            for nm in _split_names(m.group("sub")):
                                for x in name_to_chebi(nm, chebi):
                                    subs[x] = "pathway substrate: " + t["value"][:120]
                    if len(parts) >= 2:
                        m = _PW_BIO.match(parts[1])
                        if m:
                            tgt = prods if m.group("kind") == "biosynthesis" else subs
                            for x in name_to_chebi(m.group("x"), chebi):
                                tgt.setdefault(x, f"pathway {m.group('kind')}: " + t["value"][:120])
            if c["commentType"] == "CATALYTIC ACTIVITY" and rules.parse_transport(c["reaction"]["name"]):
                for x in c["reaction"].get("reactionCrossReferences", []):
                    if x["database"] != "ChEBI":
                        continue
                    res = resolver.resolve(x["id"])
                    if res["ubiquitous"] or x["id"] in V2.PRODUCT_EXCLUDED_IDS:
                        continue
                    trans[chebi.canonical(x["id"])] = "transported: " + c["reaction"]["name"][:120]
        for g in genes:
            for x, note in prods.items():
                ev[g]["pathway_product"][x] = (1.0, note, 1)
            for x, note in subs.items():
                if x not in prods:
                    ev[g]["pathway_substrate"][x] = (1.0, note, -1)
            for x, note in trans.items():
                ev[g]["transported"][x] = (1.0, note, 1)


def score_gene(e: dict, items: list[dict], w: dict) -> list[dict]:
    out = []
    # index ChEBI-keyed evidence by every id of the closure of the evidence id
    for it in items:
        comp = {}
        notes = []
        for c in COMPONENTS:
            best = None
            for key, val in e[c].items():
                hit = (key == it["family"]) if key and not key.startswith("CHEBI:") else (key in it["closure"])
                if hit and (best is None or abs(val[0]) > abs(best[0])):
                    best = val
            if best is not None:
                comp[c] = best[0]
                notes.append(best[1])
        if not comp:
            continue
        s = sum(w[c] * comp.get(c, 0.0) for c in COMPONENTS if c not in NEGATIVE) - sum(
            w[c] * comp.get(c, 0.0) for c in NEGATIVE
        )
        out.append({"id": it["id"], "name": it["name"], "score": round(s, 4), "comp": comp, "notes": notes})
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--weights", default=None)
    args = ap.parse_args()
    w = dict(DEFAULT_WEIGHTS)
    if args.weights:
        w.update(json.loads(open(args.weights).read()))
    universe = load_universe()
    direction = {r["gene"]: r["source"].split("direction=")[-1] if "direction=" in r["source"] else "LoF" for r in universe}
    entries, req_to_primary = load_entries()
    attempted = sorted(r["gene"] for r in universe if r["accession"] in req_to_primary)
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    fams, _ = V2.families_v2(chebi, seen_chebi_ids(entries))
    resolver = ChemResolver(chebi, fams)
    items = load_library(resolver, chebi)
    a2g: dict[str, list[str]] = defaultdict(list)
    for r in universe:
        if r["accession"] in req_to_primary:
            a2g[req_to_primary[r["accession"]]].append(r["gene"])
    ev = gene_evidence(entries, a2g, chebi, resolver)

    long_rows, comp_rows = [], []
    by_gene: dict[str, list[dict]] = {}
    att = set(attempted)
    for g in attempted:
        if g not in ev:
            continue
        all_rows = score_gene(ev[g], items, w)
        # every pair with a component is kept for tuning; pairs with a non-zero score are listed, and
        # unlisted pairs score 0 (scope.json unlisted_score), so negative evidence ranks below no evidence
        for r in all_rows:
            comp_rows.append({"gene": g, "intervention_id": r["id"], "name": r["name"], "score": r["score"],
                              **{c: r["comp"].get(c, "") for c in COMPONENTS}, "notes": " | ".join(r["notes"])[:600]})
        rows = [r for r in all_rows if r["score"] != 0]
        by_gene[g] = [r for r in rows if r["score"] > 0]
        d = direction.get(g, "LoF")
        dir_ok = "yes" if d == "LoF" else ("no" if d == "GoF" else "unresolved")
        for r in rows:
            long_rows.append({"gene": g, "intervention_id": r["id"], "score": r["score"],
                              "direction_ok": dir_ok if r["score"] > 0 else "no"})
    assert all(r["gene"] in att for r in long_rows)
    long_rows.sort(key=lambda r: (r["gene"], -r["score"], r["intervention_id"]))
    comp_rows.sort(key=lambda r: (r["gene"], -r["score"], r["intervention_id"]))
    _write_gz(RESULTS / "scores_long.csv.gz", long_rows, ["gene", "intervention_id", "score", "direction_ok"])
    _write_gz(RESULTS / "score_components.csv.gz", comp_rows, list(comp_rows[0].keys()))
    (RESULTS / "universe_genes.txt").write_text("\n".join(attempted) + "\n", encoding="utf-8")
    scope = {
        "genes_file": "universe_genes.txt",
        "libraries": ["L_nutr"],
        "unlisted_score": 0.0,
        "mechanism_classes": ["cofactor_or_vitamin_responsive", "transport_or_uptake_support", "product_replacement_or_bypass"],
        "notes": "cofactor_sweep_v2: every universe gene with a UniProt entry is attempted; pairs with a non-zero additive "
        "score are listed; unlisted pairs score 0, so negative evidence (substrates, inhibitors) ranks below no evidence. Weights: "
        + json.dumps(w, sort_keys=True),
    }
    (RESULTS / "scope.json").write_text(json.dumps(scope, indent=1), encoding="utf-8")
    write_hits(by_gene, direction)
    stats = {
        "attempted_genes": len(attempted),
        "genes_with_listed_pair": len({r["gene"] for r in long_rows}),
        "listed_pairs": len(long_rows),
        "library_items": len(items),
        "library_items_with_family": sum(1 for i in items if i["family"]),
        "weights": w,
    }
    (RESULTS / "score_stats.json").write_text(json.dumps(stats, indent=1, sort_keys=True), encoding="utf-8")
    print(json.dumps(stats, indent=1, sort_keys=True))


def write_hits(by_gene: dict[str, list[dict]], direction: dict[str, str], top: int = 10) -> None:
    """First-program hits schema for the CDG gene-mechanism rows, plus limiting_evidence."""
    gene_rows = [r for r in _csv_rows(SHARED / "cdg_gene_rescue_map.csv")]
    out = []
    for row in gene_rows:
        g = row["gene"]
        # one row per equivalence group (salts, hydrates, anomers of one intervention), best member first
        group = {r["intervention_id"]: r["group_id"] for r in _csv_rows(LIB / "equivalence.csv")}
        seen, rows = set(), []
        for r in sorted(by_gene.get(g, []), key=lambda r: (-r["score"], r["id"])):
            k = group.get(r["id"], r["id"])
            if k in seen:
                continue
            seen.add(k)
            rows.append(r)
        rows = rows[:top]
        for rank, r in enumerate(rows, 1):
            c = r["comp"]
            if c.get("product") and max(c, key=lambda k: abs(c[k])) == "product":
                mclass = "product_replacement_or_bypass"
            elif any("transport" in n for n in r["notes"]):
                mclass = "transport_or_uptake_support"
            else:
                mclass = "cofactor_or_vitamin_responsive"
            limiting = [n for n in r["notes"] if n.startswith(("Km:", "pathway:"))]
            caveats = "Annotation-derived hypothesis, not evidence of rescue."
            if any("[as_written]" in n for n in r["notes"]):
                caveats += " Product evidence uses the written reaction orientation, which can be the reverse of physiology (as for PMM2)."
            out.append(
                {
                    "method": "cofactor_sweep_v2",
                    "gene": g,
                    "mechanism_label": row["mechanism_label"],
                    "intervention": r["name"],
                    "intervention_id": r["id"],
                    "intervention_class": "nutrient",
                    "max_clinical_stage": "unknown",
                    "mechanism_class": mclass,
                    "direction_compatible": "yes" if direction.get(g, "LoF") == "LoF" else "unresolved",
                    "score_name": "additive_v2_default",
                    "score_value": r["score"],
                    "rank_within_gene": rank,
                    "evidence_note": " | ".join(r["notes"])[:500],
                    "limiting_evidence": " | ".join(limiting)[:300] if limiting else "listed only (no Km or pathway evidence)",
                    "caveats": caveats,
                    "source": "UniProt 2026_04; Rhea 2026-11-04; ChEBI 257; CTD 2026-10-29; humsavar 2026_04; ClinVar 2026-11-16; AlphaFold DB",
                }
            )
    cols = ["method", "gene", "mechanism_label", "intervention", "intervention_id", "intervention_class", "max_clinical_stage",
            "mechanism_class", "direction_compatible", "score_name", "score_value", "rank_within_gene", "evidence_note",
            "limiting_evidence", "caveats", "source"]
    write_csv(RESULTS / "hits.csv", out, cols)


def _write_gz(path, rows, cols):
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        fh = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        wr = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
        fh.flush()
        fh.detach()


if __name__ == "__main__":
    _ = (BUILD, ROOT)
    main()
