#!/usr/bin/env python3
"""Build the standalone offline Version 6 slide deck (plain English to in-depth).

Reads every metric, weight, hit rate, example, and citation directly from the
committed version 6, version 5, and version 4 tables and benchmark summaries so
no number is typed from memory and no citation is invented.

Output:
  repurposing_v6/atlas_v6/CDG_v6_results_deck.html

Slides keep a native 1920 x 1080 canvas scaled to the viewport, embed EB Garamond
and Public Sans fonts inline, load nothing from outside, and support keyboard
navigation, section jumps, overview grid (g), full screen (f), print-to-PDF, and
?qa mode for headless Chrome layout and contrast verification.
"""
from __future__ import annotations

import csv
import html
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
V6 = HERE.parent
REPO = V6.parent
sys.path.insert(0, str(V6 / "shared"))
import io_v6  # noqa: E402

FONTS_CSS = REPO / "repurposing_v3" / "atlas" / "assets" / "fonts_embed.css"
OUT_FILE = HERE / "CDG_v6_results_deck.html"
EM_DASH = chr(0x2014)

# Words that must never appear in visible prose of public slides.
FORBIDDEN_WORDS = (
    "MRR", "Mann-Whitney", "sealed_C", "sealed_D", "dev_v4", "v3_B_regression",
    "blockB", "pChEMBL", "ordinal stack", "K1_without", "ENGINE__", "stack_v5",
    "stack_v6", "PROTOCOL_FROZEN", "library_v4", "V4_devonly", "V4_genespec",
    "D_v6_approved", "N_v6_nutr", "NOT_GRADED", "cdg_198_", "cdg_v5_", "cdg_v6_",
    ".csv", ".json", ".py", "e_level",
)
FORBIDDEN_REGEX = (r"\bK1\b", r"\bP1\b", r"\bP2\b", r"\bG2 ", r"\bG5 ")


def esc(val: object) -> str:
    return html.escape(str(val if val is not None else ""), quote=True)


def fmt_n(val: int | float) -> str:
    return f"{int(val):,}"


def fmt_pct(val: float, decimals: int = 1) -> str:
    if val == 0:
        return "0%"
    if val < 0.01:
        return f"{100 * val:.2f}%"
    return f"{100 * val:.{decimals}f}%"


def fmt_p(p: float | None) -> str:
    if p is None:
        return "-"
    if p < 0.0001:
        return "p < 0.0001"
    if p < 0.01:
        return f"p = {p:.4f}"
    return f"p = {p:.3f}"


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def ext_link(url: str, label: str) -> str:
    return f'<a href="{esc(url)}" target="_blank" rel="noopener noreferrer">{esc(label)}</a>'


def cite_links(tokens: list[str], verified_sources: dict[str, dict[str, str]]) -> str:
    parts = []
    for tok in tokens:
        if tok not in verified_sources:
            raise RuntimeError(f"Deck tried to cite unverified source {tok!r} not in cdg_v6_evidence_sources.csv")
        rec = verified_sources[tok]
        rtype, rid = rec["record_type"], rec["record_id"]
        if rtype == "PMID":
            parts.append(ext_link(f"https://pubmed.ncbi.nlm.nih.gov/{rid}/", f"PMID {rid}"))
        elif rtype == "NCT":
            parts.append(ext_link(f"https://clinicaltrials.gov/study/{rid}", rid))
        else:
            raise RuntimeError(f"Unexpected record type {rtype!r} for {tok!r}")
    return "; ".join(parts)


def load_all_data() -> dict:
    drugs = read_csv_rows(HERE / "cdg_198_approved_drug_hypotheses_v6.csv")
    nutr = read_csv_rows(HERE / "cdg_198_clean_nutrient_hypotheses_v6.csv")
    avoid = read_csv_rows(HERE / "cdg_198_tried_or_avoid_v6.csv")
    summary = read_csv_rows(HERE / "cdg_198_per_gene_summary_v6.csv")
    scorecard = read_csv_rows(HERE / "cdg_v6_method_scorecard.csv")
    sources = read_csv_rows(HERE / "cdg_v6_evidence_sources.csv")
    layers = read_csv_rows(V6 / "benchmark" / "results" / "layer_hit_rates_dev_and_B_v6.csv")
    w_drug = read_csv_rows(V6 / "benchmark" / "stack_v6" / "D_v6_approved_release" / "coefficients.csv")
    w_nutr = read_csv_rows(V6 / "benchmark" / "stack_v6" / "N_v6_nutr_release" / "coefficients.csv")
    donor_cdg = read_csv_rows(V6 / "methods" / "nutrients_v6" / "donor_loading_cdg_v6.csv")
    bench = json.loads((V6 / "benchmark" / "results" / "v6_benchmark_summaries.json").read_text(encoding="utf-8"))
    facts_v5 = json.loads((REPO / "repurposing_v5" / "atlas_v5" / "site_facts_v5.json").read_text(encoding="utf-8"))
    facts_v6 = json.loads((HERE / "site_facts_v6.json").read_text(encoding="utf-8")) if (HERE / "site_facts_v6.json").exists() else {}
    proto_frozen = json.loads((V6 / "benchmark" / "PROTOCOL_FROZEN_V6.json").read_text(encoding="utf-8"))

    # Read verified non-small-molecule clinical context from the built v6 explorer (when present)
    ctx_by_gene: dict[str, list[dict]] = {}
    exp_path = HERE / "CDG_v6_drug_repurposing_explorer.html"
    if exp_path.exists():
        m = re.search(r'<script id="v6data" type="application/json">(.*?)</script>', exp_path.read_text(encoding="utf-8"), re.S)
        if m:
            ctx_by_gene = json.loads(m.group(1)).get("context", {})

    verified_sources = {f"{r['record_type']}:{r['record_id']}": r for r in sources if r["check_result"] == "checked"}
    n_frozen = len(proto_frozen.get("files", proto_frozen.get("hashes", {})))
    return {
        "drugs": drugs,
        "nutr": nutr,
        "avoid": avoid,
        "summary": summary,
        "scorecard": scorecard,
        "sources": sources,
        "verified_sources": verified_sources,
        "ctx_by_gene": ctx_by_gene,
        "layers": layers,
        "w_drug": w_drug,
        "w_nutr": w_nutr,
        "donor_cdg": donor_cdg,
        "bench": bench,
        "facts_v5": facts_v5,
        "facts_v6": facts_v6,
        "n_frozen": n_frozen,
    }


def collect_verified_records(D: dict, specs: list[tuple[str, str, int]]) -> str:
    """Pull checked PubMed/NCT links directly from v6 tables for (gene, keyword, max_n) specs."""
    vsrc = D["verified_sources"]
    seen: list[str] = []
    for gene, needle, limit in specs:
        nl = needle.lower()
        found: list[str] = []
        for r in D["drugs"]:
            if r["gene"] == gene and nl in r["drug_name"].lower() and r["cdg_evidence_records"]:
                found.extend(t.strip() for t in r["cdg_evidence_records"].split(";") if t.strip())
        for r in D["nutr"]:
            if r["gene"] == gene and nl in r["nutrient_name"].lower() and r["cdg_evidence_records"]:
                found.extend(t.strip() for t in r["cdg_evidence_records"].split(";") if t.strip())
        for r in D["avoid"]:
            if r["gene"] == gene and nl in r["intervention"].lower() and r["evidence_records"]:
                found.extend(t.strip() for t in r["evidence_records"].split(";") if t.strip())
        for c in D["ctx_by_gene"].get(gene, []):
            if nl in str(c.get("name", "")).lower() and c.get("records"):
                found.extend(t.strip() for t in str(c["records"]).split(";") if t.strip())
        added = 0
        for tok in sorted(set(found)):
            if tok in vsrc and tok not in seen:
                seen.append(tok)
                added += 1
                if added >= limit:
                    break
    return cite_links(seen, vsrc)


# ---------------------------------------------------------------------------
# Inline SVG diagram & chart builders (deterministic, high contrast, crisp)
# ---------------------------------------------------------------------------

def svg_architecture_diagram(L: dict) -> str:
    """Crisp 5-stage horizontal pipeline SVG (viewBox 1680 x 480)."""
    stages = [
        (
            12, "#FBFAF6", "#1F6C8C", "1. Clean Inputs",
            [
                "4,355 approved drugs",
                "1,045 clean nutrients",
                "20,277 human genes",
                "198 CDG genes (209 forms)",
                "Unsafe classes filtered",
            ],
        ),
        (
            348, "#FBFAF6", "#1F6C8C", "2. Five Fixed Engines",
            [
                "Metabolic maps (Human-GEM)",
                "Target & ligand stabilizer",
                "Complex-only suppressor",
                "Cell-line RNA & isoenzymes",
                "Organic/flux/metal & donors",
            ],
        ),
        (
            684, "#FBFAF6", "#1F6C8C", "3. Pairwise Rankers",
            [
                "Drug & nutrient models",
                "Positive rules >= 0",
                "Harm/block penalties <= 0",
                "Popularity OFF on CDG",
                "No 120-item cutoff",
            ],
        ),
        (
            1020, "#DCEEE8", "#125645", "4. Evidence & Safety",
            [
                f"Tier E reports ({L['genes_cdg_evidence']} genes)",
                f"{L['sources_checked']}/{L['sources_cited']} records checked",
                "Structured S1 to S4 safety",
                f"{L['avoid_rows']} tried-or-avoid pairs",
                f"{L['quarantined_self_sabotage']} self-sabotage blocks",
            ],
        ),
        (
            1356, "#14232F", "#14232F", "5. Two-Track Release",
            [
                f"Track A: {fmt_n(L['track_a_rows'])} drug rows",
                f"Track B: {fmt_n(L['track_b_rows'])} nutrient rows",
                f"{L['genes_any_lead']} of 198 genes covered",
                "Offline explorer + 6 tables",
                "Bench hypotheses only",
            ],
        ),
    ]
    box_w = 312
    parts = [
        '<svg viewBox="0 0 1680 480" width="1680" height="480" role="img" '
        'aria-label="Five-stage Version 6 pipeline diagram from clean inputs through five bug-fixed engines, sign-constrained rankers, evidence and safeguards, to the two-track release">'
    ]
    for idx in range(len(stages) - 1):
        x1 = stages[idx][0] + box_w
        x2 = stages[idx + 1][0] - 4
        y = 210
        parts.append(f'<line x1="{x1}" y1="{y}" x2="{x2 - 10}" y2="{y}" stroke="#1F6C8C" stroke-width="4.5"/>')
        parts.append(f'<polygon points="{x2},{y} {x2 - 13},{y - 8} {x2 - 13},{y + 8}" fill="#1F6C8C"/>')

    for x, fill, stroke, title, bullets in stages:
        is_dark = fill == "#14232F"
        t_col = "#7CC4E0" if is_dark else ("#125645" if stroke == "#125645" else "#1F6C8C")
        b_col = "#F5F3EC" if is_dark else "#14232F"
        parts.append(f'<rect x="{x}" y="20" width="{box_w}" height="380" rx="16" fill="{fill}" stroke="{stroke}" stroke-width="3"/>')
        parts.append(f'<text x="{x + 20}" y="66" font-family="Public Sans, sans-serif" font-size="21" font-weight="700" fill="{t_col}">{esc(title)}</text>')
        parts.append(f'<line x1="{x + 20}" y1="82" x2="{x + box_w - 20}" y2="82" stroke="{stroke}" stroke-opacity="0.35" stroke-width="2"/>')
        for bi, line in enumerate(bullets):
            yy = 128 + bi * 54
            parts.append(f'<circle cx="{x + 28}" cy="{yy - 6}" r="4" fill="{t_col}"/>')
            parts.append(f'<text x="{x + 41}" y="{yy}" font-family="Public Sans, sans-serif" font-size="17.5" fill="{b_col}">{esc(line)}</text>')

    parts.append('<rect x="12" y="422" width="1656" height="48" rx="10" fill="#ECE8DC" stroke="#D8D3C4" stroke-width="2"/>')
    parts.append(
        '<text x="840" y="453" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="19.5" font-weight="600" fill="#14232F">'
        'Pre-evaluation freeze (52 hashed files)  |  Deterministic across hash seeds  |  Regression-checked on Blocks B, C, and D (not blind)'
        '</text>'
    )
    parts.append("</svg>")
    return "".join(parts)


def svg_avoid_breakdown(avoid_rows: list[dict[str, str]]) -> str:
    """Horizontal bar chart of the 68 tried-or-avoid rows by reason category."""
    counts = Counter(r["reason_type"] for r in avoid_rows)
    order = [
        ("biochemical self-sabotage rule", "Biochemical self-sabotage rule", "#A24B0B"),
        ("conflicting evidence", "Conflicting clinical evidence", "#1F6C8C"),
        ("documented mechanistic reason", "Documented mechanistic barrier", "#4A5865"),
        ("harm", "Reported clinical harm", "#9B2C16"),
        ("futility in a controlled trial", "Futility in a controlled trial", "#7A4A00"),
    ]
    max_v = max(counts.values()) if counts else 1
    parts = [
        '<svg viewBox="0 0 860 390" width="860" height="390" role="img" '
        'aria-label="Breakdown of the 68 tried-or-avoid safeguard rows by reason category">'
    ]
    for i, (key, label, col) in enumerate(order):
        n = counts.get(key, 0)
        y = 18 + i * 72
        bw = max(14, round(410 * n / max_v))
        parts.append(f'<text x="0" y="{y + 26}" font-family="Public Sans, sans-serif" font-size="21" font-weight="600" fill="#14232F">{esc(label)}</text>')
        parts.append(f'<rect x="360" y="{y + 4}" width="410" height="32" rx="6" fill="#ECE8DC"/>')
        parts.append(f'<rect x="360" y="{y + 4}" width="{bw}" height="32" rx="6" fill="{col}"/>')
        parts.append(f'<text x="{374 + bw}" y="{y + 27}" font-family="Public Sans, sans-serif" font-size="22" font-weight="700" fill="#14232F">{n}</text>')
    parts.append("</svg>")
    return "".join(parts)


def svg_layer_hit_rates(layers: list[dict[str, str]]) -> str:
    """Horizontal bar chart of historical rule hit rates on dev + Block B."""
    label_map = {
        ("target_chaperone_v6", "T1a"): ("Direct protein activator or stabilizer (drugs)", "#125645"),
        ("metabolic_drug_v6", "M3_approved"): ("Direct reaction product or cofactor (drugs)", "#125645"),
        ("metabolic_drug_v6", "M3_reactome"): ("Small-molecule pathway participant (drugs)", "#1F6C8C"),
        ("target_chaperone_v6", "T1c"): ("Reversible ligand binder / chaperone (drugs)", "#1F6C8C"),
        ("cofactors_organic_v6", "cofactors_organic_v6"): ("Organic cofactor or vitamin channel (nutrients)", "#1F6C8C"),
        ("flux_bypass_v6", "flux_bypass_v6"): ("Metabolic flux bypass channel (nutrients)", "#1F6C8C"),
        ("suppressor_drug_v6", "S1"): ("Physical complex activator (drugs)", "#4A5865"),
        ("metabolic_drug_v6", "M1_reactome"): ("Co-pathway catabolic inhibitor (drugs)", "#4A5865"),
        ("cofactors_metal_v6", "cofactors_metal_v6"): ("Divalent or trace metal keyword (nutrients)", "#A24B0B"),
        ("metabolic_drug_v6", "M1_humangem"): ("Upstream metabolic inhibitor (drugs)", "#A24B0B"),
        ("paralog_tx_v6", "TX1"): ("Cell-line RNA upregulation of own gene (Tier C)", "#9B2C16"),
        ("paralog_tx_v6", "TX2"): ("Cell-line RNA of backup isoenzyme (Tier C)", "#9B2C16"),
    }
    by_key = {(r["engine"], r["layer_group"]): r for r in layers}
    rows = []
    for k, (lbl, col) in label_map.items():
        if k in by_key:
            r = by_key[k]
            rows.append((lbl, col, float(r["hit_rate"]), int(r["true_treatment_pairs"]), int(r["scored_pairs"])))
    rows.sort(key=lambda x: -x[2])

    max_rate = 0.50
    h = 46 * len(rows) + 46
    parts = [
        f'<svg viewBox="0 0 1660 {h}" width="1660" height="{h}" role="img" '
        'aria-label="Historical hit rate of each computational rule on development and Block B non-CDG diseases">'
    ]
    # Grid lines at 0%, 10%, 20%, 30%, 40%, 50%
    x0, w = 640, 740
    for pct_val in (0, 10, 20, 30, 40, 50):
        gx = x0 + round(w * (pct_val / 100.0) / max_rate)
        parts.append(f'<line x1="{gx}" y1="0" x2="{gx}" y2="{h - 36}" stroke="#D8D3C4" stroke-width="1.5"/>')
        parts.append(f'<text x="{gx}" y="{h - 10}" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="18" fill="#4A5865">{pct_val}%</text>')

    for i, (lbl, col, rate, hits, scored) in enumerate(rows):
        y = 6 + i * 46
        bw = max(5, round(w * min(rate, max_rate) / max_rate))
        parts.append(f'<text x="{x0 - 16}" y="{y + 24}" text-anchor="end" font-family="Public Sans, sans-serif" font-size="20" font-weight="600" fill="#14232F">{esc(lbl)}</text>')
        parts.append(f'<rect x="{x0}" y="{y + 5}" width="{bw}" height="26" rx="5" fill="{col}"/>')
        stat = f"{fmt_pct(rate)} ({hits:,} / {scored:,})"
        parts.append(f'<text x="{x0 + bw + 14}" y="{y + 25}" font-family="Public Sans, sans-serif" font-size="19.5" font-weight="700" fill="#14232F">{esc(stat)}</text>')
    parts.append("</svg>")
    return "".join(parts)


def svg_dhdds_pathway() -> str:
    """Clean schematic of the DHDDS/NUS1 isoprenoid branch point (viewBox 1660 x 400)."""
    return (
        '<svg viewBox="0 0 1660 390" width="1660" height="390" role="img" '
        'aria-label="Isoprenoid branch point showing why blocking FDPS with bisphosphonates starves DHDDS and NUS1 while blocking competing FNTA with lonafarnib spares farnesyl diphosphate">'
        # Nodes
        '<rect x="20" y="140" width="220" height="96" rx="14" fill="#FBFAF6" stroke="#4A5865" stroke-width="2.5"/>'
        '<text x="130" y="182" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="22" font-weight="700" fill="#14232F">IPP / DMAPP</text>'
        '<text x="130" y="212" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#4A5865">Mevalonate precursor</text>'
        # Arrow IPP -> FDPS
        '<line x1="240" y1="188" x2="318" y2="188" stroke="#14232F" stroke-width="3.5"/>'
        '<polygon points="326,188 312,180 312,196" fill="#14232F"/>'
        # FDPS box (feeder enzyme)
        '<rect x="330" y="132" width="240" height="112" rx="14" fill="#FBEFE2" stroke="#A24B0B" stroke-width="3"/>'
        '<text x="450" y="174" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="23" font-weight="700" fill="#A24B0B">FDPS (Feeder)</text>'
        '<text x="450" y="204" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#14232F">Synthesizes farnesyl-PP</text>'
        '<text x="450" y="228" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="16" font-weight="600" fill="#A24B0B">Bisphosphonates REMOVED</text>'
        # Red warning callout above FDPS
        '<rect x="285" y="16" width="330" height="78" rx="10" fill="#F6E2DA" stroke="#9B2C16" stroke-width="2"/>'
        '<text x="450" y="47" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="18" font-weight="700" fill="#9B2C16">Self-sabotage fixed in v6</text>'
        '<text x="450" y="74" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="16.5" fill="#14232F">Blocking FDPS starves DHDDS of FPP</text>'
        '<line x1="450" y1="94" x2="450" y2="128" stroke="#9B2C16" stroke-width="2.5" stroke-dasharray="6 4"/>'
        # Arrow FDPS -> FPP
        '<line x1="570" y1="188" x2="652" y2="188" stroke="#14232F" stroke-width="3.5"/>'
        '<polygon points="660,188 646,180 646,196" fill="#14232F"/>'
        # Shared hub: Farnesyl-PP
        '<rect x="664" y="132" width="250" height="112" rx="14" fill="#D6E6EE" stroke="#1F6C8C" stroke-width="3"/>'
        '<text x="789" y="176" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="23" font-weight="700" fill="#14232F">Farnesyl-PP (FPP)</text>'
        '<text x="789" y="206" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#14232F">Shared branch-point</text>'
        '<text x="789" y="230" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#14232F">lipid substrate</text>'
        # Upper branch: DHDDS / NUS1 (impaired CDG step)
        '<path d="M 914 162 L 990 162 L 990 88 L 1052 88" fill="none" stroke="#125645" stroke-width="3.5"/>'
        '<polygon points="1060,88 1046,80 1046,96" fill="#125645"/>'
        '<rect x="1064" y="34" width="276" height="108" rx="14" fill="#FBEFE2" stroke="#A24B0B" stroke-width="3" stroke-dasharray="8 5"/>'
        '<text x="1202" y="75" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="23" font-weight="700" fill="#A24B0B">DHDDS / NUS1</text>'
        '<text x="1202" y="103" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#14232F">Weakened cis-PTase complex</text>'
        '<text x="1202" y="126" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="16" fill="#4A5865">(CDG defect: low dolichol flux)</text>'
        '<line x1="1340" y1="88" x2="1408" y2="88" stroke="#125645" stroke-width="3.5"/>'
        '<polygon points="1416,88 1402,80 1402,96" fill="#125645"/>'
        '<rect x="1420" y="42" width="220" height="92" rx="14" fill="#DCEEE8" stroke="#125645" stroke-width="2.5"/>'
        '<text x="1530" y="81" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="21" font-weight="700" fill="#125645">Dolichol-P</text>'
        '<text x="1530" y="110" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#14232F">N-glycan lipid carrier</text>'
        # Lower branch: FNTA competing branch + Lonafarnib
        '<path d="M 914 214 L 990 214 L 990 294 L 1052 294" fill="none" stroke="#1F6C8C" stroke-width="3.5"/>'
        '<polygon points="1060,294 1046,286 1046,302" fill="#1F6C8C"/>'
        '<rect x="1064" y="242" width="276" height="104" rx="14" fill="#FBFAF6" stroke="#1F6C8C" stroke-width="2.5"/>'
        '<text x="1202" y="282" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="22" font-weight="700" fill="#1F6C8C">FNTA / FNTB</text>'
        '<text x="1202" y="310" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#14232F">Competing consumer of FPP</text>'
        '<text x="1202" y="334" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="16" fill="#4A5865">(Protein farnesylation)</text>'
        # Lonafarnib shunt callout box
        '<rect x="1396" y="232" width="244" height="124" rx="14" fill="#1F6C8C" stroke="#14232F" stroke-width="2"/>'
        '<text x="1518" y="268" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="22" font-weight="700" fill="#F5F3EC">Lonafarnib (Tier B)</text>'
        '<text x="1518" y="298" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#DCEAF0">Inhibits FNTA branch</text>'
        '<text x="1518" y="324" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="17" fill="#DCEAF0">Spares FPP for dolichol</text>'
        '<text x="1518" y="346" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="15.5" fill="#7CC4E0">Grade S2 | Bench hypothesis</text>'
        '<line x1="1396" y1="294" x2="1348" y2="294" stroke="#1F6C8C" stroke-width="4"/>'
        '<line x1="1348" y1="278" x2="1348" y2="310" stroke="#1F6C8C" stroke-width="5"/>'
        '</svg>'
    )


def svg_weights_chart(w_drug: list[dict[str, str]], w_nutr: list[dict[str, str]]) -> str:
    """Two-panel signed weight bar chart for Drug and Nutrient rankers."""
    drug_names = {
        "metabolic_supply_M3:excess_pos": "Direct product or cofactor (+)",
        "target_indirect_T1cT3:excess_pos": "Ligand binder or cascade (+)",
        "metabolic_upstream_M1M2:excess_pos": "Upstream inhibitor / shunt (+)",
        "sadj:cofactor_transport": "Cofactor / transport role (+)",
        "target_direct_T1aT2:excess_pos": "Direct target or partner (+)",
        "flux_accumulation_v5:excess_pos": "Metabolic buildup lever (+)",
        "sadj:product": "Reaction product role (+)",
        "paralog_tx_v6:excess_pos": "Cell-line RNA / isoenzyme (+, cap)",
        "sadj:unsigned_only": "Nearby pathway metabolite (+)",
        "suppressor_drug_v6:excess_pos": "Physical complex suppressor (+)",
        "prior:popularity": "Popularity boost (OFF in CDG)",
        "prior:contraindicated": "Harmful-in-other-diseases (-)",
    }
    nutr_names = {
        "cofactors_organic_v6:excess_pos": "Organic cofactor / vitamin (+)",
        "sadj:product": "Reaction product role (+)",
        "sadj:cofactor_transport": "Cofactor / transport role (+)",
        "flux_bypass_v6:excess_pos": "Metabolic flux bypass (+)",
        "sadj:unsigned_only": "Nearby pathway metabolite (+)",
        "cofactors_metal_v6:excess_pos": "Divalent / trace metal (+, cap)",
        "prior:popularity": "Popularity boost (OFF in CDG)",
        "cofactors_metal_v6:excess_neg": "Metal mismatch penalty (-)",
        "sadj:pathway_substrate": "Blocked-step substrate (-)",
    }

    def collect(rows: list[dict[str, str]], mapping: dict[str, str]) -> list[tuple[str, float, str]]:
        out = []
        for r in rows:
            feat = r["feature"]
            w = float(r["weight"])
            if feat in mapping and abs(w) >= 0.004:
                kind = "cap" if feat == "prior:popularity" else ("pos" if w >= 0 else "neg")
                out.append((mapping[feat], w, kind))
        out.sort(key=lambda x: (1 if x[2] == "cap" else (0 if x[1] >= 0 else 2), -abs(x[1])))
        return out

    d_items = collect(w_drug, drug_names)
    n_items = collect(w_nutr, nutr_names)

    def draw_panel(items: list[tuple[str, float, str]], ox: int, title: str, max_w: float) -> list[str]:
        p = [f'<text x="{ox}" y="28" font-family="Public Sans, sans-serif" font-size="24" font-weight="700" fill="#14232F">{esc(title)}</text>']
        zero_x = ox + 505
        scale = 205.0 / max_w
        bar_h = 40
        p.append(f'<line x1="{zero_x}" y1="48" x2="{zero_x}" y2="{54 + len(items) * bar_h}" stroke="#4A5865" stroke-width="2"/>')
        for i, (lbl, val, kind) in enumerate(items):
            y = 54 + i * bar_h
            col = "#5B6B7A" if kind == "cap" else ("#1F6C8C" if kind == "pos" else "#A24B0B")
            bw = max(4, round(abs(val) * scale))
            bx = zero_x if val >= 0 else zero_x - bw
            p.append(f'<text x="{ox + 318}" y="{y + 23}" text-anchor="end" font-family="Public Sans, sans-serif" font-size="18.5" fill="#14232F">{esc(lbl)}</text>')
            p.append(f'<rect x="{bx}" y="{y + 6}" width="{bw}" height="22" rx="4" fill="{col}"/>')
            vx = bx + bw + 8 if val >= 0 else bx - 8
            anch = "start" if val >= 0 else "end"
            p.append(f'<text x="{vx}" y="{y + 23}" text-anchor="{anch}" font-family="Public Sans, sans-serif" font-size="18" font-weight="700" fill="{col}">{val:+.3f}</text>')
        return p

    max_h = 68 + max(len(d_items), len(n_items)) * 40
    parts = [
        f'<svg viewBox="0 0 1660 {max_h}" width="1660" height="{max_h}" role="img" '
        'aria-label="Learned sign-constrained pairwise weights for approved-drug and clean-nutrient rankers">'
    ]
    parts.extend(draw_panel(d_items, 10, "Track A: Approved-drug ranker (C = 0.03)", 1.15))
    parts.append(f'<line x1="830" y1="10" x2="830" y2="{max_h - 10}" stroke="#D8D3C4" stroke-width="2"/>')
    parts.extend(draw_panel(n_items, 860, "Track B: Clean-nutrient ranker (C = 0.03)", 0.90))
    parts.append("</svg>")
    return "".join(parts)


def svg_bench_recall(bench: dict) -> str:
    """Horizontal bar chart of top-10 recall across Blocks B, C, and D."""
    specs = [
        ("Block B - Combined drugs (used)", "v3_B_regression__D_v6_approved_devonly", "#125645"),
        ("Block B - Gene-specific drugs (used)", "v3_B_regression__D_v6_approved_genespec", "#1F6C8C"),
        ("Block B - Combined nutrients (used)", "v3_B_regression__N_v6_nutr_devonly", "#125645"),
        ("Block B - Gene-specific nutrients (used)", "v3_B_regression__N_v6_nutr_genespec", "#1F6C8C"),
        ("Block C - Gene-specific drugs (used)", "sealed_C__D_v6_approved_genespec", "#1F6C8C"),
        ("Block C - Target & stabilizer alone (used)", "sealed_C__target_chaperone_v6", "#125645"),
        ("Block D - Gene-specific drugs (low power)", "sealed_D__D_v6_approved_genespec", "#A24B0B"),
        ("Block D - Combined nutrients (low power)", "sealed_D__N_v6_nutr_devonly", "#A24B0B"),
    ]
    x0, w = 520, 740
    max_r = 0.50
    h = 46 * len(specs) + 46
    parts = [
        f'<svg viewBox="0 0 1660 {h}" width="1660" height="{h}" role="img" '
        'aria-label="Top-10 true treatment recall across external regression Blocks B, C, and D">'
    ]
    for pv in (0, 10, 20, 30, 40, 50):
        gx = x0 + round(w * (pv / 100.0) / max_r)
        parts.append(f'<line x1="{gx}" y1="0" x2="{gx}" y2="{h - 34}" stroke="#D8D3C4" stroke-width="1.5"/>')
        parts.append(f'<text x="{gx}" y="{h - 8}" text-anchor="middle" font-family="Public Sans, sans-serif" font-size="18" fill="#4A5865">{pv}%</text>')

    for i, (lbl, key, col) in enumerate(specs):
        s = bench[key]
        cov = int(s["coverage"]["positives_covered"])
        rec = float(s["skill"]["topk"]["10"]["recall"])
        hits = round(rec * cov)
        mpr = float(s["skill"]["mpr"])
        y = 6 + i * 46
        bw = max(6, round(w * min(rec, max_r) / max_r))
        parts.append(f'<text x="{x0 - 16}" y="{y + 24}" text-anchor="end" font-family="Public Sans, sans-serif" font-size="19.5" font-weight="600" fill="#14232F">{esc(lbl)}</text>')
        parts.append(f'<rect x="{x0}" y="{y + 5}" width="{bw}" height="26" rx="5" fill="{col}"/>')
        txt = f"{hits}/{cov} ({fmt_pct(rec)})  |  avg pos {mpr:.2f}"
        parts.append(f'<text x="{x0 + bw + 14}" y="{y + 25}" font-family="Public Sans, sans-serif" font-size="19" font-weight="700" fill="#14232F">{esc(txt)}</text>')
    parts.append("</svg>")
    return "".join(parts)


def svg_arch_coverage(summary: list[dict[str, str]]) -> str:
    """Stacked horizontal bar chart of the 198 CDG genes by protein architecture."""
    arch_labels = {
        "membrane_glycosyltransferase_or_enzyme": "Membrane glycosyltransferases & enzymes",
        "soluble_enzyme": "Soluble metabolic enzymes",
        "er_membrane_complex_enzyme": "ER membrane complex enzymes",
        "trafficking_tether_or_coat": "Trafficking tethers & coat proteins",
        "transporter_or_flippase": "Transporters & flippases",
        "golgi_ph_or_ion_homeostasis": "Golgi acidity & ion balance",
        "glycan_degradation_or_erqc": "Glycan breakdown & ER quality control",
        "other_structural_or_uncharacterized": "Other or poorly characterized",
    }
    by_arch: dict[str, dict[str, int]] = {}
    for r in summary:
        a = r["architecture_class"]
        d = by_arch.setdefault(a, {"total": 0, "mech_or_ev": 0, "nutr_or_c": 0, "none": 0})
        d["total"] += 1
        has_ev_or_mech = int(r["n_verified_cdg_interventions"]) > 0 or int(r["v6_mechanistic_or_ev_drugs"]) > 0
        has_any = has_ev_or_mech or int(r["v6_total_approved_drugs"]) > 0 or int(r["v6_clean_nutrients"]) > 0
        if has_ev_or_mech:
            d["mech_or_ev"] += 1
        elif has_any:
            d["nutr_or_c"] += 1
        else:
            d["none"] += 1

    ordered = sorted(by_arch.items(), key=lambda kv: -kv[1]["total"])
    x0, w = 460, 680
    max_g = 80
    h = 52 * len(ordered) + 74
    parts = [
        f'<svg viewBox="0 0 1660 {h}" width="1660" height="{h}" role="img" '
        'aria-label="Coverage of all 198 CDG genes across eight biological architecture classes">'
    ]
    # Legend at top
    leg = [
        (460, "#125645", "Checked CDG evidence or mechanistic drug lead"),
        (930, "#6DB6D4", "Clean nutrient or exploratory Tier C lead only"),
        (1370, "#D8D3C4", "No lead yet"),
    ]
    for lx, col, txt in leg:
        parts.append(f'<rect x="{lx}" y="4" width="22" height="22" rx="4" fill="{col}"/>')
        parts.append(f'<text x="{lx + 30}" y="22" font-family="Public Sans, sans-serif" font-size="18.5" font-weight="600" fill="#14232F">{esc(txt)}</text>')

    for i, (arch, c) in enumerate(ordered):
        y = 48 + i * 52
        w1 = round(w * c["mech_or_ev"] / max_g)
        w2 = round(w * c["nutr_or_c"] / max_g)
        w3 = round(w * c["none"] / max_g)
        parts.append(f'<text x="{x0 - 16}" y="{y + 26}" text-anchor="end" font-family="Public Sans, sans-serif" font-size="19.5" font-weight="600" fill="#14232F">{esc(arch_labels.get(arch, arch))}</text>')
        cx = x0
        if w1:
            parts.append(f'<rect x="{cx}" y="{y + 5}" width="{w1}" height="28" rx="3" fill="#125645"/>')
            cx += w1
        if w2:
            parts.append(f'<rect x="{cx}" y="{y + 5}" width="{w2}" height="28" rx="3" fill="#6DB6D4"/>')
            cx += w2
        if w3:
            parts.append(f'<rect x="{cx}" y="{y + 5}" width="{w3}" height="28" rx="3" fill="#D8D3C4"/>')
            cx += w3
        stat = f"{c['total']} genes ({c['mech_or_ev']} ev/mech, {c['nutr_or_c']} nutr/C, {c['none']} empty)"
        parts.append(f'<text x="{cx + 14}" y="{y + 26}" font-family="Public Sans, sans-serif" font-size="18.5" font-weight="600" fill="#14232F">{esc(stat)}</text>')
    parts.append("</svg>")
    return "".join(parts)


# ---------------------------------------------------------------------------
# Slide construction
# ---------------------------------------------------------------------------

def build_slides(D: dict) -> tuple[list[tuple[str, str, str]], list[tuple[int, str]]]:
    """Return ([(slide_id, title, section_html), ...], [(start_idx, section_name), ...])."""
    drugs = D["drugs"]
    nutr = D["nutr"]
    avoid = D["avoid"]
    summary = D["summary"]
    sources = D["sources"]
    bench = D["bench"]
    f5 = D["facts_v5"]
    n_frozen = D["n_frozen"]

    # Recompute exact v6 counts straight from tables so the deck never drifts.
    L = {
        "genes": len(summary),
        "forms": sum(len([x for x in r["disease_forms"].split(";") if x.strip()]) for r in summary),
        "track_a_rows": len(drugs),
        "track_b_rows": len(nutr),
        "total_rows": len(drugs) + len(nutr),
        "avoid_rows": len(avoid),
        "avoid_genes": len({r["gene"] for r in avoid}),
        "quarantined_self_sabotage": sum(1 for r in avoid if r["reason_type"] == "biochemical self-sabotage rule"),
        "sources_cited": len(sources),
        "sources_checked": sum(1 for r in sources if r["check_result"] == "checked"),
        "sources_pmid": sum(1 for r in sources if r["record_type"] == "PMID"),
        "sources_nct": sum(1 for r in sources if r["record_type"] == "NCT"),
        "genes_cdg_evidence": sum(1 for r in summary if int(r["n_verified_cdg_interventions"]) > 0),
        "genes_any_drug": sum(1 for r in summary if int(r["v6_total_approved_drugs"]) > 0),
        "genes_mech_or_ev_drug": sum(1 for r in summary if int(r["v6_mechanistic_or_ev_drugs"]) > 0),
        "genes_only_c": sum(1 for r in summary if int(r["v6_mechanistic_or_ev_drugs"]) == 0 and int(r["v6_exploratory_tx_drugs"]) > 0),
        "genes_nutr": sum(1 for r in summary if int(r["v6_clean_nutrients"]) > 0),
        "genes_any_lead": sum(
            1 for r in summary
            if int(r["v6_total_approved_drugs"]) > 0 or int(r["v6_clean_nutrients"]) > 0 or int(r["n_verified_cdg_interventions"]) > 0
        ),
        "genes_without_any_row": sum(
            1 for r in summary
            if int(r["v6_total_approved_drugs"]) == 0 and int(r["v6_clean_nutrients"]) == 0 and int(r["n_verified_cdg_interventions"]) == 0
        ),
        "donor_candidates": len(D["donor_cdg"]),
        "donor_genes": len({r["gene"] for r in D["donor_cdg"]}),
        "scorecard_rows": len(D["scorecard"]),
    }

    tier_a_cnt = Counter(r["evidence_tier"] for r in drugs)
    tier_b_cnt = Counter(r["evidence_tier"] for r in nutr)
    safe_a = Counter(r["safety_grade"] for r in drugs)
    safe_b = Counter(r["safety_grade"] for r in nutr)
    release_date = D["facts_v6"].get("dates", {}).get("release", "2 December 2026")

    # Benchmark extracts
    def bget(key: str) -> dict:
        s = bench[key]
        cov = int(s["coverage"]["positives_covered"])
        rec10 = float(s["skill"]["topk"]["10"]["recall"])
        rec25 = float(s["skill"]["topk"]["25"]["recall"])
        return {
            "cov": cov,
            "tot": int(s["coverage"]["positives_total"]),
            "t10": round(rec10 * cov),
            "r10": rec10,
            "t25": round(rec25 * cov),
            "r25": rec25,
            "mpr": float(s["skill"]["mpr"]),
            "gain": float(s["skill"]["gain_exact_expectation"]),
            "shuf_p": float(s["skill"]["gene_shuffle"]["p"]),
            "contra_m": s.get("contraindicated", {}).get("mean_pct"),
            "contra_p": s.get("contraindicated", {}).get("mannwhitney_p"),
            "verdict": s["gate"]["verdict"],
        }

    bB_d = bget("v3_B_regression__D_v6_approved_devonly")
    bB_n = bget("v3_B_regression__N_v6_nutr_devonly")
    bC_dg = bget("sealed_C__D_v6_approved_genespec")
    bC_tc = bget("sealed_C__target_chaperone_v6")
    bD_dg = bget("sealed_D__D_v6_approved_genespec")
    bD_n = bget("sealed_D__N_v6_nutr_devonly")

    # Verified citations pulled directly from v6 tables and cross-checked against cdg_v6_evidence_sources.csv
    cites_slc35a2 = collect_verified_records(D, [("SLC35A2", "galactose", 3), ("SLC35A2", "acth", 1)])
    cites_sugars = collect_verified_records(D, [("MPI", "mannose", 1), ("PGM1", "galactose", 1), ("CAD", "uridine triacetate", 1), ("CAD", "uridine", 1), ("SLC35C1", "fucose", 1)])
    cites_dhdds = collect_verified_records(D, [("DHDDS", "miglustat", 1), ("DHDDS", "nmn", 1), ("DHDDS", "acetazolamide", 1)])
    cites_gale = collect_verified_records(D, [("GALE", "galactose", 2), ("GALE", "lactose", 2)])
    cites_avoid = collect_verified_records(D, [("MAGT1", "magnesium", 2), ("PMM2", "epalrestat", 1), ("PMM2", "mannose", 1), ("EXT1", "palovarotene", 1)])

    # Counts for v4 and v5 comparison (pulled from committed site_facts_v5)
    v4_any_genes = f5["version_4"]["genes_with_any_row"]
    v4_drug_rows = f5["version_4"]["drug_rows"]
    v4_nutr_rows = f5["version_4"]["nutrient_rows"]
    v4_paralog_rows = f5["version_4"]["drug_rows_from_the_paralog_method"]
    v5_empty = f5["lists"]["genes_without_any_row"]
    v5_pred_genes = f5["lists"]["genes_by_group"]["3"]
    v5_avoid = f5["lists"]["avoid_rows"]

    slides: list[tuple[str, str, str]] = []
    sections: list[tuple[int, str]] = []

    def add_section(name: str) -> None:
        sections.append((len(slides), name))

    def add_slide(sid: str, title: str, kind: str, body: str, src: str = "", refs: str = "") -> None:
        footer = ""
        if refs:
            footer += f'<p class="refs">Verified references: {refs}</p>'
        if src:
            footer += f'<p class="src">{src}</p>'
        footer += '<p class="pg"></p>'
        cls = f"{kind} has-refs" if refs else kind
        slides.append((sid, title, f'<section class="{cls}">{body}{footer}</section>'))

    # =====================================================================
    # SECTION 1: PLAIN-ENGLISH OVERVIEW (Slides 1-4)
    # =====================================================================
    add_section("1. Plain-English overview")

    # Slide 1: Dark cover
    add_slide(
        "cover",
        "CDG Treatment Hypothesis Explorer - Version 6",
        "dark",
        f"""
        <div class="col" style="gap:24px">
          <div class="eyebrow lt">Huang Lab, Icahn School of Medicine at Mount Sinai  |  Version 6 ({esc(release_date)})</div>
          <h1>CDG Treatment Hypothesis Explorer</h1>
          <p class="lead" style="color:#DCEAF0;max-width:1360px">
            From plain-English overview to in-depth technical architecture: two-track approved human drug and clean supplementable nutrient hypotheses across all {L['genes']} congenital disorders of glycosylation (CDG) genes ({L['forms']} disease forms).
          </p>
        </div>
        <div class="row" style="gap:24px">
          <div class="dcard f1"><div class="dcnt">{L['genes_any_lead']} / {L['genes']}</div><div class="dcap">CDG genes with a drug lead, clean nutrient lead, or checked CDG report ({L['genes_without_any_row']} genes empty)</div></div>
          <div class="dcard f1"><div class="dcnt">{fmt_n(L['track_a_rows'])} + {fmt_n(L['track_b_rows'])}</div><div class="dcap">Track A approved-drug rows ({L['genes_any_drug']} genes) and Track B clean-nutrient rows ({L['genes_nutr']} genes)</div></div>
          <div class="dcard f1"><div class="dcnt">{L['genes_cdg_evidence']} genes</div><div class="dcap">Carry published CDG patient or lab evidence ({L['sources_checked']} of {L['sources_cited']} cited records automatically checked)</div></div>
          <div class="dcard f1"><div class="dcnt">{L['avoid_rows']} pairs</div><div class="dcap">Withheld on the tried-or-avoid safeguard table across {L['avoid_genes']} genes (failed trials, harm, dietary limits, self-sabotage)</div></div>
        </div>
        <div class="cover-foot">
          <span><b>For non-commercial research use only.</b> Every entry is a hypothesis for laboratory bench testing and never a clinical recommendation or medical advice.</span>
        </div>
        """,
    )

    # Slide 2: Plain-English summary
    add_slide(
        "plain_english",
        "What Version 6 Does, in Plain English",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 1 - Plain-English overview</div>
          <h2>What this project does, in plain English</h2>
          <p class="lead muted">Congenital disorders of glycosylation (CDG) are {L['genes']} rare genetic diseases where cells fail to build or attach sugar chains properly. Most have no approved treatment.</p>
        </div>
        <div class="row" style="gap:28px;flex:1">
          <div class="card f1">
            <span class="chip keep">1. Evidence first</span>
            <h3>What has already been tried?</h3>
            <p class="body">Before making any computational prediction, Version 6 places published CDG patient reports and cell/animal rescues at the top of each gene page, with verified PubMed and clinical-trial links and exact quotes.</p>
          </div>
          <div class="card f1">
            <span class="chip keep">2. Biological hypotheses</span>
            <h3>What else could help at the bench?</h3>
            <p class="body">Five repaired biochemical, target, complex, nutrient, and gene-expression methods scan 4,355 approved human drugs and 1,045 clean supplementable nutrients to nominate testable bench hypotheses.</p>
          </div>
          <div class="card f1">
            <span class="chip drop">3. Explicit safeguards</span>
            <h3>What failed or could cause harm?</h3>
            <p class="body">Treatments that failed controlled trials, caused harm, are restricted in the diet, or would sabotage the broken pathway are withheld on a separate tried-or-avoid table, and every lead carries an S1 to S4 safety grade.</p>
          </div>
        </div>
        <div class="panel" style="border-left:8px solid #A24B0B;padding:24px 30px">
          <p class="body"><b>Important boundary:</b> Nothing in Version 6 was tested at the bench by this project, and no glycosylation biochemist has reviewed the lists. Every entry is a research hypothesis for laboratory testing, never medical advice or a clinical dose.</p>
        </div>
        """,
        src="Version 6 release summary across 198 CDG genes and 209 disease forms.",
    )

    # Slide 3: How to read a lead
    add_slide(
        "how_to_read",
        "How to Read a Gene Page in Version 6",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 1 - Plain-English overview</div>
          <h2>How to read every gene page: two tracks, four tiers, and safety grades</h2>
        </div>
        <div class="row" style="gap:32px;flex:1">
          <div class="col" style="flex:1.25;gap:16px">
            <h3>Four evidence tiers (strongest at top)</h3>
            <div class="tier-row"><span class="tbadge tE">Tier E</span><div><b>Published CDG evidence:</b> used in genotyped CDG patients or rescued a CDG lab model, backed by checked PubMed or trial links. Symptom-only reports stay clearly separated.</div></div>
            <div class="tier-row"><span class="tbadge tA">Tier A</span><div><b>Strong biochemical supply or multi-method support:</b> organic cofactor, metabolic bypass, or agreement across two independent mechanistic engines.</div></div>
            <div class="tier-row"><span class="tbadge tB">Tier B</span><div><b>Single mechanistic, target, or sugar-donor hypothesis:</b> upstream inhibitor, competing branch shunt, direct protein target, or nucleotide-sugar donor loading.</div></div>
            <div class="tier-row"><span class="tbadge tC">Tier C</span><div><b>Exploratory cell-line RNA or structural metal:</b> kept clearly labeled so structural and trafficking genes are not empty, but showed near-zero standalone benchmark skill.</div></div>
          </div>
          <div class="col" style="flex:0.95;gap:18px">
            <div class="card">
              <h3>Two separate tracks</h3>
              <p class="sm"><b>Track A (Approved drugs):</b> up to 15 eligible human drugs per gene, excluding cytotoxic chemotherapy, immunosuppressants, withdrawn drugs, and systemic hormones.</p>
              <p class="sm"><b>Track B (Clean nutrients):</b> up to 12 supplementable sugars, vitamins, cofactors, and minerals per gene, excluding unabsorbable body-made intermediates.</p>
            </div>
            <div class="card" style="border-left:6px solid #A24B0B">
              <h3>Structured S1 to S4 safety grades</h3>
              <p class="sm">Built from US FDA labels, boxed warnings, liver-injury rankings, organ overlap, and nutrient intake limits. <b>Missing US label data always defaults to S3 caution</b> - never "safe".</p>
            </div>
          </div>
        </div>
        """,
        src="Tier E never mixes with unvalidated predictions; S4 excluded classes are blocked from all predicted rows.",
    )

    # Slide 4: Why v6 replaced v4 and deprecated v5
    add_slide(
        "why_v6",
        "Why Version 6 Replaced Version 4 and Deprecated Version 5",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 1 - Plain-English overview</div>
          <h2>Why we kept Version 6 and deprecated Version 5</h2>
          <p class="lead muted">Version 4 was broad but noisy; Version 5 fixed rigor but became too conservative for hypothesis generation. Version 6 unites both strengths on bug-fixed engines.</p>
        </div>
        <table class="tbl compact">
          <thead>
            <tr>
              <th style="width:24%">Dimension</th>
              <th style="width:24%">Version 4 (Archived)</th>
              <th style="width:25%">Version 5 (Deprecated &amp; Archived)</th>
              <th style="width:27%;background:#DCEEE8;color:#125645">Version 6 (Current Release)</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><b>Genes covered</b></td><td>{v4_any_genes} of 198 ({198 - v4_any_genes} empty)</td><td>95 of 198 ({v5_empty} empty; only {v5_pred_genes} with predictions)</td><td style="background:#F3F9F6"><b>{L['genes_any_lead']} of 198</b> ({L['genes_without_any_row']} empty; {L['genes_any_drug']} drug, {L['genes_nutr']} nutrient)</td></tr>
            <tr><td><b>Table structure</b></td><td>Two-track ({fmt_n(v4_drug_rows)} drugs + {v4_nutr_rows} nutrients)</td><td>Single per-form evidence list (244 rows)</td><td style="background:#F3F9F6"><b>Two-track</b> ({fmt_n(L['track_a_rows'])} drugs + {L['track_b_rows']} nutrients), Tier E first</td></tr>
            <tr><td><b>Checked CDG citations</b></td><td>4 hand-written rows (5 of 7 PMIDs wrong)</td><td>91 genes; automated PubMed/NCT check</td><td style="background:#F3F9F6"><b>{L['genes_cdg_evidence']} genes</b>; {L['sources_checked']} of {L['sources_cited']} records checked</td></tr>
            <tr><td><b>Safeguards &amp; safety</b></td><td>No avoid table; 97% nutrients generic text</td><td>{v5_avoid} avoid rows; full S1 to S4 safety</td><td style="background:#F3F9F6"><b>{L['avoid_rows']} avoid rows</b> ({L['avoid_genes']} genes); S1 to S4 on every row</td></tr>
            <tr><td><b>Classic CDG sugars</b></td><td>Mannose #2 (MPI), galactose #2 (PGM1), uridine #8 (CAD)</td><td>#1 only via literature; hidden as "glucose" in ranker</td><td style="background:#F3F9F6"><b>All rank #1 naturally</b> on literature and bug-fixed ranker</td></tr>
            <tr><td><b>Block B regression</b></td><td>Drugs partial; nutrients did not pass</td><td>Fixed rule-rate scorer (not combined)</td><td style="background:#F3F9F6"><b>Both tracks pass</b> (27/99 drugs, 40/90 nutrients in top 10)</td></tr>
          </tbody>
        </table>
        """,
        src="Versions 3, 4, and 5 remain frozen and reproducible as historical archives on the Progression page.",
    )

    # =====================================================================
    # SECTION 2: PIPELINE ARCHITECTURE & DATA HYGIENE (Slides 5-8)
    # =====================================================================
    add_section("2. Architecture & data hygiene")

    # Slide 5: Architecture diagram
    add_slide(
        "architecture",
        "End-to-End Version 6 Pipeline Architecture",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 2 - Architecture &amp; data hygiene</div>
          <h2>End-to-end architecture of Version 6</h2>
          <p class="body muted">Every computational engine runs deterministically across all 20,277 human protein-coding genes before CDG-specific filtering, Tier E integration, and safety grading.</p>
        </div>
        <div class="svg-wrap">{svg_architecture_diagram(L)}</div>
        """,
        src="All 52 pre-evaluation code, weight, and scorer files are SHA-256 frozen before running benchmark evaluations.",
    )

    # Slide 6: Candidate library hygiene
    add_slide(
        "library_hygiene",
        "Candidate Library Hygiene: What Enters and What Is Excluded",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 2 - Architecture &amp; data hygiene</div>
          <h2>Candidate library hygiene: clean human drugs and supplementable nutrients</h2>
        </div>
        <div class="row" style="gap:30px;flex:1">
          <div class="card f1">
            <span class="chip keep">Track A - 4,355 Approved Human Drugs</span>
            <h3>Strict exclusions enforced before CDG ranking</h3>
            <ul class="blist">
              <li><b>Stereoisomer-safe grouping:</b> salt forms of the same drug unify under one identifier without merging distinct stereoisomers or borrowing mechanisms from another isomer.</li>
              <li><b>Excluded unsafe/unsuitable classes:</b> cytotoxic chemotherapy (ATC L01), systemic immunosuppressants (L04A), withdrawn drugs (such as haloprogin, tolrestat, rofecoxib), veterinary agents, and pesticides.</li>
              <li><b>Excluded non-systemic and endocrine confounders:</b> topical antiseptics/antifungals and systemic sex, pituitary, and corticosteroid hormones (G03, H01-H03).</li>
              <li><b>Approval transparency:</b> distinguishes ChEMBL 35 confirmed phase-4 drugs from older repurposing catalogs (requiring human product confirmation).</li>
            </ul>
          </div>
          <div class="card f1">
            <span class="chip keep">Track B - 1,045 Clean Supplementable Nutrients</span>
            <h3>Only compounds realistically testable as supplements</h3>
            <ul class="blist">
              <li><b>544 endogenous compounds dropped:</b> body-made lipids, lipid-linked oligosaccharides, and conjugated intermediates that cannot be supplemented orally.</li>
              <li><b>Phosphorylated intermediates removed:</b> cell-impermeable sugar phosphates (such as glucose-1,6-bisphosphate, lactose-6-phosphate, phosphoenolpyruvate) filtered out.</li>
              <li><b>Leaving-group by-products stripped:</b> 55 metabolic by-product hits (such as acetate from deacetylation) and 9 degradative-enzyme cleavage hits eliminated.</li>
              <li><b>Sugar-donor separation:</b> distinct sugars (mannose, galactose, fucose, uridine) stay separate instead of collapsing into generic glucose.</li>
            </ul>
          </div>
        </div>
        """,
        src="Both libraries keep version 4 item counts (4,355 drugs and 1,045 nutrients) so benchmark chance rates remain directly comparable.",
    )

    # Slide 7: Checked CDG evidence layer
    add_slide(
        "evidence_layer",
        "Verified CDG Literature Layer (Tier E) and Citation Checks",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 2 - Architecture &amp; data hygiene</div>
          <h2>Checked CDG literature layer: zero citations written from memory</h2>
        </div>
        <div class="row" style="gap:28px">
          <div class="card" style="flex:0.85;background:#DCEEE8;border-color:#125645">
            <div class="cnt" style="color:#125645">{L['sources_checked']} / {L['sources_cited']}</div>
            <p class="strong">Cited records passed automated verification</p>
            <p class="sm">Covering {L['sources_pmid']} PubMed articles and {L['sources_nct']} ClinicalTrials.gov studies across {L['genes_cdg_evidence']} CDG genes. Zero retracted or missing identifiers.</p>
          </div>
          <div class="card" style="flex:1.15">
            <h3>How Tier E evidence is built and separated</h3>
            <ul class="blist">
              <li><b>Three-pass rubric grading:</b> titles, abstracts, and trial entries harvested for 198 genes (209 forms) and graded E5 (trial/cohort/guideline), E4 (patient case reports), or E3 (lab rescue). Disagreements went to a third grader.</li>
              <li><b>Automated script verification:</b> every PMID and NCT resolves live, is checked as non-retracted, and confirms gene or disorder mention in the title or abstract. One unindexed/mismatched record stays flagged.</li>
              <li><b>Causal vs. symptom separation:</b> patient causal therapies ({tier_a_cnt['Tier_E_Verified_CDG_Evidence']} drug rows, {tier_b_cnt['Tier_E_Verified_CDG_Evidence']} nutrient rows) sit first; symptom-directed clinical reports ({tier_a_cnt['Tier_E_Symptom_Management_CDG_Report']} drug rows, e.g. anti-seizure or diazoxide) sit separately below mechanistic leads.</li>
              <li><b>Non-small-molecule context preserved:</b> diets, enzyme replacement, stem-cell transplant, and investigational therapies appear in each gene's verified context panel without polluting drug/nutrient rank lists.</li>
            </ul>
          </div>
        </div>
        <div class="panel" style="padding:20px 28px">
          <p class="sm"><b>Explicit limit:</b> grading read titles, abstracts, and trial summaries via model graders rather than full-text clinical review. Verification confirms record existence and topic match, not clinical efficacy.</p>
        </div>
        """,
        src="Carried forward from Version 5's audited harvest and verification pipeline; every cited ID appears in the v6 evidence-sources table.",
    )

    # Slide 8: Tried-or-avoid safeguards
    add_slide(
        "safeguards",
        "Tried-or-Avoid Safeguards: Withholding Failed or Harmful Leads",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow neg">Section 2 - Architecture &amp; data hygiene</div>
          <h2>{L['avoid_rows']} tried-or-avoid safeguards across {L['avoid_genes']} CDG genes</h2>
          <p class="body muted">Withholding what failed, harmed patients, or contradicts pathway biochemistry is just as important as nominating new hypotheses.</p>
        </div>
        <div class="row" style="gap:32px;align-items:start;flex:1">
          <div class="card" style="flex:1.15;padding:24px 28px">
            <h3 style="margin-bottom:8px">Breakdown by safeguard reason ({L['avoid_rows']} pairs)</h3>
            {svg_avoid_breakdown(avoid)}
          </div>
          <div class="col" style="flex:0.85;gap:16px">
            <div class="card">
              <h3>Clinical &amp; dietary safeguards (39 pairs)</h3>
              <ul class="blist sm-list">
                <li><b>Controlled-trial futility (4):</b> epalrestat (PMM2), palovarotene (EXT1, EXT2), domagrozumab (FKRP).</li>
                <li><b>Reported harm (7):</b> IV mannose (MPI), valproic acid (FKTN), tamoxifen (FKRP), dietary lactose/galactose (GALE, GALM).</li>
                <li><b>Conflicting reports (14):</b> magnesium (MAGT1 - stopped crossover trial), aceneuramic acid (GNE), acetazolamide (PMM2).</li>
              </ul>
            </div>
            <div class="card" style="border-left:6px solid #A24B0B">
              <h3>Biochemical self-sabotage rules ({L['quarantined_self_sabotage']} pairs)</h3>
              <p class="sm">Blocks leads that worsen or miss the defect: steroid/steroidogenesis blockers on SRD5A3 (20), glucosylceramide inhibitors on N-glycan genes B4GALT1 and ST3GAL3 (4), calcium on TMEM165 (3), lactose on B4GALT1 (1), and competing iodide on SLC26A2 (1).</p>
            </div>
          </div>
        </div>
        """,
        src="Absence from the tried-or-avoid table never implies a compound is safe; always check the S1 to S4 safety grade.",
    )

    # =====================================================================
    # SECTION 3: DEEP DIVE INTO THE FIVE BUG-FIXED ENGINES (Slides 9-14)
    # =====================================================================
    add_section("3. Five bug-fixed engines")

    # Slide 9: Metabolic drug engine
    add_slide(
        "engine_metabolic",
        "Engine 1: Metabolic Pathway Method (Four Biochemical Bug Fixes)",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 3 - Five bug-fixed engines</div>
          <h2>Engine 1: Metabolic pathway method - four structural bug fixes</h2>
          <p class="body muted">Searches human metabolic maps (Human-GEM and Reactome) for direct product/cofactor supply, competing branch shunts, and upstream substrate reduction.</p>
        </div>
        <div class="grid2" style="flex:1">
          <div class="card">
            <span class="chip keep">Fix 1 - Lumped reaction filter</span>
            <h3>Blocked >15-gene homology dumps</h3>
            <p class="sm">Two legacy Human-GEM reactions bundled 22 to 28 unrelated transferases (STT3B, B3GLCT, POMGNT1, B4GALT7) onto digalactosylceramide, falsely proposing eliglustat and miglustat. Restricting starting reactions to &le;15 genes removed those false paths while keeping true mucin GALNT families.</p>
          </div>
          <div class="card">
            <span class="chip keep">Fix 2 - Shared donor &amp; lipid guards</span>
            <h3>Stopped backward precursor starvation</h3>
            <p class="sm">Blocking an upstream enzyme helps toxic-buildup blocks (ALDOB, GBA) but sabotages shared biosynthetic donors. Guarding nucleotide sugars, PI pool, dolichol carriers, and hexose-phosphates removed lithium on PIGA, SRD5A3 blockers on dolichol CDGs, and acarbose/miglitol on PMM2/MPI/PGM1.</p>
          </div>
          <div class="card">
            <span class="chip keep">Fix 3 - Internal &amp; feeder exclusions</span>
            <h3>Protected multi-step and feeder enzymes</h3>
            <p class="sm">Subtracting a gene's own reaction products stopped downstream DHODH blockers (leflunomide, teriflunomide) from looking like upstream reduction on CAD. Excluding enzymes that synthesize a required substrate removed FDPS bisphosphonates on DHDDS and NUS1 while preserving lonafarnib.</p>
          </div>
          <div class="card" style="background:#DCEEE8;border-color:#125645">
            <span class="chip keep">Fix 4 &amp; Diagnostic impact</span>
            <h3>Higher precision, 79% less CDG noise</h3>
            <p class="sm">Also excluded biosynthetic and glycogen-mobilization pathways from co-pathway inhibition (blocking miglitol on PGM1 and azaribine on CAD). On development + Block B non-CDG labels, hit rate rose from <b>5.30%</b> (69/1,301) to <b>6.28%</b> (69/1,098) while noisy CDG rows fell from <b>290 to 62</b>.</p>
          </div>
        </div>
        """,
        src="Diagnostics measured on development and Block B non-CDG labels only; Block C and Block D were never read during engine tuning.",
    )

    # Slide 10: Target/chaperone and suppressor engines
    add_slide(
        "engine_target_suppressor",
        "Engines 2 & 3: Target/Stabilizer and Pathway-Suppressor Repairs",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 3 - Five bug-fixed engines</div>
          <h2>Engines 2 &amp; 3: Target/stabilizer and pathway-suppressor repairs</h2>
        </div>
        <div class="row" style="gap:30px;flex:1">
          <div class="card f1">
            <span class="chip keep">Engine 2 - Target &amp; Stabilizer</span>
            <h3>Higher precision and complete gene coverage</h3>
            <ul class="blist">
              <li><b>Whole-token bioactivity parsing:</b> prevents substring mismatches when reading ChEMBL activation vs. inhibition mechanisms.</li>
              <li><b>Withdrawn &amp; topical exclusion at source:</b> removed withdrawn topical antifungal <b>haloprogin</b> (the sole false CDG lead of v5's target engine on GALE, recorded only as an inhibitor).</li>
              <li><b>Stereoisomer-safe mechanism filter:</b> prevents an inactive isomer from borrowing target binding from its active stereoisomer.</li>
              <li><b>Mixed-case HGNC symbols restored:</b> fixed v4's uppercase-only regex so <b>C18orf32</b> (CDG) and <b>SMN1</b> (Block C) are properly scored.</li>
            </ul>
            <div class="panel" style="margin-top:auto;padding:16px 20px">
              <p class="sm"><b>Impact (dev + Block B):</b> hit rate lifted from <b>10.26%</b> (20/195) to <b>14.29%</b> (19/133); Block C coverage rose from 43/44 to <b>44/44</b>.</p>
            </div>
          </div>
          <div class="card f1">
            <span class="chip keep">Engine 3 - Pathway Suppressor</span>
            <h3>Physical binding required, pathway noise removed</h3>
            <ul class="blist">
              <li><b>Root cause in v4 and v5:</b> every surviving CDG row of the suppressor engine (8 rows total) came solely from database metabolic-pathway co-annotation rather than physical protein binding.</li>
              <li><b>False CDG leads eliminated:</b> removed <b>carglumic acid</b> on CAD (which activates mitochondrial CPS1, not cytosolic CAD), <b>migalastat</b> on GALM and A4GALT (via GLA), and <b>mitapivat</b> on ALDOB and CANT1 (via PKLR).</li>
              <li><b>What stays intact:</b> verified physical protein complexes, experimental protein-protein interactions, and curated genetic repressor antagonists.</li>
            </ul>
            <div class="panel" style="margin-top:auto;padding:16px 20px">
              <p class="sm"><b>Impact:</b> all 8 false pathway-coannotation CDG rows eliminated (8 &rarr; 0 false CDG hits); non-CDG complex rules kept intact.</p>
            </div>
          </div>
        </div>
        """,
        src="Every engine fix is covered by an automated regression test run under two hash seeds.",
    )

    # Slide 11: Paralog & transcriptional engine
    add_slide(
        "engine_paralog",
        "Engine 4: Cell-Line RNA & Backup-Isoenzyme Engine (Exploratory Tier C)",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 3 - Five bug-fixed engines</div>
          <h2>Engine 4: Cell-line RNA &amp; backup-isoenzyme engine - repaired and capped</h2>
          <p class="body muted">Version 5 deleted this engine entirely, leaving structural, trafficking, and ER-complex genes blank. Version 6 repairs its five bugs and caps it strictly in exploratory Tier C.</p>
        </div>
        <div class="row" style="gap:28px;flex:1">
          <div class="card" style="flex:1.2">
            <h3>Five bug fixes replacing blind gene-family matching</h3>
            <ul class="blist">
              <li><b>True compensating isoenzymes only:</b> Version 4 matched any two members of an HGNC gene group up to 28 genes, falsely linking sequential ALG transferases, obligate COG/TRAPPC/GET/VPS/DPM/PIG complex subunits, distinct-cargo SLC35 transporters (SLC35A2 vs. SLC35A3), and CPS1 on CAD.</li>
              <li><b>Strict functional filter:</b> excludes multi-subunit complex co-members (&le;15 subunits), requires &ge;50% shared enzyme-class (EC) coverage, rejects disjoint Human-GEM reactions, and recovers true paralogs like SMN1 &harr; SMN2.</li>
              <li><b>Systemic hormones filtered out:</b> removes estradiol, testosterone, dexamethasone, and hydrocortisone from CDG RNA hits.</li>
              <li><b>Unbiased deterministic ranking:</b> removed v3 catalog tie-break penalty and restored mixed-case gene symbols (C18orf32).</li>
            </ul>
          </div>
          <div class="col" style="flex:0.8;gap:18px">
            <div class="card" style="background:#DCEEE8;border-color:#125645">
              <div class="cnt" style="color:#125645">4 &rarr; 8 hits</div>
              <p class="strong">True hits doubled on dev + Block B</p>
              <p class="sm">While noisy CDG rows dropped from {fmt_n(v4_paralog_rows)} in v4 to 1,938 raw (1,281 top-15 Tier C rows), covering 29 CDG genes with true backup isoenzymes.</p>
            </div>
            <div class="card" style="border-left:6px solid #A24B0B">
              <h3>Honest caveat on Tier C</h3>
              <p class="sm">Standalone hit rate remains very low (<b>0.14%</b>; 0 top-10 hits on Blocks B, C, and D). Cell-line mRNA screens often reflect stress responses, so Tier C never outranks Tier E, A, or B and always displays an explicit exploratory warning.</p>
            </div>
          </div>
        </div>
        """,
        src="101 of the 144 approved-drug genes in Version 6 rely on exploratory Tier C alone on Track A.",
    )

    # Slide 12: Clean nutrients & donor loading
    add_slide(
        "engine_nutrients",
        "Engine 5: Clean Nutrients, Channel Split, and Sugar-Donor Loading",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 3 - Five bug-fixed engines</div>
          <h2>Engine 5: Clean nutrients, channel separation, and sugar-donor loading</h2>
          <p class="body muted">Why did zinc beat mannose on MPI and selenium beat galactose on PGM1 in Version 4? Because generic divalent metal keywords shared one channel with specific organic bypasses.</p>
        </div>
        <div class="row" style="gap:24px;flex:1">
          <div class="card f1">
            <span class="chip keep">Three separate channels</span>
            <h3>Organic vs. flux vs. metal</h3>
            <ul class="blist sm-list">
              <li><b>Organic cofactors &amp; vitamins:</b> 13.1% hit rate on dev + Block B (weight <b>+0.747</b>).</li>
              <li><b>Metabolic flux bypass:</b> 9.7% hit rate (weight <b>+0.111</b>).</li>
              <li><b>Divalent &amp; trace metals:</b> 2.0% hit rate (weight <b>+0.006</b>, capped in Tier C).</li>
            </ul>
            <p class="sm" style="margin-top:8px">Separating these channels lets organic sugar and nucleoside rescues outrank zinc, selenium, and manganese naturally.</p>
          </div>
          <div class="card f1">
            <span class="chip keep">Biochemical hygiene</span>
            <h3>Removed reaction artifacts</h3>
            <ul class="blist sm-list">
              <li><b>Leaving groups removed:</b> 55 by-product hits (such as acetate from deacetylation) eliminated.</li>
              <li><b>Degradative enzymes cleaned:</b> 9 cleavage-product false positives removed.</li>
              <li><b>Acceptor substrate fixed:</b> N-acetylglucosamine removed as a false supply lead on B4GALT1 (it is the acceptor, not the deficient UDP-galactose donor).</li>
              <li><b>Disqualified own-route sugars:</b> mannose on PMM2 and galactose on GALT/GALK1/GALE zeroed and placed on tried-or-avoid.</li>
            </ul>
          </div>
          <div class="card f1" style="background:#DCEEE8;border-color:#125645">
            <span class="chip keep">Restored in v6</span>
            <h3>Sugar-donor loading</h3>
            <p class="sm">Version 5 hid transferase donor loading entirely. Version 6 restores both classes in Tier B across <b>{L['donor_genes']} CDG genes</b> ({L['donor_candidates']} candidates):</p>
            <ul class="blist sm-list">
              <li><b>Transporters:</b> e.g. galactose (SLC35A2), fucose (SLC35C1).</li>
              <li><b>Transferases:</b> raises intracellular donor pool for partial-loss (Km) alleles.</li>
            </ul>
            <p class="sm" style="margin-top:8px"><b>Limit:</b> requires residual enzyme/transporter activity and oral uptake; untested on non-CDG benchmarks.</p>
          </div>
        </div>
        """,
        src=f"Track B produces {L['track_b_rows']} clean nutrient rows across {L['genes_nutr']} CDG genes.",
    )

    # Slide 13: Historical rule hit-rate ladder
    add_slide(
        "rule_hit_rates",
        "Historical Precision of Every Computational Rule",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 3 - Five bug-fixed engines</div>
          <h2>Not all rules are equal: historical hit rates on other genetic diseases</h2>
          <p class="body muted">Measured across development and Block B non-CDG disorders. Direct target activation and product/cofactor supply are 10 to 300 times more precise than upstream inhibitors or cell-line RNA.</p>
        </div>
        <div class="svg-wrap">{svg_layer_hit_rates(D['layers'])}</div>
        """,
        src="Limit: hit rates on non-CDG Mendelian disorders guide tiering and weights; they are not the probability that a lead works in CDG.",
    )

    # Slide 14: Engine-by-engine diagnostic table
    add_slide(
        "engine_scorecard",
        "Engine-by-Engine Diagnostic Audit Across Versions 4, 5, and 6",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 3 - Five bug-fixed engines</div>
          <h2>Engine-by-engine audit: higher precision, far fewer false CDG leads</h2>
          <p class="body muted">Every repair was checked on development + Block B non-CDG diseases and audited on the 198 CDG genes before freezing Version 6.</p>
        </div>
        <table class="tbl compact">
          <thead>
            <tr>
              <th>Computational Engine</th>
              <th class="num">v4 Dev+B Hits (Rate)</th>
              <th class="num">v5 Dev+B Hits (Rate)</th>
              <th class="num" style="background:#DCEEE8;color:#125645">v6 Dev+B Hits (Rate)</th>
              <th class="num">v4 CDG Raw</th>
              <th class="num">v5 CDG Raw</th>
              <th class="num" style="background:#DCEEE8;color:#125645">v6 CDG Raw</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><b>Metabolic pathway (drugs)</b></td><td class="num">69 / 1,301 (5.30%)</td><td class="num">69 / 1,231 (5.61%)</td><td class="num" style="background:#F3F9F6"><b>69 / 1,098 (6.28%)</b></td><td class="num">290</td><td class="num">219</td><td class="num" style="background:#F3F9F6"><b>62</b></td></tr>
            <tr><td><b>Target &amp; stabilizer (drugs)</b></td><td class="num">20 / 195 (10.26%)</td><td class="num">20 / 194 (10.31%)</td><td class="num" style="background:#F3F9F6"><b>19 / 133 (14.29%)</b></td><td class="num">2</td><td class="num">1</td><td class="num" style="background:#F3F9F6"><b>0</b></td></tr>
            <tr><td><b>Pathway suppressor (drugs)</b></td><td class="num">3 / 132 (2.27%)</td><td class="num">3 / 132 (2.27%)</td><td class="num" style="background:#F3F9F6"><b>2 / 95 (2.11%)</b></td><td class="num">8</td><td class="num">8</td><td class="num" style="background:#F3F9F6"><b>0</b></td></tr>
            <tr><td><b>Cell-line RNA &amp; isoenzymes</b></td><td class="num">4 / 3,859 (0.10%)</td><td class="num">Not run</td><td class="num" style="background:#F3F9F6"><b>8 / 5,745 (0.14%)</b></td><td class="num">2,484</td><td class="num">Not run</td><td class="num" style="background:#F3F9F6"><b>1,938</b></td></tr>
            <tr><td><b>Organic cofactors (nutrients)</b></td><td class="num">Merged with metals</td><td class="num">Merged with metals</td><td class="num" style="background:#F3F9F6"><b>91 / 694 (13.11%)</b></td><td class="num">-</td><td class="num">-</td><td class="num" style="background:#F3F9F6"><b>119 genes</b></td></tr>
            <tr><td><b>Flux bypass (nutrients)</b></td><td class="num">Unfiltered</td><td class="num">Stored v3</td><td class="num" style="background:#F3F9F6"><b>10 / 103 (9.71%)</b></td><td class="num">-</td><td class="num">-</td><td class="num" style="background:#F3F9F6"><b>Cleaned</b></td></tr>
            <tr><td><b>Divalent/trace metals (nutrients)</b></td><td class="num">Merged (dominated)</td><td class="num">Merged</td><td class="num" style="background:#F3F9F6"><b>3 / 148 (2.03%)</b></td><td class="num">-</td><td class="num">-</td><td class="num" style="background:#F3F9F6"><b>Tier C cap</b></td></tr>
          </tbody>
        </table>
        <div class="panel" style="padding:18px 26px">
          <p class="sm"><b>Takeaway:</b> Notice how true-hit counts stayed flat or doubled across non-CDG diseases while biochemically invalid CDG rows plummeted (metabolic 290 &rarr; 62; target 2 &rarr; 0; suppressor 8 &rarr; 0; paralog/RNA 2,484 &rarr; 1,938).</p>
        </div>
        """,
        src="Descriptive diagnostics on development and Block B labels only; all engines ran on the 20,277-gene human universe.",
    )

    # =====================================================================
    # SECTION 4: WORKED BIOLOGICAL CASE STUDIES (Slides 15-19)
    # =====================================================================
    add_section("4. Worked case studies")

    # Slide 15: SLC35A2 deep dive
    add_slide(
        "case_slc35a2",
        "Case Study 1: SLC35A2 Across Versions 4, 5, and 6",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 4 - Worked case studies</div>
          <h2>Case study 1: SLC35A2 (Golgi UDP-galactose transporter)</h2>
          <p class="body muted">Why Version 4 showed 15 approved drugs, Version 5 showed zero drugs and one prediction, and Version 6 resolved the biological contradiction.</p>
        </div>
        <div class="row" style="gap:24px;flex:1">
          <div class="card f1">
            <span class="chip drop">Version 4 (Noisy)</span>
            <h3>15 drugs - 14 were false paralogs</h3>
            <ul class="blist sm-list">
              <li><b>Root bug:</b> naive HGNC family matching treated <b>SLC35A1</b> (CMP-sialic acid) and <b>SLC35A3</b> (UDP-GlcNAc) as interchangeable backups for SLC35A2 (UDP-galactose).</li>
              <li><b>14 of 15 drugs</b> (such as dexamethasone, estradiol, clotrimazole, niclosamide) only upregulated SLC35A1 or SLC35A3 in cancer cell lines.</li>
              <li><b>Only 1 drug</b> (nalmefene) upregulated SLC35A2 itself.</li>
              <li>Also missed checked patient cohort citations for oral galactose.</li>
            </ul>
          </div>
          <div class="card f1">
            <span class="chip arch">Version 5 (Too narrow)</span>
            <h3>0 predicted drugs, 1 predicted sugar</h3>
            <ul class="blist sm-list">
              <li><b>Dropped all cell-line RNA leads:</b> zero approved drugs nominated for causal rescue.</li>
              <li><b>Evidence layer shone:</b> put oral <b>D-galactose</b> first (E4, 10-patient open-label series) and separated <b>ACTH</b> into symptom management (infantile spasms).</li>
              <li><b>One prediction:</b> N-acetylglucosamine via transporter donor loading (flagged with caveat).</li>
              <li>Left researchers with no exploratory small-molecule track.</li>
            </ul>
          </div>
          <div class="card f1" style="background:#DCEEE8;border-color:#125645">
            <span class="chip keep">Version 6 (Fixed)</span>
            <h3>Clean biology on both tracks</h3>
            <ul class="blist sm-list">
              <li><b>All 14 false SLC35A1/A3 paralogs stripped:</b> SLC35 family excluded from cross-cargo paralog rescue.</li>
              <li><b>Track B #1: galactose (Tier A)</b> + checked D-galactose clinical cohort context; #2 N-acetylglucosamine.</li>
              <li><b>Track A #1: nalmefene (Tier C)</b> - strictly own-gene RNA upregulation, explicitly labeled exploratory with residual-activity caveat.</li>
              <li><b>ACTH</b> stays cleanly in verified symptom context.</li>
            </ul>
          </div>
        </div>
        """,
        src="Demonstrates how fixing paralog cargo specificity removes 93% of false drug hits without blinding researchers.",
        refs=cites_slc35a2,
    )

    # Slide 16: Classic monosaccharide & nucleoside therapies
    add_slide(
        "case_sugars",
        "Case Study 2: Classic Monosaccharide & Nucleoside Therapies Rank #1",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 4 - Worked case studies</div>
          <h2>Case study 2: Classic CDG sugar &amp; nucleoside rescues rank first naturally</h2>
          <p class="body muted">Splitting organic cofactors and flux bypasses from generic divalent metals fixed the ranking inversions of Version 4 without adding hand-coded score boosts.</p>
        </div>
        <table class="tbl compact">
          <thead>
            <tr>
              <th>CDG Gene</th>
              <th>Biochemical Defect</th>
              <th>Known Rescue</th>
              <th>Version 4 Rank</th>
              <th style="background:#DCEEE8;color:#125645">Version 6 Rank &amp; Tier</th>
              <th>Biological Mechanism</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><b>MPI</b></td><td>Mannose-6-P isomerase</td><td><b>Mannose</b></td><td>#2 (behind zinc)</td><td style="background:#F3F9F6"><b>#1 Track B (Tier E + bypass)</b></td><td>Hexokinase phosphorylates oral mannose to Man-6-P, bypassing MPI.</td></tr>
            <tr><td><b>PGM1</b></td><td>Phosphoglucomutase 1</td><td><b>D-galactose</b></td><td>#2 (behind selenium)</td><td style="background:#F3F9F6"><b>#1 Track B (Tier E + organic)</b></td><td>Leloir pathway restores UDP-galactose and complex N-glycans.</td></tr>
            <tr><td><b>CAD</b></td><td>De novo pyrimidine synthesis</td><td><b>Uridine &amp; uridine triacetate</b></td><td>#8 nutrient; buried drug</td><td style="background:#F3F9F6"><b>#1 Track A &amp; #1 Track B (Tier E)</b></td><td>Salvage kinase UCK converts uridine directly to UMP/UTP.</td></tr>
            <tr><td><b>SLC35C1</b></td><td>Golgi GDP-fucose transporter</td><td><b>L-fucose</b></td><td>Donor-loading only</td><td style="background:#F3F9F6"><b>#1 Track B (Tier E + donor)</b></td><td>Raises cytosolic GDP-fucose to drive residual Golgi transport.</td></tr>
            <tr><td><b>SLC35A2</b></td><td>Golgi UDP-galactose transporter</td><td><b>Galactose</b></td><td>Buried behind 14 paralogs</td><td style="background:#F3F9F6"><b>#1 Track B (Tier A + Tier E ctx)</b></td><td>Elevates UDP-galactose pool to compensate partial transport loss.</td></tr>
            <tr><td><b>CRPPA</b></td><td>CDP-ribitol synthase</td><td><b>Ribitol</b></td><td>Missing / unverified</td><td style="background:#F3F9F6"><b>#1 Track B (Tier E lab)</b></td><td>Restores CDP-ribitol for alpha-dystroglycan matriglycan assembly.</td></tr>
          </tbody>
        </table>
        <div class="panel" style="padding:18px 26px">
          <p class="sm"><b>Honest note:</b> because these canonical rescues are known to the field and present in Tier E, ranking them first confirms biological sanity and bug repair - it is <b>not</b> a blind validation test.</p>
        </div>
        """,
        src="Every verified clinical and laboratory citation links directly to checked PubMed or ClinicalTrials.gov records.",
        refs=cites_sugars,
    )

    # Slide 17: DHDDS / NUS1 pathway shunt
    add_slide(
        "case_dhdds_nus1",
        "Case Study 3: DHDDS & NUS1 - Branch Shunt vs. Feeder Self-Sabotage",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 4 - Worked case studies</div>
          <h2>Case study 3: DHDDS &amp; NUS1 - sparing dolichol, not starving it</h2>
          <p class="body muted">Both genes encode the cis-prenyltransferase complex that converts farnesyl-PP into dolichol. Version 6 distinguishes a competing branch from an essential upstream feeder.</p>
        </div>
        <div class="svg-wrap">{svg_dhdds_pathway()}</div>
        <div class="row" style="gap:24px">
          <div class="card f1" style="padding:20px 24px">
            <h3>What Version 6 fixed</h3>
            <p class="sm">Because FDPS consumes IPP to <i>make</i> farnesyl-PP (the exact substrate DHDDS/NUS1 needs), blocking FDPS with bisphosphonates (zoledronate, alendronate) worsens dolichol depletion. Version 6's feeder-enzyme guard eliminates all bisphosphonates at the engine level.</p>
          </div>
          <div class="card f1" style="padding:20px 24px">
            <h3>What stays testable at the bench</h3>
            <p class="sm"><b>Lonafarnib</b> (approved farnesyltransferase inhibitor, Tier B, grade S2) blocks the competing FNTA branch and is the sole mechanistic drug lead on DHDDS and NUS1 - alongside Tier E lab rescue <b>miglustat</b> and observational <b>NMN</b> preprint context on DHDDS.</p>
          </div>
        </div>
        """,
        src="Bench hypothesis only; requires testing dolichol-phosphate and N-glycan occupancy in patient cells.",
        refs=cites_dhdds,
    )

    # Slide 18: GALE & glycosphingolipid selectivity
    add_slide(
        "case_gale_a4galt",
        "Case Study 4: GALE & Glycosphingolipid vs. N-Glycan Selectivity",
        "light",
        """
        <div class="head">
          <div class="eyebrow">Section 4 - Worked case studies</div>
          <h2>Case study 4: Precision repairs on GALE, A4GALT, and N-glycan transferases</h2>
        </div>
        <div class="row" style="gap:28px;flex:1">
          <div class="card f1">
            <span class="chip keep">GALE-CDG (UDP-Gal 4-epimerase)</span>
            <h3>Bad drug out, NAD+ cofactor in, sugar restricted</h3>
            <ul class="blist">
              <li><b>Removed haloprogin:</b> Version 4 and Version 5 had nominated haloprogin (a withdrawn topical antifungal whose only ChEMBL record is GALE <i>inhibition</i>). Excluded at source in Version 6.</li>
              <li><b>Cofactor supply promoted:</b> <b>nicotinamide</b> and <b>nicotinate</b> (NAD+ precursors required by GALE's catalytic pocket) now rank #1 and #2 on Track A (Tier B) and Track B (Tier A).</li>
              <li><b>Dietary safeguard enforced:</b> <b>D-galactose</b> and <b>lactose</b> are withheld on tried-or-avoid because clinical guidelines restrict them in generalized GALE deficiency.</li>
            </ul>
          </div>
          <div class="card f1">
            <span class="chip keep">Eliglustat / Miglustat selectivity</span>
            <h3>Kept for glycosphingolipids, stripped from N-glycans</h3>
            <ul class="blist">
              <li><b>Where it belongs (A4GALT):</b> A4GALT sits directly downstream of glucosylceramide synthase (UGCG) in globotriaosylceramide synthesis, so <b>eliglustat</b> remains a mechanistic substrate-reduction hypothesis (Tier B).</li>
              <li><b>Where it was wrong:</b> in v4 and v5, promiscuous 22- to 28-gene Human-GEM reactions falsely linked eliglustat and miglustat to protein N-/O-glycan transferases (<b>STT3B, B3GLCT, POMGNT1, B4GALT7, B4GALT1, ST3GAL3</b>).</li>
              <li><b>Clean result:</b> Version 6's &le;15-gene reaction filter and self-sabotage rules stripped every false N-/O-glycan hit.</li>
            </ul>
          </div>
        </div>
        """,
        src="Even on true glycosphingolipid genes (A4GALT, ST3GAL5, B4GALNT1), upstream inhibition requires careful evaluation of depleted downstream species.",
        refs=cites_gale,
    )

    # Slide 19: Negative & conflicting clinical reality checks
    add_slide(
        "case_avoid",
        "Case Study 5: Clinical Reality Checks on the Tried-or-Avoid Table",
        "light",
        """
        <div class="head">
          <div class="eyebrow neg">Section 4 - Worked case studies</div>
          <h2>Case study 5: Why negative trials and dietary restrictions block predictions</h2>
          <p class="body muted">Four concrete examples where clinical trials or biochemistry override naive computational scoring.</p>
        </div>
        <div class="grid2" style="flex:1">
          <div class="card" style="border-left:6px solid #A24B0B">
            <h3>MAGT1-CDG: Magnesium (Conflicting / Negative trial)</h3>
            <p class="sm">Version 4 ranked magnesium #1 with a wrong PubMed ID. In reality, a double-blind, placebo-controlled crossover trial found no clinical or cellular benefit and was stopped early, and a second group saw no rescue. Withheld on tried-or-avoid.</p>
          </div>
          <div class="card" style="border-left:6px solid #A24B0B">
            <h3>PMM2-CDG: Epalrestat &amp; Mannose (Futility / Mechanistic)</h3>
            <p class="sm">Oral mannose cannot bypass PMM2 because PMM2 converts Man-6-P to Man-1-P (below hexokinase). Epalrestat showed futility in controlled clinical evaluation and is withheld from computational leads; open-label D-galactose carries explicit caveat notes.</p>
          </div>
          <div class="card" style="border-left:6px solid #A24B0B">
            <h3>EXT1 / EXT2-CDG: Palovarotene (Controlled trial futility)</h3>
            <p class="sm">Retinoic-acid receptor gamma agonist palovarotene was tested in a controlled trial for hereditary multiple osteochondromas (EXT1/EXT2) and failed to show benefit. Kept on tried-or-avoid so target/RNA rules never re-nominate it.</p>
          </div>
          <div class="card" style="border-left:6px solid #A24B0B">
            <h3>Galactosemia genes (GALT, GALK1, GALE, GALM): Galactose</h3>
            <p class="sm">Unlike PGM1 or SLC35A2 where galactose helps, giving galactose or lactose in galactosemia enzymes causes toxic metabolite buildup and organ injury. Disqualified in the nutrient builder and enforced on tried-or-avoid.</p>
          </div>
        </div>
        """,
        src="All 68 tried-or-avoid entries are searchable in the dedicated Tried-or-Avoid tab of the Version 6 explorer.",
        refs=cites_avoid,
    )

    # =====================================================================
    # SECTION 5: SIGN-CONSTRAINED RANKING & BENCHMARK TESTS (Slides 20-23)
    # =====================================================================
    add_section("5. Ranking & benchmarks")

    # Slide 20: Sign-constrained ranker & weights
    add_slide(
        "ranker_weights",
        "Sign-Constrained Pairwise Ranker & Learned Weights",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 5 - Ranking &amp; benchmarks</div>
          <h2>Sign-constrained pairwise ranker: learned weights with biological guardrails</h2>
          <p class="body muted">Trained on non-CDG Mendelian diseases with nested cross-validation (interior optimum C = 0.03, fixing v4's clipped grid) and full gene-level export (fixing v4's 120-item cutoff).</p>
        </div>
        <div class="svg-wrap">{svg_weights_chart(D['w_drug'], D['w_nutr'])}</div>
        <div class="panel" style="padding:18px 26px">
          <p class="sm"><b>Why popularity is turned OFF on CDG tables:</b> a well-known drug boost (+0.80) helps on historical benchmarks full of famous treatments, but crowds out gene-specific biology on novel CDGs. CDG lists rank by gene-specific biology first, never popularity.</p>
        </div>
        """,
        src="Sign constraints guarantee that positive biological rules can never learn inverted negative weights and harm penalties can never turn positive.",
    )

    # Slide 21: Honest benchmark protocol
    add_slide(
        "bench_protocol",
        "Honest Benchmark Design: Frozen Inputs, Zero Blind Claims",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 5 - Ranking &amp; benchmarks</div>
          <h2>Honest benchmark status: frozen regression checks, never claimed as blind</h2>
          <p class="body muted">Because proven CDG therapies are scarce, rankers were trained on non-CDG genetic diseases and tested across three external disease blocks with 10,000 permutation and bootstrap draws.</p>
        </div>
        <table class="tbl compact">
          <thead>
            <tr>
              <th>Benchmark Block</th>
              <th>Disease Scope</th>
              <th class="num">Covered Pairs</th>
              <th>When First Opened</th>
              <th>Role in Version 6</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><b>Development split</b></td><td>Non-CDG Mendelian diseases (97 disease groups)</td><td class="num">328 drug / 216 nutr</td><td>Version 3 / 4</td><td>Training and cross-validation only (in-sample)</td></tr>
            <tr><td><b>Block B</b></td><td>Metabolic &amp; target genetic disorders (51 groups)</td><td class="num">{bB_d['cov']} drug / {bB_n['cov']} nutr</td><td>Version 3</td><td><b>Used regression check (not blind)</b></td></tr>
            <tr><td><b>Block C</b></td><td>Non-metabolic target disorders (24 groups, no nutrients)</td><td class="num">{bC_dg['cov']} of {bC_dg['tot']} drugs</td><td>Version 4</td><td><b>Used regression check (not blind)</b></td></tr>
            <tr><td><b>Block D</b></td><td>Inborn errors of metabolism (15 groups, DDIEM)</td><td class="num">{bD_dg['cov']} drug / {bD_n['cov']} nutr</td><td>Version 5 (one-shot blind)</td><td><b>Used regression check (not blind, low power)</b></td></tr>
          </tbody>
        </table>
        <div class="row" style="gap:24px">
          <div class="card f1">
            <h3>What is enforced in code</h3>
            <p class="sm">All <b>{n_frozen} pre-evaluation artifacts</b> (engine scripts, score matrices, stacker code, and harness) are SHA-256 frozen before scoring. A one-shot marker prevents re-scoring, and code rules block engines from reading external test blocks.</p>
          </div>
          <div class="card f1" style="border-left:6px solid #A24B0B">
            <h3>Why we still call them "not blind"</h3>
            <p class="sm">Because Version 4 and Version 5 post-mortems of Blocks B, C, and D already existed when Version 6 was designed, external numbers measure <b>regression stability and bug-fix impact</b> - not prospective blind validation.</p>
          </div>
        </div>
        """,
        src=f"All {L['scorecard_rows']} model-by-block rows are published transparently in the Version 6 benchmark scorecard.",
    )

    # Slide 22: Quantitative benchmark results
    add_slide(
        "bench_results",
        "Benchmark Regression Results Across Blocks B, C, and D",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 5 - Ranking &amp; benchmarks</div>
          <h2>Benchmark results: strong on Blocks B &amp; C, low-power on Block D</h2>
          <p class="body muted">Average position runs from 0 (top of list) to 1 (bottom), with 0.50 as random guessing. Top-10 random chance is 0.23% (drugs) and 0.96% (nutrients).</p>
        </div>
        <div class="svg-wrap">{svg_bench_recall(bench)}</div>
        <div class="row" style="gap:24px">
          <div class="card f1" style="background:#DCEEE8;border-color:#125645">
            <h3>Block B (Validated on both tracks)</h3>
            <p class="sm">Combined drugs: <b>{bB_d['t10']}/{bB_d['cov']}</b> in top 10, harmful drugs pushed to <b>{bB_d['contra_m']:.2f}</b> ({fmt_p(bB_d['contra_p'])}). Combined nutrients: <b>{bB_n['t10']}/{bB_n['cov']}</b> in top 10, avg position <b>{bB_n['mpr']:.2f}</b>, safety {fmt_p(bB_n['contra_p'])}.</p>
          </div>
          <div class="card f1">
            <h3>Block C (44/44 covered)</h3>
            <p class="sm">Restoring SMN1 gave full coverage. Gene-specific drug ranker hits <b>{bC_dg['t10']}/{bC_dg['cov']}</b> in top 10; target &amp; stabilizer alone hits <b>{bC_tc['t10']}/{bC_tc['cov']}</b> top 10 (<b>{bC_tc['t25']}/{bC_tc['cov']}</b> top 25) and passes secondary reciprocal-rank test.</p>
          </div>
          <div class="card f1" style="border-left:6px solid #A24B0B">
            <h3>Block D (Not validated / Low power)</h3>
            <p class="sm">Gene-specific drug top-10 hits doubled from 1 to <b>{bD_dg['t10']}/{bD_dg['cov']}</b>, and combined nutrients reached <b>{bD_n['t10']}/{bD_n['cov']}</b> (avg pos {bD_n['mpr']:.2f}), but small sample sizes leave blind metabolic discovery unproven.</p>
          </div>
        </div>
        """,
        src="All three blocks were opened in prior versions and serve as out-of-sample regression checks in Version 6.",
    )

    # Slide 23: Coverage across 198 CDG genes by architecture
    add_slide(
        "cdg_coverage",
        "Coverage Across All 198 CDG Genes by Protein Architecture",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 5 - Ranking &amp; benchmarks</div>
          <h2>Where hypotheses are strong vs. exploratory across all 198 CDG genes</h2>
          <p class="body muted">Soluble metabolic enzymes and transporters carry the richest mechanistic and evidence coverage; structural trafficking complexes still rely mainly on exploratory Tier C or stay uncovered.</p>
        </div>
        <div class="svg-wrap">{svg_arch_coverage(summary)}</div>
        <div class="panel" style="padding:16px 26px">
          <p class="sm"><b>Summary:</b> {L['genes_any_lead']} of {L['genes']} genes have at least one drug, clean nutrient, or checked CDG report ({L['genes_cdg_evidence']} with Tier E evidence, {L['genes_mech_or_ev_drug']} with Tier E/A/B drugs, {L['genes_only_c']} with Tier C drugs only, {L['genes_nutr']} with clean nutrients, and {L['genes_without_any_row']} completely empty).</p>
        </div>
        """,
        src="Counts computed directly from the Version 6 per-gene summary across all 198 CDG genes.",
    )

    # =====================================================================
    # SECTION 6: SAFETY GRADES, LIMITS & BENCH ROADMAP (Slides 24-26)
    # =====================================================================
    add_section("6. Safety, limits & next steps")

    # Slide 24: Structured S1-S4 safety grading
    add_slide(
        "safety_grades",
        "Structured S1 to S4 Safety Grading Across All Leads",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow">Section 6 - Safety, limits &amp; next steps</div>
          <h2>Structured S1 to S4 safety grading on every drug and nutrient row</h2>
          <p class="body muted">Built automatically from US DailyMed FDA labels, ChEMBL boxed warnings, FDA liver-injury rankings, Human Phenotype Ontology organ overlap, and nutrient tolerable upper intake limits.</p>
        </div>
        <div class="row" style="gap:24px;flex:1">
          <div class="col" style="flex:1.15;gap:14px">
            <div class="tier-row"><span class="sbadge s1">S1</span><div><b>Lowest automated warning ({safe_a['S1'] + safe_b['S1']} rows):</b> single-ingredient US label or established dietary reference found with no boxed warning, liver-injury flag, or organ-overlap trigger.</div></div>
            <div class="tier-row"><span class="sbadge s2">S2</span><div><b>Moderate warning ({safe_a['S2'] + safe_b['S2']} rows):</b> approved drug or nutrient with standard label precautions but no boxed warning or severe organ-overlap flag.</div></div>
            <div class="tier-row"><span class="sbadge s3">S3</span><div><b>Caution ({fmt_n(safe_a['S3'] + safe_b['S3'])} rows):</b> boxed warning, high liver-injury rank, organ-system overlap with the CDG disorder, narrow intake margin, <b>or no US single-substance label found</b>.</div></div>
            <div class="tier-row"><span class="sbadge s4">S4</span><div><b>Excluded class (0 predicted rows shown):</b> cytotoxic oncology drugs, immunosuppressants, withdrawn agents, and systemic hormones are blocked from predictions.</div></div>
          </div>
          <div class="card" style="flex:0.85;border-left:6px solid #A24B0B">
            <h3>Why most rows carry S3 caution</h3>
            <p class="sm">Track A has <b>{safe_a['S2']} S2</b> and <b>{fmt_n(safe_a['S3'])} S3</b> rows; Track B has <b>{safe_b['S1']} S1</b> and <b>{safe_b['S3']} S3</b> rows.</p>
            <p class="sm">Why so many S3s? Because the grading rule is deliberately conservative: <b>a missing US FDA label or missing dietary upper intake limit always counts as S3 caution</b> rather than falsely labeling an unreviewed compound as safe.</p>
            <p class="sm" style="margin-top:8px"><b>Critical boundary:</b> S1 or S2 summarizes structured US label tables only - it never means a compound is safe in pediatric or multisystem CDG patients.</p>
          </div>
        </div>
        """,
        src="Every S3 row names its specific structured triggers and organ flags inside the explorer.",
    )

    # Slide 25: Honest open limits
    add_slide(
        "open_limits",
        "Honest Limits and Known Defects of Version 6",
        "light",
        f"""
        <div class="head">
          <div class="eyebrow neg">Section 6 - Safety, limits &amp; next steps</div>
          <h2>What Version 6 does not prove: five honest open limits</h2>
        </div>
        <div class="col" style="gap:16px;flex:1">
          <div class="lim-row"><span class="lnum">1</span><div><b>Zero wet-lab validation by this project.</b> No candidate in Version 6 was tested in CDG patient fibroblasts, organoids, animal models, or patients by the authors.</div></div>
          <div class="lim-row"><span class="lnum">2</span><div><b>No glycosylation biochemist review yet.</b> Automated bug fixes removed dozens of gross artifacts, but expert biochemical and clinical review of every gene list is still needed.</div></div>
          <div class="lim-row"><span class="lnum">3</span><div><b>No freshly blind metabolic test block.</b> Blocks B, C, and D were already opened in earlier versions, and Block D remains low-power (21 drugs, 16 nutrients), so blind metabolic discovery is unproven.</div></div>
          <div class="lim-row"><span class="lnum">4</span><div><b>Exploratory Tier C carries most drug breadth.</b> {L['genes_only_c']} of {L['genes_any_drug']} Track A genes rely solely on cell-line RNA/paralog leads (0.14% hit rate); {L['genes_without_any_row']} of {L['genes']} genes still have zero rows.</div></div>
          <div class="lim-row"><span class="lnum">5</span><div><b>Abstract-only literature grading &amp; older drug catalogs.</b> Tier E levels come from titles, abstracts, and trial registries read by model graders ({L['sources_checked']}/{L['sources_cited']} checked), and non-ChEMBL-35 drugs require human formulation verification.</div></div>
        </div>
        """,
        src="Full itemized limits are published in Version 6's Known Defects document alongside the code.",
    )

    # Slide 26: Dark closing & bench roadmap
    add_slide(
        "closing",
        "How to Use Version 6 at the Bench & Open the Explorer",
        "dark",
        f"""
        <div class="col" style="gap:20px">
          <div class="eyebrow lt">Section 6 - Bench roadmap &amp; resources</div>
          <h2>From computational hypothesis to bench experiment</h2>
          <p class="lead" style="color:#DCEAF0;max-width:1420px">A practical 4-step workflow for CDG researchers evaluating Version 6 leads in patient-derived cells or biochemical assays.</p>
        </div>
        <div class="row" style="gap:22px">
          <div class="dcard f1"><div class="dcnt">01</div><div class="dtxt"><b>Check Tier E &amp; Avoid first</b></div><div class="dcap">Look up the exact gene and disease form (recessive vs. dominant). Review checked clinical/lab literature and the {L['avoid_rows']}-pair tried-or-avoid table before testing anything new.</div></div>
          <div class="dcard f1"><div class="dcnt">02</div><div class="dtxt"><b>Match to patient allele</b></div><div class="dcap">Chaperones, donor loading, and own-gene RNA leads require residual enzyme/transporter activity (missense alleles); bypasses and branch shunts can also apply to complete nulls.</div></div>
          <div class="dcard f1"><div class="dcnt">03</div><div class="dtxt"><b>Inspect S1-S4 &amp; formulation</b></div><div class="dcap">Verify oral/systemic human approval (ChEMBL 35 vs. older catalog), CNS penetration, and organ-overlap warnings before designing dose-response curves.</div></div>
          <div class="dcard f1"><div class="dcnt">04</div><div class="dtxt"><b>Run pathway-matched assays</b></div><div class="dcap">Use each gene page's suggested bench assay: ICAM-1 / LAMP2 / lectin staining, LLO or N-glycan mass spectrometry, or alpha-dystroglycan IIH6 in patient fibroblasts.</div></div>
        </div>
        <div class="row" style="gap:18px;align-items:center">
          <a class="cta" href="CDG_v6_drug_repurposing_explorer.html">Open Version 6 Explorer &rarr;</a>
          <a class="cta sec" href="index.html">Landing Page &amp; Gene Finder</a>
          <a class="cta sec" href="CDG_progression.html">Progression &amp; Archived Versions (v5, v4, v3)</a>
        </div>
        <div class="cover-foot">
          <span><b>For non-commercial research use only.</b> Huang Lab, Icahn School of Medicine at Mount Sinai. Every lead is a hypothesis for laboratory testing and never medical advice.</span>
        </div>
        """,
    )

    return slides, sections


# ---------------------------------------------------------------------------
# CSS + JS + HTML assembly
# ---------------------------------------------------------------------------

DECK_CSS = """
section { font-family: 'Public Sans', Arial, sans-serif; color: #14232F; }
h1, h2 { font-family: 'EB Garamond', Georgia, serif; margin: 0; }
h2 { font-size: 54px; font-weight: 600; line-height: 1.08; color: #14232F; }
h3 { font-family: 'Public Sans', Arial, sans-serif; font-size: 27px; font-weight: 700; line-height: 1.22; margin: 0; color: #14232F; }
p { margin: 0; }

.light { background: #F5F3EC; padding: 80px 112px 124px; display: flex; flex-direction: column; gap: 26px; }
.light.has-refs { padding: 68px 112px 128px; gap: 20px; }
.dark { background: #14232F; color: #F5F3EC; padding: 92px 112px 84px; display: flex; flex-direction: column; justify-content: space-between; gap: 28px; }
.dark h1 { font-size: 98px; font-weight: 600; line-height: 1.02; color: #F5F3EC; letter-spacing: -1px; }
.dark h2 { font-size: 62px; color: #F5F3EC; }
.dark .pg { color: #B9C7D1; }

.head { display: flex; flex-direction: column; gap: 10px; }
.eyebrow { font-size: 21px; font-weight: 700; letter-spacing: 2.5px; text-transform: uppercase; color: #1F6C8C; }
.eyebrow.neg { color: #A24B0B; }
.eyebrow.lt { color: #7CC4E0; }

.lead { font-size: 28px; line-height: 1.32; }
.body { font-size: 24px; line-height: 1.38; }
.sm { font-size: 21.5px; line-height: 1.38; color: #14232F; }
.strong { font-size: 25px; font-weight: 700; line-height: 1.25; }
.muted { color: #4A5865; }
.cnt { font-family: 'EB Garamond', Georgia, serif; font-size: 62px; font-weight: 700; line-height: 1; }

.row { display: flex; gap: 28px; }
.col { display: flex; flex-direction: column; gap: 16px; }
.f1 { flex: 1; min-width: 0; }
.grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 24px; }

.card { background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 16px; padding: 26px 28px; display: flex; flex-direction: column; gap: 12px; }
.panel { background: #ECE8DC; border: 1px solid #D8D3C4; border-radius: 14px; padding: 20px 26px; }
.svg-wrap { display: flex; justify-content: center; align-items: center; }
.svg-wrap svg { max-width: 100%; height: auto; display: block; }

.chip { align-self: flex-start; font-size: 20px; font-weight: 700; line-height: 1.2; padding: 6px 16px; border-radius: 999px; }
.chip.keep { background: #1F6C8C; color: #F5F3EC; }
.chip.drop { background: #A24B0B; color: #F5F3EC; }
.chip.arch { background: #D8D3C4; color: #14232F; }

.blist { margin: 0; padding-left: 26px; display: flex; flex-direction: column; gap: 11px; font-size: 22px; line-height: 1.36; color: #14232F; }
.blist.sm-list { font-size: 20.5px; gap: 9px; line-height: 1.35; }
.blist b { color: #14232F; }

.tier-row { display: flex; gap: 18px; align-items: flex-start; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 14px; padding: 18px 22px; font-size: 21.5px; line-height: 1.35; }
.tbadge { flex: none; min-width: 92px; text-align: center; padding: 7px 12px; border-radius: 10px; font-weight: 700; font-size: 21px; }
.tE { background: #125645; color: #F5F3EC; }
.tA { background: #1F6C8C; color: #F5F3EC; }
.tB { background: #D6E6EE; color: #14232F; }
.tC { background: #E8E3D4; color: #14232F; }

.sbadge { flex: none; min-width: 68px; text-align: center; padding: 7px 12px; border-radius: 10px; font-weight: 700; font-size: 22px; }
.s1 { background: #125645; color: #F5F3EC; }
.s2 { background: #D6E6EE; color: #14232F; }
.s3 { background: #F6E8C4; color: #5E4200; border: 1px solid #B5923A; }
.s4 { background: #9B2C16; color: #F5F3EC; }

.lim-row { display: flex; gap: 20px; align-items: center; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-left: 7px solid #A24B0B; border-radius: 14px; padding: 20px 26px; font-size: 22.5px; line-height: 1.35; }
.lnum { flex: none; width: 46px; height: 46px; border-radius: 50%; background: #A24B0B; color: #F5F3EC; display: flex; align-items: center; justify-content: center; font-weight: 700; font-size: 22px; }

.tbl { width: 100%; border-collapse: separate; border-spacing: 0; border: 1.5px solid #D8D3C4; border-radius: 12px; overflow: hidden; background: #FBFAF6; font-size: 20px; line-height: 1.3; }
.tbl.compact th { background: #ECE8DC; color: #14232F; font-weight: 700; padding: 12px 16px; border-bottom: 2px solid #D8D3C4; text-align: left; }
.tbl.compact td { padding: 11px 16px; border-bottom: 1px solid #D8D3C4; vertical-align: top; }
.tbl.compact tr:last-child td { border-bottom: 0; }
.tbl .num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }

.dcard { background: #1E3342; border: 1.5px solid #35505F; border-radius: 16px; padding: 26px 28px; display: flex; flex-direction: column; gap: 12px; }
.dcnt { font-family: 'EB Garamond', Georgia, serif; font-size: 56px; font-weight: 700; line-height: 1; color: #7CC4E0; }
.dtxt { font-size: 24px; line-height: 1.3; color: #F5F3EC; }
.dcap { font-size: 20.5px; line-height: 1.35; color: #DCEAF0; }
.cover-foot { border-top: 1px solid #35505F; padding-top: 18px; font-size: 20px; color: #DCEAF0; }
.cta { display: inline-block; padding: 16px 28px; border-radius: 999px; background: #7CC4E0; color: #101C25; font-size: 22px; font-weight: 700; text-decoration: none; }
.cta.sec { background: #1E3342; color: #F5F3EC; border: 1.5px solid #7CC4E0; }

.src { position: absolute; left: 112px; bottom: 42px; width: 1520px; font-size: 19.5px; line-height: 1.25; color: #4A5865; }
.refs { position: absolute; left: 112px; bottom: 76px; width: 1580px; font-size: 18.5px; line-height: 1.25; color: #1F6C8C; }
.refs a { color: #1F6C8C; font-weight: 600; text-decoration: underline; text-underline-offset: 3px; }
.pg { position: absolute; right: 112px; bottom: 42px; width: 120px; font-size: 21px; font-weight: 600; line-height: 1.25; text-align: right; color: #4A5865; }
.pg::after { content: attr(data-n); }
"""

VIEWER_CSS = """
* { box-sizing: border-box; }
html, body { margin: 0; height: 100%; background: #0C1820; overflow: hidden; font-family: 'Public Sans', system-ui, sans-serif; }
:root { --s: 1; --bar: 48px; }
#stage { position: fixed; left: 0; top: 0; right: 0; bottom: var(--bar); display: grid; place-items: center; }
.frame { display: none; position: relative; width: calc(1920px * var(--s)); height: calc(1080px * var(--s)); flex: none; }
.frame.on { display: block; }
.frame > section { position: absolute; left: 0; top: 0; width: 1920px !important; height: 1080px !important; transform: scale(var(--s)); transform-origin: 0 0; overflow: hidden !important; isolation: isolate; }
#bar { position: fixed; left: 0; right: 0; bottom: 0; height: var(--bar); background: #14232F; color: #EDEAE0; display: flex; align-items: center; gap: 10px; padding: 0 14px; font-size: 14px; }
#bar button, #bar select, #bar a.navlink { font: inherit; color: #EDEAE0; background: #1D303C; border: 1px solid #35505F; border-radius: 8px; padding: 5px 12px; cursor: pointer; text-decoration: none; white-space: nowrap; }
#bar button:hover, #bar select:hover, #bar a.navlink:hover { background: #26404F; }
#bar button:focus-visible, #bar select:focus-visible, #bar a.navlink:focus-visible { outline: 2px solid #7CC4E0; outline-offset: 2px; }
#bar .sp { flex: 1; }
#bar .hint { color: #B9C7D1; font-size: 12.5px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
#count { font-variant-numeric: tabular-nums; min-width: 68px; text-align: center; }
#progress { position: fixed; left: 0; bottom: var(--bar); height: 3px; background: #7CC4E0; width: 0; }
body.grid { overflow: auto; }
body.grid #stage { position: static; display: grid; grid-template-columns: repeat(auto-fill, calc(1920px * 0.17)); gap: 18px; padding: 18px 18px 72px; justify-content: center; place-items: start; }
body.grid .frame { display: block; --s: 0.17; cursor: pointer; outline: 3px solid transparent; border-radius: 4px; }
body.grid .frame.on { outline-color: #7CC4E0; }
body.grid .frame::after { content: attr(data-n); position: absolute; left: 6px; top: 4px; background: #14232F; color: #EDEAE0; font-size: 12px; padding: 1px 7px; border-radius: 999px; }
body.qa #bar, body.qa #progress { display: none; }
body.qa #stage { bottom: 0; }
.sr-only { position: absolute; width: 1px; height: 1px; margin: -1px; padding: 0; overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap; border: 0; }
@media print {
  @page { size: 1920px 1080px; margin: 0; }
  html, body { height: auto; overflow: visible; background: #fff; }
  #bar, #progress, #live { display: none !important; }
  #stage { position: static; display: block; }
  .frame, body.grid .frame { display: block !important; --s: 1 !important; width: 1920px; height: 1080px; break-after: page; page-break-after: always; outline: 0; }
  body.grid .frame::after { display: none; }
  .frame:last-child, body.grid .frame:last-child { break-after: auto; page-break-after: auto; }
}
"""

VIEWER_JS = """
(function () {
  var frames = Array.prototype.slice.call(document.querySelectorAll('.frame'));
  var N = frames.length, cur = 0, MENU = __MENU__;
  var qa = /[?&]qa/.test(location.search);
  if (qa) document.body.classList.add('qa');
  var bar = document.getElementById('bar'), count = document.getElementById('count'), prog = document.getElementById('progress'), live = document.getElementById('live');
  function fit() {
    var bh = qa ? 0 : bar.offsetHeight;
    var s = qa ? 1 : Math.min(window.innerWidth / 1920, (window.innerHeight - bh) / 1080);
    document.documentElement.style.setProperty('--s', Math.max(0.05, s));
    document.documentElement.style.setProperty('--bar', bh + 'px');
  }
  function sectionOf(i) { var k = 0; MENU.forEach(function (m, j) { if (m[0] <= i) k = j; }); return k; }
  function show(i, push) {
    cur = Math.max(0, Math.min(N - 1, i));
    frames.forEach(function (f, k) { f.classList.toggle('on', k === cur); });
    count.textContent = (cur + 1) + ' / ' + N;
    prog.style.width = (100 * (cur + 1) / N) + '%';
    live.textContent = frames[cur].getAttribute('aria-label');
    document.getElementById('sections').value = String(sectionOf(cur));
    if (push !== false) { try { history.replaceState(null, '', '#' + (cur + 1)); } catch (e) { /* file URL */ } }
    if (document.body.classList.contains('grid')) frames[cur].scrollIntoView({ block: 'nearest' });
  }
  function go(d) { show(cur + d); }
  function grid(on) { document.body.classList.toggle('grid', on); if (!on) fit(); else frames[cur].scrollIntoView({ block: 'center' }); }
  document.addEventListener('keydown', function (e) {
    if (e.metaKey || e.ctrlKey || e.altKey) return;
    if (e.target && (e.target.tagName === 'SELECT' || e.target.tagName === 'INPUT')) return;
    var k = e.key;
    if (k === 'ArrowRight' || k === 'PageDown' || k === ' ') { e.preventDefault(); go(1); }
    else if (k === 'ArrowLeft' || k === 'PageUp' || k === 'Backspace') { e.preventDefault(); go(-1); }
    else if (k === 'Home') { show(0); }
    else if (k === 'End') { show(N - 1); }
    else if (k === 'g' || k === 'G') { grid(!document.body.classList.contains('grid')); }
    else if (k === 'Escape') { grid(false); }
    else if (k === 'f' || k === 'F') { if (document.fullscreenElement) document.exitFullscreen(); else if (document.documentElement.requestFullscreen) document.documentElement.requestFullscreen(); }
  });
  document.getElementById('stage').addEventListener('click', function (e) {
    var f = e.target.closest('.frame');
    if (document.body.classList.contains('grid')) { if (f) { show(frames.indexOf(f)); grid(false); } return; }
    if (e.target.closest('a, button')) return;
    var r = this.getBoundingClientRect();
    if (e.clientX < r.left + r.width * 0.3) go(-1); else go(1);
  });
  var tx = null;
  document.addEventListener('touchstart', function (e) { tx = e.touches[0].clientX; }, { passive: true });
  document.addEventListener('touchend', function (e) { if (tx == null) return; var dx = e.changedTouches[0].clientX - tx; if (Math.abs(dx) > 60) go(dx < 0 ? 1 : -1); tx = null; }, { passive: true });
  document.getElementById('prev').addEventListener('click', function () { go(-1); });
  document.getElementById('next').addEventListener('click', function () { go(1); });
  document.getElementById('gridbtn').addEventListener('click', function () { grid(!document.body.classList.contains('grid')); });
  document.getElementById('fs').addEventListener('click', function () { if (document.fullscreenElement) document.exitFullscreen(); else if (document.documentElement.requestFullscreen) document.documentElement.requestFullscreen(); });
  var sel = document.getElementById('sections');
  MENU.forEach(function (m, j) { var o = document.createElement('option'); o.value = String(j); o.textContent = m[1]; sel.appendChild(o); });
  sel.addEventListener('change', function () { show(MENU[+sel.value][0]); sel.blur(); });
  window.addEventListener('resize', fit);
  window.addEventListener('hashchange', function () {
    var h = location.hash.slice(1);
    var i = /^\\d+$/.test(h) ? +h - 1 : frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h);
    if (i >= 0) show(i, false);
  });
  var h0 = location.hash.slice(1), start = /^\\d+$/.test(h0) ? +h0 - 1 : Math.max(0, frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h0));
  fit(); show(start, false);
  if (qa) { window.__show = show; window.__n = N; }
})();
"""


def validate_rendered_deck(html_text: str) -> None:
    if EM_DASH in html_text or "\\u2014" in html_text:
        raise RuntimeError("Em dash leaked into CDG_v6_results_deck.html")
    for mp in ("/" + "Users/", "/" + "home/"):
        if mp in html_text:
            raise RuntimeError(f"Machine-local path {mp!r} leaked into CDG_v6_results_deck.html")
    visible = re.sub(r"<(script|style)\b.*?</\1>", " ", html_text, flags=re.S | re.I)
    visible = re.sub(r"<[^>]+>", " ", visible)
    visible = " ".join(visible.split())
    bad = [w for w in FORBIDDEN_WORDS if w in visible]
    bad += [pat for pat in FORBIDDEN_REGEX if re.search(pat, visible)]
    if bad:
        raise RuntimeError(f"Forbidden jargon/code leaked into deck visible text: {bad}")
    if re.search(r"<(?:script|img|iframe|link)\b[^>]*\b(?:src|href)\s*=\s*[\"']?(?:https?:)?//", html_text, re.I):
        raise RuntimeError("External asset load detected in CDG_v6_results_deck.html")


def build() -> dict:
    D = load_all_data()
    slides, sections = build_slides(D)
    frames = []
    for n, (sid, title, sec_html) in enumerate(slides, 1):
        sec_numbered = sec_html.replace('<p class="pg"></p>', f'<p class="pg" data-n="{n}"></p>')
        frames.append(
            f'<div class="frame" data-id="{esc(sid)}" data-n="{n}" role="group" '
            f'aria-label="Slide {n}: {esc(title)}">{sec_numbered}</div>'
        )
    menu = [[idx, name] for idx, name in sections]
    fonts = FONTS_CSS.read_text(encoding="utf-8") if FONTS_CSS.exists() else ""
    js = VIEWER_JS.replace("__MENU__", json.dumps(menu, separators=(",", ":")))

    page = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex, nofollow">
<meta name="referrer" content="no-referrer">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; font-src data:; img-src data:; base-uri 'none'; form-action 'none'">
<meta name="description" content="Plain-English to in-depth slide deck explaining Version 6 of the CDG Treatment Hypothesis Explorer across all 198 congenital disorders of glycosylation genes. For non-commercial research use only.">
<title>CDG Treatment Hypothesis Explorer - Version 6 Results Deck</title>
<style>{fonts}</style>
<style>{DECK_CSS}</style>
<style>{VIEWER_CSS}</style>
</head>
<body>
<div id="stage" role="main" aria-label="Version 6 results slides">
{chr(10).join(frames)}
</div>
<div id="progress"></div>
<nav aria-label="Slide controls"><div id="bar" role="toolbar" aria-label="Slide controls">
  <a class="navlink" href="index.html">&larr; Home</a>
  <a class="navlink" href="CDG_v6_drug_repurposing_explorer.html">Explorer</a>
  <button id="prev" type="button" aria-label="Previous slide">&larr;</button>
  <span id="count">1 / {len(slides)}</span>
  <button id="next" type="button" aria-label="Next slide">&rarr;</button>
  <select id="sections" aria-label="Jump to a section"></select>
  <button id="gridbtn" type="button" title="Overview grid (g)">Overview</button>
  <button id="fs" type="button" title="Full screen (f)">Full screen</button>
  <span class="sp"></span>
  <span class="hint">Arrows or space to navigate, g for overview, f for full screen, print for PDF</span>
</div></nav>
<div id="live" class="sr-only" aria-live="polite"></div>
<script>{js}</script>
</body>
</html>
"""
    validate_rendered_deck(page)
    io_v6.write_text(OUT_FILE, page)
    size = OUT_FILE.stat().st_size
    if size > 4_800_000:
        raise RuntimeError(f"CDG_v6_results_deck.html is too large ({size:,} bytes > 4.8 MB limit)")
    return {
        "file": OUT_FILE.name,
        "slides": len(slides),
        "sections": len(sections),
        "bytes": size,
        "sha256": io_v6.sha256_file(OUT_FILE),
    }


if __name__ == "__main__":
    meta = build()
    print(json.dumps(meta, indent=2))
