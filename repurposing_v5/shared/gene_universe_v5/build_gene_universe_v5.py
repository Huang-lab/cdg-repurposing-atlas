#!/usr/bin/env python3
"""The gene table of version 5: every row of the version 4 table, then the UniProt symbols that the version 4 symbol filter dropped.

Why.
The graph builder of version 4 (`repurposing_v4/shared/build_approved_drug_graph_v4.py`, function `build_universe_and_graph`) keeps a gene symbol only when it
matches `[A-Z][A-Z0-9-]{0,23}`, that is capital letters, digits and hyphens.
It therefore dropped 265 reviewed human UniProt primary names (known defects 23 and 24 of `repurposing_v4/KNOWN_DEFECTS.md`): symbols with lower-case letters
(the chromosome open reading frame names), a few with an underscore or a slash, and the entries whose primary name lists several genes ("A; B").

What this script does.
No gene symbol is written in this file; every dropped symbol is derived.
1. It applies the version 4 rule to the primary names of `uniprot_human_reviewed.csv.gz` and checks that the dropped names are exactly the primary names that
   are absent from `gene_universe_v4.csv` (the diff); it stops if the two disagree.
2. A primary name that lists several genes is split into one symbol per gene.
   A symbol that is already a row of the version 4 table is left as it is, because the version 4 rows are never changed; the others become patch rows.
3. A patch row is built by the rule of the version 4 builder (the branches for a CDG gene, a gene of the version 3 universe and any other gene).
   `rebuild_v4_rows` applies the same rule to the 20,012 version 4 symbols and the stored inputs, and a test requires that it gives the version 4 table
   exactly, so the patch rows are what the version 4 builder would have written had its filter let them through.
4. The direction of disease.
   The version 4 builder tags it with `classify_uniprot_direction` on the UniProt `cc_disease` and `ft_variant` text when it fetches the reviewed table, and
   stores the result in the column `genetic_direction` for every reviewed entry, dropped or not.
   That text is not stored in the repository and there is no network access, so the function cannot be applied again here; its stored output is read.
   A test shows that for the version 4 genes that this rule covers, the stored column is the direction that the version 4 table carries.
5. `in_cdg198` is set from `repurposing_v3/shared/cdg_gene_universe_v2.csv` (column `gene`).

Outputs (next to this script): `gene_universe_patch_v5.csv` (the added rows, the version 4 columns plus `reason`), `gene_universe_v5.csv` (the 20,012 version 4
rows unchanged and in their order, then the patch rows sorted by symbol) and `run_summary.json`.
The reason of a row is a list of tokens joined by ";": `multi_gene_entry` (the symbol comes from a primary name that lists several genes), `lowercase_letter`,
`underscore`, `slash`, `other_character`, `first_character_not_capital` and `longer_than_24` (why the symbol fails the version 4 rule).

Run from the repository root: repurposing_v5/.venv/bin/python -I repurposing_v5/shared/gene_universe_v5/build_gene_universe_v5.py
The same inputs give the same bytes; nothing is read from or written to the network, and `repurposing_v3/` and `repurposing_v4/` are only read.
"""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

# The rule of the version 4 builder, copied from the line `all_genes = [g for g in all_genes if re.fullmatch(r"[A-Z][A-Z0-9-]{0,23}", g)]`;
# a test reads the version 4 source and requires this exact pattern in it.
V4_SYMBOL_PATTERN = r"[A-Z][A-Z0-9-]{0,23}"
V4_SYMBOL_RULE = re.compile(V4_SYMBOL_PATTERN)
V4_COLUMNS = ["hgnc_symbol", "uniprot_acc", "in_cdg198", "in_v3_universe", "in_chembl_mech", "in_omnipath", "default_direction"]
PATCH_COLUMNS = [*V4_COLUMNS, "reason"]
REASON_TOKENS = ("multi_gene_entry", "first_character_not_capital", "lowercase_letter", "underscore", "slash", "other_character", "longer_than_24")

LIBRARY = paths_v5.LIBRARY_V4
UNIPROT_V4 = LIBRARY / "uniprot_human_reviewed.csv.gz"
UNIVERSE_V4 = LIBRARY / "gene_universe_v4.csv"
MECHANISMS_V4 = LIBRARY / "chembl_approved_mechanisms.csv.gz"
ACTIVITIES_V4 = LIBRARY / "chembl_approved_bioactivities.csv.gz"
TARGETS_V4 = LIBRARY / "chembl_human_targets.csv.gz"
OMNIPATH_V4 = LIBRARY / "omnipath_directed_human.csv.gz"
CDG_GENES_V3 = paths_v5.V3 / "shared" / "cdg_gene_universe_v2.csv"
UNIVERSE_V3 = paths_v5.V3 / "shared" / "library_v2" / "gene_universe.csv"
V4_BUILDER = paths_v5.V4 / "shared" / "build_approved_drug_graph_v4.py"
COMMAND = "repurposing_v5/.venv/bin/python -I repurposing_v5/shared/gene_universe_v5/build_gene_universe_v5.py"


def read_table(path: Path) -> pd.DataFrame:
    """A table with every cell as text and no cell turned into a missing value, so that a symbol such as `NA` stays what it is."""
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def relative(path: Path) -> str:
    return Path(path).resolve().relative_to(paths_v5.REPO).as_posix()


@dataclass(frozen=True)
class Inputs:
    uniprot: pd.DataFrame
    universe_v4: pd.DataFrame
    cdg_genes: frozenset[str]
    v3_universe: dict[str, dict[str, str]]
    chembl_mechanism_genes: frozenset[str]
    omnipath_genes: frozenset[str]
    chembl_target_acc: dict[str, str]
    activity_genes: frozenset[str]


def load_inputs() -> Inputs:
    omnipath = read_table(OMNIPATH_V4)
    targets = read_table(TARGETS_V4)
    v3 = read_table(UNIVERSE_V3)
    return Inputs(
        uniprot=read_table(UNIPROT_V4),
        universe_v4=read_table(UNIVERSE_V4),
        cdg_genes=frozenset(read_table(CDG_GENES_V3)["gene"]),
        v3_universe={row["hgnc_symbol"]: row for row in v3.to_dict("records")},
        chembl_mechanism_genes=frozenset(read_table(MECHANISMS_V4)["gene"]),
        omnipath_genes=frozenset(omnipath["source_gene"]) | frozenset(omnipath["target_gene"]),
        chembl_target_acc=dict(zip(targets["gene"], targets["uniprot_acc"], strict=True)),
        activity_genes=frozenset(read_table(ACTIVITIES_V4)["gene"]),
    )


def uniprot_lookups(uniprot: pd.DataFrame) -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    """Primary-name and synonym lookups as the version 4 builder makes them: the first entry in table order wins, and a synonym never replaces a primary name."""
    primary: dict[str, tuple[str, str]] = {}
    synonym: dict[str, tuple[str, str]] = {}
    for row in uniprot.itertuples(index=False):
        if row.gene_primary and row.gene_primary not in primary:
            primary[row.gene_primary] = (row.uniprot_acc, row.genetic_direction)
        for name in (row.gene_synonyms or "").split():
            if name and name not in synonym:
                synonym[name] = (row.uniprot_acc, row.genetic_direction)
    return primary, synonym


def v4_row(symbol: str, up_hit: tuple[str, str] | None, inp: Inputs) -> dict[str, str]:
    """The row that the version 4 builder writes for a symbol; `up_hit` is the (accession, direction) of its UniProt entry, or None."""
    in_mech = "yes" if symbol in inp.chembl_mechanism_genes else "no"
    in_omni = "yes" if symbol in inp.omnipath_genes else "no"
    if symbol in inp.cdg_genes:
        v3 = inp.v3_universe[symbol]
        return {"hgnc_symbol": symbol, "uniprot_acc": v3["uniprot_acc"] or (up_hit[0] if up_hit else ""), "in_cdg198": "yes", "in_v3_universe": "yes",
                "in_chembl_mech": in_mech, "in_omnipath": in_omni, "default_direction": v3["default_direction"]}
    if symbol in inp.v3_universe:
        v3 = inp.v3_universe[symbol]
        u_dir = up_hit[1] if up_hit else v3["default_direction"]
        return {"hgnc_symbol": symbol, "uniprot_acc": v3["uniprot_acc"] or (up_hit[0] if up_hit else inp.chembl_target_acc.get(symbol, "")), "in_cdg198": "no",
                "in_v3_universe": "yes", "in_chembl_mech": in_mech, "in_omnipath": in_omni,
                "default_direction": u_dir if (up_hit and u_dir in ("GoF", "mixed")) else v3["default_direction"]}
    return {"hgnc_symbol": symbol, "uniprot_acc": (up_hit[0] if up_hit else "") or inp.chembl_target_acc.get(symbol, ""), "in_cdg198": "no", "in_v3_universe": "no",
            "in_chembl_mech": in_mech, "in_omnipath": in_omni, "default_direction": up_hit[1] if up_hit else "LoF"}


def rebuild_v4_rows(inp: Inputs) -> pd.DataFrame:
    """Apply the row rule to the symbols of the version 4 table with the stored inputs; a test requires the result to equal `gene_universe_v4.csv`."""
    primary, synonym = uniprot_lookups(inp.uniprot)
    rows = []
    for symbol in inp.universe_v4["hgnc_symbol"]:
        up_hit = primary.get(symbol) or (synonym.get(symbol) if symbol not in primary else None)
        rows.append(v4_row(symbol, up_hit, inp))
    return pd.DataFrame(rows, columns=V4_COLUMNS)


def dropped_entries(inp: Inputs) -> pd.DataFrame:
    """The UniProt entries whose primary name fails the version 4 rule; stops unless they are exactly the primary names that the version 4 table lacks."""
    named = inp.uniprot[inp.uniprot["gene_primary"] != ""]
    failing = named[~named["gene_primary"].map(lambda name: bool(V4_SYMBOL_RULE.fullmatch(name)))]
    by_rule = set(failing["gene_primary"])
    by_diff = set(named["gene_primary"]) - set(inp.universe_v4["hgnc_symbol"])
    if by_rule != by_diff:
        raise RuntimeError(f"the version 4 rule and the diff disagree: {len(by_rule - by_diff)} dropped by the rule but in the table, {len(by_diff - by_rule)} absent for another reason")
    return failing


def split_names(primary: str) -> list[str]:
    return [part.strip() for part in primary.split(";") if part.strip()]


def drop_reason(symbol: str, from_multi_gene_entry: bool) -> str:
    """Why a symbol was not in the version 4 table, as tokens joined by ';' (see the module text)."""
    tokens = ["multi_gene_entry"] if from_multi_gene_entry else []
    if not V4_SYMBOL_RULE.fullmatch(symbol):
        if not re.match(r"[A-Z]", symbol):
            tokens.append("first_character_not_capital")
        if re.search(r"[a-z]", symbol):
            tokens.append("lowercase_letter")
        if "_" in symbol:
            tokens.append("underscore")
        if "/" in symbol:
            tokens.append("slash")
        if re.search(r"[^A-Za-z0-9_/-]", symbol):
            tokens.append("other_character")
        if len(symbol) > 24:
            tokens.append("longer_than_24")
    return ";".join(tokens)


def build_patch(inp: Inputs) -> tuple[pd.DataFrame, dict]:
    failing = dropped_entries(inp)
    v4_symbols = set(inp.universe_v4["hgnc_symbol"])
    first_entry: dict[str, tuple[str, str, str, bool]] = {}   # symbol -> accession, direction, primary name, listed with other genes
    occurrences: dict[str, int] = {}
    for row in failing.itertuples(index=False):
        parts = split_names(row.gene_primary)
        for symbol in parts:
            occurrences[symbol] = occurrences.get(symbol, 0) + 1
            first_entry.setdefault(symbol, (row.uniprot_acc, row.genetic_direction, row.gene_primary, len(parts) > 1))
    already = sorted(s for s in first_entry if s in v4_symbols)
    rows = []
    for symbol in sorted(s for s in first_entry if s not in v4_symbols):
        acc, direction, _, multi = first_entry[symbol]
        row = v4_row(symbol, (acc, direction), inp)
        row["reason"] = drop_reason(symbol, multi)
        rows.append(row)
    patch = pd.DataFrame(rows, columns=PATCH_COLUMNS)
    v4_acc = dict(zip(inp.universe_v4["hgnc_symbol"], inp.universe_v4["uniprot_acc"], strict=True))
    stats = {
        "uniprot_entries": int(len(inp.uniprot)),
        "uniprot_entries_without_gene_name": int((inp.uniprot["gene_primary"] == "").sum()),
        "uniprot_distinct_primary_names": int(inp.uniprot.loc[inp.uniprot["gene_primary"] != "", "gene_primary"].nunique()),
        "dropped_primary_names": int(failing["gene_primary"].nunique()),
        "dropped_entries": int(len(failing)),
        "dropped_entries_that_list_several_genes": int(sum(len(split_names(p)) > 1 for p in failing["gene_primary"])),
        "symbols_after_split": len(first_entry),
        "symbols_listed_by_more_than_one_dropped_entry": sorted(s for s, n in occurrences.items() if n > 1),
        "symbols_already_in_v4_table": already,
        "symbols_already_in_v4_table_without_uniprot_acc_and_the_accession_of_their_uniprot_entry": {s: first_entry[s][0] for s in already if not v4_acc[s]},
    }
    return patch, stats


def other_sources_failing(inp: Inputs) -> list[str]:
    """Symbols of the other sources of the version 4 table (version 3 universe, ChEMBL, OmniPath) that fail the rule and are not a UniProt primary name."""
    named = set(inp.uniprot.loc[inp.uniprot["gene_primary"] != "", "gene_primary"])
    others = set(inp.v3_universe) | inp.chembl_mechanism_genes | inp.activity_genes | inp.omnipath_genes
    return sorted(s for s in others if not V4_SYMBOL_RULE.fullmatch(s) and s not in named)


def cdg_missing(cdg_genes: frozenset[str], symbols) -> list[str]:
    return sorted(cdg_genes - set(symbols))


def build(out_dir: str | Path | None = None) -> dict:
    out = Path(out_dir) if out_dir is not None else HERE
    inp = load_inputs()
    patch, stats = build_patch(inp)
    v4 = inp.universe_v4
    v5 = pd.concat([v4[V4_COLUMNS], patch[V4_COLUMNS]], ignore_index=True)
    if not v5["hgnc_symbol"].is_unique:
        raise RuntimeError("the version 5 table has a duplicate symbol")
    io_v5.write_csv(out / "gene_universe_patch_v5.csv", patch)
    io_v5.write_csv(out / "gene_universe_v5.csv", v5)
    reasons = patch["reason"].str.split(";").explode().value_counts()
    summary = {
        "command": COMMAND,
        "rule": {"version_4_symbol_pattern": V4_SYMBOL_PATTERN, "source": relative(V4_BUILDER)},
        "inputs": {relative(p): {"sha256": io_v5.sha256_file(p)} for p in (UNIPROT_V4, UNIVERSE_V4, CDG_GENES_V3, UNIVERSE_V3, MECHANISMS_V4, ACTIVITIES_V4, TARGETS_V4, OMNIPATH_V4)},
        "direction_source": "genetic_direction column of uniprot_human_reviewed.csv.gz: the output of classify_uniprot_direction of the version 4 builder, whose UniProt text input is not stored",
        "uniprot": stats,
        "rows": {"version_4": int(len(v4)), "patch": int(len(patch)), "version_5": int(len(v5))},
        "patch_rows_by_reason_token": {token: int(reasons.get(token, 0)) for token in REASON_TOKENS},
        "patch_rows_by_direction": {k: int(v) for k, v in patch["default_direction"].value_counts().sort_index().items()},
        "patch_rows_in_v3_universe": patch.loc[patch["in_v3_universe"] == "yes", "hgnc_symbol"].tolist(),
        "patch_rows_in_cdg198": patch.loc[patch["in_cdg198"] == "yes", "hgnc_symbol"].tolist(),
        "patch_rows_in_omnipath": int((patch["in_omnipath"] == "yes").sum()),
        "patch_rows_in_chembl_mech": int((patch["in_chembl_mech"] == "yes").sum()),
        "cdg_genes": len(inp.cdg_genes),
        "cdg_genes_missing_before": cdg_missing(inp.cdg_genes, v4["hgnc_symbol"]),
        "cdg_genes_missing_after": cdg_missing(inp.cdg_genes, v5["hgnc_symbol"]),
        "other_sources_symbols_failing_the_rule_and_not_a_uniprot_name": other_sources_failing(inp),
    }
    io_v5.write_json(out / "run_summary.json", summary)
    return summary


def main() -> None:
    summary = build()
    print(f"rows: version 4 {summary['rows']['version_4']}, patch {summary['rows']['patch']}, version 5 {summary['rows']['version_5']}")
    print(f"CDG genes missing before: {summary['cdg_genes_missing_before']}, after: {summary['cdg_genes_missing_after']}")


if __name__ == "__main__":
    main()
