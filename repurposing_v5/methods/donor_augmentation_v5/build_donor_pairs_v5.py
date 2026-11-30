#!/usr/bin/env python3
"""Donor loading: give the salvageable sugar precursor of a donor to a nucleotide-sugar transporter or to a transferase that uses the donor (protocol section 4.7).

The idea comes from two curated CDG treatments (galactose for a UDP-galactose transporter, fucose for a GDP-fucose transporter).
It is a CDG-specific idea outside the benchmark: no other disease tests it, it needs some working protein, and no score of the engines goes into it.

The classes are derived from two files of version 3 and not by choosing genes:
- transporters: the rows of kind `precursor_of_transported` of `evidence_v1kinds_long.csv.gz` (a gene, the nucleotide sugar it carries and the sugar family of that donor);
  only rows whose transport reaction is experimental count;
- transferases: the genes that have a nucleotide sugar (UDP-, GDP-, CMP- or CDP- sugar) as a substrate in `reaction_participants.csv.gz`.
  The protocol names the EC classes 2.4, 2.7.8 and 2.8.2 for this class; the participants table does not store EC numbers, so the donor itself is the test (Amendment 5).
The lead is the free sugar of the donor's family that the libraries hold (a nutrient or an approved drug), by exact name.

A pair is disqualified, and becomes an avoid row, when
- the gene lies on the precursor's own activation route: one of its reactions has the free sugar or a sugar phosphate of the family as a participant
  (`GALK1`, `GALM`, `GALT` for galactose, `PMM2` and `GMPPB` for mannose, `FCSK` for fucose), or it is the epimerase of the Leloir route (`GALE`, from `rules_v5.py`: the participants table cannot show it);
- the gene regulates the donor pathway without a reaction of its own (`GMPPA`, from `methods/curation_v5/rules_v5.py`: the table has no row for it);
- the disease form is dominant or the gene is a gain-of-function gene.
Only transporter donor loading is shown in the main list (it has helped patients with two CDGs); transferase donor loading stays in the package and is not shown.

Output: `donor_pairs_v5.csv` and `run_summary.json` next to this script.
Run from the repository root: repurposing_v5/.venv/bin/python -I repurposing_v5/methods/donor_augmentation_v5/build_donor_pairs_v5.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
sys.path.insert(0, str(REPO / "repurposing_v5" / "methods" / "curation_v5"))
from io_v5 import sha256_file, write_csv, write_json  # noqa: E402
from rules_v5 import DONOR_REGULATOR_GENES, DONOR_ROUTE_SUPPLEMENT, GENE_ITEM_NOTES  # noqa: E402

KINDS = REPO / "repurposing_v3" / "methods" / "cofactors_v2" / "results" / "stage1" / "evidence_v1kinds_long.csv.gz"
PARTICIPANTS = REPO / "repurposing_v3" / "methods" / "cofactors_v2" / "results" / "stage1" / "reaction_participants.csv.gz"
FORMS = REPO / "repurposing_v3" / "shared" / "cdg_gene_rescue_map.csv"
UNIVERSE = REPO / "repurposing_v5" / "shared" / "gene_universe_v5" / "gene_universe_v5.csv"
CDG_GENES = REPO / "repurposing_v3" / "shared" / "cdg_gene_universe_v2.csv"
LIB_NUTRIENT = REPO / "repurposing_v4" / "shared" / "library_v4" / "L_nutr_clean_v4.csv"
LIB_DRUG = REPO / "repurposing_v4" / "shared" / "library_v4" / "L_drug_approved_v4.csv"

# Sugar family of a nucleotide sugar or of a free sugar, by its ChEBI name (first match wins, so the N-acetylated amino sugars come before the plain sugars).
FAMILY_PATTERNS = (
    ("n_acetylgalactosamine", re.compile(r"n-acetyl-.*galactosamine")),
    ("n_acetylglucosamine", re.compile(r"n-acetyl-.*glucosamine")),
    ("sialic_acid", re.compile(r"neuraminate")),
    ("galactose", re.compile(r"galactose")),
    ("glucuronic_acid", re.compile(r"glucuronate")),
    ("glucose", re.compile(r"glucose")),
    ("xylose", re.compile(r"xylose")),
    ("mannose", re.compile(r"mannose")),
    ("fucose", re.compile(r"fucose")),
    ("ribitol", re.compile(r"ribitol")),
)
# The library names of the free sugar of a family (exact, lower case); a family with no name has no lead and is reported.
FAMILY_LIBRARY_NAMES = {
    "galactose": ("galactose",),
    "fucose": ("6-deoxy-l-galactose",),                 # the name that the libraries give to L-fucose
    "n_acetylglucosamine": ("n-acetylglucosamine",),
    "mannose": ("mannose",),
    "xylose": ("d-xylose",),
    "ribitol": ("ribitol",),
}
NUCLEOTIDE_SUGAR = re.compile(r"^(?:UDP|GDP|CMP|CDP)-(?P<sugar>.+)$")
FREE_NUCLEOTIDE = re.compile(r"^(?:UDP|GDP|CMP|CDP|UMP|GMP|CTP|UTP|GTP|ADP|ATP|AMP)$")
FREE_SUGAR = re.compile(r"^(?:N-acetyl-)?(?:alpha-|beta-)?[DL]-(?P<sugar>[a-z]+)(?: \d(?:,\d)?-(?:bis)?phosphate)?$")


def clean(name: str) -> str:
    """A ChEBI name without its charge suffix, for example `UDP-alpha-D-galactose(2-)`."""
    return re.sub(r"\(\d[+-]\)$", "", (name or "").strip())


def family_of(text: str) -> str:
    lowered = text.lower()
    for family, pattern in FAMILY_PATTERNS:
        if pattern.search(lowered):
            return family
    return ""


def nucleotide_sugar_family(name: str) -> str:
    """The sugar family of a nucleotide sugar, or an empty string when the name is not a nucleotide sugar."""
    match = NUCLEOTIDE_SUGAR.match(clean(name))
    return family_of(match.group("sugar")) if match else ""


def free_sugar_family(name: str) -> str:
    """The family of a free sugar or a sugar phosphate (not a nucleotide sugar, not a glycan), or an empty string."""
    name = clean(name)
    if NUCLEOTIDE_SUGAR.match(name):
        return ""
    if name.startswith("N-acetyl-"):
        return family_of(name) if FREE_SUGAR.match(name) else ""
    match = FREE_SUGAR.match(name)
    return family_of(match.group("sugar")) if match else ""


def activation_route_families(participants: pd.DataFrame) -> dict[str, set[str]]:
    """Gene to the sugar families whose activation it takes part in.

    A reaction is on the route when
    - a sugar phosphate of the family is one of its participants, or
    - a free neutral sugar of the family is a substrate of a reaction that uses no nucleotide sugar as a substrate (a kinase or a mutarotase; the neutral sugar
      that a transferase takes as an acceptor does not count, and neither does a sugar that a glycosidase releases), or
    The epimerase of nucleotide sugars of the Leloir route (`GALE`) shows none of these and is added from `rules_v5.DONOR_ROUTE_SUPPLEMENT`.
    The table cannot tell it from the epimerase of the de novo route to GDP-fucose (`GFUS`), for which fucose stays open because the salvage route bypasses it.
    """
    route: dict[str, set[str]] = {}
    for gene, group in participants.groupby("gene"):
        for _rhea, reaction in group.groupby("rhea"):
            names = [clean(n) for n in reaction["chebi_name"]]
            sides = list(reaction["side"])
            substrates = [n for n, side in zip(names, sides) if side == "substrate"]
            uses_nucleotide_sugar = any(nucleotide_sugar_family(n) for n in substrates)
            for name, side in zip(names, sides):
                family = free_sugar_family(name)
                if family and ("phosphate" in name or (side in ("substrate", "both") and not uses_nucleotide_sugar)):
                    route.setdefault(gene, set()).add(family)
    for gene, (family, _why) in DONOR_ROUTE_SUPPLEMENT.items():
        route.setdefault(gene, set()).add(family)
    return route


def transporter_classes(kinds: pd.DataFrame) -> list[tuple[str, str, str]]:
    """(gene, donor family, donor name) of every experimental `precursor_of_transported` row."""
    rows = kinds[(kinds["kind"] == "precursor_of_transported") & (kinds["strength"] == "experimental")]
    return sorted({(g, f, clean(n)) for g, f, n in zip(rows["gene"], rows["family"], rows["chemical_name"])})


def transferase_classes(participants: pd.DataFrame) -> list[tuple[str, str, str]]:
    """(gene, donor family, donor name) of every nucleotide sugar that a gene uses as a substrate (or as either side of a reversible reaction)."""
    out = set()
    sub = participants[participants["side"].isin(["substrate", "both"])]
    for gene, name in zip(sub["gene"], sub["chebi_name"]):
        family = nucleotide_sugar_family(name)
        if family:
            out.add((gene, family, clean(name)))
    return sorted(out)


def library_items(family: str, nutrients: pd.DataFrame, drugs: pd.DataFrame) -> list[tuple[str, str, str]]:
    """(library, therapeutic_id, name) of the free sugar of a family, by exact lower-cased name."""
    items = []
    for library, frame in (("nutrient", nutrients), ("drug", drugs)):
        for tid, name in zip(frame["therapeutic_id"], frame["name"]):
            if name.lower().strip() in FAMILY_LIBRARY_NAMES.get(family, ()):
                items.append((library, tid, name))
    return items


def is_dominant(inheritance: str) -> bool:
    return inheritance == "ad" or inheritance.startswith("MONOALLELIC")


def build() -> tuple[pd.DataFrame, dict]:
    kinds = pd.read_csv(KINDS, dtype=str).fillna("")
    participants = pd.read_csv(PARTICIPANTS, dtype=str).fillna("")
    forms = pd.read_csv(FORMS, dtype=str, usecols=["gene", "mechanism_label", "inheritance"]).fillna("")
    universe = pd.read_csv(UNIVERSE, dtype=str, usecols=["hgnc_symbol", "default_direction"]).fillna("")
    direction = dict(zip(universe["hgnc_symbol"], universe["default_direction"]))
    cdg = set(pd.read_csv(CDG_GENES, dtype=str)["gene"])
    nutrients, drugs = pd.read_csv(LIB_NUTRIENT, dtype=str).fillna(""), pd.read_csv(LIB_DRUG, dtype=str).fillna("")
    route = activation_route_families(participants)
    classes = [("transporter", *c) for c in transporter_classes(kinds) if c[0] in cdg] + [("transferase", *c) for c in transferase_classes(participants) if c[0] in cdg]
    rows, no_item = [], set()
    for klass, gene, family, donor in classes:
        items = library_items(family, nutrients, drugs)
        if not items:
            no_item.add((klass, gene, family))
            continue
        for _form_row in forms[forms["gene"] == gene].itertuples(index=False):
            reasons = []
            if family in route.get(gene, ()):
                reasons.append("own_activation_route")
            if gene in DONOR_REGULATOR_GENES and DONOR_REGULATOR_GENES[gene][0] == family:
                reasons.append("regulator_of_donor_pathway")
            if is_dominant(_form_row.inheritance) or direction.get(gene) == "GoF":
                reasons.append("dominant_or_gain_of_function")
            for library, tid, name in items:
                note = GENE_ITEM_NOTES.get((gene, name)) or GENE_ITEM_NOTES.get((gene, name.lower()))
                if note is None:
                    note = next((v for (g, i), v in GENE_ITEM_NOTES.items() if g == gene and i.lower() in (family, name.lower(), family.replace("_", "-"))), None)
                rows.append({
                    "gene": gene, "form": _form_row.mechanism_label, "inheritance": _form_row.inheritance, "class": klass,
                    "donor": donor, "donor_family": family, "library": library, "therapeutic_id": tid, "precursor": name,
                    "status": "disqualified" if reasons else "candidate", "reasons": ";".join(reasons),
                    "shown_in_main_list": klass == "transporter" and not reasons,
                    "note": note[0] if note else "",
                })
    # Genes that are neither transporters nor donor-using transferases but lie on the route of a family, or regulate it: the natural idea of giving the sugar is
    # disqualified for them, and the pair is an avoid row (galactose for GALK1 and GALM, mannose for PMM2, fucose for FCSK, and so on).
    covered = {(r["gene"], r["donor_family"]) for r in rows}
    extra = {(g, f): "own_activation_route" for g, fams in route.items() if g in cdg for f in fams}
    for gene, (family, _why) in DONOR_REGULATOR_GENES.items():
        if gene in cdg:
            extra[(gene, family)] = "regulator_of_donor_pathway"
    for (gene, family), reason in sorted(extra.items()):
        items = library_items(family, nutrients, drugs)
        if (gene, family) in covered or not items:
            continue
        for _form_row in forms[forms["gene"] == gene].itertuples(index=False):
            reasons = [reason] + (["dominant_or_gain_of_function"] if is_dominant(_form_row.inheritance) or direction.get(gene) == "GoF" else [])
            for library, tid, name in items:
                rows.append({
                    "gene": gene, "form": _form_row.mechanism_label, "inheritance": _form_row.inheritance, "class": "route_or_regulator_gene",
                    "donor": "", "donor_family": family, "library": library, "therapeutic_id": tid, "precursor": name,
                    "status": "disqualified", "reasons": ";".join(reasons), "shown_in_main_list": False, "note": "",
                })
    frame = pd.DataFrame(rows).drop_duplicates().sort_values(["class", "gene", "form", "precursor", "donor"]).reset_index(drop=True)
    summary = {
        "classes": {k: int(sum(1 for c in classes if c[0] == k)) for k in ("transporter", "transferase")},
        "route_or_regulator_genes_with_a_library_sugar": sorted({f"{g}:{f}" for (g, f) in extra if library_items(f, nutrients, drugs)}),
        "pairs": int(len(frame)),
        "pairs_by_class_and_status": {f"{k[0]}:{k[1]}": int(v) for k, v in frame.groupby(["class", "status"]).size().items()},
        "disqualified_by_reason": {k: int(v) for k, v in frame[frame["status"] == "disqualified"]["reasons"].value_counts().items()},
        "shown_in_main_list": int(frame["shown_in_main_list"].sum()),
        "classes_without_library_item": sorted(f"{k}:{g}:{f}" for k, g, f in no_item),
        "distinct_precursors": sorted(set(frame["precursor"])),
        "inputs": {p.name: sha256_file(p) for p in (KINDS, PARTICIPANTS, FORMS, UNIVERSE, CDG_GENES, LIB_NUTRIENT, LIB_DRUG)},
    }
    return frame, summary


def main() -> None:
    frame, summary = build()
    write_csv(HERE / "donor_pairs_v5.csv", frame)
    write_json(HERE / "run_summary.json", summary)
    print(frame.groupby(["class", "status"]).size())
    print("shown in the main list:", summary["shown_in_main_list"])


if __name__ == "__main__":
    main()
