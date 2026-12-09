#!/usr/bin/env python3
"""Recount every base rate, comparison and tier figure on a card from the flat tables the scorer wrote, without using the package that wrote them.

Version 7 published "about 1 in N" for each kind of lead, and the figure counted at most five leads from a disease group and kept the right ones first. Nothing in the package could have shown that,
because the one function that counted was the function that was being trusted. This script is the check that would have: it shares no code with `repurposing_v8/`, reads only what the scorer
published (the report, the table of every lead shown to every test gene, and the table of every answer), works every figure out again from those two tables with plain loops and numpy, and says which
figures differ. It also checks the tables themselves: that a lead is marked right exactly when its item is a known treatment of its gene, and that the chance beside each lead is what the answers say.

It is written from the definition of each figure (what a base rate counts, how a range is resampled, what a slot swap is) and not from the package's code, and it imports nothing of the package;
a test holds it to that. Where the two agree, two implementations of one definition reached the same numbers; where they do not, one of them has a mistake, and which one is for a person to decide.

What it cannot find: both were written by one author, so a misreading of a definition that is the same in both would pass. It finds what version 7 had, which was a rule in the arithmetic (a cap, a
sort order, a dropped lead, a wrong group, a hit marked wrongly) that nothing small enough to check had ever been asked to show. The definitions themselves are what the protocol and a reviewer check.

A third mode checks what is *shown*. The report card, the tables of kinds of lead and of methods, and the figure beside every lead of the two lead tables are held to what the score reported, and the figure
beside a lead is held to the choice that its definition makes (the first look when its kind has enough leads and the track is large enough to be called blind, then the lists opened in earlier versions,
then the list the methods were built on), made here again from the definition and not taken from the package, and so is whether the method of the lead reads a source that the answers of that list also draw on. Together with the first two modes this closes the chain: a figure on a page is a figure
of the score, and a figure of the score is what two implementations count from the leads and the answers.

The third mode checks what a table or a card should hold as well as what it does: a method with no card, a kind of lead with no row, a row that is there twice while another is missing, and a lead of a kind
the score has never heard of are each said by name, and none stops the recount. On the card it holds to the score the lists and their tracks, every figure of every method and kind, the figure chosen to be
read for each, the check on the published records of CDG, the genes a method speaks for (against the ranking), and the section and place of every kind (against the order fixed before the score).

usage, from the repository root:
    python3 -I scripts/recount_rates.py development     the development list, before the freeze: development.json, development_leads.csv.gz, development_answers.csv.gz
    python3 -I scripts/recount_rates.py score           the score: results.json, test_leads.csv.gz, test_answers.csv.gz
    python3 -I scripts/recount_rates.py shown           the report card and the published tables, against the score

Exit status 0 when every recounted figure agrees, 1 when one does not. It writes nothing.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

OUTPUTS = Path(__file__).resolve().parent.parent / "repurposing_v8" / "outputs" / "benchmark"
PUBLISHED = Path(__file__).resolve().parent.parent / "repurposing_v8" / "public" / "tables"
RANKED = Path(__file__).resolve().parent.parent / "repurposing_v8" / "outputs" / "rank"

# The constants of the specification. They are checked against what the report says it used, so a report that used others is found.
TOP = 10
DRAWS = 10_000
SEED = 20261208
SLOT_SWAP_K = 3
ENOUGH_LEADS, ENOUGH_GROUPS = 20, 8
RULE_OF_THREE = 3.0
Z_ALPHA, Z_POWER = 1.959964, 0.841621
TIERS = ("one", "two or three", "four or more")
ROUNDED_TO = 6


def read_table(path: Path) -> pd.DataFrame:
    """A table written as one file or as shards with an index, the shards put back together and each checked against the hash the index records."""
    index = Path(str(path) + ".shards.json")
    if index.is_file():
        record = json.loads(index.read_text(encoding="utf-8"))
        pieces = []
        for shard in record["shards"]:
            piece = path.parent / shard["name"]
            if hashlib.sha256(piece.read_bytes()).hexdigest() != shard["sha256"]:
                raise SystemExit(f"{shard['name']} does not hash to what {index.name} records")
            pieces.append(pd.read_csv(piece, dtype=str, keep_default_na=False))
        return pd.concat(pieces, ignore_index=True)
    return pd.read_csv(path, dtype=str, keep_default_na=False)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The arithmetic, from the specification
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def percentiles(values: np.ndarray) -> tuple[float, float]:
    ordered = np.sort(values)
    return float(ordered[int(0.025 * len(ordered))]), float(ordered[int(0.975 * len(ordered))])


def draws_of_groups(group_count: int) -> np.ndarray:
    """Whole disease groups drawn with replacement: one row of indices for every draw, from one fixed seed."""
    return np.random.default_rng(SEED).integers(0, group_count, size=(DRAWS, group_count))


def base_rate(tallies: dict[str, tuple[int, int, float]], testable: bool) -> dict:
    """The base rate of a set of leads: every lead counted, its range from resampling whole groups, its lift over what chance would have found, and the label for question one."""
    given = {group: t for group, t in tallies.items() if t[0] > 0}
    leads = sum(t[0] for t in given.values())
    hits = sum(t[1] for t in given.values())
    expected = sum(t[2] for t in given.values())
    out = {"leads": leads, "hits": hits, "groups": len(given), "rate": None, "low": None, "high": None, "group_balanced": None, "expected_hits": 0.0,
           "chance_rate": None, "lift": None, "lift_low": None, "lift_high": None, "enough_to_tell": False}
    if not leads:
        out["label"] = label(out, testable)
        return out
    out.update(expected_hits=expected)
    enough = leads >= ENOUGH_LEADS and len(given) >= ENOUGH_GROUPS
    if enough:
        out.update(rate=hits / leads, group_balanced=sum(t[1] / t[0] for t in given.values()) / len(given),
                   chance_rate=expected / leads if expected else None, lift=hits / expected if expected else None, enough_to_tell=True)
        names = sorted(given)
        group_leads = np.array([given[g][0] for g in names], dtype=np.int64)
        group_hits = np.array([given[g][1] for g in names], dtype=np.int64)
        group_expected = np.array([given[g][2] for g in names], dtype=np.float64)
        picked = draws_of_groups(len(names))
        draw_leads, draw_hits, draw_expected = group_leads[picked].sum(axis=1), group_hits[picked].sum(axis=1), group_expected[picked].sum(axis=1)
        usable = draw_leads > 0
        out["low"], out["high"] = percentiles(draw_hits[usable] / draw_leads[usable])
        has_chance = draw_expected > 0
        if has_chance.any():
            out["lift_low"], out["lift_high"] = percentiles(draw_hits[has_chance] / draw_expected[has_chance])
        if hits == 0:
            out["high"] = max(out["high"], RULE_OF_THREE / leads)
            if out["lift_high"] is not None and expected > 0:
                out["lift_high"] = max(out["lift_high"], RULE_OF_THREE / expected)
    out["label"] = label(out, testable)
    return out


def label(found: dict, testable: bool) -> str:
    if not testable:
        return "cannot be tested"
    if not found["enough_to_tell"] or found["lift_low"] is None or found["lift_high"] is None:
        return "too few to tell"
    if found["lift_low"] > 1.0:
        return "better than guessing"
    if found["lift_high"] < 1.0:
        return "worse than guessing"
    return "not distinguishable from guessing"


def pooled_mean(per_group: dict[str, list[float]]) -> tuple[float | None, float | None, float | None, np.ndarray]:
    """A mean of per-gene values pooled over groups, from [sum, count] per group, with its range from resampling groups and the draws themselves."""
    names = sorted(per_group)
    total = sum(per_group[g][1] for g in names)
    if not names or not total:
        return None, None, None, np.zeros(0)
    sums = np.array([per_group[g][0] for g in names], dtype=np.float64)
    counts = np.array([per_group[g][1] for g in names], dtype=np.int64)
    picked = draws_of_groups(len(names))
    draw_counts = counts[picked].sum(axis=1)
    usable = draw_counts > 0
    values = sums[picked].sum(axis=1)[usable] / draw_counts[usable]
    low, high = percentiles(values)
    return float(sums.sum() / total), low, high, values


def smallest_gap(values: np.ndarray) -> float | None:
    return float((Z_ALPHA + Z_POWER) * np.std(values, ddof=1)) if len(values) >= 2 else None


def sign_flip_p(by_group: dict[str, float]) -> float:
    differences = np.array([by_group[g] for g in sorted(by_group)], dtype=np.float64)
    if not len(differences):
        return 1.0
    observed = differences.mean()
    signs = np.random.default_rng(SEED).integers(0, 2, size=(DRAWS, len(differences))) * 2 - 1
    flipped = (signs * differences).mean(axis=1)
    return float((1 + int((flipped >= observed - 1e-12).sum())) / (1 + DRAWS))


def by_group_sums(genes: list[str], group_of: dict[str, str], value_of) -> dict[str, list[float]]:
    out: dict[str, list[float]] = {}
    for gene in genes:
        total = out.setdefault(group_of[gene], [0.0, 0])
        total[0] += value_of(gene)
        total[1] += 1
    return out


def hit(wanted: set[str], items: list[str]) -> int:
    return int(bool(wanted & set(items)))


def swapped(common: list[str], own: list[str]) -> list[str]:
    keep = list(common[: TOP - SLOT_SWAP_K])
    held = set(keep)
    added = [item for item in own if item not in held][:SLOT_SWAP_K]
    held |= set(added)
    refill = [item for item in common[TOP - SLOT_SWAP_K: TOP] if item not in held][: SLOT_SWAP_K - len(added)]
    return keep + added + refill


def chance_of_ten(counts: list[int], size: int) -> float:
    rates = []
    for count in counts:
        missing = 1.0
        for i in range(TOP):
            missing *= (size - count - i) / (size - i)
        rates.append(1 - missing)
    return sum(rates) / len(rates) if rates else 0.0


def share_of(genes: list[str], group_of: dict[str, str], wanted: dict[str, set[str]], items_of) -> dict:
    """The registered share of version 7, kept as context: the genes with a known treatment among the first ten of a list, pooled over genes, its range from resampling groups."""
    per_group = by_group_sums(genes, group_of, lambda gene: hit(wanted[gene], items_of(gene)[:TOP]))
    share, low, high, _values = pooled_mean(per_group)
    return {"genes": sum(n for _s, n in per_group.values()), "groups": len(per_group), "genes_with_one": int(sum(s for s, _n in per_group.values())), "share": share, "low": low, "high": high,
            "group_balanced": sum(s / n for s, n in per_group.values()) / len(per_group) if per_group else None}


def difference_of(genes: list[str], group_of: dict[str, str], wanted: dict[str, set[str]], items_of, common: dict[str, list[str]]) -> dict:
    """The share of a list minus the share of the common list, with version 7's sign-flip p and the smallest gap it could have seen."""
    per_group = by_group_sums(genes, group_of, lambda gene: hit(wanted[gene], items_of(gene)[:TOP]) - hit(wanted[gene], common[gene][:TOP]))
    share, low, high, values = pooled_mean(per_group)
    by_group = {g: s / n for g, (s, n) in per_group.items()}
    return {"difference": share, "low": low, "high": high, "group_balanced_difference": sum(by_group.values()) / len(by_group) if by_group else None,
            "p": sign_flip_p(by_group), "smallest_gap_detectable": smallest_gap(values)}


def swap_of(genes: list[str], group_of: dict[str, str], wanted: dict[str, set[str]], items_of, common: dict[str, list[str]]) -> dict:
    """Genes gained and lost when the last slots of the common list's first ten are given to the list."""
    deltas = {gene: hit(wanted[gene], swapped(common[gene], items_of(gene))) - hit(wanted[gene], common[gene][:TOP]) for gene in genes}
    per_group = by_group_sums(genes, group_of, deltas.__getitem__)
    share, low, high, values = pooled_mean(per_group)
    return {"genes": len(genes), "groups": len(per_group), "gained": sum(1 for d in deltas.values() if d > 0), "lost": sum(1 for d in deltas.values() if d < 0), "net": sum(deltas.values()),
            "net_share": share, "low": low, "high": high, "p": sign_flip_p({g: s / n for g, (s, n) in per_group.items()}), "smallest_gap_detectable": smallest_gap(values)}


def found_of(genes: list[str], group_of: dict[str, str], answers_of, items_of) -> dict:
    """Of the genes that have an answer of some kind, how many have one among the first ten of a list."""
    with_answers = [gene for gene in genes if answers_of(gene)]
    per_group = by_group_sums(with_answers, group_of, lambda gene: hit(answers_of(gene), items_of(gene)[:TOP]))
    share, low, high, values = pooled_mean(per_group)
    return {"genes": len(with_answers), "groups": len(per_group), "found": int(sum(s for s, _n in per_group.values())), "share": share, "low": low, "high": high,
            "smallest_gap_detectable": smallest_gap(values)}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# One track of one list
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

class Disagreements:
    def __init__(self) -> None:
        self.found: list[str] = []
        self.compared = 0

    def check(self, where: str, mine, reported) -> None:
        """Two integers must be equal; two numbers of which one is a float agree to the rounding the report was written with; anything else, including a missing figure, must be equal."""
        self.compared += 1
        both_numbers = all(isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_)) for v in (mine, reported))
        if both_numbers and not any(isinstance(v, (float, np.floating)) for v in (mine, reported)):
            same = int(mine) == int(reported)
        elif both_numbers:
            same = abs(float(mine) - float(reported)) <= 10 ** -ROUNDED_TO
        else:
            same = mine == reported
        if not same:
            self.found.append(f"{where}: recounted {mine!r}, reported {reported!r}")


def compare_figures(bad: Disagreements, where: str, mine: dict, reported: dict) -> None:
    """Every figure of a group of figures, and a figure that is in one and missing from the other."""
    for key in sorted(set(mine) | set(reported)):
        bad.check(f"{where} {key}", mine.get(key, "(missing)"), reported.get(key, "(missing)"))


def compare_rate(bad: Disagreements, where: str, mine: dict, reported: dict) -> None:
    for key in ("leads", "hits", "groups", "rate", "low", "high", "group_balanced", "expected_hits", "chance_rate", "lift", "lift_low", "lift_high", "enough_to_tell", "label"):
        bad.check(f"{where} {key}", mine[key], reported[key])


# The lists that a method may read as an input, by the name the package gives each one as a resource, and the name the answer table gives the list.
LISTS_READ_AS_INPUTS = {"the development list": "development", "block B": "block_b"}

# The list that was built after the freeze names the source of an answer, or both sources joined by " + " in a fixed order when both support it, and neither source names the resources it draws on. The definition,
# in the words of the package's account of the overlaps, is that a source counts for what it is said to draw on: DrugCentral counts an indication only where the drug has an approval of the FDA, the EMA or the PMDA;
# MeDIC was extracted from the labels of the FDA, the EMA, the PMDA and the CDSCO, with the drug and disease lists of Every Cure as an input. The names are the ones the methods use for their inputs.
# This is a copy of facts and not of code, and a test holds it to the package's table, so that a change in one that is not made in the other is found.
ANSWER_SOURCES_JOINED_BY = " + "
SOURCES_DRAW_ON = {
    "DrugCentral": ("FDA labels and approvals", "EMA assessment reports"),
    "MeDIC": ("FDA labels and approvals", "EMA assessment reports", "Every Cure MATRIX"),
}


def answers_reaching(known: pd.DataFrame) -> dict[str, int]:
    """For each resource, how many known treatments stand for it: recorded as that resource, recorded as one of the sources a joined name joins, or recorded as a source that is said to draw on it.

    An answer is counted once for a resource however many of its sources reach it, because what is counted is answers. For every list but the one built after the freeze this is the plain count of each name.
    """
    reached: dict[str, int] = defaultdict(int)
    for recorded in known["resource"]:
        names = set(str(recorded).split(ANSWER_SOURCES_JOINED_BY))
        for part in tuple(names):
            names |= set(SOURCES_DRAW_ON.get(part, ()))
        for name in names:
            reached[name] += 1
    return dict(reached)


def recount_overlaps(bad: Disagreements, where: str, found: dict, known: pd.DataFrame) -> None:
    """What the answers say about where they came from, against what the report says a method's inputs and the catalogue share with them.

    A method that reads a list has read the answers of that list and no others; a method whose inputs include a resource shares the answers that came from it; and the catalogue every method chooses from
    shares what it shares. Each count is made again here from the `block` and `resource` of each known treatment in the answer table, a source counting for the resources it draws on (see `answers_reaching`).
    """
    by_resource = answers_reaching(known)
    by_block = known["block"].value_counts().to_dict()
    total = len(known)
    for flag in found["catalogue"]["flags"]:
        bad.check(f"{where} catalogue {flag['resource']} answers from it", by_resource.get(flag["resource"], 0), flag["answers_from_it"])
        bad.check(f"{where} catalogue {flag['resource']} answers", total, flag["answers"])
    flagged = {flag["resource"] for flag in found["catalogue"]["flags"]}
    bad.check(f"{where} catalogue sources that the answers share and the report does not flag", [], sorted(r for r in found["catalogue"]["sources"] if by_resource.get(r, 0) and r not in flagged))
    for method, flags in found["ancestry"].items():
        for flag in flags:
            if flag["reads_the_list_itself"]:
                block = LISTS_READ_AS_INPUTS.get(flag["resource"])
                counted = by_block.get(block, 0) if block else f"(a list this recount does not know: {flag['resource']})"
            else:
                counted = by_resource.get(flag["resource"], 0)
            bad.check(f"{where} {method} flag {flag['resource']} answers from it", counted, flag["answers_from_it"])
            bad.check(f"{where} {method} flag {flag['resource']} answers", total, flag["answers"])


def recount_track(bad: Disagreements, where: str, track: str, found: dict, leads: pd.DataFrame, answers: pd.DataFrame, popularity_answers: pd.DataFrame) -> None:
    """Everything one track of one list reports, worked out again from its table of leads and its table of answers."""
    mine = answers[answers["track"] == track]
    known = mine[mine["says"] == "known_treatment"]
    harmful = mine[mine["says"] == "harmful_or_failed"]
    wanted: dict[str, set[str]] = defaultdict(set)
    particular: dict[str, set[str]] = defaultdict(set)
    by_tier: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    group_of: dict[str, str] = {}
    tier_of: dict[tuple[str, str], str] = {}
    for row in known.itertuples():
        wanted[row.gene].add(row.item)
        group_of[row.gene] = row.group
        tier_of[(row.gene, row.item)] = row.tier
        by_tier[row.gene][row.tier].add(row.item)
        if row.shared == "0":
            particular[row.gene].add(row.item)
    harmful_of: dict[str, set[str]] = defaultdict(set)
    for row in harmful.itertuples():
        harmful_of[row.gene].add(row.item)
    genes = sorted(wanted)
    size = found["catalogue_size"]
    chance = {gene: len(wanted[gene]) / size for gene in genes}

    bad.check(f"{where} genes_tested", len(genes), found["genes_tested"])
    bad.check(f"{where} disease_groups", len(set(group_of.values())), found["disease_groups"])
    bad.check(f"{where} known_treatments", len(known), found["known_treatments"])
    bad.check(f"{where} distinct_treatments", len(set(known["item"])), found["distinct_treatments"])
    bad.check(f"{where} harmful_pairs", len(harmful), found["harmful_pairs"])
    bad.check(f"{where} chance_of_ten", chance_of_ten([len(wanted[gene]) for gene in genes], size), found["chance_of_ten"])
    if "ancestry" in found:
        recount_overlaps(bad, where, found, known)

    # The table of leads is checked against the table of answers before anything is counted from it.
    rows = leads[leads["track"] == track].copy()
    rows["place"] = rows["place"].astype(int)
    rows["hit"] = rows["hit"].astype(int)
    rows["strength"] = rows["strength"].astype(float)
    for row in rows.itertuples():
        method, _, own_grade = row.kind.partition("/")
        grades = found["methods"][method]["grades"]
        if row.grade_shown not in grades or grades.index(row.grade_shown) < grades.index(own_grade):
            bad.found.append(f"{where} lead {row.gene} {row.item}: shown at grade {row.grade_shown!r}, which is neither the grade its method gave ({own_grade!r}) nor a lower one")
        right = int(row.item in wanted.get(row.gene, ()))
        if row.hit != right:
            bad.found.append(f"{where} lead {row.gene} {row.item}: marked {row.hit} but the answers say {right}")
        elif row.tier != tier_of.get((row.gene, row.item), ""):
            bad.found.append(f"{where} lead {row.gene} {row.item}: tier {row.tier!r} but the answer is {tier_of.get((row.gene, row.item), '')!r}")
        if row.gene in chance and abs(float(row.chance) - chance[row.gene]) > 1e-8:
            bad.found.append(f"{where} lead {row.gene} {row.item}: chance {row.chance} but the answers say {chance[row.gene]:.8f}")
    for gene, frame in rows.groupby("gene"):
        if sorted(frame["place"]) != list(range(1, len(frame) + 1)):
            bad.found.append(f"{where} {gene}: the places of its leads are not 1 to {len(frame)}")

    def tallies_of(frame: pd.DataFrame) -> dict[str, tuple[int, int, float]]:
        out: dict[str, list] = {}
        for row in frame.itertuples():
            total = out.setdefault(group_of.get(row.gene, row.group), [0, 0, 0.0])
            total[0] += 1
            total[1] += row.hit
            total[2] += chance.get(row.gene, 0.0)
        return {group: (t[0], t[1], t[2]) for group, t in out.items()}

    def methods_of(row) -> set[str]:
        return {row.kind.partition("/")[0]} | {kind.partition("/")[0] for kind in row.also_by.split(";") if kind}

    # Every kind of lead is counted on the leads credited to it, and every method on every lead it proposed.
    for kind, card in found["kinds"].items():
        of_this_kind = rows[rows["kind"] == kind]
        compare_rate(bad, f"{where} kind {kind}", base_rate(tallies_of(of_this_kind), card["testable"]), card)
        bad.check(f"{where} kind {kind} lowered_by_the_register", int((of_this_kind["grade_shown"] != kind.partition("/")[2]).sum()), card["lowered_by_the_register"])
    unknown = sorted(set(rows["kind"]) - set(found["kinds"]))
    bad.check(f"{where} kinds shown that the report has no card for", [], unknown)
    shown_by_gene = {gene: frame.sort_values("place") for gene, frame in rows.groupby("gene")}

    def own_list(method: str, gene: str) -> list[str]:
        if gene not in shown_by_gene:
            return []
        grades = found["methods"][method]["grades"]
        mine_here = []
        for row in shown_by_gene[gene].itertuples():
            if method not in methods_of(row):
                continue
            if row.kind.partition("/")[0] == method:
                grade, number = row.kind.partition("/")[2], -row.strength
            else:
                grade = next(kind.partition("/")[2] for kind in row.also_by.split(";") if kind.partition("/")[0] == method)
                number = 0.0
            mine_here.append((grades.index(grade), number, row.item))
        return [item for _, _, item in sorted(mine_here)]

    def together_list(gene: str) -> list[str]:
        return list(shown_by_gene[gene]["item"]) if gene in shown_by_gene else []

    # The comparison list: items used by the most other disease groups, the gene's own group left out, from the lists popularity is counted over.
    used_by: dict[str, set[str]] = defaultdict(set)
    for row in popularity_answers[(popularity_answers["track"] == track) & (popularity_answers["says"] == "known_treatment")].itertuples():
        used_by[row.item].add(row.group)
    common: dict[str, list[str]] = {}
    for gene in genes:
        ranked = sorted(used_by, key=lambda item: (-len(used_by[item] - {group_of[gene]}), item))
        common[gene] = [item for item in ranked if used_by[item] - {group_of[gene]}]

    lists = {name: (lambda gene, m=name: own_list(m, gene)) for name in found["methods"]}
    lists["every method together"] = together_list
    for name, card in {**found["methods"], "every method together": found["every method together"]}.items():
        lists_of = lists[name]
        proposals = rows if name == "every method together" else rows[[name in methods_of(row) for row in rows.itertuples()]]
        compare_rate(bad, f"{where} {name}", base_rate(tallies_of(proposals), card["testable"]), card["base_rate"])
        bad.check(f"{where} {name} genes_with_a_lead", sum(1 for gene in genes if lists_of(gene)), card["genes_with_a_lead"])

        # The registered share, kept as context, and the difference from the common list.
        compare_figures(bad, f"{where} {name} share", share_of(genes, group_of, wanted, lists_of), card["share_in_first_ten"])
        compare_figures(bad, f"{where} {name} difference", difference_of(genes, group_of, wanted, lists_of, common), card["compared_with_the_common_list"])
        compare_figures(bad, f"{where} {name} slot swap", swap_of(genes, group_of, wanted, lists_of, common), card["slot_swap"])

        # The answers particular to one disease, and every tier of popularity, found in the first ten.
        compare_figures(bad, f"{where} {name} particular", found_of(genes, group_of, lambda gene: particular.get(gene, set()), lists_of), card["particular"])
        for tier in TIERS:
            compare_figures(bad, f"{where} {name} tier {tier}", found_of(genes, group_of, lambda gene, t=tier: by_tier.get(gene, {}).get(t, set()), lists_of), card["tiers"][tier])

        counted_by_tier: dict[str, int] = defaultdict(int)
        for row in proposals.itertuples():
            if row.hit:
                counted_by_tier[row.tier] += 1
        for tier in TIERS:
            bad.check(f"{where} {name} hits in tier {tier}", counted_by_tier.get(tier, 0), card["hits_by_tier"][tier])

    # The comparison list itself, which is measured on the same figures as a method and has no base rate.
    common_card = found["the treatments other diseases use"]
    bad.check(f"{where} common genes_with_a_lead", sum(1 for gene in genes if common[gene]), common_card["genes_with_a_lead"])
    common_of = common.__getitem__
    compare_figures(bad, f"{where} common share", share_of(genes, group_of, wanted, common_of), common_card["share_in_first_ten"])
    compare_figures(bad, f"{where} common particular", found_of(genes, group_of, lambda gene: particular.get(gene, set()), common_of), common_card["particular"])
    for tier in TIERS:
        compare_figures(bad, f"{where} common tier {tier}", found_of(genes, group_of, lambda gene, t=tier: by_tier.get(gene, {}).get(t, set()), common_of), common_card["tiers"][tier])

    # What was shown that is known to be harmful or to have failed.
    for name in found["methods"]:
        bad.check(f"{where} {name} harmful shown", sum(len(harmful_of.get(gene, set()) & set(lists[name](gene)[:TOP])) for gene in genes), found["harmful_shown_in_the_first_ten"][name])
    bad.check(f"{where} together harmful shown", sum(len(harmful_of.get(gene, set()) & set(together_list(gene)[:TOP])) for gene in genes), found["harmful_shown_in_the_first_ten"]["every method together"])


def recount_family(bad: Disagreements, name: str, report: dict, leads: pd.DataFrame, answers: pd.DataFrame) -> None:
    """One list, or one family of lists: every track of it, with popularity counted over the lists the report says it was counted over."""
    in_family = answers[answers["family"] == name]
    popularity = answers[answers["block"].isin(report["popularity_over"])]
    for track, found in report["tracks"].items():
        recount_track(bad, f"{name} {track}", track, found, leads[leads["family"] == name], in_family, popularity)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is shown
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

# The lists a reader should trust most first. The first look is read only when its track is large enough to be called blind.
BY_TRUST = ("first_look", "seen_before", "development")
TOO_FEW = "too few to tell"
NO_LEAD = "no lead of this kind was shown for a test gene"
NOT_APPLICABLE = "not applicable"
LEAD_TABLES = {"approved_drug_leads": "drug", "nutrient_leads": "nutrient"}
FIGURE_COLUMNS = (("base_rate", "rate"), ("range_low", "low"), ("range_high", "high"), ("chance_rate", "chance_rate"), ("lift", "lift"), ("lift_low", "lift_low"), ("lift_high", "lift_high"))


def read_published(folder: Path, name: str) -> pd.DataFrame:
    """A published table, whether it is one file or the parts of one, put back in order."""
    single = folder / f"{name}.csv"
    if single.is_file():
        return pd.read_csv(single, dtype=str, keep_default_na=False)
    parts = sorted(folder.glob(f"{name}_part_*_of_*.csv"))
    if not parts:
        raise SystemExit(f"{name} is not published in {folder}")
    return pd.concat([pd.read_csv(part, dtype=str, keep_default_na=False) for part in parts], ignore_index=True)


def chosen(by_family: dict[str, dict], blind: dict[str, bool]) -> tuple[str | None, str | None, dict]:
    """Which list a figure beside a lead is read from, by its definition: the most trusted list on which the kind has enough leads to be told, and when none has, nothing is chosen and the counts are those of the
    list that holds the most leads (the more trusted of two that hold as many). Returns the list chosen, the list the counts come from, and the figures."""
    for family in BY_TRUST:
        if by_family[family]["enough_to_tell"] and (family != "first_look" or blind[family]):
            return family, family, by_family[family]
    held = [(by_family[family]["leads"], -place, family) for place, family in enumerate(BY_TRUST) if by_family[family]["leads"]]
    if held:
        family = max(held)[2]
        return None, family, by_family[family]
    return None, None, by_family[BY_TRUST[0]]


def same_text_or_number(bad: Disagreements, where: str, shown, reported) -> None:
    """A cell of a published table against a figure of the report: a number to the rounding the report was written with, and words as they are."""
    if isinstance(reported, (int, float)) and not isinstance(reported, bool):
        try:
            bad.check(where, float(shown), float(reported))
        except ValueError:
            bad.found.append(f"{where}: shown {shown!r}, reported {reported!r}")
            bad.compared += 1
    else:
        bad.check(where, shown, reported if reported is not None else TOO_FEW)


TRACKS = ("drug", "nutrient")


def same_json(bad: Disagreements, where: str, shown, reported) -> None:
    """Two things of the report that must be the same whatever they are made of: a number, a sentence, a list, a nest of both."""
    bad.check(where, json.dumps(shown, sort_keys=True), json.dumps(reported, sort_keys=True))


def same_names(bad: Disagreements, where: str, shown, reported) -> None:
    """Two collections of names that must hold the same names once each. What the one lacks and the other has is said by name, and so is a name that is there twice; a count alone would pass a table
    that repeats one row and leaves another out."""
    shown, reported = list(shown), list(reported)
    bad.compared += 1
    for name in sorted(set(reported) - set(shown), key=str):
        bad.found.append(f"{where}: {name} is missing from what is shown")
    for name in sorted(set(shown) - set(reported), key=str):
        bad.found.append(f"{where}: {name} is shown and the score does not have it")
    for name in sorted({name for name in shown if shown.count(name) > 1}, key=str):
        bad.found.append(f"{where}: {name} is shown twice")


def recount_lists_of_the_card(bad: Disagreements, results: dict, card: dict) -> None:
    """What the card says each family of lists is, and what each track of it holds, against the score."""
    same_names(bad, "card: the families of lists", card["lists"], results["lists"])
    for family, found in card["lists"].items():
        held = results["lists"].get(family)
        if held is None:
            continue
        for key in ("status", "says", "lists", "how_each_list_was_used", "answer_key", "popularity_over"):
            same_json(bad, f"card {family} {key}", found[key], held[key])
        for track, shown in found["tracks"].items():
            scored = held["tracks"][track]
            for key in ("genes_tested", "disease_groups", "known_treatments", "distinct_treatments", "harmful_pairs", "catalogue_size", "chance_of_ten", "floor", "can_be_called_blind", "blind"):
                same_json(bad, f"card {family} {track} {key}", shown[key], scored[key])
            same_json(bad, f"card {family} {track} what_guessing_means", shown["what_guessing_means"], scored["catalogue"]["what_guessing_means"])
            same_json(bad, f"card {family} {track} every_method_together", shown["every_method_together"], scored["every method together"])
            same_json(bad, f"card {family} {track} the_common_list", shown["the_common_list"], scored["the treatments other diseases use"])


def recount_methods_of_the_card(bad: Disagreements, results: dict, card: dict, order: dict, ranking: dict) -> None:
    """Every method of the score has a card, and each card holds its figures, its kinds of lead, the figure chosen to be read for each, the section and place of each kind, and its check on the published records of CDG."""
    held = {family: {track: results["lists"][family]["tracks"][track] for track in TRACKS} for family in BY_TRUST}
    flags = {track: {family: held[family][track]["can_be_called_blind"] for family in BY_TRUST} for track in TRACKS}
    names = [method_card["method"] for method_card in card["cards"]]
    for family in BY_TRUST:
        for track in TRACKS:
            same_names(bad, f"card: the methods of the score on {family} {track}", names, held[family][track]["methods"])
    kinds_of_the_score = sorted({kind for family in BY_TRUST for track in TRACKS for kind in held[family][track]["kinds"]})
    same_names(bad, "card: the kinds of lead of every method", [kind["kind"] for method_card in card["cards"] for kind in method_card["kinds_of_lead"]], kinds_of_the_score)
    records = results["the_published_cdg_records"]
    same_json(bad, "card the published records of CDG label", card["the_published_records_of_cdg"]["label"], records["label"])
    same_json(bad, "card the published records of CDG records", card["the_published_records_of_cdg"]["records"], records["records"])

    for method_card in card["cards"]:
        name = method_card["method"]
        if name not in held["development"]["drug"]["methods"]:
            continue                      # already said, by name, above
        same_names(bad, f"card {name}: the kinds of lead", [kind["kind"] for kind in method_card["kinds_of_lead"]], [kind for kind in kinds_of_the_score if kind.partition("/")[0] == name])
        for family in BY_TRUST:
            for track in TRACKS:
                for key, value in held[family][track]["methods"][name].items():
                    same_json(bad, f"card {name} {family} {track} {key}", method_card["by_list"][family][track].get(key, "(missing)"), value)
        for track in TRACKS:
            by_family = {family: held[family][track]["methods"][name]["base_rate"] for family in BY_TRUST}
            family, counted_on, figures = chosen(by_family, flags[track])
            same_json(bad, f"card {name} headline {track}", method_card["headline"][track], {"family": family, "counted_on": counted_on, "figures": figures})
            asked = method_card["cdg_check"][track]
            scored = records["tracks"][track]
            mine = scored["methods"][name]["share_in_first_ten"]
            for key, value in (
                ("genes", mine["genes"]), ("disease_groups", mine["groups"]), ("genes_with_one_in_the_first_ten", mine["genes_with_one"]), ("share", mine["share"]), ("low", mine["low"]), ("high", mine["high"]),
                ("common_list_genes_with_one", scored["the treatments other diseases use"]["share_in_first_ten"]["genes_with_one"]),
                ("every_method_together_genes_with_one", scored["every method together"]["share_in_first_ten"]["genes_with_one"]), ("label", records["label"]),
            ):
                same_json(bad, f"card {name} cdg_check {track} {key}", asked[key], value)
        same_json(bad, f"card {name} speaks_for_cdg_genes", method_card["speaks_for_cdg_genes"], ranking["genes_per_method"].get(name, 0))
        same_json(bad, f"card {name} of_cdg_genes", method_card["of_cdg_genes"], ranking["genes"])

        main_kind = {track: False for track in TRACKS}
        for kind in method_card["kinds_of_lead"]:
            for family in BY_TRUST:
                for track in TRACKS:
                    scored_kind = held[family][track]["kinds"].get(kind["kind"], "(missing)")
                    same_json(bad, f"card {kind['kind']} {family} {track}", kind["by_list"][family][track], scored_kind)
            for track in TRACKS:
                by_family = {family: held[family][track]["kinds"].get(kind["kind"]) for family in BY_TRUST}
                if None not in by_family.values():
                    family, counted_on, figures = chosen(by_family, flags[track])
                    same_json(bad, f"card {kind['kind']} headline {track}", kind["headline"][track], {"family": family, "counted_on": counted_on, "figures": figures})
                # The fixed order says which kinds are main and where each stands; a kind it does not name is exploratory and goes after those it does.
                ordered = order["order"].get(track, [])
                exploratory = kind["kind"] in order["exploratory"].get(track, []) or kind["kind"] not in ordered
                main_kind[track] = main_kind[track] or not exploratory
                same_json(bad, f"card {kind['kind']} {track} section", kind["section"][track], "exploratory" if exploratory else "main list")
                bad.check(f"card {kind['kind']} {track} is named by the fixed order", kind["kind"] in ordered, True)
                if kind["kind"] in ordered:
                    same_json(bad, f"card {kind['kind']} {track} place", kind["place"][track], ordered.index(kind["kind"]))
        for track in TRACKS:
            same_json(bad, f"card {name} has_a_main_kind {track}", method_card["has_a_main_kind"][track], main_kind[track])


def recount_shown(bad: Disagreements, results: dict, outputs: Path, published: Path, ranking: Path) -> None:
    """The report card, the tables of methods and kinds, and the figure beside every lead, each held to the score. What the card holds is checked, and so is what it should hold and does not."""
    card = json.loads((outputs / "report_card.json").read_text(encoding="utf-8"))
    order = json.loads((outputs / "kinds_order.json").read_text(encoding="utf-8"))
    summary = json.loads((ranking / "summary.json").read_text(encoding="utf-8"))["cdg_genes"]
    recount_lists_of_the_card(bad, results, card)
    recount_methods_of_the_card(bad, results, card, order, summary)

    statuses = {family: results["lists"][family]["status"] for family in BY_TRUST}
    blind = {track: {family: results["lists"][family]["tracks"][track]["can_be_called_blind"] for family in BY_TRUST} for track in TRACKS}

    # The table of kinds: one row for every kind on every list and track, with the figures of the score and nothing else.
    kinds = read_published(published, "kinds_of_lead")
    by_name = {(f, t, kind): figures for f in BY_TRUST for t in TRACKS for kind, figures in results["lists"][f]["tracks"][t]["kinds"].items()}
    same_names(bad, "kinds_of_lead: the rows (list, track, kind)", list(zip(kinds["family"], kinds["track"], kinds["kind"])), by_name)
    for row in kinds.itertuples():
        figures = by_name.get((row.family, row.track, row.kind))
        if figures is None:
            continue                      # said, by name, above
        where = f"kinds_of_lead {row.family} {row.track} {row.kind}"
        bad.check(f"{where} leads", int(row.leads), figures["leads"])
        bad.check(f"{where} known_treatments", int(row.known_treatments), figures["hits"])
        bad.check(f"{where} disease_groups", int(row.disease_groups), figures["groups"])
        bad.check(f"{where} question_one", row.question_one, figures["label"])
        for column, key in FIGURE_COLUMNS:
            same_text_or_number(bad, f"{where} {column}", getattr(row, column), figures[key] if figures[key] is not None else figures["label"])

    # The table of methods is the scorecard of the score with one column added.
    scorecard = pd.read_csv(outputs / "scorecard.csv", dtype=str, keep_default_na=False)
    methods = read_published(published, "method_report_card")
    bad.check("method_report_card rows", len(methods), len(scorecard))
    bad.check("method_report_card columns", list(methods.columns[:len(scorecard.columns)]), list(scorecard.columns))
    for column in scorecard.columns:
        for place, (shown_cell, reported_cell) in enumerate(zip(methods[column], scorecard[column])):
            bad.check(f"method_report_card row {place} {column}", shown_cell, reported_cell)

    # The figure beside every lead of the two lead tables, against the choice made again from its definition.
    said_once: set[tuple[str, str, str]] = set()
    for table, track in LEAD_TABLES.items():
        rows = read_published(published, table)
        leads = rows[rows["what_this_is"] == "lead"]
        for row in leads.itertuples():
            kind = f"{row.method}/{row.kind_of_lead}"
            where = f"{table} {row.gene} {row.item} {kind}"
            by_family = {f: results["lists"][f]["tracks"][track]["kinds"].get(kind) for f in BY_TRUST}
            if None in by_family.values():
                bad.compared += 1
                bad.found.append(f"{where}: the score has no kind {kind}")
                continue
            family, counted_on, figures = chosen(by_family, blind[track])
            bad.check(f"{where} figure_from", row.figure_from, statuses[counted_on] if counted_on else NO_LEAD)
            bad.check(f"{where} figure_is_blind", row.figure_is_blind, "yes" if family == "first_look" else "no")
            bad.check(f"{where} leads_judged", int(row.leads_judged), figures["leads"])
            # Whether the method of the lead reads a source that the answers of the list its figure was counted on also draw on: from the flags the score holds for that method on that list, the counts of every one of which
            # `recount_overlaps` makes again from the answers, and not from the card or the package. Where the figure was counted on no list there is nothing to overlap.
            held_flags = results["lists"][counted_on]["tracks"][track].get("ancestry") if counted_on else None
            if counted_on is None:
                bad.check(f"{where} possible_overlap", row.possible_overlap, NOT_APPLICABLE)
            elif held_flags is None or row.method not in held_flags:
                # Said once for the list, the track and the method, however many leads are counted on them, so that one cause is one line and not thousands that hide it.
                cause = (counted_on, track, row.method if held_flags is not None else "")
                if cause not in said_once:
                    said_once.add(cause)
                    bad.compared += 1
                    named = f"the method {row.method} on {counted_on} {track}" if held_flags is not None else f"any method on {counted_on} {track}"
                    bad.found.append(f"{table}: the score holds no flags, not even an empty list of them, for {named}, so the overlap beside the leads counted there cannot be held to it")
            else:
                bad.check(f"{where} possible_overlap", row.possible_overlap, "yes" if any(flag["answers_from_it"] > 0 for flag in held_flags[row.method]) else "no")
            bad.check(f"{where} of_those_known_treatments", int(row.of_those_known_treatments), figures["hits"])
            if family is None:
                for column, _key in FIGURE_COLUMNS:
                    bad.check(f"{where} {column}", getattr(row, column), TOO_FEW)
                bad.check(f"{where} question_one", row.question_one, figures["label"])
            else:
                for column, key in FIGURE_COLUMNS:
                    same_text_or_number(bad, f"{where} {column}", getattr(row, column), figures[key])
                bad.check(f"{where} question_one", row.question_one, figures["label"])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("which", choices=["development", "score", "shown"])
    ap.add_argument("--folder", type=Path, default=OUTPUTS, help="where the scorer wrote its files")
    ap.add_argument("--tables", type=Path, default=PUBLISHED, help="where the published tables are, for the mode that checks what is shown")
    ap.add_argument("--ranking", type=Path, default=RANKED, help="where the ranking wrote its summary, for the mode that checks what is shown")
    args = ap.parse_args(argv)

    if args.which == "shown":
        results = json.loads((args.folder / "results.json").read_text(encoding="utf-8"))
        bad = Disagreements()
        recount_shown(bad, results, args.folder, args.tables, args.ranking)
        for line in bad.found[:60]:
            print(line)
        if len(bad.found) > 60:
            print(f"... and {len(bad.found) - 60} more")
        print(f"compared {bad.compared:,} figures of the report card and of the published tables with the score: " + ("every one agrees" if not bad.found else f"{len(bad.found)} differ"))
        return 1 if bad.found else 0

    names = {"development": ("development.json", "development_leads.csv.gz", "development_answers.csv.gz"), "score": ("results.json", "test_leads.csv.gz", "test_answers.csv.gz")}[args.which]
    report = json.loads((args.folder / names[0]).read_text(encoding="utf-8"))
    leads = read_table(args.folder / names[1])
    answers = read_table(args.folder / names[2])
    families = {"development": report["list"]} if args.which == "development" else dict(report["lists"])
    families["cdg_published"] = report["the_published_cdg_records"]

    bad = Disagreements()
    for name, found in families.items():
        recount_family(bad, name, found, leads, answers)
    for line in bad.found[:60]:
        print(line)
    if len(bad.found) > 60:
        print(f"... and {len(bad.found) - 60} more")
    print(f"recounted {bad.compared:,} figures from {len(leads):,} leads and {len(answers):,} answers: " + ("every one agrees" if not bad.found else f"{len(bad.found)} differ"))
    return 1 if bad.found else 0


if __name__ == "__main__":
    sys.exit(main())
