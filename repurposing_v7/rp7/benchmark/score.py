#!/usr/bin/env python3
"""What each method is worth, measured on what is actually shown, and said in counts a reader can check.

This is the only module in the package allowed to name the evaluation blocks that were opened in earlier versions. Nothing else can see them, so nothing else can be fitted to them.

**What is measured is what is shown.** The same `nominate` that builds a gene page is what is scored here, with the published-evidence overlay switched off and the gene's own
disease group held out. Version 6 scored a ranker that never decided what appeared on a page, so no figure on the pages had been tested and no figure from the benchmark described them.

**Four questions, four measures, no single score.** A single number hides which question it answers.

| The question a reader has | The measure |
| --- | --- |
| does the method say anything for this gene? | the share of test genes it offers a lead for |
| is a known treatment near the top? | the share of genes with a known treatment in the first ten leads |
| how often is a lead it shows right? | known treatments among the leads shown, as "at least", because the key is incomplete |
| does it put forward things known to be harmful? | the share of the harmful-or-failed pairs it shows |

**The bar is not chance.** A list of the treatments that the most other diseases use already puts a known treatment in the first ten for a large share of genes, while knowing
nothing about the disease in front of it. Every method is compared with that list, and the comparison is the registered test. Three quarters of the answers are treatments some other
disease also uses, so the same measures are also computed on only the answers particular to their own disease, which is where a method has to show it knows something.

**What this cannot tell anyone.** No CDG gene is in any answer key, so nothing measured here is about CDG. Every block had been opened before this version was designed,
so every figure is an upper limit and none of it is blind. Both sentences go on the public page beside the numbers.
"""
from __future__ import annotations

import math
import random
from collections import defaultdict
from dataclasses import dataclass

from .. import known, library, nominate, paths, rules
from ..engines import borrowed
from . import truth

# Where each answer key lives. This module is the only one that may name the two that were opened.
BLOCKS = {
    "development": paths.TRUTH / "development.csv",
    "block_b": paths.TRUTH / "block_b.csv",
    "block_c": paths.USED_BLOCKS / "block_c.csv",
    "block_d": paths.USED_BLOCKS / "block_d.csv",
}
HOW_EACH_BLOCK_WAS_USED = {
    "development": "used to build the methods",
    "block_b": "used to judge the fixes between versions",
    "block_c": "opened in version 4",
    "block_d": "opened in version 5",
}

TOP = 10
DRAWS = 10_000
SEED = 20261207
# Below this a bin has too few leads behind it for a rate to mean anything, and counts are shown instead.
ENOUGH_LEADS, ENOUGH_GROUPS = 20, 8
# Pseudo-counts for the shrunk estimate of a bin's precision, carried over from the version that measured it.
SHRINKAGE = 10
# No disease group may contribute more leads than this to one bin's precision, so one well-studied disease cannot set it.
MOST_FROM_ONE_GROUP = 5


@dataclass(frozen=True)
class Measured:
    entry: str                  # a method and grade, a whole method, or a comparison list
    kind: str                   # method or comparison
    track: str
    genes_tested: int
    groups_tested: int
    known_treatments: int
    genes_with_a_lead: int
    leads_shown: int
    leads_that_are_known: int
    treatments_listed: int
    genes_hit_top: int
    top_rate: float
    top_low: float
    top_high: float
    particular_genes: int
    particular_hits: int
    harmful_pairs: int
    harmful_shown: int

    @property
    def precision_at_least(self) -> float:
        return self.leads_that_are_known / self.leads_shown if self.leads_shown else 0.0


def answer_key() -> truth.Key:
    return truth.build(BLOCKS)


def _held_out(group: str):
    """The package as it would be if one disease group had never been recorded: the borrowing method may not use it, and nothing else reads the key at all."""
    def established(gene: str):
        return frozenset() if known.group(gene) == group else known.established(gene)
    return established


def leads_for(gene: str, track: str) -> list:
    """What would be shown for this gene, with its own disease group held out and the published-evidence overlay off."""
    established = _held_out(known.group(gene))
    out = []
    for nomination in nominate.nominate(gene, established=established):
        if nomination.shown and nomination.candidate.track == track:
            out.append(nomination)
    return out


def _ordered(found: list) -> list:
    """The order a reader sees: by how direct the reasoning is, then by the method's own number, then by name, so the order never depends on a dictionary."""
    return sorted(found, key=lambda n: (nominate.how_direct(n.candidate), -n.candidate.strength, n.candidate.item))


def common_treatments(key: truth.Key, track: str) -> dict[str, list[str]]:
    """The comparison list: the items used by the most other disease groups, with the gene's own group left out.

    It knows nothing about the disease in front of it, and it is a strong list. Beating it is the test.
    """
    groups_using: dict[str, set[str]] = defaultdict(set)
    for answer in key.treatments(track):
        groups_using[answer.item].add(answer.group)
    out: dict[str, list[str]] = {}
    for gene in key.genes(track):
        own = known.group(gene)
        ranked = sorted(groups_using, key=lambda item: (-len(groups_using[item] - {own}), item))
        out[gene] = [item for item in ranked if groups_using[item] - {own}]
    return out


def _bootstrap(values_by_group: dict[str, list[float]], draws: int, seed: int) -> tuple[float, float]:
    """A range for a mean, resampling whole disease groups, because two genes of one disorder are not two independent facts."""
    groups = sorted(values_by_group)
    if not groups:
        return 0.0, 0.0
    rng = random.Random(seed)
    means = []
    for _ in range(draws):
        picked = [rng.choice(groups) for _ in groups]
        values = [v for group in picked for v in values_by_group[group]]
        means.append(sum(values) / len(values) if values else 0.0)
    means.sort()
    return means[int(0.025 * len(means))], means[int(0.975 * len(means))]


def _group_balanced(values_by_group: dict[str, list[float]]) -> float:
    if not values_by_group:
        return 0.0
    return sum(sum(v) / len(v) for v in values_by_group.values()) / len(values_by_group)


def measure(entry: str, kind: str, track: str, ranked_for: dict[str, list[str]], key: truth.Key,
            shown_counts: dict[str, int] | None = None) -> Measured:
    """One entry, one track, every measure, from the ranked list it would show for each gene."""
    treatments = key.by_gene(track)
    genes = key.genes(track)
    harmful_by_gene: dict[str, set[str]] = defaultdict(set)
    for answer in key.harmful(track):
        harmful_by_gene[answer.gene].add(answer.item)
    particular = {gene: {a.item for a in key.treatments(track) if a.gene == gene and not a.shared} for gene in genes}

    hits_by_group: dict[str, list[float]] = defaultdict(list)
    genes_hit = listed = leads = right = with_a_lead = 0
    particular_genes = particular_hits = harmful_shown = 0
    harmful_total = sum(len(items) for items in harmful_by_gene.values())

    for gene in genes:
        ranked = ranked_for.get(gene, [])
        wanted = treatments[gene]
        top = ranked[:TOP]
        hit = 1.0 if wanted & set(top) else 0.0
        hits_by_group[known.group(gene)].append(hit)
        genes_hit += int(hit)
        with_a_lead += int(bool(ranked))
        listed += len(wanted & set(ranked))
        leads += len(top) if shown_counts is None else min(shown_counts.get(gene, 0), TOP)
        right += len(wanted & set(top))
        harmful_shown += len(harmful_by_gene[gene] & set(top))
        if particular[gene]:
            particular_genes += 1
            particular_hits += int(bool(particular[gene] & set(top)))

    low, high = _bootstrap(hits_by_group, DRAWS, SEED)
    return Measured(
        entry=entry, kind=kind, track=track,
        genes_tested=len(genes), groups_tested=len(key.groups(track)),
        known_treatments=len(key.treatments(track)),
        genes_with_a_lead=with_a_lead, leads_shown=leads, leads_that_are_known=right,
        treatments_listed=listed, genes_hit_top=genes_hit,
        top_rate=_group_balanced(hits_by_group), top_low=low, top_high=high,
        particular_genes=particular_genes, particular_hits=particular_hits,
        harmful_pairs=harmful_total, harmful_shown=harmful_shown,
    )


def expected_by_chance(key: truth.Key, track: str) -> float:
    """What picking ten at random would find, worked out rather than simulated."""
    size = len(library.items(track))
    treatments = key.by_gene(track)
    rates = []
    for gene, wanted in treatments.items():
        missing = 1.0
        for i in range(TOP):
            missing *= (size - len(wanted) - i) / (size - i)
        rates.append(1 - missing)
    return sum(rates) / len(rates) if rates else 0.0


def sign_flip(method: dict[str, float], comparison: dict[str, float], draws: int, seed: int) -> float:
    """How often the difference between a method and the comparison list could have come out this way by chance, counting each disease group once."""
    groups = sorted(set(method) & set(comparison))
    differences = [method[g] - comparison[g] for g in groups]
    observed = sum(differences) / len(differences) if differences else 0.0
    if not differences:
        return 1.0
    rng = random.Random(seed)
    at_least_as_big = 0
    for _ in range(draws):
        flipped = sum(d if rng.random() < 0.5 else -d for d in differences) / len(differences)
        at_least_as_big += int(flipped >= observed)
    return (1 + at_least_as_big) / (1 + draws)


def bin_precision(key: truth.Key) -> dict[str, dict]:
    """How often a lead of each kind turns out to be a known treatment, with the gene's own disease group left out, and nothing read from a bin too small to say.

    The estimate is pulled towards the method's own rate, and no disease group may contribute more than a few leads, so one well-studied disease cannot set a bin's number.
    """
    per_bin: dict[str, dict[str, list[int]]] = defaultdict(lambda: defaultdict(list))
    for track in (library.DRUG, library.NUTRIENT):
        treatments = key.by_gene(track)
        for gene, wanted in treatments.items():
            for nomination in leads_for(gene, track):
                per_bin[nomination.candidate.bin][known.group(gene)].append(int(nomination.candidate.item in wanted))

    method_rate: dict[str, tuple[int, int]] = defaultdict(lambda: (0, 0))
    capped: dict[str, tuple[int, int, int]] = {}
    for name, by_group in per_bin.items():
        hits = total = 0
        for outcomes in by_group.values():
            kept = sorted(outcomes, reverse=True)[:MOST_FROM_ONE_GROUP]
            hits += sum(kept)
            total += len(kept)
        capped[name] = (hits, total, len(by_group))
        method = name.split("/")[0]
        was = method_rate[method]
        method_rate[method] = (was[0] + hits, was[1] + total)

    out: dict[str, dict] = {}
    for name, (hits, total, groups) in sorted(capped.items()):
        method = name.split("/")[0]
        rate = method_rate[method][0] / method_rate[method][1] if method_rate[method][1] else 0.0
        estimate = (hits + SHRINKAGE * rate) / (total + SHRINKAGE) if total else rate
        tested = total >= ENOUGH_LEADS and groups >= ENOUGH_GROUPS
        out[name] = {
            "leads": total, "known_treatments_among_them": hits, "disease_groups": groups,
            "about_one_in": round(1 / estimate) if estimate > 0 else None,
            "estimate": round(estimate, 5),
            "low": round(_beta_low(hits, total), 5) if tested else None,
            "enough_to_tell": tested,
        }
    return out


def _beta_low(hits: int, total: int) -> float:
    """The low end of a plain interval for a share, which is what a lead is ordered by, so that a bin with few leads cannot rank high on luck."""
    if total == 0:
        return 0.0
    rate = hits / total
    spread = 1.96 * math.sqrt(max(rate * (1 - rate), 1e-9) / total)
    return max(0.0, rate - spread)


__all__ = ["BLOCKS", "answer_key", "measure", "common_treatments", "bin_precision", "expected_by_chance", "sign_flip", "leads_for", "Measured"]
_ = borrowed, rules


def refusal_reason() -> str:
    """Why a score may not be taken right now, or nothing when it may.

    A pure function, so a test can check every guard without ever starting a score. Version 6 had a test that spawned its scorer and was safe only because a marker file happened to exist.
    """
    import os

    if os.environ.get("PYTEST_CURRENT_TEST"):
        return "a score is taken by a person, not by a test"
    if not paths.FREEZE_RECORD.is_file():
        return "nothing has been frozen yet: run freeze first, so that what is scored is fixed before the score is taken"
    if paths.SCORED_MARKER.is_file():
        return f"this has already been scored once, on {_marker().get('when', 'an earlier day')}; a benchmark that can be scored again until it looks good measures the person running it"
    return ""


def _marker() -> dict:
    import json

    return json.loads(paths.SCORED_MARKER.read_text(encoding="utf-8")) if paths.SCORED_MARKER.is_file() else {}


def everything() -> dict:
    """Every measure for every method, every grade and every comparison list, on both tracks and on each block.

    Nothing here decides anything; it reports. What counts as a pass is written in the protocol before any of this is run.
    """
    key = answer_key()
    report: dict = {"answer_key": key.counts(), "blocks": HOW_EACH_BLOCK_WAS_USED, "top": TOP, "draws": DRAWS, "seed": SEED, "tracks": {}}

    for track in (library.DRUG, library.NUTRIENT):
        genes = key.genes(track)
        shown: dict[str, list] = {gene: _ordered(leads_for(gene, track)) for gene in genes}
        ranked_all = {gene: [n.candidate.item for n in found] for gene, found in shown.items()}
        counts_all = {gene: len(found) for gene, found in shown.items()}

        entries: dict[str, Measured] = {
            "every method together": measure("every method together", "method", track, ranked_all, key, counts_all),
        }
        for module in nominate.METHODS:
            ranked = {gene: [n.candidate.item for n in found if n.candidate.method == module.METHOD] for gene, found in shown.items()}
            entries[module.METHOD] = measure(module.METHOD, "method", track, ranked, key,
                                             {gene: len(items) for gene, items in ranked.items()})
        common = common_treatments(key, track)
        entries["the treatments other diseases use"] = measure("the treatments other diseases use", "comparison", track, common, key,
                                                               {gene: len(items) for gene, items in common.items()})

        per_group = {
            name: {known.group(gene): (1.0 if set(key.by_gene(track).get(gene, ())) & set(items[:TOP]) else 0.0)
                   for gene, items in (ranked_all if name == "every method together" else common).items()}
            for name in ("every method together", "the treatments other diseases use")
        }
        gap = {
            "difference": round(entries["every method together"].top_rate - entries["the treatments other diseases use"].top_rate, 5),
            "p": round(sign_flip(per_group["every method together"], per_group["the treatments other diseases use"], DRAWS, SEED), 5),
        }
        report["tracks"][track] = {
            "expected_by_chance": round(expected_by_chance(key, track), 5),
            "entries": {name: vars(found) | {"precision_at_least": round(found.precision_at_least, 5)} for name, found in entries.items()},
            "registered_test": gap,
        }

    report["how_often_a_lead_of_each_kind_is_right"] = bin_precision(key)
    return report


def run() -> dict:
    """Take the score, once."""
    import datetime as dt
    import json

    import pandas as pd

    from .. import io

    reason = refusal_reason()
    if reason:
        raise PermissionError(reason)

    report = everything()
    io.write_json(paths.BENCHMARK_OUTPUTS / "results.json", report)

    rows = []
    for track, found in report["tracks"].items():
        for name, measured in found["entries"].items():
            rows.append({
                "track": track, "entry": name, "kind": measured["kind"],
                "genes_tested": measured["genes_tested"], "disease_groups_tested": measured["groups_tested"],
                "known_treatments": measured["known_treatments"],
                "genes_with_a_lead": measured["genes_with_a_lead"], "leads_shown": measured["leads_shown"],
                "leads_that_are_known_treatments": measured["leads_that_are_known"],
                "precision_at_least": measured["precision_at_least"],
                "known_treatments_listed_anywhere": measured["treatments_listed"],
                "genes_with_one_in_the_first_ten": measured["genes_hit_top"],
                "share_of_genes_with_one_in_the_first_ten": round(measured["top_rate"], 5),
                "share_low": round(measured["top_low"], 5), "share_high": round(measured["top_high"], 5),
                "share_by_chance": found["expected_by_chance"],
                "genes_with_a_treatment_particular_to_them": measured["particular_genes"],
                "those_found_in_the_first_ten": measured["particular_hits"],
                "pairs_known_to_be_harmful_or_to_have_failed": measured["harmful_pairs"],
                "of_those_shown_in_the_first_ten": measured["harmful_shown"],
            })
    io.write_csv(paths.BENCHMARK_OUTPUTS / "scorecard.csv", pd.DataFrame(rows))

    when = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    io.write_json(paths.SCORED_MARKER, {
        "when": when,
        "freeze": json.loads(paths.FREEZE_RECORD.read_text(encoding="utf-8"))["sha256_of_the_record"],
        "entries_scored": len(rows),
        "note": "A benchmark is scored once. Remove this file and the next score is a different benchmark, which has to be frozen again and said so in the documents.",
    })
    return {"entries_scored": len(rows), "scored_at": when}
