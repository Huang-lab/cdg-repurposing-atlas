#!/usr/bin/env python3
"""Recount how often a lead of each kind turned out to be a known treatment, counting every lead.

The figure published for each kind of lead ("about 1 in N") came from `score.bin_precision`. That function lets no disease group contribute more than five leads to a kind
and, when a group has more than five, keeps the right ones first. The intention was that one well-studied disease could not set a kind's number. The effect is that a kind
is counted on the best five leads per disease and the rest are dropped, so a kind that shows dozens of leads for each of a few diseases is scored on its luckiest handful.
The more leads a kind shows, the more that flatters it, and the method that shows the most leads is the one it flatters most.

The scorer and its results are frozen and were taken once, so they cannot be changed. This module leaves them alone and does three things beside them:

- it recounts, from the same leads and the same answer key, with nothing dropped;
- it counts the published way as well, and refuses to go on unless that reproduces every published count exactly, so that the two figures are known to be about the same leads;
- it works out how many of those leads would have been known treatments if they had been picked at random, so that a reader has something to put the figure beside.

The registered test is not touched by any of this: the share of genes with a known treatment in the first ten leads uses no cap.

It reads the answer key only through the scorer's own functions, names no file of answers, takes no score, and writes one file: `rate_audit.json`.
"""
from __future__ import annotations

import json
from collections import defaultdict

from .. import io, known, library, paths
from . import score

# What the scorer let one disease group contribute to one kind of lead. Read from the scorer, never typed here, so that this stays the thing it recounts.
CAP = score.MOST_FROM_ONE_GROUP


def one_in(hits: int, total: int) -> int | None:
    """'About one in this many', or nothing when there was no hit to divide by."""
    return round(total / hits) if hits else None


def counted_as_published(outcomes_by_group: dict[str, list[int]], cap: int = CAP) -> tuple[int, int]:
    """Known treatments and leads, counted the way the scorer counted them: no more than `cap` leads from a disease group, the right ones first."""
    hits = total = 0
    for outcomes in outcomes_by_group.values():
        kept = sorted(outcomes, reverse=True)[:cap]
        hits += sum(kept)
        total += len(kept)
    return hits, total


def counted_every_lead(outcomes_by_group: dict[str, list[int]]) -> tuple[int, int]:
    """Known treatments and leads, with nothing dropped."""
    return sum(sum(outcomes) for outcomes in outcomes_by_group.values()), sum(len(outcomes) for outcomes in outcomes_by_group.values())


def recount() -> dict[str, dict]:
    """For each kind of lead: the outcome of every lead shown for a test gene, by disease group, and how many of them picking at random would have got right."""
    key = score.answer_key()
    kinds: dict[str, dict] = defaultdict(lambda: {"outcomes": defaultdict(list), "expected": 0.0})
    for track in (library.DRUG, library.NUTRIENT):
        size = len(library.items(track))
        treatments = key.by_gene(track)
        for gene in sorted(treatments):  # sorted, so that a sum of floats comes out the same whatever order a set happens to iterate in
            wanted = treatments[gene]
            # One random item out of the whole catalogue is a known treatment for this gene with this probability; the same figure the scorer uses for ten.
            chance = len(wanted) / size
            for nomination in score.leads_for(gene, track):
                found = kinds[nomination.candidate.bin]
                found["outcomes"][known.group(gene)].append(int(nomination.candidate.item in wanted))
                found["expected"] += chance
    return kinds


def _published() -> dict[str, dict]:
    return json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))["how_often_a_lead_of_each_kind_is_right"]


def audit(kinds: dict[str, dict], published: dict[str, dict]) -> dict[str, dict]:
    """The figures for every kind of lead, after checking that the published way of counting is reproduced exactly. A pure function, so a test can feed it a made-up bin."""
    if set(kinds) != set(published):
        raise RuntimeError(f"the recount found different kinds of lead from the published ones: {sorted(set(kinds) ^ set(published))}")
    out: dict[str, dict] = {}
    for name in sorted(kinds):
        outcomes, expected = kinds[name]["outcomes"], kinds[name]["expected"]
        hits, total = counted_as_published(outcomes)
        was = published[name]
        if (hits, total, len(outcomes)) != (was["known_treatments_among_them"], was["leads"], was["disease_groups"]):
            raise RuntimeError(
                f"counted the published way, {name} is {hits} of {total} from {len(outcomes)} disease groups, but it was published as "
                f"{was['known_treatments_among_them']} of {was['leads']} from {was['disease_groups']}: the recount is not of the same leads, so it is not shown"
            )
        every_hits, every_total = counted_every_lead(outcomes)
        out[name] = {
            "leads": every_total,
            "known_treatments": every_hits,
            "disease_groups": len(outcomes),
            "about_one_in": one_in(every_hits, every_total),
            "expected_by_chance": round(expected, 2),
            "by_chance_about_one_in": round(every_total / expected) if expected else None,
            "times_chance": round(every_hits / expected, 1) if expected else None,
            "as_published": {"leads": total, "known_treatments": hits, "about_one_in": was["about_one_in"]},
        }
    return out


def build() -> dict:
    result = {
        "what_this_is": ("The same leads and the same answers as the published rates, recounted with nothing dropped. "
                         "The published rates counted at most five leads from any one disease and kept the right ones first."),
        "most_leads_counted_from_one_disease_as_published": CAP,
        "kinds": audit(recount(), _published()),
    }
    io.write_json(paths.BENCHMARK_OUTPUTS / "rate_audit.json", result)
    return result


def run() -> dict:
    result = build()
    return {"kinds": len(result["kinds"])}


__all__ = ["build", "run", "audit", "recount", "counted_as_published", "counted_every_lead", "one_in", "CAP"]
