#!/usr/bin/env python3
"""Every measure of one answer list, for every method, from the leads each method shows.

This module computes and decides nothing about *whether* a list may be read: that is `score.py`, the only module that names a list. Here a caller hands in an answer key, the key that popularity
is counted over, and a function that says what is shown for a gene, and gets back every figure. That keeps the arithmetic testable with a made-up key and made-up methods, and it means the
same code measures the development list before the freeze and every other list after it.

**What is measured is what is shown.** The leads of a gene come from `nominate`, with the gene's own disease group held out and the published-evidence overlay off, and they are put in the order
a reader sees them in (`order.display_order`). Version 6 scored a ranker that never decided what appeared on a page.

**Two questions for every method, and for every kind of lead.**

1. *Is it better than guessing?* The known treatments among every lead shown, against what picking the same number of items at random would have found, with a range from resampling whole disease groups.
2. *Does it add something the common treatments do not?* The common list's first ten with its last three slots given to the method, counted in genes gained and lost; and the answers particular to one disease,
   which the common list cannot contain because it is made of what other diseases use.

The list of common treatments is context for the second question. It is never a gate, and a method that answers neither question well is still reported in full.

**A kind of lead is the method's own grade.** The register of rules can lower a lead it has something against, one grade for each thing said against it (`nominate._lower`), and a reader sees
the lowered grade beside the lead. The lead keeps its place in the order of its method's own grade and is counted under that grade's kind, because the kind is what the method claimed and the
track record of a kind is a record of the method. The register's cautions are a separate layer and are kept beside it, not folded into it: every lead carries the grade it is shown at
(`grade_shown`), and every kind says how many of its leads the register lowered (`lowered_by_the_register`), so a reader can see how far the figure of a kind and the grade on the page differ.

**A method is measured on what it proposed, not on what it was credited with.** When two methods propose the same thing, `nominate` shows one lead and credits the more direct method. Counting only credited leads
would measure the weaker method on what the stronger one did not already say, which is the leftover, so a method's own figures count every lead it proposed, credited or not. A *kind* of lead, which is what a
reader sees beside a lead, is counted on the leads credited to it, because that is the lead the reader is looking at.
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Sequence

from .. import library, order
from . import estimators as est
from . import truth

TRACKS = (library.DRUG, library.NUTRIENT)
TOGETHER = "every method together"
COMMON = "the treatments other diseases use"


def common_treatments(popularity: truth.Key, track: str, group_of_gene: dict[str, str]) -> dict[str, list[str]]:
    """The comparison list: the items used by the most other disease groups, with the gene's own group left out.

    It knows nothing about the disease in front of it, and it is a strong list. It is context for the second question and not a gate.
    """
    groups_using = popularity.groups_using(track)
    out: dict[str, list[str]] = {}
    for gene, own in sorted(group_of_gene.items()):
        ranked = sorted(groups_using, key=lambda item: (-len(groups_using[item] - {own}), item))
        out[gene] = [item for item in ranked if groups_using[item] - {own}]
    return out


def proposed_by(nomination) -> set[str]:
    """Every method that proposed a lead: the one it is credited to and every other that said the same thing."""
    methods = {nomination.candidate.method}
    for kind in nomination.candidate.also_by:
        methods.add(kind.partition("/")[0])
    return methods


def _grade_by(nomination, method: str) -> str | None:
    if nomination.candidate.method == method:
        return nomination.candidate.grade
    for kind in nomination.candidate.also_by:
        name, _, grade = kind.partition("/")
        if name == method:
            return grade
    return None


def list_of_method(found: Sequence, module) -> list[str]:
    """What one method proposed for a gene, best first by its own grades: the leads it is credited with and the leads it shared, so that it is measured on what it said."""
    mine = []
    for nomination in found:
        grade = _grade_by(nomination, module.METHOD)
        if grade is None:
            continue
        own_number = -nomination.candidate.strength if nomination.candidate.method == module.METHOD else 0.0
        mine.append((module.GRADES.index(grade), own_number, nomination.candidate.item))
    return [item for _grade, _strength, item in sorted(mine)]


def _tallies(rows: Sequence[tuple[str, int, float]]) -> dict[str, est.Tally]:
    by_group: dict[str, list] = defaultdict(lambda: [[], []])
    for group, hit, chance in rows:
        by_group[group][0].append(hit)
        by_group[group][1].append(chance)
    return {group: est.tally(outcomes, chances) for group, (outcomes, chances) in sorted(by_group.items())}


def _found(found: est.Found) -> dict:
    return found.as_dict()


def _list_figures(views: Sequence[est.GeneView], lists_of: Callable, others_of: Callable | None) -> dict:
    """The figures for one list, which may be a method's own or the common list: the registered share, the particular answers and the tiers."""
    out = {
        "share_in_first_ten": {k: (round(v, 6) if isinstance(v, float) else v) for k, v in est.share_with_a_known_treatment(views, lists_of).items()},
        "particular": _found(est.found_in_first_ten(views, lambda v: v.particular, lists_of)),
        "tiers": {tier: _found(est.found_in_first_ten(views, lambda v, t=tier: v.wanted_by_tier.get(t, frozenset()), lists_of)) for tier in est.TIERS},
    }
    if others_of is not None:
        out["compared_with_the_common_list"] = {k: (round(v, 6) if isinstance(v, float) else v) for k, v in est.difference_from(views, lists_of, others_of).items()}
    return out


def measure_track(track: str, key: truth.Key, popularity: truth.Key, leads_for: Callable[[str, str], list], methods: Sequence,
                  size: int | None = None, order_leads: Callable[[list], list] = order.display_order) -> tuple[dict, list[dict]]:
    """Every figure for one track of one list, and the table of every lead it came from, one row for each."""
    size = size if size is not None else len(library.items(track))
    genes = key.genes(track)
    wanted = key.by_gene(track)
    group_of = key.group_of()
    particular = key.particular_by_gene(track)
    tiered = key.by_gene_and_tier(track)
    tier_of_pair = {(a.gene, a.item): a.tier for a in key.treatments(track)}
    harmful: dict[str, set[str]] = defaultdict(set)
    for answer in key.harmful(track):
        harmful[answer.gene].add(answer.item)
    common = common_treatments(popularity, track, {gene: group_of[gene] for gene in genes})
    shown = {gene: order_leads(leads_for(gene, track)) for gene in genes}
    block_of: dict[str, str] = {}
    for answer in key.answers:
        block_of.setdefault(answer.gene, answer.block)

    # One row for every lead shown to every test gene, which is the table every figure below is a sum of.
    lead_rows: list[dict] = []
    kind_rows: dict[str, list] = defaultdict(list)
    lowered_by_kind: dict[str, int] = defaultdict(int)
    method_rows: dict[str, list] = defaultdict(list)
    together_rows: list = []
    hits_by_tier: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for gene in genes:
        chance = len(wanted[gene]) / size
        group = group_of[gene]
        for place, nomination in enumerate(shown[gene], 1):
            item = nomination.candidate.item
            hit = int(item in wanted[gene])
            kind = nomination.candidate.bin
            together_rows.append((group, hit, chance))
            kind_rows[kind].append((group, hit, chance))
            lowered_by_kind[kind] += int(nomination.grade != nomination.candidate.grade)
            for method in proposed_by(nomination):
                method_rows[method].append((group, hit, chance))
                if hit:
                    hits_by_tier[method][tier_of_pair[(gene, item)]] += 1
            lead_rows.append({
                "track": track, "block": block_of[gene], "gene": gene, "group": group, "place": place, "item": item, "kind": kind, "grade_shown": nomination.grade,
                "also_by": ";".join(nomination.candidate.also_by), "strength": nomination.candidate.strength,
                "hit": hit, "tier": tier_of_pair[(gene, item)] if hit else "", "chance": round(chance, 8),
            })

    def views_for(lists_of: Callable[[str], list[str]]) -> list[est.GeneView]:
        return [est.GeneView(gene, group_of[gene], wanted[gene], common[gene], lists_of(gene), particular.get(gene, frozenset()), tiered.get(gene, {})) for gene in genes]

    def method_card(name: str, lists_of: Callable[[str], list[str]], rows: list, testable: bool, grades: Sequence[str] = ()) -> dict:
        views = views_for(lists_of)
        base = est.estimate(_tallies(rows))
        figures = _list_figures(views, lambda v: v.own, lambda v: v.common)
        return {
            "testable": testable,
            "grades": list(grades),
            "genes_with_a_lead": sum(1 for gene in genes if lists_of(gene)),
            "leads": base.leads,
            "base_rate": {**base.as_dict(), "label": est.question_one(base, testable)},
            "hits_by_tier": {tier: hits_by_tier[name].get(tier, 0) for tier in est.TIERS} if name in hits_by_tier or name != TOGETHER else {},
            "slot_swap": est.slot_swap(views).as_dict(),
            **figures,
        }

    methods_out = {}
    for module in methods:
        methods_out[module.METHOD] = method_card(module.METHOD, lambda gene, m=module: list_of_method(shown[gene], m), method_rows[module.METHOD], module.CAN_BE_TESTED, module.GRADES)
    together = method_card(TOGETHER, lambda gene: [n.candidate.item for n in shown[gene]], together_rows, True)
    together["hits_by_tier"] = {tier: sum(1 for row in lead_rows if row["hit"] and row["tier"] == tier) for tier in est.TIERS}

    common_views = views_for(lambda gene: common[gene])
    common_card = {"genes_with_a_lead": sum(1 for gene in genes if common[gene]), **_list_figures(common_views, lambda v: v.own, None)}

    kinds_out = {}
    for module in methods:
        for grade in module.GRADES:
            kind = f"{module.METHOD}/{grade}"
            base = est.estimate(_tallies(kind_rows.get(kind, [])))
            kinds_out[kind] = {"method": module.METHOD, "grade": grade, "means": module.MEANING[grade], "testable": module.CAN_BE_TESTED,
                               **base.as_dict(), "label": est.question_one(base, module.CAN_BE_TESTED), "lowered_by_the_register": lowered_by_kind.get(kind, 0)}

    harmful_total = sum(len(items) for items in harmful.values())
    harmful_shown = {name: sum(len(harmful[gene] & set(lists_of(gene)[:est.TOP])) for gene in genes)
                     for name, lists_of in [(module.METHOD, (lambda gene, m=module: list_of_method(shown[gene], m))) for module in methods]}
    harmful_shown[TOGETHER] = sum(len(harmful[gene] & {n.candidate.item for n in shown[gene][:est.TOP]}) for gene in genes)

    report = {
        "genes_tested": len(genes),
        "disease_groups": len(key.groups(track)),
        "known_treatments": len(key.treatments(track)),
        "distinct_treatments": len({a.item for a in key.treatments(track)}),
        "chance_of_ten": round(est.chance_of_ten([len(wanted[gene]) for gene in genes], size), 6),
        "catalogue_size": size,
        "harmful_pairs": harmful_total,
        "harmful_shown_in_the_first_ten": harmful_shown,
        "kinds": kinds_out,
        "methods": methods_out,
        TOGETHER: together,
        COMMON: common_card,
    }
    return report, lead_rows


def answer_rows(key: truth.Key) -> list[dict]:
    """The key as a flat table, so that every figure can be recomputed from this and the table of leads alone."""
    return [{
        "block": a.block, "gene": a.gene, "group": a.group, "track": a.track, "item": a.item, "says": a.says, "strength": a.strength,
        "shared": int(a.shared), "groups_using_it": a.groups_using_it, "tier": a.tier, "resource": a.resource,
    } for a in key.answers if a.in_the_catalogue]


def measure(key: truth.Key, popularity: truth.Key, leads_for: Callable[[str, str], list], methods: Sequence,
            sizes: dict[str, int] | None = None, order_leads: Callable[[list], list] = order.display_order) -> dict:
    """Every figure for both tracks of one list, with the table of leads and the table of answers they came from."""
    report: dict = {"answer_key": key.counts(), "tracks": {}}
    leads: list[dict] = []
    for track in TRACKS:
        found, rows = measure_track(track, key, popularity, leads_for, methods, (sizes or {}).get(track), order_leads)
        report["tracks"][track] = found
        leads += rows
    return {"report": report, "leads": leads, "answers": answer_rows(key)}
