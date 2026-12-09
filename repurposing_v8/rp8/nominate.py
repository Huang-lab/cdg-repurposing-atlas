#!/usr/bin/env python3
"""The one path from a gene to a list of leads.

Everything a reader ever sees comes through here, and so does everything the benchmark ever scores.
That is the whole point: in version 6 the public tables were built from files the engines wrote under rules that only applied to the 198 CDG genes, while the benchmark scored a different thing entirely,
so no number on the pages had ever been tested and no number from the benchmark described what was shown.

`nominate(gene)` runs every method, merges what two methods say about one thing into one lead with two reasons, puts each lead to the rule register, and returns everything:
what is shown, at what grade, and what was removed, with the rule that removed it. Nothing disappears silently; a caller that wants only the shown leads asks for those.

**A sentence is judged on its own, and a lead stands while one of its reasons does.** Some rules read the sentence a method gives for a lead, because a drug that blocks the enzyme before the broken one
rarely says so in its name. If the sentences of two methods were read as one, a method that names a compound it is comparing the item with (a look-alike of lactose) would remove another method's lead for
the same item for a reason that has nothing to do with that lead. So each reason is read alone. A reason that a rule removes is not part of the lead and is written as a removal of its own, with its rule;
the others are merged, and the lead is shown if any is left.

The facts about a lead are another matter and are shared: that the item is what the enzyme makes, which metabolite it is, which metal. They are true whichever method proposed it, and a rule that rests on one
(the product of an enzyme that breaks down, which is too much and not too little) removes every reason for the item, as it did in version 7. This changes nothing for a lead that has one reason,
nor for reasons that no rule reads differently.
"""
from __future__ import annotations

from collections import defaultdict
from functools import reduce

from . import library, resources, rules
from .candidates import Candidate, Nomination, merge
from . import engines

# Every method, and the five of version 7 that version 8 carried over unchanged. A test that has to show the carried methods say what they said there asks for the second and for nothing else,
# because a method added since can propose a lead that a carried one proposed too, and a lead that is shared is credited to the more direct of the two.
METHODS = engines.ALL
CARRIED_FROM_VERSION_7 = engines.CARRIED_FROM_VERSION_7
BY_NAME = {module.METHOD: module for module in METHODS}


def how_direct(candidate: Candidate) -> int:
    """Where a lead's grade sits in its own method's order, counting from the most direct. The one number that is comparable between methods."""
    return BY_NAME[candidate.method].GRADES.index(candidate.grade)


def _to_one_track(candidate: Candidate) -> Candidate:
    track, key = library.one_track(candidate.track, candidate.item)
    if (track, key) == (candidate.track, candidate.item):
        return candidate
    return Candidate(**{**candidate.__dict__, "track": track, "item": key})


# The lists of answers that a method may read. A method that names one of them among its inputs reads the answers, and is the kind that has to be told what it is allowed to have seen.
THE_LISTS_A_METHOD_MAY_READ = (resources.THE_DEVELOPMENT_LIST, resources.BLOCK_B)


def reads_the_answers(module) -> bool:
    """Whether a method reads the answers of a list, which it says itself by naming the list among its inputs. The benchmark says the same of it beside every figure of that list (`benchmark/ancestry.py`)."""
    return bool(set(THE_LISTS_A_METHOD_MAY_READ) & set(module.INPUT_RESOURCES))


def reasons_for(gene: str, established=None, methods=None) -> dict[tuple[str, str, str], list[Candidate]]:
    """What every method has to say about one gene, by lead, with each method's reason kept apart: the leads in the order they were first proposed, the reasons of a lead in the order of the methods.

    `established` is for the benchmark: it says what the methods that read the answer keys are allowed to have seen, so a disease group can be held out.
    Left out, every method sees what a release sees. `methods` is for a test that needs only some of the methods; left out, it is all of them.
    """
    found: dict[tuple[str, str, str], list[Candidate]] = {}
    for module in (METHODS if methods is None else methods):
        extra = {"established": established} if established is not None and reads_the_answers(module) else {}
        for candidate in module.for_gene(gene, **extra):
            candidate = _to_one_track(candidate)
            found.setdefault((candidate.gene, candidate.track, candidate.item), []).append(candidate)
    return found


def _merged(reasons: list[Candidate]) -> Candidate:
    """Two methods proposing the same thing counted once, in the order the reasons were given."""
    return reduce(lambda one, other: merge(one, other, how_direct), reasons)


def _judged(gene: str, reason: Candidate, facts: Candidate) -> list[rules.Decision]:
    """What the register says about offering this item for this gene on the strength of one reason, with what is known of the lead as a whole: what it is, and what it is to the gene's enzyme."""
    return rules.judge(
        gene, library.items(facts.track)[facts.item],
        because=reason.read_by_the_register,
        lowers_a_supply=facts.lowers_a_supply,
        supplies_a_product=facts.supplies_a_product,
        metal_element=facts.metal_element,
        chebi_ids=facts.chebi_ids,
    )


def _nomination(candidate: Candidate, decisions: list[rules.Decision]) -> Nomination:
    removed = rules.removed_by(decisions)
    lowered = rules.lowered_by(decisions)
    return Nomination(
        candidate=candidate,
        grade=_lower(candidate, len(lowered)),
        removed_because=[d.says for d in removed],
        lowered_because=[d.says for d in lowered],
        marks=[d.says for d in rules.marked_by(decisions)],
        rules_fired=[d.rule.id for d in decisions],
    )


def nominate(gene: str, established=None, methods=None) -> list[Nomination]:
    """Every lead for one gene, each with its grade, what the register said, and whether it is shown, and every reason of a lead that a rule removed while the lead stood on another."""
    out: list[Nomination] = []
    for reasons in reasons_for(gene, established=established, methods=methods).values():
        everything = _merged(reasons)
        if len(reasons) == 1:
            out.append(_nomination(everything, _judged(gene, everything, everything)))
            continue
        alone = [(reason, _judged(gene, reason, everything)) for reason in reasons]
        standing = [reason for reason, decisions in alone if not rules.removed_by(decisions)]
        lead = _merged(standing) if standing else everything
        out.append(_nomination(lead, _judged(gene, lead, everything)))
        out += [_nomination(reason, decisions) for reason, decisions in alone if standing and rules.removed_by(decisions)]
    return sorted(out, key=lambda n: (n.candidate.track, n.candidate.method, n.candidate.grade, -n.candidate.strength, n.candidate.item, n.shown))


def _lower(candidate: Candidate, steps: int) -> str:
    """A lead the register has something against keeps its place in the order of its own method, one grade lower for each thing said against it."""
    grades = BY_NAME[candidate.method].GRADES
    at = grades.index(candidate.grade)
    return grades[min(at + steps, len(grades) - 1)]


def shown_for(gene: str) -> list[Nomination]:
    return [nomination for nomination in nominate(gene) if nomination.shown]


def summary(genes: list[str], methods=None) -> dict:
    """What the methods between them say about a list of genes, in counts, which is what the coverage figures on the pages are. `methods` is for a test that needs only some of them.

    `removed_by_rule` counts each reason a rule removed, so a lead that stands on another reason adds to it too.
    """
    shown: dict[str, int] = defaultdict(int)
    removed: dict[str, int] = defaultdict(int)
    genes_with_a_lead: set[str] = set()
    per_method: dict[str, set[str]] = defaultdict(set)
    for gene in genes:
        for nomination in nominate(gene, methods=methods):
            if nomination.shown:
                shown[nomination.candidate.bin] += 1
                genes_with_a_lead.add(gene)
                per_method[nomination.candidate.method].add(gene)
            else:
                for rule_id in nomination.rules_fired:
                    if rules.BY_ID[rule_id].does == rules.REMOVES:
                        removed[rule_id] += 1
    return {
        "genes": len(genes),
        "genes_with_a_lead": len(genes_with_a_lead),
        "leads_shown": sum(shown.values()),
        "shown_by_bin": dict(sorted(shown.items())),
        "removed_by_rule": dict(sorted(removed.items())),
        "genes_per_method": {method: len(genes) for method, genes in sorted(per_method.items())},
    }


def run(methods=None, into=None) -> dict:
    """Every lead, and every candidate a rule removed, written out side by side.

    `methods` and `into` are for the check that the five methods of version 7 alone still write what version 7 wrote: that run is given those five and a folder of its own.
    Left out, it is every method, written to the folders of this package.

    Two tables, not one. A reader who wants to know what is proposed reads the first; a reader who wants to know what was taken away, and by which rule, reads the second.
    Version 6 had only the first, so the second question had no answer at all.

    A row of the second table is one of two things: a lead that no reason supports, which is not in the first table, or one reason that a rule took away from a lead that stands on another reason, which is.
    So the second table counts what the register took away reason by reason, and a gene and item can be in both: the lead is shown on the reasons that stand and the reason that was removed is on record.

    These cover the genes that are used: the 198 CDG genes, which the release is about, and the genes of the answer keys, which the benchmark is about.
    The sweep over every gene a method reaches is a coverage statistic and lives in the work folder; `outputs/engines/coverage.json` carries its counts.
    """
    import pandas as pd

    from . import io, known, paths
    from .universe import cdg_genes

    rank_outputs = paths.RANK_OUTPUTS if into is None else into / "rank"
    used = sorted(set(cdg_genes()) | {row["gene"] for row in known._answer_keys()})
    shown_rows, removed_rows = [], []
    for gene in used:
        for nomination in nominate(gene, methods=methods):
            candidate = nomination.candidate
            common = {
                "gene": gene, "track": candidate.track, "item": candidate.item,
                "name": library.items(candidate.track)[candidate.item].name,
                "method": candidate.method, "grade_from_the_method": candidate.grade, "grade": nomination.grade,
                "because": candidate.because, "also_proposed_by": ";".join(candidate.also_by),
            }
            if nomination.shown:
                shown_rows.append({**common, "lowered_because": " | ".join(nomination.lowered_because), "shown_with": " | ".join(nomination.marks)})
            else:
                removed_rows.append({**common, "removed_by": ";".join(r for r in nomination.rules_fired if rules.BY_ID[r].does == rules.REMOVES),
                                     "removed_because": " | ".join(nomination.removed_because)})

    io.write_table(rank_outputs / "leads.csv.gz", pd.DataFrame(shown_rows), sort_by=["gene", "track", "method", "grade", "item"])
    io.write_table(rank_outputs / "removed.csv.gz", pd.DataFrame(removed_rows), sort_by=["gene", "track", "method", "grade", "item"])
    io.write_csv(rank_outputs / "rule_register.csv", pd.DataFrame(rules.register_rows()))

    cdg = summary(list(cdg_genes()), methods=methods)
    io.write_json(rank_outputs / "summary.json", {
        "genes_used": {"genes": len(used), "leads": len(shown_rows), "removed": len(removed_rows), "genes_with_a_lead": len({r["gene"] for r in shown_rows})},
        "cdg_genes": cdg,
        "rules": len(rules.RULES),
    })
    return {"leads": len(shown_rows), "removed": len(removed_rows), "cdg_genes_with_a_lead": cdg["genes_with_a_lead"]}
