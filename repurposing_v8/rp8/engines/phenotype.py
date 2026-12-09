#!/usr/bin/env python3
"""Borrow a treatment from the genes whose diseases look most like this one's.

A clinician who meets a disease that no one has treated asks what else looks like it. Two genes whose diseases are recorded with the same features (the same seizures, the same enlarged liver, the same low blood sugar) are often
close in the biology, and a treatment that is established for one is a reason to ask about the other. `phenotype.py` says how alike two genes are by the clinical features recorded for their diseases in the Human Phenotype Ontology,
and this method asks what is established for the five of the genes that something is established for that are most alike this one. It does not use the biology the other method of this kind (`borrowed`) uses, a shared complex or reaction or pathway, and it finds a gene that
nothing in the metabolic model relates to this one: a disease can look like another with no enzyme in common.

**The five are chosen among the genes that something is established for.** A gene with nothing established lends nothing, so it takes no place: the five are the closest of those genes and not the five closest genes of all. Those genes are a small part
of the genes that have a clinical feature recorded (the genes of the answer keys and of the published CDG records), so a gene that is asked can be far down the list of the genes most alike this one, and the reason of a lead says whom the five were chosen from.

It reads the answers, which makes the same two rules as for `borrowed` non-negotiable.

**The gene's own disease group is always left out.** A gene of the same disease is never one of the five, whether it is the most alike or not, at release as well as in the benchmark: the five are chosen among the genes of other diseases that something is established for.
Without that the method would hand back the answer it was given and call it a prediction.

**It is measured against the same list without the likeness.** The list of the treatments that the most other diseases use is a strong one, and the question this method has to answer is whether knowing *which* diseases look alike
beats simply knowing which treatments are common. The benchmark puts that question to every method and this one has no exemption.

**What is lent.** Every treatment that is established for one of the five (in the development list, in block B, or in the published CDG records), on whichever track it is. **How well supported it is** is how many different disease groups
the five that lend it belong to, and not how many genes: genes of one disease repeat one another, so two genes of one group are one witness. A treatment that two or more groups lend is `F1`, one that a single group lends is `F2`.
Within a grade the leads are in the order of how many groups lend them and then of how alike the closest lender is.

**What it cannot see.** The features of a gene are merged over every disease the gene has, so a gene with two unrelated diseases looks like both. A feature that is rare in its disease counts like one that every patient has, and a gene that
has been studied more has more features written down and is alike more genes for that reason. A treatment that is established for a gene is a treatment for that gene's disease, and two diseases that look alike can differ in the very thing
that the treatment acts on. It can only offer a treatment that is already established for some gene, so it cannot find one that no list records.

| Grade | The treatment is established for |
| --- | --- |
| `F1` | genes of two or more other diseases, among the five genes with a treatment established whose recorded clinical features are closest to this gene's |
| `F2` | a gene of one other disease, among the same five |
"""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache

from .. import library, phenotype as reader, resources
from ..candidates import Candidate

METHOD = "phenotype"
# This method says something about genes of every disease that has a feature recorded, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
# It reads the answers of the development list and of block B, for the diseases other than the one it is asked about, and the clinical features recorded for every gene. Naming the two lists here is what makes `nominate` tell it, in the
# benchmark, which answers it is allowed to have seen, and what makes the benchmark say beside every figure of those two lists that this method has read them.
INPUT_RESOURCES = (resources.THE_DEVELOPMENT_LIST, resources.BLOCK_B, resources.HPO)

# How many genes are asked what is established for them: of the genes that something is established for, the most alike this one first. Five was set in the proposal, before any list was measured; the development list was also
# measured with three, ten and twenty, which are in `LEARNED_ON` because they were in view.
NEIGHBOURS = 5
IN_WORDS = dict(enumerate(("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty"), 1))
NEIGHBOURS_IN_WORDS = IN_WORDS[NEIGHBOURS]      # a number a reader sees is said in words: how many are asked here, and in the reason of a lead how many diseases lend it (never more than are asked)
# How many of the features that a lender and the gene share are named in the reason of a lead.
FEATURES_NAMED = 3

LEARNED_ON = (
    "the answers of the development list and of block B for other diseases, which it copies to the genes whose recorded clinical features are most alike, among the genes that something is established for. No parameter was fitted. Two choices were made with the development list in view: "
    f"how many alike genes are asked ({NEIGHBOURS_IN_WORDS}, set in the proposal before any list was measured; three, ten and twenty were measured on the development list as well, and each is better than guessing there), "
    "and that how well a lead is supported counts the disease groups that lend it and not the genes, which was chosen after both were measured on the development list (counting groups gave the higher rate for the leads that more than one lend)"
)

GRADES = ("F1", "F2")
MEANING = {
    "F1": f"established for genes of two or more other diseases, among the {NEIGHBOURS_IN_WORDS} genes with a treatment established whose recorded clinical features are closest to this gene's",
    "F2": f"established for a gene of one other disease, among the {NEIGHBOURS_IN_WORDS} genes with a treatment established whose recorded clinical features are closest to this gene's",
}
CANNOT = ("the five are chosen among the genes that something is established for, which are few, so a gene that is asked can be far from the closest of all genes; "
          "the features of a gene are merged over every disease it has, a feature that is rare in its disease counts like one that every patient has, and a gene that has been studied more has more features written down and is alike more genes for that reason; "
          "a treatment established for a gene is a treatment for that gene's disease, and two diseases that look alike can differ in the very thing the treatment acts on; "
          "it can only offer a treatment that is already established for some gene")


@lru_cache(maxsize=1)
def lenders() -> tuple[str, ...]:
    """The genes that a treatment can be borrowed from: those with something established for them (in the answer keys or in the published CDG records) and a clinical feature recorded."""
    from .. import known

    return tuple(sorted((set(known.established_for_other_diseases()) | set(known.established_for_cdg())) & reader.genes()))


def alike_genes(gene: str, established=None, group_of=None) -> list[tuple[str, float]]:
    """The genes this one is asked about, closest first, with how alike each is: the most alike of the genes that something is established for and that belong to another disease group.

    `established` and `group_of` are as in `borrowed`: the benchmark runs this method with one disease group held out and has to be able to say so, and left out they are what `rp8.known` records.
    """
    from .. import known

    established = established or known.established
    group_of = group_of or known.group
    own_group = group_of(gene)
    asked = [other for other in lenders() if group_of(other) != own_group and established(other)]
    return reader.held().alike(gene, asked, NEIGHBOURS)


def _joined(names: list[str]) -> str:
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def _because(gene: str, name: str, who: list[tuple[str, float]], groups: int) -> str:
    """The reason of a lead, with no code in it: who it is established for, how many diseases that is, how alike the closest of them is, and what the two share."""
    closest, similarity = who[0]
    lent_by = _joined([other for other, _similarity in who])
    kind = "a gene of another disease" if len(who) == 1 else (f"genes of {IN_WORDS[groups]} other diseases" if groups > 1 else "genes of one other disease")
    how_alike = f"alike by {similarity:.2f}" if len(who) == 1 else f"the closest of them, {closest}, is alike by {similarity:.2f}"
    shared = _joined(reader.held().in_common(gene, closest, FEATURES_NAMED))
    return (f"{name} is established for {lent_by}, {kind}, among the {NEIGHBOURS_IN_WORDS} genes with a treatment established whose recorded clinical features are closest to those of {gene} "
            f"({how_alike} on a scale of 0 to 1, by the Human Phenotype Ontology; in common: {shared}): a treatment of one may help the other, which has not been shown")


def for_gene(gene: str, established=None, group_of=None) -> list[Candidate]:
    """Leads borrowed for one gene from the genes whose recorded clinical features are most alike its own."""
    from .. import known

    group_of = group_of or known.group
    established = established or known.established
    lent: dict[tuple[str, str], list[tuple[str, float]]] = defaultdict(list)
    for other, similarity in alike_genes(gene, established, group_of):
        for track_and_key in sorted(established(other)):
            lent[track_and_key].append((other, similarity))
    out = []
    for (track, key), who in sorted(lent.items()):
        groups = len({group_of(other) for other, _similarity in who})
        name = library.items(track)[key].name
        out.append(Candidate(
            gene=gene, track=track, item=key, method=METHOD, grade="F1" if groups >= 2 else "F2",
            because=_because(gene, name, who, groups), strength=round(groups + who[0][1], 6), via=who[0][0],
            claim=f"{name} is established for {_joined([other for other, _similarity in who])}",
        ))
    return out


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method has a lead for: a gene with a clinical feature recorded that shares one with a gene of another disease that something is established for."""
    return frozenset(gene for gene in sorted(reader.genes()) if for_gene(gene))
