#!/usr/bin/env python3
"""How each method does on what has been published for the CDG genes themselves, with the published-evidence overlay off.

No CDG gene is in any answer list, so everything the benchmark measures is about other diseases. This is the one place the methods are held against CDG, and it is held against records
that were read before some of the rules were written: a rule of the register was added because a published CDG record showed the lead it removed would have been right,
and the same goes for the shape of a method here and there. So the result is reported, in counts, and labelled **not blind**. It shows what a gene page would have said and not how well a
method will do on a CDG gene it has never seen.

The records are the published benefits in patients and the rescues in the laboratory (`known.established_for_cdg`), and a lead is the same lead the pages show, with the gene's own disease group held out
so that the method that borrows a treatment cannot borrow it from the gene's own record.

Every figure is the same figure that is computed for an answer list, from the same function: the check is `measure.measure` run on a key made of these records, so a definition cannot differ.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence

from .. import known, order
from . import measure, truth

BLOCK = "cdg_published"
LABEL = ("Not blind: some of the rules of this package were written after these records were read, "
         "so this shows what the gene pages would have said and does not predict a CDG gene that has not been written about.")


def cdg_key(popularity: truth.Key, record: Mapping[str, frozenset[tuple[str, str]]] | None = None, group_of: Callable[[str], str] | None = None) -> truth.Key:
    """The published CDG records as an answer key, tiered by how many disease groups use the same item in the list popularity is counted over.

    `popularity` is a key made of the older lists, never of anything newer than the freeze, so the check can be taken before the freeze as well as after.
    """
    record = known.established_for_cdg() if record is None else record
    group_of = group_of or known.group
    used_by = {track: popularity.groups_using(track) for track in measure.TRACKS}
    answers = []
    for gene, pairs in sorted(record.items()):
        group = group_of(gene)
        for track, item in sorted(pairs):
            users = set(used_by[track].get(item, ())) | {group}
            answers.append(truth.Answer(
                block=BLOCK, gene=gene, group=group, track=track, item=item, says="known_treatment", strength="published",
                in_the_catalogue=True, shared=len(users - {group}) > 0, groups_using_it=len(users), resource="published CDG records",
            ))
    return truth.Key(tuple(answers))


def check(popularity: truth.Key, leads_for: Callable[[str, str], list], methods: Sequence,
          record: Mapping[str, frozenset[tuple[str, str]]] | None = None, order_leads: Callable[[list], list] = order.display_order,
          popularity_lists: Sequence[str] = ("development",)) -> dict:
    """Every figure of an answer list, for the published CDG records, labelled not blind. `popularity_lists` says which lists `popularity` was counted over, so a recount can find them."""
    key = cdg_key(popularity, record)
    measured = measure.measure(key, popularity, leads_for, methods, order_leads=order_leads)
    return {"label": LABEL, "lists": [BLOCK], "popularity_over": list(popularity_lists), "records": key.counts(), "tracks": measured["report"]["tracks"],
            "leads": measured["leads"], "answers": measured["answers"]}
