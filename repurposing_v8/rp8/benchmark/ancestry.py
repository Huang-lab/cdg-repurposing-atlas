#!/usr/bin/env python3
"""Where a method's inputs and an answer list meet.

A method that reads a resource, and a list whose answers were taken from the same resource, are not independent. The method may have been given the answer in some form,
so a good score on that list proves less than it seems to, and a reader has to be told. Nothing here decides whether the overlap matters: it counts how much of the list it touches
and says so beside the method, in words, and the figures stay where they are. The flag is *possible leakage*, because an overlap in a source is not proof that the answer was used.

Three kinds of overlap are found, and all three are plain set arithmetic on names kept in `resources.py`:

- **A shared resource.** The method's inputs include ChEMBL, and some of the list's answers were taken from ChEMBL. The flag says how many.
- **The list itself.** The method reads the answers of a list, for other diseases, which is what the method that borrows a treatment from a close disease does. The flag says how many answers of the list
  it has read, which is the answers of the lists it reads and not every answer of the family: a family of lists that holds only one list the method reads has been read only in part.
- **The catalogue.** Every method chooses its leads from the same two catalogues, so a source that a catalogue and a list share is shared by every method at once. It is said once, beside the catalogue,
  together with what guessing means, which is picking at random from that catalogue and not from all chemicals.

A learned model has a fourth kind, which the same arithmetic covers: a model trained on regulatory indications shares a resource with every list of regulatory approvals.

A fifth is the one the list built after the freeze has: its two sources do not name the resources they draw on in their answers, so a source that is said to draw on a resource (`resources.DRAWS_ON`)
counts for that resource too, and the flag names the sources the answers were taken from.
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping

from .. import resources


def _reached(answers_by_resource: Mapping[str, int]) -> dict[str, dict[str, int]]:
    """For each resource, the recorded names that the answers of the list were taken from and that stand for it, with how many answers each name has.

    A recorded name stands for the resource it is, for each of the sources it names when it names both, and for everything those sources draw on. An answer is counted once for a resource
    however many of the sources it was taken from draw on it, because the count is of answers.
    """
    reached: dict[str, dict[str, int]] = defaultdict(dict)
    for recorded, count in answers_by_resource.items():
        if not count:
            continue
        names = set(resources.parts_of(recorded))
        for part in tuple(names):
            names |= set(resources.DRAWS_ON.get(part, ()))
        for name in names:
            reached[name][recorded] = int(count)
    return reached


def shared(method_inputs: Iterable[str], answers_by_resource: Mapping[str, int], lists_read: Mapping[str, int] | None = None) -> list[dict]:
    """What a method's inputs have in common with a list: for each resource, how many of the list's answers came from it.

    `answers_by_resource` is what the list records about where its answers came from. `lists_read` names the lists that a method may read as an input, by the name `resources.py` gives each one,
    with the number of the list's answers that each one contributed: a method that reads such a list has read exactly those answers, and no more.
    A resource that a source of the list draws on counts the answers of that source too, and `drawn_through` says which sources and how many answers each, besides the answers recorded as the resource itself.
    """
    total = sum(answers_by_resource.values())
    read = dict(lists_read or {})
    reached = _reached(answers_by_resource)
    found = []
    for resource in sorted(set(method_inputs)):
        if resource in read:
            if read[resource]:
                found.append({"resource": resource, "answers_from_it": int(read[resource]), "answers": total, "reads_the_list_itself": True})
        elif reached.get(resource):
            names = reached[resource]
            flag = {"resource": resource, "answers_from_it": sum(names.values()), "answers": total, "reads_the_list_itself": False}
            through = {recorded: count for recorded, count in sorted(names.items()) if resource not in resources.parts_of(recorded)}
            if through:
                flag["drawn_through"] = through
            found.append(flag)
    return found


def says(flag: dict, method: str) -> str:
    """The flag in the words a reader sees beside the method, with its limit in the same sentence."""
    share = flag["answers_from_it"] / flag["answers"] if flag["answers"] else 0.0
    if flag["reads_the_list_itself"]:
        return (f"Possible leakage: {method} reads the answers of {flag['resource']} for other diseases, which are {flag['answers_from_it']:,} of the {flag['answers']:,} known treatments on this list ({share:.0%}), "
                f"so on this list it is measured with the disease's own group left out, and what it shows here is an upper limit.")
    if flag.get("drawn_through"):
        sources = _joined(f"{name} ({count:,})" for name, count in flag["drawn_through"].items())
        return (f"Possible leakage: the inputs of {method} include {flag['resource']}, and {flag['answers_from_it']:,} of the {flag['answers']:,} known treatments on this list ({share:.0%}) "
                f"were taken from {flag['resource']} or from sources that draw on it ({sources}), so some of what it finds here it may have been given.")
    return (f"Possible leakage: the inputs of {method} include {flag['resource']}, and {flag['answers_from_it']:,} of the {flag['answers']:,} known treatments on this list ({share:.0%}) "
            f"were taken from {flag['resource']}, so some of what it finds here it may have been given.")


def for_methods(methods: Iterable, answers_by_resource: Mapping[str, int], lists_read: Mapping[str, int] | None = None) -> dict[str, list[dict]]:
    """Every method's flags against one list on one track, each with the sentence that goes on the card. A method that touches nothing gets an empty list, which is a finding too."""
    out: dict[str, list[dict]] = {}
    for module in methods:
        flags = shared(module.INPUT_RESOURCES, answers_by_resource, lists_read)
        out[module.METHOD] = [{**flag, "says": says(flag, module.METHOD)} for flag in flags]
    return out


def _joined(names: Iterable[str]) -> str:
    names = list(names)
    if not names:
        return "no recorded source"
    if len(names) == 1:
        return names[0]
    return ", ".join(names[:-1]) + " and " + names[-1]


def the_catalogue(noun: str, items: int, sources: Mapping[str, int], answers_by_resource: Mapping[str, int]) -> dict:
    """The one catalogue that every method chooses from, in words: what a guess is, where the catalogue came from, and which of those sources the answers of the list also came from.

    Every method proposes items of this catalogue, so what it shares with a list is shared by every method at once. That is why it is said here, once, and not beside each method.
    """
    total = sum(answers_by_resource.values())
    reached = _reached(answers_by_resource)
    flags = []
    for resource, count in sources.items():
        names = reached.get(resource, {})
        taken = sum(names.values())
        if taken:
            through = {recorded: answers for recorded, answers in sorted(names.items()) if resource not in resources.parts_of(recorded)}
            where = (f"were also taken from {resource} or from sources that draw on it ({_joined(f'{name} ({answers:,})' for name, answers in through.items())})" if through
                     else f"were also taken from {resource}")
            flags.append({
                "resource": resource, "items_from_it": int(count), "items": items, "answers_from_it": taken, "answers": total,
                **({"drawn_through": through} if through else {}),
                "says": (f"Possible leakage, for every method alike: all of them choose from one catalogue of {items:,} {noun}, {count:,} of which ({count / items:.0%}) came from {resource}, "
                         f"and {taken:,} of the {total:,} known treatments on this list ({taken / total:.0%}) {where}, "
                         f"so which {noun} are in the catalogue at all is not independent of this list."),
            })
    named = [f"{name} ({count:,})" for name, count in sources.items()]
    return {
        "items": items,
        "sources": {name: int(count) for name, count in sources.items()},
        "what_guessing_means": (
            f"Guessing means picking {noun} at random from the catalogue of {items:,} that every method chooses from. That catalogue was assembled from {_joined(named)}, "
            f"so it is already a field of compounds that some resource recorded and not a random sample of chemicals, which makes it a harder bar than picking at random from all of them."
        ),
        "flags": flags,
    }
