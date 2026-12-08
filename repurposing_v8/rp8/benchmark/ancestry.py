#!/usr/bin/env python3
"""Where a method's inputs and an answer list meet.

A method that reads a resource, and a list whose answers were taken from the same resource, are not independent. The method may have been given the answer in some form,
so a good score on that list proves less than it seems to, and a reader has to be told. Nothing here decides whether the overlap matters: it counts how much of the list it touches
and says so beside the method, in words, and the figures stay where they are. The flag is *possible leakage*, because an overlap in a source is not proof that the answer was used.

Two kinds of overlap are found, and both are plain set arithmetic on names kept in `resources.py`:

- **A shared resource.** The method's inputs include ChEMBL, and some of the list's answers were taken from ChEMBL. The flag says how many.
- **The list itself.** The method reads the answers of the list, for other diseases, which is what the method that borrows a treatment from a close disease does. Every answer of the list is touched.

A learned model has a third kind, which the same arithmetic covers: a model trained on regulatory indications shares a resource with every list of regulatory approvals.
"""
from __future__ import annotations

from collections.abc import Iterable, Mapping


def shared(method_inputs: Iterable[str], answers_by_resource: Mapping[str, int], names_of_the_list: Iterable[str] = ()) -> list[dict]:
    """What a method's inputs have in common with a list: for each resource, how many of the list's answers came from it.

    `answers_by_resource` is what the list records about where its answers came from, and `names_of_the_list` are the names the list is itself known by as an input:
    a method that reads the list shares every one of its answers.
    """
    total = sum(answers_by_resource.values())
    own = set(names_of_the_list)
    found = []
    for resource in sorted(set(method_inputs)):
        if resource in own:
            found.append({"resource": resource, "answers_from_it": total, "answers": total, "reads_the_list_itself": True})
        elif answers_by_resource.get(resource):
            found.append({"resource": resource, "answers_from_it": int(answers_by_resource[resource]), "answers": total, "reads_the_list_itself": False})
    return found


def says(flag: dict, method: str) -> str:
    """The flag in the words a reader sees beside the method, with its limit in the same sentence."""
    if flag["reads_the_list_itself"]:
        return (f"Possible leakage: {method} reads the answers of {flag['resource']} for other diseases, so on this list it is measured with the disease's own group left out, "
                f"and what it shows here is an upper limit.")
    share = flag["answers_from_it"] / flag["answers"] if flag["answers"] else 0.0
    return (f"Possible leakage: the inputs of {method} include {flag['resource']}, and {flag['answers_from_it']:,} of the {flag['answers']:,} known treatments on this list ({share:.0%}) "
            f"were taken from {flag['resource']}, so some of what it finds here it may have been given.")


def for_methods(methods: Iterable, answers_by_resource: Mapping[str, int], names_of_the_list: Iterable[str] = ()) -> dict[str, list[dict]]:
    """Every method's flags against one list on one track, each with the sentence that goes on the card. A method that touches nothing gets an empty list, which is a finding too."""
    names = tuple(names_of_the_list)
    out: dict[str, list[dict]] = {}
    for module in methods:
        flags = shared(module.INPUT_RESOURCES, answers_by_resource, names)
        out[module.METHOD] = [{**flag, "says": says(flag, module.METHOD)} for flag in flags]
    return out
