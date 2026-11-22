"""Minimal gene-protein-rule parser (Ensembl ids, 'and', 'or', parentheses), isozyme-aware evaluation and cut sets."""
from __future__ import annotations

import itertools
import re

_TOK = re.compile(r"\(|\)|\band\b|\bor\b|[A-Za-z0-9_.\-]+", re.I)


def parse(s: str):
    s = (s or "").strip()
    if not s:
        return None
    toks = _TOK.findall(s)
    pos = 0

    def peek():
        return toks[pos] if pos < len(toks) else None

    def eat():
        nonlocal pos
        t = toks[pos]
        pos += 1
        return t

    def p_or():
        parts = [p_and()]
        while peek() is not None and peek().lower() == "or":
            eat()
            parts.append(p_and())
        return parts[0] if len(parts) == 1 else ("or", parts)

    def p_and():
        parts = [p_atom()]
        while peek() is not None and peek().lower() == "and":
            eat()
            parts.append(p_atom())
        return parts[0] if len(parts) == 1 else ("and", parts)

    def p_atom():
        t = eat()
        if t == "(":
            node = p_or()
            if peek() == ")":
                eat()
            return node
        return ("g", t)

    return p_or()


def genes(tree) -> set:
    if tree is None:
        return set()
    if tree[0] == "g":
        return {tree[1]}
    return set().union(*(genes(c) for c in tree[1]))


def active(tree, ko: set) -> bool:
    """True when the reaction keeps at least one functional enzyme after the genes of `ko` are deleted."""
    if tree is None:
        return True
    k = tree[0]
    if k == "g":
        return tree[1] not in ko
    if k == "or":
        return any(active(c, ko) for c in tree[1])
    return all(active(c, ko) for c in tree[1])


def cut_sets(tree, maxsize=4, maxsets=64):
    """Minimal sets of genes whose joint deletion disables the reaction (empty tree: no cut set)."""
    if tree is None:
        return set()
    k = tree[0]
    if k == "g":
        return {frozenset([tree[1]])}
    child = [cut_sets(c, maxsize, maxsets) for c in tree[1]]
    if k == "and":                                   # disabled when any complex member is lost
        out = set().union(*child)
    else:                                            # 'or': every alternative must be lost
        out = {frozenset()}
        for cs in child:
            nxt = set()
            for a, b in itertools.product(out, cs):
                u = a | b
                if len(u) <= maxsize:
                    nxt.add(u)
            out = nxt
            if not out:
                return set()
            if len(out) > maxsets:
                out = set(sorted(out, key=lambda x: (len(x), sorted(x)))[:maxsets])
    return minimal(out)


def minimal(sets):
    sets = sorted(set(sets), key=len)
    keep = []
    for s in sets:
        if not any(t <= s for t in keep):
            keep.append(s)
    return set(keep)
