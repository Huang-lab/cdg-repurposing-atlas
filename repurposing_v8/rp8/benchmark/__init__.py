"""The benchmark: what the methods are measured against, how, and what the measurement is worth.

Four things are kept apart on purpose.

`estimators` is arithmetic and nothing else: counts in, a figure with its range and a label out, with no file read and no answer list named, so that every figure can be checked by hand on a made-up case.
`truth` puts the answer keys into one shape, without judging anything.
`score` is the only module in the package allowed to name an answer list, and it is the only one that computes a result.
`freeze` writes down the hash of everything a score will depend on, before any score is taken.

The order matters and is enforced rather than hoped for: freeze, then build the answer list that no earlier version opened, then score, each run once, by a person, never by a test.
A benchmark that can be scored again until it looks good measures the person running it.
"""
