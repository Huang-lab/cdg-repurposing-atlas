"""The benchmark: what the methods are measured against, how, and what the measurement is worth.

Three things are kept apart on purpose.

`truth` puts the answer keys into one shape, without judging anything.
`score` is the only module in the package allowed to name the blocks that were opened in earlier versions, and it is the only one that computes a result.
`freeze` writes down the hash of everything a score will depend on, before any score is taken.

The order matters and is enforced rather than hoped for: freeze, then score, each run once, by a person, never by a test.
A benchmark that can be scored again until it looks good measures the person running it.
"""
