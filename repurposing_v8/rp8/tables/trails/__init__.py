"""The builders of trails, one module for each method, named as the method is (`trails/matrix.py` for the method `matrix`).

A builder has one function, `trace(candidate)`, that takes one reason of one lead (a `Candidate` as a method proposed it) and returns its steps (`trail.Link`). `trail.trace` calls it and holds what it returns to the lead.
A builder may set `VIA_IS_NAMED = False` when what its method writes as `via` is not something a reader reads and so is not named in the steps.
"""
