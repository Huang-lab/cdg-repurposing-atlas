# Leakage note: direction-aware target pharmacology (SPEC section 6, independence caveat)

The matcher has no trainable parameter and was fitted to nothing.
It is built on public drug-target knowledge bases, and those hold facts that the truth builder can also collect, so a pass on a sealed block must be labelled "possible train-test leakage", never "validated".
A fail is not affected by leakage.

## What the method is built on

All statements below were checked in the first program's code and README (`targets/README.md`, `targets/code/protocol.py`) and in the code of this folder.

- ChEMBL mechanism-of-action records (ChEMBL_37, REST), Open Targets drug and clinical-candidate records (release 26.09, derived from ChEMBL), DGIdb 5 interaction claims (data version 202610; the first-program README says DGIdb ingests ChEMBL, GtoPdb, TTD, NCI and the Broad Drug Repurposing Hub among others) and SIGNOR signed edges (through OmniPath).
- The protocol (rules, thresholds, tier base scores) was frozen in the first program on 2026-11-19 at 15:09 UTC before any truth row was evaluated, and its AST hash is unchanged here (`tests/test_frozen_logic.py`).
- The score uses no indication.
  Open Targets lists the indications of a drug (disease, clinical stage); the frozen code copies the first three into the evidence note of a hit, and never into the score or the ordering.

## Where a sealed pair could still be reproduced from the sources

- A mechanism record exists because a drug was developed or approved for some disease.
  If a sealed positive is a drug that acts on the gene's own protein (an activator, chaperone or cofactor-type agent), a paralog or a SIGNOR regulator, the record may exist because of that very use.
- The mechanism tiers do not know the treatment relation, only the target relation.
  The matcher cannot name a nutrient, a vitamin, a metal or a bypass substrate at all (no recorded target action on the gene), and it lists nothing for a gene without a recorded agent.
- The T3 tier (signed upstream regulators) reaches agents that act on another protein than the gene's own, from curated signalling edges, not from disease knowledge.

## What the dev run shows about overlap

Of the 86 dev positives that the declared scope covers, exactly one is scored by this method: carglumic acid for CPS1 (a tier-1 record with an activating action on the gene's own protein; `results/benchmark_dev_pairs.csv`, truth id TV2-0191).
The other 85 positives and all 29 covered contraindicated pairs are unscored.
That one pair is the kind of case where the mechanism record may exist because of the very use that the truth row documents, so a sealed pass would deserve the leakage label.
The sealed blocks are scored by the coordinator.

## Status of this baseline

- Training data of the method: none (rule-based).
- Source knowledge: drug-target-action records and signed edges as listed; no drug-disease treatment pairs are read except for the evidence note.
- Gate label if it passes on a sealed block: "possible train-test leakage".
