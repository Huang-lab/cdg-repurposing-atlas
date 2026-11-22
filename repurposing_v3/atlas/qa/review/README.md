# Model review of the atlas explanations

A language model, not a human expert, read samples of the atlas records and judged their biochemistry.
The aim was to find errors that a rule can remove.
It is not a review by a glycosylation biochemist, and it shares blind spots with the model that wrote the rules.

## What the reviewer got

- `BRIEF.md`: the instructions of round 1; later rounds repeated them with the round's file name and the output format of the previous round.
- One packet per round (`packet_round1.json` to `packet_round4.json`): for each record the gene and its function text, the item, tier, role, route, explanation, caveats and the first evidence records.
  A packet holds no truth label, rank score, file path or any information about the project beyond the record itself.
- Web search was allowed for public facts about genes, enzymes and compounds (gene symbols and compound names only).

## Rounds

| round | file | records | what it checked |
|---|---|---|---|
| 1 | `packet_round1.json`, `report_round1.txt` | 68 | every route-backed lead of the first build plus random draws of tiers A to D |
| 2 | `packet_round2.json`, `report_round2.txt` | 96 | the same 68 records after the first fixes, plus 28 new records |
| 3 | `packet_round3.json`, `report_round3.txt` | 87 | 38 re-check records plus 49 new records drawn from tiers A to E |
| 4 | `packet_round4.json`, `report_round4.txt` | 71 | 22 re-check records plus 49 new records drawn from tiers A to E |

194 different records were read in all.
The packets are the text that the reviewer saw; the atlas has changed since, so a packet is not the current text of a record.
`../../code/make_review_packet.py` draws a packet from `data/atlas.json` with a fixed seed (rounds 3 and 4 were drawn with seeds 20261122 and 20261123; the draw of round 3 reproduces from the build it was drawn from).

## How to read the numbers

- Verdicts are the reviewer's own words ("ok", "questionable", "overclaim", "wrong", "n/a" for a record without route, "unsure").
- The fixes of a round were tuned on the records that the reviewer had seen, so a later round on the same records measures repair and not the error rate.
  Only the new records of a round measure what is left, and each round after the first used new records for that purpose.
- A record can have a problem in the route, the explanation or the tier (the reviewer also judged whether the tier fits its definition from round 3 on).
- The reports are model output, kept as written (the indentation added by the tool that returned them is removed).

## Results in short

| round | new records | wrong routes | wrong explanations | overclaiming explanations | records with any problem |
|---|---|---|---|---|---|
| 1 (first build) | 68 | 9 of 68 | 17 of 68 | 20 of 68 | not counted |
| 2 | 28 | 1 | 5 | 2 | 7 of 28 explanations wrong or overclaiming |
| 3 | 49 | 0 | 1 | 8 | 13 (27 percent), tier included |
| 4 | 49 | 1 | 1 | 5 | 12 (24 percent), tier included |

- The repairs worked on the records that they were tuned on: of the 68 records of round 1, routes wrong fell from 9 to 0 and explanations wrong from 17 to 3 in round 2.
- On records that nobody had tuned on, about a quarter still had some problem in rounds 3 and 4 (25 of 98), mostly tier opinions, overclaiming wording and rare cases; each round found a different tail, so a fifth round would find more.
- After round 4 the builder was changed once more (see `KNOWN_DEFECTS.md` item 31); those changes were not read by the reviewer.

## What the review changed

Each class of error became a rule in `../../code/modelgraph.py`, `../../code/leads.py` or `../../code/leads_build.py`, with a test in `../../tests/test_atlas.py` where the rule can be tested; `../../../METHODS.md` section 7 lists the rules and `../../../KNOWN_DEFECTS.md` items 26 to 36 the limits that remain.
