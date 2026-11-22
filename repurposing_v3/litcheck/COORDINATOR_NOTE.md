# Coordinator note on the blinded literature check (20 Nov 2026)

Design, in order.
1. The hits (gene-specific and generic leads of the release ranker), the two kinds of matched controls and 16 calibration pairs were merged, shuffled and given opaque ids; the key and the analysis plan were written to the coordinator's private folder and hashed before any retrieval (`ANALYSIS_PLAN.md` sha256 19e1c230e5725e405889e39eda2ad71f7fd1ffbad995ddb9f30888dfb4ea2340; `pairs_blinded.csv` sha256 d155a4c925cdc5a03bfab7a2726387c99a5bdc822e5e3b423ca84335ab5018ce).
2. A retrieval agent that never saw the key collected European PMC and ClinicalTrials.gov records with one query builder for all 321 pairs (`README.md`, `DEVIATIONS.md`, `quality/`).
3. Grader packets were built by `make_packets.py` with one rule for every pair: a European PMC record is shown if it was returned by the fielded query Q1 (gene and intervention terms in title or abstract at European PMC) or if its title or abstract mentions at least one intervention term and at least one gene or condition term; all trials are shown.
   Pairs without a shown record or trial are graded E0 automatically (227 of 321).
   The first version of the rule had no Q1 pass-through; the pass-through was added before the key was opened for any purpose, because Q1 records already satisfy the rule at the source.
   After the packets were final the key was opened once to check coverage of the calibration pairs (8 of 8 textbook positives have records, 0 of 8 nonsense pairs); the rule was not changed afterwards.
4. Three graders (R1 to R3) received disjoint thirds of the 94 pairs with records and the ring rule gave a different grader a random 24 of them for a second grade (`make_assignments.py`).
   Graders saw only packets, the rubric and their assignment files.
5. Analysis follows the frozen plan (`benchmark/harness/analyze_litcheck.py`).

Known limits.
- Only title, abstract and trial records are graded, and only records returned by the two queries; the packet rule can drop a record that the gene or compound names differently from the synonym lists.
- The plan's second-grader sample is 25 percent of the pairs that have records (24 of 94), not of all 321.
- The controls are of two kinds, each controlling one confounder; neither controls both gene and compound prominence.
