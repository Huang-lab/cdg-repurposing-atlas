# Pass 3 protocol, version 1.1: pre-data addendum (amendments A, B and C requested by the coordinator)

Status: frozen before any PXD050018 abundance value was read.
Version 1.1 = `PROTOCOL_PASS3.md` (unchanged, SHA-256 ce58ff5fd83e74974a90f298e06374ac95ccb3570b7c03c27a51d063e34538da, frozen 2026-11-19T21:52:07Z) plus this addendum.
Where this addendum and version 1.0 differ, this addendum wins; everything else in version 1.0 stays in force.
The SHA-256 of this addendum and its UTC time are in `PROTOCOL_PASS3.sha256`.

## A. Treatment-split fallback (Level T)

- Level T is tested only if Level O fails and the only failed Level O conditions are pairing conditions A1, A2 or A3 (section 4.1 of version 1.0).
  If O2, O3 or O4 fails for any other reason, or the pairing is accepted, Level T is not tested.
- Channel score: for each of HMGCR, LDLR, FDFT1 and SQLE, the prepared log2 values (section 3 of version 1.0) are z-scored over the 16 channels; the sterol score of a channel is the mean of the four z-scores.
  The 8 channels with the highest score are called treated, the other 8 untreated.
- T1 (gap): g = (score of the 8th ranked channel minus score of the 9th) divided by the pooled within-group standard deviation of the scores (the square root of the mean of the two group variances, each with 7 degrees of freedom); T1 holds if g >= 1.0.
- T2 (stability): the selection-set sterol genes are the core genes plus every selection gene in the exclusion list of section B that comes from GO:0006695 or GO:0045540.
  This set is the core alone (HMGCR, LDLR, FDFT1, SQLE), because no other selection gene is in those terms (checked before the data were opened).
  In 1,000 bootstrap resamples of these genes with replacement (seed 20261119), the score is recomputed; T2 holds if the same 8 treated channels are called in at least 990.
- T3 (hold-out): over the hold-out genes whose documented direction is the same in every disease where they are documented (the gene set of O3), the sign of the unpaired difference (mean of the treated channels minus mean of the untreated channels) agrees with the documented direction for at least 90% of the quantified genes.
- T4 (chance probability): statistic g; null: the four core genes are replaced by four proteins drawn at random without replacement from the same deciles of variance over the 16 channels, and the split and g are recomputed; B = 2,000, seed 20261119; p_T = (1 + number of null g >= observed) / (B + 1) must be below 0.001.
- If Level T is accepted and Level O is not: only the pooled unpaired contrast (limma, design 0 + treatment, unit = channel, residual df = 14, trend on log2 PSMs, BH, Tier 1 and Tier 2 computed) labelled "unpaired, treatment split only", and the three pooled known-rescue pairings KRP2_4, KRP2_8 and KRP2_12 are run.
  No per-disease result is produced under Level T.
- If neither Level O nor Level T is accepted, the reconstruction is rejected as in section 7 of version 1.0.

## B. Circularity guard for the known-rescue test

- The orientation uses the sterol module, and the authors note that the liposome carrier may drive part of it, so a rescue correlation that includes those genes is partly imposed by the layout.
- Every known-rescue pairing is therefore computed twice, with the same statistics as PROTOCOL_PASS2 section 6:
  - (i) on all shared proteins;
  - (ii) on the shared proteins after removing every gene of `notes/exclusion_list.csv`.
- A pairing is called rescue-sensitive only if both (i) and (ii) meet the rule (rho < 0 and one-sided permutation p < 0.05 for the primary pairing).
- The exclusion list is fixed now: 115 genes, the union of the 68 named genes of `notes/documented_values.csv` and the 54 human gene symbols annotated to GO:0006695 (cholesterol biosynthetic process) or GO:0045540 (regulation of cholesterol biosynthetic process), descendants included, from QuickGO (www.ebi.ac.uk/QuickGO, retrieved 2026-11-19T21:54:23Z, cached in `downloads/quickgo/`, built by `code/build_exclusion_list.py`).
  SHA-256: notes/exclusion_list.csv 97e6618420739a6165613b4c86523ec89d225faa9f31e10052b3ae59086f0d6a, downloads/quickgo/GO_0006695.tsv cbf8d78d9d05db55f42c0a3c880c91bd3023b15f43eb7f117a198ac4280f8f9d, downloads/quickgo/GO_0045540.tsv ccf2e1787aa97530f88ccf86ee8a2c7e1079017d1344c73f8033e6fba8f2f76a.
- Matching to the data is by gene symbol (GN= field); a protein row whose symbol is in the list is removed.
- The report states that GLM101 is compared with no empty-liposome control in this plex, so carrier effects and mannose-1-phosphate effects cannot be separated.

## C. Audit trail

- The only code that opens `protein_table_raw.csv.gz` is `code/prepare_data.py`.
  Before it opens the table, it recomputes the SHA-256 of `PROTOCOL_PASS3.md` and of this addendum, compares them with the values in `PROTOCOL_PASS3.sha256`, refuses to run on a mismatch, and on the first run writes the UTC time and both hashes to `logs/abundance_first_opened.txt` (later runs append a line and never overwrite the first).
