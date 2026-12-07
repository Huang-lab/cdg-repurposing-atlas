# What Changed from Version 4 and Version 5 (`CHANGES_FROM_V4_AND_V5.md`)

This file summarizes why version 4 and version 5 produced sharply different CDG outputs and how version 6 resolves the trade-off between coverage and rigor.
Every number below comes from the committed manifests and scorecards of versions 4, 5, and 6, and every row remains a bench hypothesis rather than clinical advice.

## 1. Side-by-Side Comparison

| Dimension | Version 4 (`repurposing_v4`) | Version 5 (`repurposing_v5`, deprecated) | Version 6 (`repurposing_v6`) |
| --- | --- | --- | --- |
| CDG genes with any row | 180 of 198 (18 empty) | 95 of 198 (103 empty) | 178 of 198 (20 empty) |
| CDG genes with computational predictions | 180 of 198 | 8 of 198 (Group 3) | 175 of 198 (144 drug, 123 nutrient) |
| Table structure | Two-track (up to 15 drugs + 12 nutrients per gene) | Single evidence-first list per form | Two-track (up to 15 drugs + 12 nutrients) with Tier E verified evidence first |
| Verified CDG clinical/lab literature | 4 hand-written additions (3 had wrong PMIDs before correction) | 91 genes with script-checked PMID/NCT records | All 91 genes carried forward with 344/345 checked PMID/NCT records |
| Tried-or-avoid safeguard table | None (`epalrestat` absent only by score; `magnesium` #1 on `MAGT1`) | 39 clinical/dietary rows | 68 rows across 32 genes (39 literature/dietary + 29 quarantined self-sabotage) |
| Structured S1-S4 safety grading | Boxed-warning boolean only; 97% of nutrients had generic disclaimer | Full S1-S4 label, organ-overlap, and intake-limit grading | Full S1-S4 grading attached to every Track A and Track B row |
| Known CDG sugar therapies (`MPI`, `PGM1`, `CAD`) | `mannose` #2 behind `zinc` on `MPI`; `galactose` #2 behind `selenium` on `PGM1`; `uridine` #8 on `CAD` | Ranked #1 via Group 1 literature | Ranked #1 on both literature AND bug-fixed channel-split ranker (without hand-coded boosts) |
| `C18orf32` and `SMN1` symbol bug | Dropped by uppercase-only regex (`43/44` covered on Block C) | Fixed (`20,277` genes) | Fixed (`44/44` covered on Block C; all 198 CDG genes scored) |
| Block B regression verdict (drugs / nutrients) | `validated on secondary endpoint` / `not validated` | Not scored with combined ordinal ranker | `validated` / `validated` |
| Block D metabolic regression top-10 hits (gene-specific drug / combined nutrient) | 1 of 21 / 2 of 16 | 1 of 21 / 0 of 16 (`P1`) | 2 of 21 / 2 of 16 (low power, used regression check) |

## 2. Key Repairs Over Version 4

1. **Eliminated promiscuous >15-gene Human-GEM homology dumps (`R_MAR00924`, `R_MAR00925`)** that falsely proposed glucosylceramide synthase inhibitors (`eliglustat`, `miglustat`) for `STT3B`, `B3GLCT`, `POMGNT1`, and `B4GALT7`.
2. **Stopped `M1` backward precursor starvation and `M2` feeder-enzyme inhibition**, removing `SRD5A3` inhibitors on dolichol-dependent genes, `FDPS` bisphosphonates on `DHDDS` and `NUS1` (leaving `lonafarnib` as the clean farnesyltransferase shunt), `IMPA1` lithium starvation on `PIGA`, and intestinal alpha-glucosidase blockers on `PMM2`, `MPI`, `PGM1`, and `GFPT1`.
3. **Restricted `suppressor_drug_v6` `S1` activation to physical complexes or experimental PPIs**, eliminating all 8 `STRING_db` pathway-coannotation false positives (`CAD -> carglumic acid`, `GALM -> migalastat`).
4. **Restricted `paralog_tx_v6` `TX2` paralogs to functionally compensating isoenzymes**, removing sequential `ALG*` glycosyltransferases, `COG*`/`TRAPPC*` complex subunits, distinct-cargo `SLC35*` transporters (`SLC35A2` vs `SLC35A3`), and 1-of-5-domain `CPS1` on `CAD`, while doubling `dev + B` true hits from 4 to 8 and filtering systemic sex/corticosteroid hormones.
5. **Split `cofactors_organic_v6`, `flux_bypass_v6`, and `cofactors_metal_v6`**, fixing leaving-group (`BY_PRODUCT_CHEBI`), degradative-gene (`DEGRADATIVE_GENES`), and glycosyltransferase acceptor (`B4GALT1 + N-acetylglucosamine`) false positives and preventing divalent metal keywords from outranking true monosaccharide bypasses.
6. **Fixed `stack_v4.py` Defect 16 (clipped CV regularization grid) and Defect 44 (120-item per-gene truncation)**.

## 3. Key Expansions Over Version 5

1. **Restored full two-track CDG hypothesis breadth (178 of 198 genes covered)** instead of hiding all computational rules with historical precision below 5%.
2. **Restored both transporter and transferase nucleotide-sugar donor-loading (`donor_loading_cdg_v6.csv`, 40 candidates across 38 CDG genes)** in `Tier_B` with explicit biosynthesis/transport caveats.
3. **Restored bug-fixed transcriptional and backup-isoenzyme hypotheses (`paralog_tx_v6`)** in a clearly labeled exploratory `Tier_C` rather than discarding coverage for trafficking, tethering, and ER complex genes.
