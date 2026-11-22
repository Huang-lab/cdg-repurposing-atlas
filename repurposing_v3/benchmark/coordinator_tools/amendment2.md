
## 11. Amendment 2 (20 Nov 2026, written before sealed block B was opened or scored)

This amendment fixes how sealed block B is used.
It was written by the coordinator after sealed block A had been scored for the individual methods and for the first combined ranker, and before any file of block B was opened, scored or inspected.

1. Status of the blocks.
   Block A is spent: it was scored for several methods and for the first combined ranker, and it was used for Amendments 1, 1b and 1c.
   Block B has not been read, scored or inspected by anyone.
   Only the frozen combined rankers listed in item 2 are scored on B, once each.
   No individual method is scored on B; each keeps its sealed-A verdict.
2. Rankers scored on B (all frozen and hashed before B is opened).
   - N1, primary, L_nutr: the features of the first combined ranker (cofactors_v2, popularity prior, contraindication prior, adjacency flag), trained on dev only.
     This is the ranker already scored on block A (verdict there: partly validated); N1 is its replication on fresh data.
   - N2, secondary, L_nutr: the features of N1, trained on dev plus block A.
   - N3, secondary, L_nutr: the features of N1 plus metabolic_v2, trained on dev only.
   - D1, exploratory, L_drug: target matcher and accumulation_v2 with the two priors and the adjacency flag, trained on dev only.
   - D2, exploratory, L_drug: D1 plus MATRIX, labelled "possible train-test leakage".
   The verdict of the nutrient partition is the verdict of N1.
   N2, N3, D1 and D2 are reported with the same metrics and cannot replace the verdict of N1 after B has been seen.
3. Why N1 does not contain metabolic_v2.
   The rule is that the primary ranker contains only methods whose sealed-A verdict is `partly validated` or better.
   metabolic_v2 was frozen on 20 Nov 2026 (63 hashes verified) and scored once on block A: verdict `not validated` (gene-specific gain +0.015, +0.000 after dropping the two most influential disorder clusters, top-10 recall 0.015).
   N3 is the pre-registered test of whether it adds value inside a combined ranker.
   The target matcher, MATRIX and accumulation_v2 have verdict `not validated` and are drug-side; they enter only the exploratory L_drug rankers.
4. Baselines on B.
   The popularity baseline of a ranker is computed from the same training clusters as that ranker (dev for N1, N3, D1, D2; dev plus A for N2).
   The adjacency baseline is unchanged.
   The gate, the secondary endpoints and the verdict ladder are those of section 6 and Amendments 1, 1b and 1c.
5. Release model.
   After the block B results are recorded, the release ranker for L_nutr is refit on dev, A and B with the feature set of N1 and the same selection procedure for C, and it produces the CDG hit list.
   The release model is not scored on any block.
   Its evidence is the block B verdict of N1.
6. Methods revised after this point are new versions with no sealed evidence and are labelled `untested`.
