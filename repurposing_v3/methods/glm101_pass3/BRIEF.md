# Brief: GLM101 proteome (PXD050018), pre-registered layout reconstruction and known-rescue test

Read `shared/COMMON_BRIEF_V2.md` first (the sealed-set rules do not concern you, but the other constraints do).
Also read `proteomics/README.md`, `proteomics/PROTOCOL_PASS2.md` (especially sections 3 and 4) and the pass 2 code under `proteomics/code/`, which you may read and reuse.

## Situation

- The GLM101 plex (PXD050018, Budhraja et al. 2024, Mol Genet Metab 142:108487, PMID 38733638, PMC11166087) is TMTpro 16-plex of fibroblasts from 8 patients, each with and without GLM101: 3 PMM2-CDG, 3 ALG2-CDG and 2 ALG11-CDG individuals (Figure 1B), so 3+3+3+3+2+2 = 16 channels and no healthy controls.
- The pass 2 agent extracted the protein table (channels S1 to S16) and kept it in `proteomics/data/pass2/PXD050018/`.
  It refused to infer the layout, so all four GLM101 contrasts were blocked.
- The user has now approved a reconstruction under pre-registration, with every result labelled "layout reconstructed".
- The paper text reports effects that can validate a layout without using the downstream test: for example HMGCR up about 3.6-fold in PMM2 and 3.4-fold in ALG2 (treated over untreated), SERPINB2 and other named proteins, and "no significant increase" in ALG11 (read the full text and figures for exact statements).
  Figures 2 to 5 and supplementary figures S1 to S4 show labelled proteins; the figure images are at `https://cdn.ncbi.nlm.nih.gov/pmc/blobs/168f/11166087/...` (links on the PMC page `https://pmc.ncbi.nlm.nih.gov/articles/PMC11166087/`), and you can view downloaded images with the Read tool.

## Stage 1: pre-registration (do NOT open the PXD050018 abundance table yet)

1. Gather every documented fact: group sizes and design, TMTpro channel naming in the pdResult metadata that the pass 2 agent already recorded (read its notes, not the abundances), the paper's numeric statements and labelled proteins with their approximate fold changes and directions (note the source and an uncertainty for values read from images), and any statement about channel order.
2. Write `glm101_pass3/PROTOCOL_PASS3.md` BEFORE opening abundances.
   It must contain:
   - The identifiability question: is the layout (which channel is which individual and which treatment) recoverable from documented information plus treatment-agnostic structure in the data?
   - The search space, fixed now.
     Suggested: (a) donor pairing is inferred from the data (treatment-agnostic: each individual's two channels are the most similar pair after regressing out nothing about treatment); (b) treatment orientation within each pair and disease assignment of the 8 pairs are scored against the documented values (HMGCR and the other named proteins), with the search space of all assignments consistent with 3+3+2 pairs and 2 orientations per pair (560 x 256 layouts) or a smaller pre-specified set that follows the figure order; you may design a better scheme, but fix it before looking.
   - The scoring rule and the acceptance rule, with numbers: tolerance on each published fold change, a hold-out of at least a third of the named proteins that are NOT used for selection and must be reproduced afterwards, a minimum margin between the best and the second-best layout, and a permutation analysis over the same search space that gives the chance probability of a layout fitting this well.
     State the thresholds, for example acceptance only if the best layout fits all hold-out proteins in direction and within tolerance, the margin is clear, and the search-space-corrected p is below 0.001.
   - What happens on rejection: the layout stays unresolved, the email to the authors is the only route, and nothing further is run.
   - The downstream analyses (Stage 2) and the rule that the known-rescue result must not influence layout choice.
3. Compute the SHA-256 of the protocol and write it to `PROTOCOL_PASS3.sha256` with the UTC time.
   Then `SendMessage` to `main` with a five-line summary of the protocol and its path, and stop.
   The coordinator will reply with a go-ahead or with changes.
   Do not open the abundance table before that reply.

Also in Stage 1 (it does not touch abundances): write `glm101_pass3/email_to_authors.md`, a short polite draft to the corresponding authors asking for the TMT channel map of PXD050018 (channel to individual and treatment, GLM101 dose and duration, any pooled reference channel).
Use placeholders for the sender; contain no project description beyond the public accession and paper.
Do not send anything anywhere.

## Stage 2 (after the go-ahead): execute

1. Run the pre-registered reconstruction exactly as written, including the permutation analysis and the hold-out check.
   If the acceptance rule fails, stop, report the result as "layout not identifiable", and do not widen the search space or the tolerances.
2. If accepted, run the four GLM101 contrasts of pass 2 (PMM2, ALG2, ALG11, pooled; line-blocked limma as in PROTOCOL_PASS2 section 2) and compare the counts of significant proteins with the paper's statements.
3. Run the known-rescue validation as specified in PROTOCOL_PASS2 section 4, labelled "layout reconstructed", and report the 12 pairings with permutation p-values.
   Also report the result when only the documented-value layout evidence is considered for each disease separately.
4. If the layout is accepted and the known-rescue check shows reversal of a disease signature, state exactly what that supports and what it does not (no healthy controls in the plex, three or fewer lines per disease).
5. Update `proteomics`-style outputs in your own directory: `results/layout_candidates.csv`, `results/layout_acceptance.json`, `results/glm101_contrasts.csv`, `results/known_rescue_validation_pass3.csv`, `README.md`, `DEVIATIONS.md`.
   Keep the run reproducible (`run_all.sh`), with the pass 2 code referenced by path or copied in.

Do not alter anything in `proteomics/`.
Final report at most 500 words.
