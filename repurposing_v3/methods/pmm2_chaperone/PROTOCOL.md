# Protocol: PMM2 pharmacological chaperone triage behind a benchmark

Version 1.0, written on 2026-11-19 (UTC), before any scoring strategy was run on any benchmark compound.
The SHA-256 of this file is in `PROTOCOL.sha256`, and the SHA-256 of every frozen benchmark input is in `benchmark/FROZEN_HASHES.txt`.
Nothing in sections 1 to 9 may change after the hash is written.
A change would be a new protocol version with the old result kept in the record (see `DEVIATIONS.md`).

## 1. Question and decision rule

Question: can a structure-based or ligand-based triage recover published PMM2 stabilisers and activators better than property-matched decoys?
If yes, the strategy is applied to approved and clinical-stage drugs (Stage 2).
If no, no screen is run, and the report says "not validated".
A hit is a hypothesis and never a recommendation.

## 2. Benchmark

### 2.1 PMM2 set

- Source: `benchmark/actives.csv` (every row has a PMID or DOI, a location in the source, a verbatim quote that was machine-checked against the cached open text, and the SMILES derivation).
- Primary actives (`role = pmm2_primary`, n = 8): compound VIII, alpha-Glc-1,6-P2, beta-Glc-1,6-P2, alpha-Man-1,6-P2, alpha-Glc-1-P, alpha-Glc-6-P, alpha-Man-1-P, alpha-Man-6-P.
  All were shown to raise the thermal stability of purified PMM2 (differential scanning fluorimetry or circular dichroism), and compound VIII and alpha-Glc-1,6-P2 also bind by isothermal titration calorimetry.
- Secondary active (`pmm2_secondary`, n = 1): 1,3-bis(3-chlorophenyl)urea, the impurity of the compound VIII screening sample.
  It is used in a sensitivity analysis only.
- Indirect modulators (`pmm2_indirect`, `pmm2_indirect_negative`): celastrol, MG132, epalrestat, alpha-cyano-4-hydroxycinnamic acid, fisetin, pyrogallin, purpurogallin-4-carboxylic acid, suramin, theasinensin A, and eight aldose reductase inhibitors that were not reproducibly active.
  They do not bind PMM2 by the evidence on file.
  They are excluded from the gate and from the decoys, and their scores are reported descriptively.
- Not recoverable: seven of the eight hits of the 2017 screen (Yuste-Checa et al.), because the full text and the supplement are behind a publisher gate (HTTP 403 for scripted access, not bypassed) and no open copy was found.
- Chemotype clusters (`benchmark/clusters.csv`): connected components of the graph that joins two actives with ECFP4 Tanimoto above 0.35.
  The PMM2 primary set has 2 clusters (compound VIII; the seven sugar phosphates).
  The effective sample size is therefore close to 2, whatever the number of actives.
  This is declared before scoring.

### 2.2 External set

- Source: `benchmark/external_actives.csv`, with `benchmark/external_excluded.csv` listing every candidate that was considered and rejected, with the reason.
- Inclusion rule, fixed before scoring: (E1) a deposited crystal structure of the human enzyme in complex with the intact, non-covalent ligand; (E2a) a published statement, checked against the abstract or open text, that the compound rescues or enhances the activity or trafficking of a mutant enzyme in cells, or that it is an approved chaperone.
  Compounds with in vitro stabilisation or a "potential chaperone" statement only are E2b (secondary).
- Targets: GBA1 (6 actives), GLA (7 primary + galactose secondary), GAA (2), HEXA (1), PAH (2 primary + compound IV secondary).
  The primary set has 18 actives and the secondary set adds 2.
- Orthosteric-site filter (computed from structure only, `benchmark/structures/external_site_check.csv`): the residues lining the ligand in its own complex must overlap at least 50% with those lining the reference ligand of the receptor.
  All 20 pass.
- The primary set has 8 chemotype clusters, dominated by one iminosugar cluster.

### 2.3 Decoys

- 50 decoys per active, in `benchmark/decoys.csv`, from the Broad Drug Repurposing Hub (release 2020-03-24) compounds that are Launched or Phase 1 to 3 (4,220 after standardisation).
  `shared/library_v2/L_drug.csv` did not exist, so the brief's fallback was used.
- Matching properties: exact molecular weight, Crippen logP, hydrogen-bond donors and acceptors (Lipinski definitions), rotatable bonds, and net charge at about pH 7.4 (rule based, `chemlib.ionize_ph74`).
  The distance is the Euclidean distance of property differences scaled by 25 Da, 0.7 logP units, 1 donor, 1.2 acceptors, 1.5 rotatable bonds and 0.5 charge units.
  The 50 nearest unique candidates are taken, scarce actives first.
- Constraints: ECFP4 Tanimoto at most 0.35 to every active of the set (for PMM2, to every PMM2 modulator including the indirect ones; for the external set, to every external active of any target); no known PMM2 modulator; for the external targets, no compound that is a known ligand in the PDB entries of that target; chemotype exclusions of plausible binders (hexose phosphates for PMM2, glycomimetics for the glycosidases, pterins and catecholamine or aromatic amino acid analogues for PAH).
- Matching quality is reported in `benchmark/decoy_matching_report.csv`.
  Declared in advance: the sugar bisphosphates are far outside the property range of approved drugs (net charge -4, seven donors).
  The decoys are less charged and less polar than these actives, so any scoring function that rewards charge or polarity will look better than it is.
  The property baselines of section 6 exist to measure this.

## 3. Ligand preparation

- Standardisation (RDKit `rdMolStandardize`): cleanup, largest fragment, neutralisation.
  The tautomer drawn by the source is kept; the canonical tautomer is used only to remove duplicates.
- Ionisation: the rule-based pH 7.4 form of `chemlib.ionize_ph74` (carboxylic, phosphorus oxo-acid and sulfonic acids deprotonated; aliphatic amines and one centre per amidine or guanidine system protonated).
- Conformers: ETKDGv3, seed 20261119, pruning RMS 0.5 A, MMFF94 minimisation (UFF if parameters are missing).
  Docking uses the lowest-energy of 10 conformers.
  The 3-D similarity strategy uses up to 20 conformers.
- Docking input: Meeko 0.8.0 `MoleculePreparation()` defaults, written as PDBQT.

## 4. Receptors and sites (fixed from structure only)

| receptor | PDB entry | chain(s) | site definition | box |
| --- | --- | --- | --- | --- |
| PMM2_P1 | 7O0C (wild type, apo) | A + Mg2+ | Glc-1,6-P2 site, mapped from 7O4G chain A by local superposition | 22 A |
| PMM2_P2 | 7O0C | A and B + Mg2+ | midpoint of the F119 CZ atoms of the two subunits (dimer interface and Cl- patch) | 20 A |
| GBA1 | 6TN1 (unliganded) | A | site of the covalent ligand of 6YUT | 22 A |
| GLA | 3HG2 (empty active site) | A | site of the covalent ligand of 6IBT | 22 A |
| GAA | 5NN3 (unbound) | A | site of the covalent ligand of 7P2Z | 22 A |
| HEXA | 2GJX (unbound) | A | site of NGT in 2GK1 | 22 A |
| PAH | 1J8T (catalytic domain, Fe2+) | A + Fe | site of the adrenaline inhibitor in 3PAH | 22 A |

- Apo or unrelated-ligand structures are used so that no benchmark ligand shaped its own pocket, except that PMM2_P1 and HEXA take their box centre from the complexes of alpha-Glc-1,6-P2 and NGT (acknowledged; both are benchmark actives).
- Preparation: PDB2PQR 3.8.0 with PROPKA at pH 7.4 and the AMBER force field, waters and ligands removed, functional metals kept (Mg2+ in PMM2, Fe in PAH; the Mg2+ ions of the GBA1 entry are crystallisation ions and are dropped), Meeko `mk_prepare_receptor.py`, rigid receptor, run without network access.
- No discrete cavity exists at the PMM2 dimer interface in the crystal structures (the buried-cavity search finds a 32 A^3 cleft at the interface; relaxed settings merge the interface groove into one large region).
  PMM2_P2 therefore tests surface and groove binding at the F119/I120/Cl- patch.
  The binding site of compound VIII is unknown (crystallography failed).

## 5. Candidate strategies

All scores are higher-is-better.

- S1 `dock_site`: AutoDock Vina 1.2.7 built from the pinned source release (Boost 1.87.0), exhaustiveness 8, one mode, seed 20261119, one CPU per job; PMM2 set into PMM2_P1, external set into the receptor of its target.
  Score = minus the best affinity in kcal/mol.
  A failed preparation or docking is scored as the worst value and counted.
- S2 `dock_interface`: the same into PMM2_P2; defined for the PMM2 set only.
  It has no external analogue, so it cannot pass the two-set gate (section 8); it is reported descriptively.
- S3 `lig3d`: USRCAT (RDKit) 3-D shape and pharmacophore descriptors on heavy-atom conformers; the similarity of two molecules is the maximum `GetUSRScore` over all conformer pairs; the score of a query is the maximum over its reference actives.
- S4 `lig2d`: FCFP4 (2048 bits, radius 2) Tanimoto; the score is the maximum over reference actives.
- S5 `consensus`: mean of the within-group percentile ranks of S1 and S3.
- Reference actives for S3, S4 and S5 (leave-cluster-out, the primary version): for a query that is an active or one of its decoys, the references are the primary actives of the set that are not in the cluster of that active.
  For the external set the references are all primary external actives of all targets outside that cluster.
  A query and its own decoys always share one reference set, so the comparison is matched.
- Leave-one-out version (analog recognition; reported but not used for the gate): the references are all other primary actives, including cluster mates.

## 6. Baselines and controls (diagnostics, not candidates)

- Property baselines: AUROC of each of heavy-atom count, molecular weight, logP, topological polar surface area, donors, acceptors, rotatable bonds, aromatic rings and net charge, in the direction that maximises AUROC (so this baseline is optimistic).
  The best of them is the "property baseline".
- Random scores (seed 20261119) as a sanity check.
- Pose reproduction: redocking of the co-crystal ligand into its apo receptor for G16 (PMM2_P1), isofagomine, DGJ, DNJ and tetrahydrobiopterin (run after scoring; a pipeline check, not a gate).

## 7. Metrics

- Per active, the scores of its 50 decoys give a mean and a standard deviation; every score of that group is converted to a z-score with them, so that groups docked into different receptors or compared against different reference sets are comparable.
  A zero standard deviation gives z = 0.
- AUROC on the pooled list of all z-scores (ties count 0.5), and the mean of the within-group AUCs (reported).
- Early enrichment EF1% and EF5% on the pooled list: EF(x) = (expected number of actives in the top ceil(x N) ranks / number of actives) / x, with random tie-breaking in expectation.
- Intervals: 10,000 bootstrap resamples of the actives with replacement (each carries its 50 decoys), numpy generator seeded 20261119, percentile 95% interval.
  The cluster bootstrap resamples chemotype clusters with replacement and keeps all actives of a drawn cluster.

## 8. Gate and verdicts

- Formal gate (the brief): AUROC lower 95% bound above 0.5 and EF5% at least 2, on the PMM2 primary actives and on the external primary actives separately.
  A strategy passes only if it passes on both sets.
- Strict gate: the same with the cluster bootstrap interval.
- Property check: the AUROC point estimate of the strategy must exceed that of the best property baseline on the same set.
- Verdicts: `validated` = formal gate, strict gate and property check all met on both sets; `formal pass only` = the formal gate met, the strict gate or the property check not met (screening is allowed and the hits are labelled "not validated at the chemotype level"); `not validated` = the formal gate not met on at least one set.
- The number of strategies tested is five (S2 cannot pass).
  No multiplicity correction is applied to the gate; the report states the number of candidate tests and the expected number of false passes under the null (about 0.05 per test on each set).
- No setting is tuned on the benchmark.
  Parameters in sections 3 to 5 are the defaults above.
  Any change is a deviation and is logged.

## 9. Stage 2 (only for strategies that pass the formal gate)

- Library: `shared/library_v2/L_drug.csv` if it exists at that time, otherwise the same 4,220 Hub compounds used for the decoys, standardised as in section 3.
- Rank by the passing strategy, cluster by Bemis-Murcko scaffold, flag PAINS and Brenk alerts (RDKit filter catalogues), flag cytotoxic or high-risk compounds from the Hub annotations, and annotate each top hit with the pocket and the variants it could help (`benchmark/structures/pmm2_variant_map.csv`).
- Every row of `results/screen_hits.csv` carries the verdict of its strategy and the label "not validated" unless the verdict is `validated`.
- If no strategy passes the formal gate, no library is screened.

## 10. Reproducibility

- Environment: `requirements.lock` (uv, hashes), CPython 3.12.14, RDKit 2026.09.2, Meeko 0.8.0, PDB2PQR 3.8.0, Biopython 1.88, gemmi 0.7.5, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.1.
- Vina: `tools/bin/vina` built by `scripts/build_vina.sh` from the GitHub release v1.2.7 (source archive) and Boost 1.87.0 (SHA-256 checked against the release checksum); its SHA-256 is in `tools/bin/vina.sha256`.
- Data manifest: `data/manifest.tsv` (URL, retrieval time, bytes and SHA-256 of every download) and `network_hosts.md`.
- Seed: 20261119 everywhere.
- At most 5 sustained cores and 12 GB of memory.
- `run_all.sh` rebuilds everything from the cached downloads.

## 11. Limitations declared in advance

- The PMM2 set has two chemotype clusters; seven of the eight actives are sugar phosphates that are substrates, products or activators and not drug-like.
  Only one drug-like compound (compound VIII) is available, and its binding site is unknown.
- The matched decoys cannot reproduce the charge and polarity of the sugar phosphates.
- The external set is dominated by iminosugars that bind the substrate site of glycosidases; a pass there would show that docking recognises substrate mimics, not that it finds allosteric or interface chaperones.
- Six receptors are single rigid conformations; PMM2 changes conformation on ligand binding (cap and core close).
- Decoys are assumed inactive; some could bind.
