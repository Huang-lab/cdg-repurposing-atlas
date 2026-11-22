# Response to the independent review of the source tables (21 Nov 2026)

The reviewer is a model that took no part in building the tables.
`BRIEF.md` is the brief that it received and `report.txt` is its report as it came back; only the names of the local folders in its first lines were replaced by `<build tree>`, `<package>` and `<archive>`.
It returned 41 items in the tasks A to G.
Each item was checked against the file or the live source that it names before anything was changed.
38 items were confirmed and 3 were confirmed in part (A3, A4 and C4); none was rejected.
Of the eight hand-written notes on single papers, two were wrong (G1 and G2) and one claimed more than the registries show (G3); they were corrected or dropped.
A model is not an expert in the fields behind the papers, and most checks of papers used the abstracts; the full text was read only for PMID 41075780 (G1).
No author of a source has seen the tables.

After the changes the registry has 99 sources (11 added), 237 papers and trials (2 added) and 266 link checks, of which 263 are ok and 3 are blocked as before (ctd, europe_pmc and omim).
The full link check was repeated live after the changes, and the tests, the lint and the layout check of the pages passed.

## Task A: facts of the curated sources

- A1, confirmed.
  The archive says that the two saved TxGNN lookup files were verified byte for byte against Biomni's official public release (Biomni revision 400c1f366b96...), and the TxGNN repository has no releases (GitHub API record of 18 Nov 2026).
  The program refitted the pinned official TxGNN architecture itself (archive folder `txgnn_cdg_complete_fit_v1`).
  The rows `txgnn_repo` and `biomni_repo` now say all of this.
- A2, confirmed.
  The README of OREVID v1.3.0 gives the code license as MIT and the license of the data and results as CC BY-NC-SA 4.0.
  The license and the note of `orevid_software` say so.
- A3, confirmed in part.
  The code of the truth builder (`truth_v2/scripts/build_universe.py`, `freeze_libraries.py`) and `truth_v2/README.md` use the gene column of Table 2; `truth_v2/LIBRARY_RULES.md` line 26 says Table 1, which is wrong.
  The row `treatable_id_2021` now names Table 2.
  The frozen document was left as it is, and the inconsistency is item 48 of `KNOWN_DEFECTS.md`.
- A4, confirmed in part.
  `validation_package/inputs/RUN_PLAN.md` step 6 names PXD050018 (the missing channel layout is the blocker), so the tag `validation` stays.
  The method that read the dataset (`glm101_pass3`) had no tag; the new tag `glm101` is on `pride_pxd050018`.
- A5, confirmed.
  `methods/matrix_v2/README.md` names `mondo.sssom.tsv` of the master branch, fetched 2026-11-19.
  The version of `mondo` now names both uses.
- A6, confirmed.
  `methods/matrix_v2/README.md` line 37: of 1,927 entries, 1,743 have scores, 1,406 map to the drug library, 141 to the nutrient library and 391 to neither.
  `matrix_lists` now says that.
- A7, confirmed.
  `methods/pmm2_chaperone/network_hosts.md` and its README name RCSB PDB (7O0C, 7O1B, 7O4G, 7O58, 7O5Z, 2AMY and 2Q4R), AutoDock Vina 1.2.7, RDKit 2026.09.2 and OpenAlex, which were missing.
  The Repurposing Hub (2020-03-24), PubChem, AlphaFold (AF-O15305-F1, version 6), UniProt (O15305) and Europe PMC were not tagged for the method.
  Four rows are added, and the new tag `pmm2` is on the five existing rows.
- A8, confirmed.
  `methods/glm101_pass3/network_hosts.md` and its README name QuickGO (GO:0006695 and GO:0045540) and limma 3.66.0 with R 4.5.
  Two rows are added with the tag `glm101`.
- A9, confirmed.
  The tag `flux` is added to `uniprot` and `ncbi_eutils` (`methods/metabolic_v2/network_hosts.md`), `truth` to `human_gem` and `human_gem_repo` (`truth_v2/LIBRARY_RULES.md`), `accumulation` to `libsbml` (the module reads the frozen SBML file `data/model/Human-GEM_cdgx.xml`) and `maps` to `highs` (the maps call HiGHS through SciPy `linprog`).
- A10, confirmed.
  `truth_v2/README.md` says that the open PMC reviews were not needed and not used.
  The row `ncbi_eutils` now lists the Treatable-ID paper, the validation package and the abstracts behind the patch rows of the flux model.
- A11, confirmed.
  `truth_v2/LIBRARY_RULES.md`: a PubChem CID is required for nutrient library items only, and a drug without one is kept.
  The row `pubchem` says that.
- A12, confirmed.
  The archive records the revisions of Biomni (400c1f366b96...), TxGNN (0e0203c3939f...) and DRKG (d4bb1974312...), and GitHub confirms the three commits.
  They are now the version of the three rows.
- A13, confirmed.
  `shared/cdg_gene_universe_v2.csv` names 2026 primary and emerging literature as the catalog source of B4GALT5 and RPN1, which no panel or nosology lists.
  The note of `ng_nosology_2024` and the README of the sources folder say so.
- A14, confirmed.
  The abstract of PMID 32294159 reports four patients with glycogen storage disease type Ib; G6PC3 deficiency is named only as the second disease of the 1,5-anhydroglucitol-6-phosphate mechanism.
  The row `wortmann_2020` now says that the paper is the precedent for SLC37A4 and that the G6PC3 row rests on the shared mechanism.
  The slide keeps both papers because Veiga da Cunha et al. 2019 covers both genes.

## Task B: bibliographic data

- B1, confirmed.
  Crossref lists three versions of the OREVID preprint (20, 22 and 27 Oct 2026), and the README of OREVID v1.3.0 names version 3.
  The row `orevid_preprint` now cites version 3 and says that three versions exist.
- B2, confirmed.
  The PRIDE API lists a second publication for PXD034214 (Willems et al. 2023, iScience, PMID 37520696).
  The notes of `pride_pxd034214` and `omics_wessels_2024` say so.

## Task C: method mapping

- C1, confirmed.
  `atlas/inputs/other_methods/orevid_full_summary.md` and the archive README say that the rebuild had no Orphanet gene path.
  `orphadata` is removed from the OREVID sources, and the text of the card says so.
- C2, confirmed.
  The archive README and the OREVID README name more inputs: STRING 12.5, PubTator3, CTD, HGNC, MONDO, HPO, the FDA Orange Book and Purple Book and the EMA medicines table.
  Rows are added for STRING, HPO, FDA and EMA, and all of them are listed under OREVID.
  The note of `open_targets` says that OREVID v1.3.0 pins release 26.06.
- C3, confirmed.
  The rows of `transcriptome_reversal_hits.csv` cite the Drug Repurposing Hub of 2020-03-24, CLUE LINCS2020 and ChEMBL 37.
  The cards of the expression reversal and L1000 now list them, and the two papers of the reversal datasets as context.
- C4, confirmed in part.
  `methods/targets_v2/results/source_versions.json` records PubChem and Pharos, and the coverage table has their columns.
  Both are added to the target matcher card (Pharos as a new row).
  GtoPdb is named only in the archive README of the first programme; neither the rerun nor the coverage table uses it, so it was not added.
- C5, confirmed.
  The flux method reads PubMed abstracts and the SBML file, and its 1,5-anhydroglucitol module rests on Veiga da Cunha et al. 2019; the accumulation module reads the Human-GEM files.
  The card of the flux model now lists `ncbi_eutils`, `libsbml` and `veiga_da_cunha_2019`, and the card of the accumulation module `human_gem_repo` and `libsbml`.
- C6, confirmed.
  The MATRIX list of entries was read and mapped, so it is data; the paper `medic_nar` is context.
  The cards of MATRIX and of the drug stack D2 now agree.
- C7, confirmed.
  `methods/metabolic_v2/extension/EXTENSION_REPORT.md` shows that rules and curated additions wrote the 1,407 patch rows; they were not reviewed one by one.
  The cards, the registry and `METHODS.md` now say "a patch of 1,407 rows written by rules and curated additions".
  The group of papers in the Sources tab is now "Rows of the flux model extension that cite papers".

## Task D: slides

- D1, confirmed.
  The slide how-flux tabulates six methods and names neither L1000 nor OREVID.
  Its links are now Robinson et al. 2020 (Human-GEM), the Every Cure platform paper, AutoDock Vina 1.2 and PRIDE PXD050018.
- D2, confirmed.
  The slide how-sealed names no label source, so its line "Papers and data" is removed.
- D3, confirmed.
  The nosology supports the gene list only.
  The line of the slide val-cdg now adds four papers behind rows of its table: GeneReviews for SLC39A8 (PMID 37023243), SLC35A2 with galactose (32103184), SLC35C1 with fucose (41529427) and TMEM165 with manganese (38013006).
- D4, confirmed.
  The slide txgnn-verdict never names PrimeKG, so the link is removed.

## Task E: shortlist evidence

- E1 to E5, confirmed from the abstracts.
  P36: the line "none found in the screened records" omits PMID 32103184 (one patient without improvement) and PMID 42927181 (seven non-responders mentioned).
  P34: PMID 34246313 describes no manganese treatment of its own patients, and PMID 43036732 describes one untreated infant and supports monitoring, not toxicity in excess.
  P44: the abstract of PMID 41968365 names no PMM1 inhibition or knockout.
  P38: PMID 43016729 shows a combined Mn2+ and Fe3+ effect without a depletion test, and PMID 39737871 is a molecular-dynamics study.
  The notes are in `atlas/inputs/sources/pair_notes.csv` and are shown under the pair on the lead cards, on the Sources tab and in `REFERENCES.md`.
  The shortlist file itself was not changed (item 48 of `KNOWN_DEFECTS.md`).

## Task F: network code

- F1, confirmed.
  The curl fallback of `verify_references.py` now starts with `-q`.
  The README examples write into the sources folder and into a private cache folder.
  The script makes its cache folder for the current user only and refuses one that another user owns or that others can write to; a cached response carries its SHA-256.
- F2, confirmed.
  `fetch_literature.py` keeps its cache in `~/.cache/cdg_literature_cache` (or `$XDG_CACHE_HOME`) with mode 700, checks the URL and the SHA-256 of each cached response, and no longer creates the folder of its output file.
- F3, confirmed.
  `verify_gene_ids.py` refuses an identifier that does not have the form `HGNC:digits` or `MONDO:` and seven digits, percent-encodes what it sends, and uses curl (with `-q`) only after a failed certificate check.
- F4, read.
  `collect_literature_ids.py` has no network call and writes only its output file and the ledger snapshot beside it; it no longer creates the folder of the output file.

## Task G: cautions

- G1, confirmed; the earlier note was wrong.
  The author manuscript of PMID 41075780 (PMC12768559) says that isotope tracing confirmed the prediction (uptake of labelled N-acetylglucosamine 3.5 times higher in cells that overexpress UNC93A, free N-acetylglucosamine more than 8 times lower), and UniProt Q86WB7 cites the paper as experimental evidence.
  The published abstract still says candidate; the note now says both.
- G2, confirmed; the earlier note was wrong.
  UniProt Q9Y694 (release 2026_04) lists the transport of GMP, GDP and GTP by SLC22A7 with PMID 18216183 as experimental evidence.
  The note was based on the abstract alone and is dropped.
- G3, confirmed.
  bioRxiv, Europe PMC and Crossref do not link PPR789668 to PMID 38900808; the two have the same title and the same authors.
  The note now says "very likely".
- G4, confirmed.
  bioRxiv and Europe PMC record that PPR107934 is the preprint of PMID 32341126 (J Biol Chem 2020), and its abstract is about Aspergillus fumigatus.
  A note is added.
  PMID 32341126 and PMID 38870945 (the Cell erratum that another note names) are now checked papers of the literature table, so that every PMID in a note is a verified link.
- G5, confirmed.
  OmniPath lists PRKCA for GFPT1 serine 205 under PMID 10806197 (PhosphoSite lists PRKACA for the same residue), and HGNC gives PAK1 as an alias symbol of PKN1; OmniPath lists PAK1 and PKN1 for PGM1 under PMID 15378030.
  The causes are added to the two notes, to the limits of the target matcher card and to `KNOWN_DEFECTS.md`.

## What nobody has checked yet

The reviewer could not check the claims about the deleted first-programme folders (L1000, transcriptomes, kg_controls) beyond the archive README, the sentences `own` of the L1000 and reversal cards, the Hugging Face versions, the EFSA figure on the slide how-example, the trial figures on the slide negatives and the 47-patient cohort on the slide slc-moghe.
It read abstracts, not full texts, of the shortlist papers; the full text of PMID 18216183 was not read by anyone.
These parts rest on the records of the package as they are.
