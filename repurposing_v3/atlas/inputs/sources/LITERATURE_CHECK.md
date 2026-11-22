# Literature check of the identifiers in the atlas and the deck

Date of the check: 21 Nov 2026.
The files of this folder list every literature identifier that the atlas or the deck shows or will show, resolve each one against the live services and record what was found.
A wrong PubMed id silently misleads, so each identifier was compared with the record that it points at.

## Files

- `literature_ids.csv`: one row per identifier and place of use (id_type, id, source, linked_to), with the `context` terms that a paper linked at this place must mention and the title and DOI that the source table gives for it.
- `literature.csv`: one row per paper (235 rows) with title, authors, year, journal, kind, groups, where it is linked (`linked_to`), URL, `status`, the time of the check and `notes`.
- `reference_ledger_subset.csv`: the 65 entries of the numbered reference ledger of the first program that the truth-set tables cite, with the identifier that each resolves to (the package can rebuild the id list from it without the archive).
- `../../code/collect_literature_ids.py` and `../../code/fetch_literature.py` made the first two files (the third is written by the collector).
- Rerun: `python -I code/collect_literature_ids.py <package root> data/atlas.json inputs/sources/literature_ids.csv` and then `python -I code/fetch_literature.py inputs/sources/literature_ids.csv inputs/sources/literature.csv --cache <cache folder>`.
- The second step needs network and sends only public identifiers (PMIDs, DOIs, preprint ids and NCT numbers) with the client name generic-client, at most two requests per second per host; no gene symbol, compound name or project term is sent.
- A rerun after the atlas data changed can add identifiers; the counts below are those of the run of 21 Nov 2026.

## What was collected

- 684 rows, 303 different identifiers: 175 PMIDs, 99 DOIs, 23 trial numbers, 3 Europe PMC preprint ids and 3 PMC ids.
- Merged by paper (a DOI is joined to its PMID) they are 235 papers: 207 with a PMID, 23 registered trials and 5 records without a PubMed id.
- Different identifiers per source group: shortlist 135 (pmids and nct_ids columns of `validation_package/inputs/shortlist.csv`, every id named in its text columns, and the same ids as the atlas carries them in the short record of a lead), validation 112 (`validation_package/sources.csv`, S01 to S56 with PMID and DOI each), truth 45 (the references of the 33-row CDG truth set), lit 16 (the blinded literature check), slc35a2 14 (studies behind the claims that the SLC35A2 slides cite), patch 9 (rows of the extended Human-GEM patch that cite papers), methods 7 (text of the target-matcher rows of the Other methods data) and deck 2 (trial numbers on the slide Negatives).
- Papers per group (one paper can belong to several): shortlist 134, validation 56, truth 42, lit 16, slc35a2 14, patch 9, methods 7, deck 2.
- The group `methods` is not one of the groups named in the brief; it holds the ids that occur in the text of the Other methods data.
- The atlas data of 21 Nov 2026 carries the shortlist ids in the `short` record of 23 leads; they equal the pmids, nct_ids and preprint ids of `shortlist.csv` for the same pair with no difference (checked for all 23 leads).
- The truth-set references: the numbers `[@N]` of `shared/cdg_benchmarks.csv` (B01 to B09) and `shared/cdg_candidates_ranked.csv` (C01 to C16) are the index numbers of the reference ledger of the portable release (`reference_ledger.json`, 320 entries), not the numbers of the list at the end of the integrated assessment.
- That list has only 107 entries with another numbering (its entry 52 is an epalrestat trial, the ledger entry 52 is the SLC35A2 galactose paper), so a reader who looks `[@52]` up there finds the wrong paper.
- The 76 reference links of the truth-set tables are 65 different ledger entries: 49 resolve to a paper or a trial (39 DOIs, 7 trial numbers, 2 PMC ids and 1 PMID, two of the DOIs recovered from the assessment's list by title), 16 are web pages without a DOI (12 drug labels of DailyMed, the EMA page of Zavesca, a conference abstract book and two EU trial register pages); these are kept in `reference_ledger_subset.csv` with their URLs and are not literature.
- Candidate C08 (ibuprofen for MAN1B1) therefore has only non-literature references (a conference abstract book and a drug label).
- The benchmark rows B10 and B11 are not used by the truth set and were not collected.
- The entry S57 of `sources.csv` is a PubChem record (molecular weight of efavirenz) and was left out.

## How each identifier was checked

- PMIDs: NCBI esummary and efetch (title, authors, journal, year, abstract, publication types, links to retractions and errata); chapters of GeneReviews are PubMed book records and carry the chapter authors and the contribution year.
- DOIs: Crossref for every DOI of the 235 papers, then the PubMed record of the same DOI (esearch on the DOI); a DOI that Crossref does not know is looked up at doi.org to find its registration agency.
- Preprint ids PPR...: Europe PMC (title, authors, year, abstract); trials: ClinicalTrials.gov API v2 (title, sponsor, start year, status, summary and conditions).
- Retractions and corrections: the publication type and the retraction and erratum links of PubMed, and the update links of Crossref (publisher notices and the Retraction Watch database).
- Link checks: where the source table names a title (validation sources, truth references, SLC35A2 studies), the retrieved title must be at least 85 percent similar, and a DOI that the table gives together with a PMID must be the DOI of that PubMed record.
- Where the source table names a pair (gene and intervention), the title and abstract (for a trial the registry summary) must contain at least one term of the pair: the gene symbol or a protein name, an intervention term, or a disease term.
- A paper is marked `mismatch` only if every one of its links fails; a paper that passes for one link and fails for another stays `ok` and `notes` names the failing link.

## Result

- All 235 papers resolved: status ok 235, notfound 0, mismatch 0, retracted 0.
- Kinds: 207 articles and chapters, 5 preprints and 23 trials.
- Crossref knows 205 of the 208 DOIs.
- Two of the others, `10.3760/cma.j.cn112140-20221108-00950` (PMID 37096266) and `10.3760/cma.j.cn112140-20250513-00403` (PMID 40962549), are registered with ISTIC (the Chinese agency) and resolve at doi.org.
- The third, `10.1684/mrh.2019.0456`, is the DOI that PubMed lists for PMID 32162606 (Magnesium Research 2019); doi.org says that it does not exist, so `literature.csv` leaves the DOI of that row empty and the atlas must link the PubMed record.
- No paper is retracted or withdrawn, and none carries an expression of concern, according to PubMed and to Crossref with the Retraction Watch links (205 DOIs and 207 PubMed records).
- Two papers have an erratum: PMID 21949237 (J Biol Chem 2011;286(50):43588, source S56) and PMID 38821050 (Cell 2024, erratum PMID 38870945, DOI 10.1016/j.cell.2024.06.004); both stay valid, and a page that shows them should name the erratum.
- Five records have no PubMed id and could not be checked for retraction in PubMed: PMC6898207, the bioRxiv preprint `10.64898/2026.08.12.744424` and the three Europe PMC preprints (PPR107934, PPR1287987, PPR789668); the update links of Crossref list nothing for them.
- PMC6898207 is a conference abstract (J Anim Sci 2019, selenium in pig muscle) that exists only in PMC, so the atlas must link `https://pmc.ncbi.nlm.nih.gov/articles/PMC6898207/` and not PubMed.
- PPR789668 (bioRxiv) and PMID 38900808 (PLoS Pathogens 2024) have the same title and the same authors and are very likely the preprint and the published version of one study, but bioRxiv, Europe PMC and Crossref do not link the two records (both are in the pmids column of pair P10, and the text of pair P07 names PMID 38900808); `notes` says so, and a page should show the published version.
- PPR107934 (bioRxiv, cited for GNPNAT1 with N-acetylglucosamine) is the preprint of PMID 32341126 (J Biol Chem 2020), as bioRxiv and Europe PMC record; the work is on the fungus Aspergillus fumigatus (Gna1), and a page should show the published version.
- The `year` of a trial is its start year and can lie in the future (NCT05402384 starts in 2027).

## Audit by group

### Shortlist (45 pairs)

- Every PMID of the pmids column and every PMID that the text columns name was tested against its pair: no link is without a plausible tie to the gene, the disease or the intervention.
- Of the 90 (pair, PMID) links of the pmids columns, 72 mention both the gene and the intervention, 10 the gene (or the intervention with the disease) and 8 only the intervention or the disease; of the 134 (pair, PMID) mentions in the text columns (57 of them for PMIDs that are not in the pmids column of that pair) the numbers are 80, 34 and 20.
- I read the title of every link in the lower two classes: they are either the gene's own patient or model papers, general reviews, or papers on manganese, zinc or galactose safety that the pair cites as context or as contrary evidence.
- I compared the summary sentence of the nine pairs rated established or partly explored (P03, P09, P12, P13, P15, P34, P35, P36, P37) with the titles of the PMIDs that the sentence quotes, and every quoted PMID matches its claim (for example PMID 32820246 is the CAD deficiency cohort and PMID 37096266 the six Chinese children, PMID 42703731 the GLM101 phase 2 report and PMID 38013006 the TMEM165 patient on manganese and galactose).
- The 23 trial numbers all exist and their registry titles fit the pair (for example NCT03404869 is ORL-1M D-mannose in CDG-Ib, NCT04833322 galactose for MOGHE, NCT05549219 GLM101 in PMM2-CDG).
- No PMID of the shortlist is wrong, but the pair texts give some PMIDs a role that is not evidence for the pair; the role is stated in the section on links below.

### Validation sources (`sources.csv`)

- All 56 literature entries: the PMID and the DOI of the table belong to the same PubMed record, and the year agrees.
- The title agrees at 95 percent or more for 51 entries; for five (S08, S10, S11, S21, S37) the table abbreviates the title or differs in capitals and commas, and the DOI agrees, so they are the same papers.

### Blinded literature check (`lit`)

- The 15 PMIDs of the E2 records and PMID 32162606 (named in the note of the MAGT1 and glucose lead, grade E0) each match the statement of their note: for example PMID 38063077 is the study of DHAP accumulation in podocytes (ALDOB and DHAP), PMID 29131453 the transition-path study of human PGM1 (glucose-1,6-bisphosphate), PMID 40836090 the Nature paper on the TGDS product and UXS1 (NAD+), PMID 41651821 the cryo-EM paper on GLT25D1 (COLGALT1 and UDP-galactose).
- The dirty `lit.pmid` values of the first atlas build (a placeholder string for the 87 records without a PMID, and a trailing '.0' on nine PMIDs) are clean in the atlas data of 21 Nov 2026, and the PMC id has its own field.

### Truth-set references

- All 48 DOIs of the truth-set and SLC35A2 references resolve in Crossref and their titles agree with the ledger titles at 97 percent or more.
- The 7 trial numbers exist; their titles were not compared, because the ledger gives the title of the protocol document and not that of the registry record.
- The two ledger entries without a DOI that are scientific papers (a Cell 2024 paper on SRD5A3 and an IJMS 2025 paper on DHDDS and miglustat) have the same DOI as another ledger entry of the same candidate, so no paper is lost.

### SLC35A2 slides

- Three of the four SLC35A2 slides cite claims of the ledger (`slc35a2_claim_evidence_v1.csv`): slc-constitutional (claims C03, C04, C07, C18) gives 4 papers, slc-moghe (C05, C06, C14) 2 papers and slc-models (C08 to C13, C16, C17) 9 papers; the slide slc-contexts names no claim and gets none.
- All 14 DOIs resolve and match the titles of the studies file.

### Patch rows of the extended Human-GEM

- The 15 rows of the patch that cite PubMed ids (all rows except MCX_GPRT_*, which UniProt made) cite 9 PMIDs: 32047108, 31699897, 18216183, 41075780, 26687144, 26923585, 27130732, 27194101 and 30626647.
- Seven match their rows: the four ISPD (CRPPA) papers for the ribitol rows CRPPA, FKRP, FKTN and the ribitol uptake row (26687144, 26923585, 27130732, 27194101), the 1,5-anhydroglucitol-6-phosphate paper for the five 1,5-AG rows (30626647), the TMEM165 paper for the Golgi manganese row (32047108) and the ZIP8 and ZIP14 paper for the manganese import row (31699897).
- PMID 41075780 (Cell Metab 2025) is an SLC25A45 paper; its published abstract calls UNC93A a candidate plasma membrane transporter for acetylglucosamine, but the author manuscript (PMC12768559) shows the uptake of labelled N-acetylglucosamine by isotope tracing in cells that overexpress UNC93A, and UniProt (Q86WB7) cites the paper as experimental evidence, so the row `MCX_TR_MAM02527_ec` (N-acetylglucosamine transport by UNC93A) rests on a transport shown by tracing in cells.
- PMID 18216183 shows in its abstract that hOAT2 (SLC22A7) transports cGMP and 'other guanine nucleotides'; UniProt (Q9Y694, release 2026_04) lists the transport of GMP, GDP and GTP with this paper as experimental evidence, so the three rows `MCX_TR_MAM01948_ec`, `MCX_TR_MAM02016_ec` and `MCX_TR_MAM02034_ec` are supported.
- An earlier version of this audit judged these three rows supported only in general terms, from the abstract alone; the independent review of 21 Nov 2026 corrected that (`atlas/qa/review_sources/RESPONSE.md`).

### Text of the Other methods data (target-matcher rows)

- Seven PMIDs occur in the regulator rows of the target matcher: 12045255 (ATP6AP2 and renin), 4092695 (CAD and protein phosphatase 1), 10806197 (GFPT1), 15378030 (PGM1), 23395175 (OGT and GSK3B), 29515166 (GLS and PKC epsilon) and 33754076 (GLS and PPARG).
- Five match the regulator claim that the row states; the abstract of each names the regulator and the target, and OmniPath lists the edge with that PMID for ATP6AP2, CAD, OGT and the PKC epsilon edge of GLS (the PPARG edge is a transcriptional one that the query did not cover).
- Two do not match the kinase that the row names.
- PMID 10806197: the row says 'PRKCA inhibits GFPT1', and OmniPath confirms that SIGNOR lists this edge with this PMID, but the paper is about phosphorylation of GFAT at serine 205 by cAMP-dependent protein kinase (PKA), and its abstract does not mention protein kinase C; OmniPath lists the edge PRKCA to GFPT1 serine 205 under this PMID (sources SIGNOR, KEA and ProtMapper) and lists PRKACA for the same residue in PhosphoSite, so the assignment in the databases looks wrong.
- PMID 15378030: the row says 'PKN1 stimulates PGM1', and OmniPath confirms that SIGNOR lists PKN1 and PAK1 with this PMID, but the paper is about p21-activated kinase 1 (Pak1) phosphorylating PGM1, and its abstract does not name PKN1; HGNC gives PAK1 as an alias symbol of PKN1, which is the likely source of the SIGNOR assignment.
- Do not show PMID 10806197 as evidence that PKC regulates GFPT1, or PMID 15378030 as evidence that PKN1 regulates PGM1; they support PKA and PAK1.
- The rows that depend on these two edges (GFPT1: midostaurin, quercetin, ingenol mebutate; PGM1: quercetin, tofacitinib) are hypothesis grade already; the cited papers do not support the kinase on which the route rests.

### Deck

- The slide Negatives names NCT04925960 (epalrestat in PMM2-CDG) and NCT04679389 (acetazolamide in PMM2-CDG); both exist and both are registered as terminated.

## First pass flags and how each was resolved

- The first pass marked 7 papers as `mismatch`; all 7 were faults of the checker, and none was a wrong identifier.
- PMID 41782195 (pair P19): a PIGM paper that the caveat of P19 cites as the class-level precedent for butyrate in CDG; its abstract reports phenylbutyrate in one patient without benefit, and the checker missed it because the term list had butyrate and the paper says phenylbutyrate (long terms now also match inside a word).
- NCT02234024 (P19, ganglioside supplementation in GM3 synthase deficiency) and NCT01632605 (P26, the Vienna RAP pilot study): the registry titles name neither the gene nor the drug class; the registry summary does, and trials are now checked against the title together with the summary and conditions.
- PPR1287987 (P33, quercetin and GFPT1): the preprint was checked on its title only; its abstract is now read (Europe PMC core record).
- NCT03471143, NCT03643562, NCT04958642 (candidate C10): the ledger gives the title of the protocol document, which is not the registry title; the title comparison is no longer applied to trial numbers.
- Other faults found and fixed on the way: a DOI taken from a Frontiers URL kept the suffix `/full` (it is the DOI of the Treatment Options review that B01, B02, B03, B04, B06 and B08 cite); GeneReviews chapters are PubMed book records that the first parser did not read; one PMC-only abstract had no PubMed id; the entry S57 was a URL and not a DOI.

## Links that the atlas should not show as evidence

No identifier of the lists was found to point at an unrelated paper.
The following links are wrong only as evidence for the pair, and the text of the pair itself says so.

- Judged by the pair text as off target or as not a rescue (do not link as evidence): P21 with PMID 30059277 (it does not name ATP6V1A); P22 with PMID 38075676 (context for the mTOR pairs, not for this pair); P23 with PMID 26675233 (rapamycin only as a dimerization tool); P24 with PMIDs 23169651 and 23322149 (yeast studies that use rapamycin to mimic autophagy, not a rescue); P17 with PMID 40769148 (a T-cell study, not a rescue rationale).
- Contrary or weak evidence only: P33 with PMID 33868895 (a docking study; the direction may be inhibitory), so the only support of P33 is the preprint PPR1287987, which predicts quercetin as the strongest binder of GFPT1 and found no effect in worms.
- Class-level precedent, not evidence for the pair: P44 (PGM1 and glucose-1,6-bisphosphate) cites six papers on the PMM2 and PMM1 proposal (16847318, 31454904, 31636082, 38458414, 40169095, 41968365); its own evidence is PMIDs 29131453 and 17804405.
- Class-level precedent: P19 (ST3GAL5) cites the PIGM papers 17442906, 31445883 and 41782195 as the only use of an HDAC inhibitor in a CDG; PMID 41782195 reports no benefit in one patient.
- Class-level precedent: P16 (ALG5 and miglustat) cites PMID 40003936, the DHDDS patient-cell paper.
- P15 is the pair PMM2 with ADP-mannose, but all its PMIDs and trials concern mannose-1-phosphate replacement (GLM101, liposomal mannose-1-phosphate) or PMM2 models; the pair text says that ADP-mannose itself is untested, so show them as support for the mannose-1-phosphate bypass.
- P09 (GFUS and L-fucose): the pmids column also lists 40421778 and 39446915, two papers on GDP-fucose pathways that the summary does not cite; they are context, and the GFUS evidence is PMID 34468083.
- The patch rows and target-matcher rows of the audit above: PMID 41075780 shows the UNC93A transport by isotope tracing in cells (its published abstract says candidate), PMID 18216183 is cited by UniProt for the GMP, GDP and GTP transport of SLC22A7, PMID 10806197 supports PKA and not PKC, and PMID 15378030 supports PAK1 and not PKN1.

The role of every link is in the column `source` of `literature_ids.csv`: `shortlist:pmids` is the evidence list of the pair, and the other `shortlist:` sources are mentions in the text of the pair.
Cited only in the text of a pair and not in its pmids column (57 links): P02: 35985342; P03: 28007989, 32461667; P04: 40879313; P06: 40879313, 42387671; P07: 38900808, 40879313; P08: 37340906; P10: 32591345, 35427807, 36097642; P11: 32591345, 35427807, 36097642; P12: 37908211; P13: 36709920; P16: 40003936; P17: 40769148; P19: 17442906, 31445883, 41782195; P21: 30059277; P22: 38075676; P23: 26675233, 38075676, 42264299; P24: 23169651, 23322149; P33: 33868895; P34: 28749473, 42563869; P35: 28323990, 31652305, 42531133, 42563869; P37: 35772493; P38: 15449940, 33925013, 43020999; P39: 20236943, 33925013, 43020999; P40: 33925013, 43020999; P41: 33925013, 43020999; P42: 33925013, 43020999; P43: 7547862; P44: 16847318, 31454904, 31636082, 38458414, 40169095, 41968365; P45: 42387671.
Cited in the pmids column and also as contrary evidence (31 links, show with a contra label): P04: 21290786; P05: 21290786, 29409891; P06: 26501342, 32615907; P10: 38900808; P12: 41172867, 42376639; P13: 36873091, 40242152; P14: 24878975; P26: 21681021, 42701438; P29: 41178719; P34: 43036732; P35: 28270545; P37: 38843991; P38: 28749473, 42563869; P39: 28749473, 42563869; P40: 28749473, 42563869; P41: 28749473, 42563869; P42: 28749473, 42563869; P43: 40866286, 41539972; P45: 21290786, 40879313.
Cited only as contrary evidence (16 links): P13: 36709920; P33: 33868895; P34: 42563869; P35: 31652305, 42531133, 42563869; P38: 33925013, 43020999; P39: 33925013, 43020999; P40: 33925013, 43020999; P41: 33925013, 43020999; P42: 33925013, 43020999.

## Limits

- The context test finds out whether a paper can be about the pair; it does not show that the paper supports the claim attached to it.
- For the nine established pairs and the 16 records of the blinded literature check I read the claim against the title, and for the patch rows and target-matcher rows I read the abstract; of the other shortlist links only the titles of the weak and medium links were read.
- A retraction that PubMed, Crossref and Retraction Watch do not yet list cannot be found by this check.
- The 16 web pages of the truth-set references (drug labels, regulator pages, a conference abstract book) were not fetched.
- The atlas data and the Other methods data change when the atlas is rebuilt, so run the two scripts again before relying on this file for a new build.
