# Self-check

Date: 20 November 2026.

## 1. Quote verification, all statements rather than a sample

The brief asks for at least 30 randomly chosen numeric statements to be re-opened in the sources.
Instead of a sample, every one of the 110 rows of `claim_traceability.csv` was re-checked automatically against the locally cached source text, which is the same text that was fetched from Europe PMC, NCBI E-utilities and PubChem.
The check is `tests/check_quotes.py`, it normalises only unicode dashes, quotation marks, the micro sign and whitespace, and it fails if a quote is not present verbatim.

Result: `checked 110 quotes, 0 not found`.

Of the 110 rows, the ones carrying an explicit number or dose are the majority, and they include every concentration, duration, dose, sample size and pool size that appears in `validation_package.md`, `manganese_plan.md` and `assay_matrix.csv`.

## 2. Disagreements found and fixed

Two quotes failed the first run and both were my transcription, not the source.

1. C67 (S29, PMID 16339137): I had written "we found that mannose caused a concentration- and time-dependent accumulation of Man 6-P ...".
   The abstract reads "mannose caused a concentration- and time-dependent accumulation of Man 6-P in Mpi(-/-) fibroblasts".
   Fix: the leading words were removed so that the quote is verbatim.
   The number (ATP down by more than 70 percent at 24 hours) was unaffected.
2. C92 (S44, PMID 11741891): I had written "Mn2+" and "Ca2+" where the source writes "Mn(2+)" and "Ca(2+)".
   Fix: the quote now matches the source exactly.

Two further corrections were made before the quote check.

3. DOIs: 10 of the 57 source rows initially carried a DOI written from my own reading of the record list rather than from the fetched record.
   All DOIs in `sources.csv` were then overwritten from the cached PubMed records, and 10 were wrong and were corrected, among them PMID 32461667 (10.1038/s41436-020-0833-2, not the value I had), PMID 37162335 (10.1128/jvi.00369-23), PMID 36456551 (10.1038/s41467-022-35014-w), PMID 40082985 (10.1186/s12915-025-02184-0), PMID 38900808 (10.1371/journal.ppat.1011979), PMID 26501342 (10.3390/biom5042758), PMID 35693943 (10.3389/fcell.2022.903953), PMID 32103184 (10.1038/s41436-020-0767-8).
   This is a direct instance of the rule that a citation must never be written from memory.
4. Every source row now has a locally cached record; `tests/check_quotes.py` would fail otherwise.

## 3. Style check

`tests/check_style.py` checks that no file contains an em dash or an en dash outside a verbatim quote, and that every source id used in any deliverable exists in `sources.csv`.

Result: `style check: 7 files, 0 problems`.

Verbatim quotes in `claim_traceability.csv` do contain en dashes, for example in the GlcNAc concentration range of source S07 and in the spelling of LC-MS/MS in several sources, because those sources are written that way, and they are deliberately left unchanged.
All prose that I wrote uses the plain hyphen.

One sentence per line was applied to every Markdown file I wrote.

## 4. Numbers that are mine and not from a source

These are flagged in the text itself and are repeated here so that no reader mistakes them for literature values.

- The planning arithmetic in section 2.4 of `validation_package.md` (about 6 lines per group for a 40 percent effect, 3 to 4 for a 60 percent effect) follows from an assumed coefficient of variation of 20 percent and is not from any publication.
- The effect-size thresholds in the go rules (50 percent, 30 percent, 70 percent, 20 percent viability loss) are design choices.
- The concentration ladders are anchored on cited values, but the intermediate spacing is a design choice, which is stated where it occurs.
- The conversion of 4000 micrograms per litre of efavirenz to about 12.7 micromolar, and of the median 2188 micrograms per litre to about 6.9 micromolar, is arithmetic from the PubChem molecular weight of 315.67 g/mol (S57) and the plasma figures (S23), and is labelled as such in the text.

## 5. What was not verified

- Full text could not be retrieved for several records that are not open access, among them PMID 40879313 (the galactose rescue of Gfpt1-deficient models) and PMID 39053125.
  For those, only the abstract was read, and no number was taken beyond what the abstract states.
  The in vitro galactose concentration of PMID 40879313 is therefore recorded as "no published value found".
- The shortlist, evidence table and run plan were read as inputs and their claims were re-checked only where this package relies on them.
- No sealed file, truth table or label set was read, and no search outside this directory and `shared/` was performed.
