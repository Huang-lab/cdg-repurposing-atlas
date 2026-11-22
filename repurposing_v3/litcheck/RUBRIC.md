# Evidence rubric for the blinded literature check

This rubric is the one used in the first program's prior-art check (`ref/first_program_evidence_PROTOCOL.md`, sections 2 and 3), copied here without change of meaning.
A pair is a gene and an intervention (a nutrient, cofactor, metal, vitamin or other small molecule).
The question is: has the intervention been used, tested or argued in the gene-specific disorder, with what level of evidence, and is there evidence against it?

## Levels (strongest relevant evidence found for the pair, in the gene-specific disorder)

The gene-specific disorder is the disorder caused by loss or altered function of the gene.
For enzymes and transporters, work on the same gene or protein in a disease model counts as the same disorder.

- E5 established: standard of care, a guideline or consensus recommendation, an interventional clinical trial with reported results, or a patient cohort (at least 5 patients treated and followed with outcome reporting) in the disorder, reporting benefit.
- E4 patient reports: case reports or small series (fewer than 5 treated patients, or descriptive reports without systematic outcomes) using the intervention in the disorder, with any outcome (benefit, no benefit or harm).
  A registered interventional trial in the disorder without reported results also counts as E4.
- E3 preclinical: patient-derived cells or a disease model (cell line knock-out or knock-down, yeast, fly, worm, zebrafish or mouse) of that gene or disorder tested with the intervention.
- E2 mechanistic only: the intervention is shown to act on the same protein, pathway step or gene expression in general, without a disease model of that gene.
- E1 mention only: a review or hypothesis statement that proposes or discusses the intervention for that gene or disorder, without new data.
- E0 nothing found: no relevant record among the records provided.

Rules that keep the levels comparable:

- Class-level prior art (the same intervention used in other disorders) does not raise the level of a pair.
- Phenotype-level evidence in a genetically heterogeneous phenotype in which carriers of the gene are not identified is not scored.
- Benefit means that the authors report a clinical or biochemical improvement, even partial.
- A claim counts only if it is visible in a provided record (title or abstract, or the trial record).
  Do not use what you remember about the field to raise a level.
  Evidence that exists only in full text, and that the abstract does not reveal, is not detected.
- A record is relevant only when it links the intervention (or a listed synonym) to the gene or its disorder with data or an explicit argument.
  Records that mention only the gene or only the intervention are not relevant.
  A record that mentions both words in unrelated contexts (for example a list of many compounds) is not relevant.

## Contra-evidence (recorded separately from the level)

- strong: documented harm or failure of the intervention in patients with the disorder, a trial terminated for futility or safety, or a documented biochemical or mechanistic reason, stated in a provided record, that the intervention cannot work or is expected to be toxic in the disorder.
- weak: general safety concerns that are not specific to the disorder.
- none: nothing of the kind in the provided records.
