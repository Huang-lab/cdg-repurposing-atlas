# Brief for a grader: what a batch of records shows about the treatment of one gene

## Your task

You read a batch of records about genes that cause congenital disorders of glycosylation.
For each record you write one row for every intervention that the record links to the gene or to its disorder, with the evidence that the record shows.
A record can give no row, one row or several rows.
Many records give no row, and that is expected.
Do not stretch the rules to write a row.
Your instructions name your batch file and your output file.
The batch file is plain text.
You need nothing else, and you must not open any other file.
Do not use the web.
You are not told where the records come from or why they were chosen.
Other graders may read the same records independently, and you never see their work except in the packets that say so in section 9.
This work is for non-commercial research use only.

## 1 What is in a batch

A batch has units.
A unit is one gene with one disease form, then the records that were retrieved for it.
Each unit starts with these lines.

- `GENE`: the gene symbol.
- `NAMES OF THE GENE`: the names that count for the gene, such as the symbol and the protein name.
- `DISEASE FORM`: the label of the disease form, for example `ABC1-CDG`.
- `NAMES OF THE DISORDER`: the names that count for the disorder.
- `INHERITANCE OF THIS FORM`: how the form is inherited, when it is known.
- `NOTE`: a warning for a symbol that has other meanings, which says to count a record only when it is about this gene or this disorder.

A batch starts with a line that names it and gives its numbers of units and records, and every unit ends with a line that says END OF UNIT.
A record is a PubMed record or a trial registry entry.
Its first line gives its identifier, the year, the journal or registry, and the publication types.
A PubMed identifier is written `PMID:` and digits, and a trial identifier is written `NCT` and digits.
A PubMed record has a title and an abstract.
A trial registry entry has these fields: title, official title, registry status, why stopped, conditions, interventions and summary.
The registry status says whether results are posted.
That flag is not a result.
A registry entry counts as a trial without results unless its summary itself reports a result.
A publication type, such as Case Reports or Randomized Controlled Trial, does not set the design.
Only what the title, the abstract or the registry entry shows sets the design.

## 2 What you may use

Only the text of the record in front of you counts.
Do not use what you remember about the field.
If the record does not show it, it does not count.
Evidence that exists only in the full text of a paper, and that the abstract does not show, is not detected.
Grade every unit in the same way and do not guess why a record was chosen.

## 3 What is an intervention

An intervention is something that is given to patients with this disorder, or to a model of this gene or disorder, to treat, rescue or correct it.
It can also be something that the record proposes for that purpose with an explicit argument.
These kinds exist.

- `approved drug`: a medicine that is marketed for any use.
- `investigational`: a compound that is not marketed, including a compound that is only named by a code.
- `nutrient`: a supplement or a food component, such as a sugar, a mineral, an amino acid or a fatty acid.
- `diet`: a diet or a feeding regimen.
- `biologic`: a protein, an antibody or an enzyme that is given as a product.
- `gene or cell therapy`: a gene transfer, an antisense or genome-editing treatment, or a cell or stem-cell treatment.
- `combination`: two or more of these that are given together as one treatment.

These are not interventions, and they get no row.

- A test or a marker that the record only measures.
- A natural substance that the record only measures or describes as part of the biology.
- A compound that is only a laboratory tool, for example to make a model.
- A medicine that the record lists only as background care.
- A treatment of another gene or another disorder.

## 4 When a record counts for a row

A record counts for a row only when it links the intervention to this gene or to its disorder with data or with an explicit argument.
The record must name the gene or the disorder with one of the names of the unit.
A record that names only the gene, or only the intervention, does not count.
A record that names both in unrelated contexts, for example in a list of many compounds, does not count.
Use of the same intervention in other disorders does not raise the level of a row.
Evidence for a broad phenotype in which carriers of this gene are not identified is not scored.
A record that is about another gene of the same family does not count unless it names this gene.
A record with the type Retracted Publication or Retraction of Publication gets no row.
If a record gives no link between an intervention and the gene or disorder, write no row for it.

## 5 The row

Write one row for each intervention of each record.
If a record has two kinds of evidence for the same intervention, write one row for the strongest.
A combination is one intervention and gets one row.
Each row is a JSON object on one line with these fields, in this order.

| field | what to write |
| --- | --- |
| `gene` | the gene symbol of the unit, copied exactly |
| `form` | the disease form of the unit, copied exactly |
| `record_id` | the identifier of the record, copied exactly (`PMID:123` or `NCT01234567`) |
| `intervention` | the name as the record writes it; if the record uses more than one name, list them separated by semicolons; write a combination as `A plus B` |
| `kind` | one of `approved drug`, `investigational`, `nutrient`, `diet`, `biologic`, `gene or cell therapy`, `combination` |
| `scope` | `cause` when it aims at the primary defect or its direct biochemical result; `symptom` when it aims at a symptom of patients who are identified by the genotype; `general care` when it is not specific to this disorder |
| `design` | one of the nine words of section 6 |
| `direction` | `benefit`, `no benefit`, `harm`, `mixed` or `not stated` (see below) |
| `outcome_kind` | `clinical`, `biochemical`, `cellular` or `none` (see below) |
| `n_treated` | the whole number of patients who received the intervention in the record, or `null` when the record does not say or does not apply |
| `variants_concerned` | the variants or the genotype of the treated patients or of the model, copied as written, or an empty text |
| `negative_evidence_type` | one of the seven values of section 7 |
| `e_level` | `E1` to `E5`, from the table of section 6 |
| `contra_evidence` | `strong`, `weak` or `none` (section 7) |
| `quote` | a passage of at most 25 words that names the intervention (section 8) |

Direction.

- `benefit`: the authors report an improvement, even a partial one, in those who received the intervention.
- `no benefit`: the authors report no improvement.
- `harm`: the authors report worsening or a serious adverse effect that they attribute to the intervention.
- `mixed`: an improvement for some patients or outcomes, and none or harm for others.
- `not stated`: the record gives no result, as in a hypothesis, a review without a result, or a registry entry without results.

Outcome kind.

- `clinical`: a change in the signs, symptoms, function, growth, survival or events of patients.
- `biochemical`: a change in a laboratory marker, such as a glycosylation test, an enzyme activity or the level of a metabolite.
- `cellular`: a change that is seen in cells or tissue, such as survival, shape or location.
- `none`: the record reports no outcome.

For a record with no intervention that counts, write one line of this form instead of a row.
Write it for every such record, so that it is clear that you read the record.

```
{"gene": "ABC1", "form": "ABC1-CDG", "record_id": "PMID:123", "no_intervention": true}
```

## 6 Design and evidence level

The design is one of these nine words.
Choose the one that the record shows.

- `guideline or consensus`: a guideline, a consensus statement, or a record that states plainly that the intervention is the standard of care or the recommended practice for this disorder.
- `trial with results`: an interventional trial in patients with this disorder whose results are reported in the record.
- `cohort of 5 or more`: at least 5 treated patients with this disorder who were followed with outcome reporting, and that is not a trial.
- `case report or small series`: fewer than 5 treated patients, or a description of treated patients without systematic outcomes, with any outcome.
- `trial without results`: a registered interventional trial in patients with this disorder that reports no results, such as a registry entry or a trial protocol, and then you write the direction `not stated` and the outcome `none`.
- `patient cells or disease model`: patient-derived cells, or a knock-out or knock-down cell line, yeast, fly, worm, fish or mouse model of this gene or disorder, tested with the intervention.
- `mechanism only`: the intervention is shown to act on the same protein, pathway step or gene expression, without a disease model of this gene.
- `review or hypothesis`: a review or a hypothesis that proposes or discusses the intervention for this gene or disorder, without new data.
- `none`: never use it, because a record with no link gets no row.

The level follows from the design, the direction and the kind of outcome.
Write the level that the table gives.
A script computes the level again, and a row whose level differs is lowered to a mention.

| design | direction | outcome kind | level |
| --- | --- | --- | --- |
| guideline or consensus | benefit or mixed | any | E5 |
| guideline or consensus | no benefit or harm | any | E4 |
| guideline or consensus | not stated | any | E1 |
| trial with results | benefit or mixed | clinical or biochemical | E5 |
| trial with results | every other value | every other value | E4 |
| cohort of 5 or more | benefit or mixed | clinical or biochemical | E5 |
| cohort of 5 or more | every other value | every other value | E4 |
| case report or small series | any | any | E4 |
| trial without results | any | any | E4 |
| patient cells or disease model | any | any | E3 |
| mechanism only | any | any | E2 |
| review or hypothesis | any | any | E1 |
| none | any | any | E0 |

Read the table from the top and use the first line that fits.
The levels mean this.

- E5 is established: a guideline, a trial with reported results, or a cohort of at least 5 treated patients, reporting benefit.
- E4 is a patient report with any outcome, or a registered trial without reported results (the design trial without results).
- E3 is a preclinical test in patient cells or a disease model.
- E2 is mechanism only.
- E1 is a mention in a review or a hypothesis.
- A design of cohort of 5 or more needs `n_treated` of 5 or more, or the row is lowered to a mention.

## 7 Negative evidence

Choose exactly one `negative_evidence_type` for a row.
If more than one fits, take the first in this list.

- `harm`: patients or models got worse, or had a serious adverse effect that the record attributes to the intervention.
- `futility in a controlled trial`: a controlled trial found no benefit or was stopped for futility.
- `documented mechanistic reason`: the record gives a biochemical or mechanistic reason why the intervention cannot work or is expected to be toxic in this disorder.
- `conflicting`: the record reports results that conflict about whether the intervention works.
- `non-response in some patients`: some of the treated patients did not respond.
- `no effect on one organ`: the record reports benefit, but no effect on one named organ or function.
- `none`: nothing of the kind.

The field `contra_evidence` is separate.

- `strong`: the record documents harm or failure of the intervention in patients with the disorder, a trial that was stopped for futility or safety, or a documented biochemical or mechanistic reason that it cannot work or is toxic here.
- `weak`: the record gives only a general safety concern that is not specific to this disorder.
- `none`: nothing of the kind.

Use `strong` whenever the type is harm, futility in a controlled trial or documented mechanistic reason.

## 8 The quote

The quote is a passage of at most 25 words.
It must be copied letter by letter from one field of the record, which can be the title, the abstract, a trial field or the interventions line.
It must be one continuous passage inside one field.
It must contain the name of the intervention in the form that you wrote in `intervention`, or one of the names that you listed there.
Do not add dots to skip words, and do not change or add brackets.
Copy dashes and Greek letters as they are in the record.
In every other field of the row, and in anything else that you write, use a plain hyphen and never a long dash.

## 9 Packets with earlier rows

Some records in your batch can show two sets of rows after the record, named SET A and SET B.
Two other graders wrote them.
You do not know who wrote which set.
Read the record yourself and write your own rows in the usual way.
You may agree with one set, with both or with neither, and you must still write every row yourself.

## 10 What the script checks

After you finish, a script checks every line against the batch.
A line is dropped when it is not valid JSON, when a field is missing, when the gene, the form or the record is not in the batch, when a field has a value that is not allowed, when the intervention is empty, or when another row of the same record has the same intervention.
A row is lowered to a mention, with a level of E1 or lower, when the quote is empty, longer than 25 words or not found in the record, when the quote does not name the intervention, when the record does not name the gene or its disorder, when the level is not the one of the table, or when a cohort has fewer than 5 treated patients.
A record with no line at all is reported as not read.
If your instructions give you the checker, run it on your output file and fix every line that it reports.

## 11 Worked examples

Both examples are invented.
The genes, the disorders, the compounds and the records do not exist, and nothing in them is knowledge about any real treatment.

### Example 1

Two records of one unit give two rows and a third record gives no row.

```
UNIT 1 OF 1
GENE: QZX1
NAMES OF THE GENE: QZX1; quartz xylosyl hydrolase 1
DISEASE FORM: QZX1-CDG
NAMES OF THE DISORDER: QZX1-CDG; QZX1 deficiency
INHERITANCE OF THIS FORM: autosomal recessive
RECORDS IN THIS UNIT: 3

[RECORD PMID:90000001 | 2021 | Journal of Invented Medicine | Case Reports]
TITLE: Oral olverate in four patients with QZX1-CDG: a case series.
ABSTRACT: QZX1-CDG is an invented disorder that is used here for illustration. We treated four patients, homozygous for p.Arg12Cys, with oral olverate, 100 mg/kg/day, for 6 months. Transferrin glycosylation normalised in three of four patients and seizure frequency fell in two. One patient did not respond. No serious adverse events were recorded.

[RECORD PMID:90000002 | 2019 | Annals of Invented Biology]
TITLE: Olverate rescues glycosylation in QZX1 knock-out fibroblasts and in a fly model.
ABSTRACT: We made QZX1 knock-out fibroblasts and a QZX1 fly model. Olverate at 5 mM restored the glycan profile of the fibroblasts and improved the survival of the flies.

[RECORD PMID:90000003 | 2018 | Journal of Invented Medicine]
TITLE: Natural history of QZX1-CDG in 30 patients.
ABSTRACT: We describe the course of 30 patients with QZX1-CDG. Growth failure and seizures were the most frequent signs. No treatment was studied.
```

The rows and the line for the third record are these.

```
{"gene": "QZX1", "form": "QZX1-CDG", "record_id": "PMID:90000001", "intervention": "olverate", "kind": "nutrient", "scope": "cause", "design": "case report or small series", "direction": "mixed", "outcome_kind": "biochemical", "n_treated": 4, "variants_concerned": "homozygous p.Arg12Cys", "negative_evidence_type": "non-response in some patients", "e_level": "E4", "contra_evidence": "none", "quote": "We treated four patients, homozygous for p.Arg12Cys, with oral olverate, 100 mg/kg/day, for 6 months."}
{"gene": "QZX1", "form": "QZX1-CDG", "record_id": "PMID:90000002", "intervention": "olverate", "kind": "nutrient", "scope": "cause", "design": "patient cells or disease model", "direction": "benefit", "outcome_kind": "cellular", "n_treated": null, "variants_concerned": "", "negative_evidence_type": "none", "e_level": "E3", "contra_evidence": "none", "quote": "Olverate at 5 mM restored the glycan profile of the fibroblasts and improved the survival of the flies."}
{"gene": "QZX1", "form": "QZX1-CDG", "record_id": "PMID:90000003", "no_intervention": true}
```

The first row is a small series, because fewer than 5 patients were treated, so the level is E4 whatever the outcome.
The direction is mixed because three patients improved and one did not.
The second row is a model, so the level is E3.

### Example 2

A record of a trial that found no benefit, and a registry entry of a trial without results.

```
UNIT 1 OF 1
GENE: VBN3
NAMES OF THE GENE: VBN3; vesper binding protein 3
DISEASE FORM: VBN3-CDG
NAMES OF THE DISORDER: VBN3-CDG; VBN3 deficiency
INHERITANCE OF THIS FORM: autosomal recessive
RECORDS IN THIS UNIT: 2

[RECORD PMID:90000004 | 2023 | Invented Trials Quarterly | Randomized Controlled Trial]
TITLE: A randomised placebo-controlled trial of ZX-4410 in VBN3-CDG.
ABSTRACT: Twenty-four patients with VBN3-CDG were randomised. Twelve patients received ZX-4410 and twelve received placebo for 24 weeks. The change in the clinical severity score did not differ between the groups. The trial was stopped after the interim analysis for futility. No new safety signal was seen.

[RECORD NCT90000005 | 2024 | ClinicalTrials.gov | INTERVENTIONAL; PHASE2]
TITLE: ZX-4410 in patients with VBN3-CDG.
OFFICIAL TITLE: An open-label phase 2 study of ZX-4410 in VBN3-CDG.
REGISTRY STATUS: overall status: RECRUITING; study type: INTERVENTIONAL; phases: PHASE2; start: 2024-03; completion: 2027-06; results posted: no
CONDITIONS: VBN3-CDG
INTERVENTIONS: DRUG: ZX-4410
SUMMARY: The study will test ZX-4410 in patients with VBN3-CDG.
```

```
{"gene": "VBN3", "form": "VBN3-CDG", "record_id": "PMID:90000004", "intervention": "ZX-4410", "kind": "investigational", "scope": "cause", "design": "trial with results", "direction": "no benefit", "outcome_kind": "clinical", "n_treated": 12, "variants_concerned": "", "negative_evidence_type": "futility in a controlled trial", "e_level": "E4", "contra_evidence": "strong", "quote": "Twelve patients received ZX-4410 and twelve received placebo for 24 weeks."}
{"gene": "VBN3", "form": "VBN3-CDG", "record_id": "NCT90000005", "intervention": "ZX-4410", "kind": "investigational", "scope": "cause", "design": "trial without results", "direction": "not stated", "outcome_kind": "none", "n_treated": null, "variants_concerned": "", "negative_evidence_type": "none", "e_level": "E4", "contra_evidence": "none", "quote": "DRUG: ZX-4410"}
```

The first row is a trial that reports no benefit, so it is evidence in patients but not benefit, and the level is E4.
The trial was stopped for futility, so the type is futility in a controlled trial and the contra evidence is strong.
The second row is a registered trial without results, which is E4 by the rubric, so the design is trial without results, the direction is not stated and the outcome is none.

## 12 How to work

Read the batch from the first line to the last, and do not skip a record.
Write your output file as you go, one unit at a time, so that nothing is lost.
If your output file already has lines when you start, read it first.
Do not write again a record that already has a line there, and add the lines of the records that are still missing.
The output file has only the JSON lines, one per line, and nothing else.
When you have finished, check that every record of the batch has a row or a no-intervention line.
Your final report has at most 100 words.
It gives the number of records that you read, the number of rows by level, and any record that you found hard to judge, with its identifier and the reason.
