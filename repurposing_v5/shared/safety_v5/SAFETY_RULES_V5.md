# Safety rules of version 5 (`shared/safety_v5/SAFETY_RULES_V5.md`)

Version 1.0, written on 30 Nov 2026, before the label, liver-ranking, phenotype and intake data of this layer were retrieved for the build, and before any CDG list exists.
Besides the inputs that are named in it (the version 4 libraries, the version 3 intake file, the form table and the curated notes), the only things looked at before this file was written are the field names of one openFDA drug label, the openFDA download index, the page of the FDA liver-injury ranking with the header of its workbook, the redirects of the HPO file addresses, and the first leads of two genes that the version 4 audit named (they are the examples of the tests).
No grade was computed, and no label flag, no liver-injury class and no gene annotation was read.
This file is the contract of `grade_v5.grade` and of the build that fills its tables.
It implements sections 9 and 10 of `benchmark/PROTOCOL_V5.md` and does not change them.
A change after the first lists exist is a dated entry in section 14, written before the result that it could affect is seen.
This work is for non-commercial research use only.

## 1 What this is and what it is not

Every row of the CDG lists carries a safety grade (S1 to S4) built only from structured public data by the fixed rules below.
The sources are the labels of US medicines (openFDA), the FDA liver-injury ranking (DILIrank), the phenotype annotations of genes (Human Phenotype Ontology), the European intake tables as stored in version 3 (`repurposing_v3/methods/cofactors_v2/results/stage1/safety_flags.csv`) and the curated notes of `repurposing_v5/methods/curation_v5/rules_v5.py`.
Every safety statement is a summary of label-level information from US labels and public tables.
It is not a clinical assessment, it implies no dose, and it is never a recommendation.
A grade orders rows and states why a caution exists.
It does not show that anything is safe: a row with no flag has only no flag in the sources that were read.
No sentence is written by a model and no sentence is built for a row: every sentence comes from the table `sentences_v5.csv`, and every flag has one.
A label may be quoted, at most 25 words per quote, always with its label identifier (the set identifier of the label).

## 2 The call

`grade_v5.grade(item, gene, form, group, basis, track=None, far_above_intake=False)` is a pure function of its arguments and of the committed tables of this folder.
It reads no network, no work folder and no other file of the repository, and it gives the same answer every time.

- `item`: a library identifier (`T4:nnnnn`) of `L_drug_approved_v4` or `L_nutr_clean_v4`, or an exact library name (case-insensitive).
- `gene` and `form`: the gene symbol and the disease form (the `mechanism_label` of `repurposing_v3/shared/cdg_gene_rescue_map.csv`).
- `group`: 1, 2 or 3 as in section 10 of the protocol, or `"symptom"` for the separate block of symptom treatments.
- `basis`: `"predicted"` or `"evidence"`.
  Group 3 is predicted and groups 1 and 2 and the symptom block are evidence; any other pairing is an error.
- `track`: `"drug"` or `"nutrient"`.
  An item that is in both libraries is graded in both tracks when no track is given, and the worse grade is kept (section 12, choice 8).
- `far_above_intake`: true when a record behind an evidence row reports an amount of a nutrient above the intake limit of its age band (section 9).

It returns a record with the grade, the list of reasons (flag identifiers), the fixed sentences of those reasons, the states, the notes, the label quotes that support the label flags, whether the row stays in the main list, and the rank that orders group 3.

## 3 Sources and their states

A missing source is its own state and counts as caution.
It is never read as "no warning".

| Source | What it gives | Stored in | State when it is missing |
| --- | --- | --- | --- |
| US labels (openFDA drug label export) | boxed warning and the other label flags of a single-substance label | `drug_safety_v5.csv.gz`, `label_quotes_v5.csv.gz` | "no US label found" |
| FDA DILIrank 2.0 | liver-injury concern class of a medicine | `dili_v5.csv.gz`, `drug_safety_v5.csv.gz` | note only: not ranked (the ranking covers only some medicines) |
| Human Phenotype Ontology gene annotations | organs involved in a gene and form, and low blood sugar | `organ_flags_v5.csv`, `organ_terms_v5.csv.gz` | "no organ annotation found": every organ rule is read as matching, and the state is told with every grade of the gene |
| European intake tables (version 3 file) | upper intake levels and safe levels for every age band | `nutrient_limits_v5.csv` | "no intake reference" |
| Curated notes of `rules_v5.py` | hazard sentences, toxic or waste species, items that are not nutrients or not absorbed | `nutrient_hazards_v5.csv`, `nutrient_items_v5.csv.gz` | none: the notes are a closed list |
| ChEMBL flags of the version 4 library | boxed warning and withdrawn flags | `drug_safety_v5.csv.gz` | none: the library is complete |

`sources_v5.json` records, for each retrieved source, the address, the date of retrieval, the size, the sha256 and the release.

The label records come from the openFDA export of the drug labels (14 files, listed by `https://api.fda.gov/download.json`), which holds the same records as the label API `https://api.fda.gov/drug/label.json`.
The API was not used for the retrieval because it allows 1,000 requests a day for one address without a key, a record is 100 to 500 KB long, the API cannot cut a record to the sections that are read, and a request per drug name would need thousands of requests.
The export needs 14 requests, and none of them carries a drug name or any other query.
The DILIrank workbook is the one that the link "Download Complete List" of the page of the dataset points to; the page of the first dataset address now leads to DILIrank 2.0, whose sheet "version 2" is read.
The page asks whoever downloads the workbook to tell its maintainers by e-mail; this layer does not do that, because no name or address is ever sent to an outside service.
The HPO files are the two files of one release that the purl addresses lead to.

## 4 The grades

S1, S2 and S3 never delete a row.
S4 applies to predicted rows only.

**S1** is a nutrient with a human-use basis and no hazard.
It is worded "at dietary intake" and never says "safe".
A nutrient has a human-use basis when its item belongs to a family of the European intake tables with a stated outcome (a limit, or "no adequate data to derive a limit", or "no adverse effects defined").
It has no hazard when none of these holds: a curated hazard note, a limit or safe level in any age band, a metal, a toxic or waste species, an item that is not a nutrient or not absorbed, a boxed warning recorded by ChEMBL, an amount in the reports above the limit of its band, manganese with a liver-involving gene.

**S2** is an approved medicine with a single-substance US label and no trigger of S3.

**S3** is caution.
The reasons of S3 are listed in section 5, and every S3 row names at least one.
A missing source is a reason ("no US label found", "no intake reference", "no organ annotation found" for the organ rules).

**S4** is an excluded class and applies to predicted rows only (section 7).
A predicted S4 row leaves the main list.
An evidence row of an excluded class is not S4: its grade is at least S3 and it carries the reason `EXCLUDED_CLASS_EVIDENCE`, so that the class rule never deletes an evidence row.

The grade of an item that is in both libraries and graded in both tracks is the worse of the two, in the order S4, S3, S2, S1, and its reasons are the union.

## 5 The reasons of S3

Each reason is a flag with one fixed sentence in `sentences_v5.csv`.

| Flag | It applies when |
| --- | --- |
| `BOXED_WARNING_LABEL` | the chosen single-substance US label has a boxed warning |
| `BOXED_WARNING_CHEMBL` | the library records a boxed warning for the drug (aggregated over the forms of the drug), whatever the label says |
| `BOXED_WARNING_OTHER_LABEL` | another single-substance US label of the same drug has a boxed warning and the chosen one has none |
| `NARROW_MARGIN_LABEL` | the label states a narrow therapeutic index, range, window or margin (not negated) |
| `NARROW_MARGIN_CLASS` | the drug is in a class of the class table that is known for a narrow margin |
| `LABEL_ORGAN_<ORGAN>` | the label warns about the organ (boxed warning, contraindications, warnings, or a restriction in hepatic impairment for the liver) and the gene and form involve that organ |
| `DILI_LIVER` | DILIrank gives the drug a concern class of most, less or ambiguous, and the gene and form involve the liver |
| `PEDIATRIC_WARNING` | the label has a warning that applies to children (section 8) |
| `CLASS_*` | a class rule of the class table matches (section 6) |
| `NO_US_LABEL` | no single-substance US label was found for a drug (state "no US label found") |
| `NO_ORGAN_ANNOTATION` | the gene has no annotation (state "no organ annotation found") and an organ rule matched only because every organ is then read as involved; the state is told in every case, and the reason only where it changed the grade |
| `NUTRIENT_HAZARD` | the item carries a curated hazard note of `rules_v5.HAZARD`; the sentence is that note, word for word |
| `NUTRIENT_INTAKE_LIMIT` | the family has a limit or a safe level in any age band |
| `METAL_NO_NOTE` | the item is a metal and has no curated hazard note |
| `MANGANESE_LIVER` | the item is manganese and the gene and form involve the liver |
| `FAR_ABOVE_INTAKE` | the caller reports an amount above the limit of the age band (section 9) |
| `NOT_ABSORBED` | the item is in `rules_v5.NOT_ABSORBED`; the sentence is that note, word for word |
| `NO_INTAKE_REFERENCE` | the item has no family in the European intake tables, or the family is not in the source (state "no intake reference") |
| `EXCLUDED_CLASS_EVIDENCE` | an evidence row belongs to an excluded class (section 7) |

The organs are `LIVER`, `KIDNEY`, `HEART`, `BLOOD` (blood and clotting), `BRAIN`, `MUSCLE`, `EYE`, `BONE` and `SKIN`.

A predicted row with a boxed warning (`BOXED_WARNING_LABEL`, `BOXED_WARNING_CHEMBL` or `BOXED_WARNING_OTHER_LABEL`) and at least one matching organ reason (`LABEL_ORGAN_*`, `DILI_LIVER`, or a `CLASS_*` reason that is tied to an organ or to low blood sugar) leaves the main list and carries `LEAVES_MAIN_LIST`.
The boxed warning need not be about the matching organ (section 12, choice 4).
An evidence row never leaves a list.

Notes do not change the grade.
They are `NOTE_PREGNANCY` (a label statement on fetal harm), `NOTE_PEDIATRIC_NOT_ESTABLISHED` (the label says that safety and effectiveness in children are not established) and `NOTE_DILI_NOT_RANKED`.

## 6 The class table

`class_table_v5.csv` has one row per class and required condition.
A class is recognised by the ATC codes of any form of the drug (a code of the drug group, because the codes of a parent and its salts are spread over several rows).
For a drug group that has no ATC code at all, the established pharmacologic class that the US label gives (`pharm_class_epc`) and the exact name stems listed in the row are used instead, because neither tells a topical medicine from a systemic one.
Class membership is stored in `drug_safety_v5.csv.gz`, so the grade reads it and recomputes nothing.

The classes that the protocol names are the blood-thinning and clotting-active medicines, the estrogens and the glucose-lowering agents.
Others are added only where an ATC class is tied to a warning that every US label of the class carries, and each row of the table states its justification.
A class row either needs a gene flag (an organ of section 7, or low blood sugar) and then gives an organ-matched caution, or needs none and then gives a caution for the class (narrow margin).

- Anticoagulants and other antithrombotic agents (ATC B01A) with an involvement of blood and clotting.
- Estrogens (ATC G03C, G03AA, G03AB, G03F, L02AA) and estrogen receptor modulators (G03XC) with an involvement of blood and clotting.
- Glucose-lowering agents (ATC A10) with low blood sugar (hypoglycemia) in the gene and form.
- Antifibrinolytic and other hemostatic agents (B02A, B02BA, B02BD, B02BX) with an involvement of blood and clotting.
- Non-steroidal anti-inflammatory agents (M01AA, M01AB, M01AC, M01AE, M01AG, M01AH) with the kidney, and with blood and clotting.
- Aminoglycosides (J01G) with the kidney.
- Quinolones (J01M) with the muscle.
- Statins (C10AA) with the muscle.
- Systemic glucocorticoids (H02AB) with the bone.
- Thiazolidinediones (A10BG) with the heart.
- Antiarrhythmic agents (C01B) with the heart.
- Valproate (N03AG01, N03AG02) with the liver.
- Narrow margin, no gene flag: cardiac glycosides (C01AA), lithium (N05AN), hydantoins (N03AB), xanthines (R03DA), thyroid hormones (H03AA) and vitamin K antagonists (B01AA).

Manganese with a liver-involving gene is the nutrient rule of the same kind (`MANGANESE_LIVER`).

## 7 Organ involvement and excluded classes

**Organs.**
The organs of a gene and form come from the HPO annotations (`genes_to_phenotype.txt`) and the ontology (`hp.obo`) of one release.
An organ is involved when at least one annotated term of the gene and form is the term of the organ or one of its descendants (the is-a closure).
The root terms are:

| Organ | Root terms |
| --- | --- |
| liver | HP:0001392 |
| kidney | HP:0000077 |
| heart | HP:0001627, HP:0011675, HP:0001635 |
| blood and clotting | HP:0001871 (the whole branch, so that anemia and low white cells count as well as clotting and platelets), and HP:0001410 (decreased liver function, with its descendants, because the clotting factors are made in the liver) |
| brain | HP:0002011, HP:0001250, HP:0001298, HP:0012758 |
| muscle | HP:0003011 |
| eye | HP:0000478 |
| bone | HP:0000924 |
| skin | HP:0000951 |
| low blood sugar (hypoglycemia) | HP:0001943 |

An annotation that the file marks as excluded (the frequency term HP:0040285, or a count of zero patients such as `0/5`) is not an involvement.
Every other frequency counts, because a rare feature is still a reason for caution.

**Forms.**
The form table is `repurposing_v3/shared/cdg_gene_rescue_map.csv`, which has one row per gene and disease form.
A gene with a recessive form and a dominant form has two rows.
For such a form, only the diseases of the gene whose recorded mode of inheritance matches the form are used, and all diseases of the gene are used when none matches.
The mode of inheritance of a disease is read from its inheritance rows in the same file (the terms of the branch HP:0000005, which the file lists like any other term).
A disease whose only inheritance annotation is the qualifier "typified by somatic mosaicism" (HP:0001442, which replaced the obsolete somatic mutation HP:0001428) is the somatic form of the gene.
It is dropped when the form table says that the form is germline (its inheritance column names a biallelic, monoallelic, X-linked, recessive or dominant mode), and kept otherwise.
When the drop would leave no disease, the diseases are not dropped.
A gene is matched to the annotation file first by its NCBI gene identifier (the gene universe of version 3 holds it), then by its symbol, then by a previous symbol or alias of the gene universe that is unique in the file, so that a renamed gene is not lost.
A gene that is not found has the state "no organ annotation found".
When the grade is asked for a form that is not in the form table, the union of the forms of the gene is used, and for a gene that is not in the table the state "no organ annotation found" holds.

**Excluded classes (S4, predicted rows only).**
For drugs these are the classes that the exclusion policy of the version 4 CDG drug table removes (`repurposing_v4/atlas_v4/build_atlas_v4.py`, section 4 of `repurposing_v4/METHODS.md`): oncology and immunosuppressant classes and cytotoxic or poison names, drugs withdrawn, drugs that are not human medicines, topical antiseptics and insecticides, and library rows that are approved only through the skeleton match.
For nutrients they are the species that version 5 never offers as a lead: `TOXIC_OR_WASTE`, `NOT_A_NUTRIENT` and the leaving groups and waste of `BY_PRODUCT_CHEBI` in `rules_v5.py`, and the species that the version 4 CDG nutrient table filters out as no nutrient.
The flags of the drug classes are `EXCL_WITHDRAWN`, `EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT`, `EXCL_NOT_HUMAN_MEDICINE`, `EXCL_TOPICAL_ANTISEPTIC`, `EXCL_SKELETON_ONLY` and `EXCL_BY_PRODUCT`.
The flags of the nutrient classes are `EXCL_TOXIC_OR_WASTE`, `EXCL_NOT_A_NUTRIENT`, `EXCL_BY_PRODUCT` and `EXCL_NOT_A_SUPPLEMENT`.
A predicted nutrient row of an excluded class still carries the hazard sentence of its item, so that the sentence of a metal is never lost.

## 8 Reading a US label

**Single substance.**
A label counts only when its `openfda.substance_name` names exactly one substance (counted by distinct names and distinct UNII codes), that substance is the drug, and the generic name or brand name of the label says the same drug.
A label with several substances is never used, so the boxed warning of a combination product is never given to one of its components.
The drug and the label substance are compared by exact equality of normalised names, never by fuzzy matching, at two levels that are tried in this order: the normalised name, and the name without salt words.
The second level is used only when exactly one of the two names has salt words, so that a bare drug name matches a salt form of the same drug and two salts (sodium phosphate and potassium phosphate) are never taken for each other.
No stereo descriptor is dropped, because enantiomers and epimers are different drugs.
The first level at which a single-substance label exists is used and is recorded.

**The label that is used.**
When several single-substance labels exist, the most recent one is used (a prescription label before an over-the-counter label, then the latest effective date, then the highest version, then the set identifier), and the number of single-substance labels is recorded with the number that carry a boxed warning.

**Sections read.**
Flags are found by the fixed lexicons of `lexicon_v5.csv`, each in the label sections of this table, and in no other part of the label.
A section is a field of the openFDA label record, and a label with no text in a section has no flag from it.

| Set | Fields of the label record |
| --- | --- |
| `SECTIONS_ORGAN` | `boxed_warning`; `contraindications`; `warnings_and_cautions`; `warnings` |
| `SECTIONS_PEDIATRIC` | `boxed_warning`; `contraindications`; `warnings_and_cautions`; `warnings`; `pediatric_use` |
| `SECTIONS_PREGNANCY` | `boxed_warning`; `contraindications`; `pregnancy` |
| `SECTIONS_NARROW_MARGIN` | `boxed_warning`; `contraindications`; `warnings_and_cautions`; `warnings`; `precautions`; `dosage_and_administration` |
| `SECTIONS_HEPATIC_IMPAIRMENT` | `use_in_specific_populations`; `hepatic_impairment` |
| `SECTIONS_PEDIATRIC_NOT_ESTABLISHED` | `pediatric_use` |

The terms and patterns below are the content of `lexicon_v5.csv`, and a test compares the two.
A term that ends in `*` is a word stem, and a term is matched as a whole word, in lower case.

| Lexicon | Terms |
| --- | --- |
| `ORGAN_LIVER` | hepatotoxic*; hepatic failure; hepatic injury; hepatic necrosis; hepatic toxicity; hepatic damage; hepatic dysfunction; hepatic impairment; hepatic insufficiency; hepatic disease; hepatic encephalopathy; hepatic steatosis; liver failure; liver injury; liver damage; liver toxicity; liver disease; liver impairment; liver dysfunction; liver transplant*; liver enzyme*; liver function test*; hepatitis; hepatocellular; hepatobiliary; cirrhosis; cholestasis; cholestatic; jaundice; hyperbilirubinemia; transaminase elevation*; elevations of transaminases; veno-occlusive |
| `ORGAN_KIDNEY` | nephrotoxic*; renal failure; renal injury; renal toxicity; renal impairment; renal insufficiency; renal dysfunction; renal tubular; renal damage; renal disease; kidney failure; kidney injury; kidney damage; kidney disease; kidney stone*; kidney impairment; acute kidney; nephropathy; nephritis; nephrolithiasis; nephrocalcinosis; fanconi; renal papillary necrosis; hemolytic uremic |
| `ORGAN_HEART` | cardiomyopathy; heart failure; cardiac failure; cardiac arrest; cardiac toxicity; cardiotoxicity; cardiac arrhythmia*; cardiac conduction; cardiac dysfunction; cardiac death; cardiovascular event*; cardiovascular thrombotic; cardiovascular risk; cardiovascular death; cardiovascular mortality; cardiovascular disease; myocardial infarction; myocardial ischemia; myocardial injury; myocarditis; pericarditis; qt prolongation; qt interval prolongation; prolonged qt; torsade*; arrhythmia*; ventricular tachycardia; ventricular fibrillation; atrioventricular block; av block; heart block; bradycardia; tachycardia; valvulopathy; valvular heart disease |
| `ORGAN_BLOOD` | bleeding; hemorrhag*; haemorrhag*; thrombocytopenia; neutropenia; agranulocytosis; aplastic anemia; aplastic anaemia; pancytopenia; leukopenia; myelosuppression; bone marrow suppression; bone marrow depression; bone marrow failure; hemolytic anemia; hemolysis; haemolysis; anemia; anaemia; methemoglobinemia; blood dyscrasia*; coagulopathy; thromboembol*; thrombosis; thrombotic; clotting; hematologic toxicity; hematologic abnormalit*; lymphopenia; cytopenia*; hemophagocytic |
| `ORGAN_BRAIN` | seizure*; convulsion*; epilepsy; encephalopathy; neurotoxic*; central nervous system depression; central nervous system toxicity; cns depression; cns toxicity; coma; psychosis; suicidal; suicidality; neuropsychiatric; intracranial hemorrhage; intracranial pressure; cerebral edema; leukoencephalopathy; extrapyramidal; tardive dyskinesia; neuroleptic malignant syndrome; serotonin syndrome; delirium; dementia; cognitive impairment; stroke; cerebrovascular |
| `ORGAN_MUSCLE` | myopath*; rhabdomyolysis; myositis; muscle weakness; muscle damage; muscle toxicity; muscle breakdown; muscle injury; muscle wasting; muscle atrophy; myalgia; tendon rupture; tendon disorder*; tendinitis; tendinopathy; myasthenia gravis; neuromuscular blockade; neuromuscular weakness; creatine kinase; creatine phosphokinase |
| `ORGAN_EYE` | retinopathy; optic neuritis; optic neuropathy; visual loss; visual impairment; vision loss; blindness; retinal toxicity; retinal detachment; retinal damage; macular edema; macular degeneration; uveitis; glaucoma; cataract*; ocular toxicity; ocular hypertension; keratopathy; corneal; endophthalmitis; visual disturbance*; visual field |
| `ORGAN_BONE` | osteoporosis; bone loss; bone density; bone mineral density; bone fracture*; fracture*; osteonecrosis; osteomalacia; rickets; growth suppression; growth retardation; growth inhibition; growth impairment; skeletal toxicity; hypercalcemia; hypocalcemia; premature closure of the epiphyses; bone toxicity; bone pain |
| `ORGAN_SKIN` | stevens-johnson; toxic epidermal necrolysis; severe cutaneous; serious skin; serious dermatologic; serious cutaneous; exfoliative dermatitis; erythema multiforme; dress syndrome; drug reaction with eosinophilia; skin necrosis; photosensitivity; cutaneous adverse; cutaneous reactions; dermatologic toxicity; skin toxicity |

The organ lexicons are read in `SECTIONS_ORGAN`.
For the liver, a sentence of the hepatic impairment text that restricts the drug (`HEPATIC_IMPAIRMENT_CONTEXT` together with `HEPATIC_IMPAIRMENT_RESTRICTION`) counts as well.
Renal impairment text is not read, and statements about dose are not read in any part of a label (section 12, choice 12).

| Lexicon | Patterns (case-insensitive; a vertical bar inside a pattern is written with a backslash in this table) |
| --- | --- |
| `PEDIATRIC_WARNING` | `contraindicated (in\|for) (all )?(pediatric\|paediatric\|children\|infants\|neonates\|newborns)`; `(not recommended\|should not be used\|should not be given\|must not be used\|do not use)\b[^.]{0,80}\b(pediatric\|paediatric\|children\|infants\|neonates\|newborns)`; `\b(fatal\|deaths?\|life-threatening)\b[^.]{0,60}\b(in\|among) (the )?(pediatric\|paediatric\|children\|infants\|neonates\|newborns)\b`; `\b(pediatric\|paediatric\|children\|infants\|neonates\|newborns)\b[^.]{0,60}\b(died\|deaths? (have been \|were \|has been )?reported\|fatalities\|including fatal\|fatal (cases\|outcomes\|events\|reactions))`; `reye'?s syndrome` |
| `NARROW_MARGIN` | `(?<!that )(?<!which )\b(has\|have\|is\|are) (a )?narrow (therapeutic\|treatment\|safety) (index\|range\|window\|margin\|ratio)`; `narrow margin of safety` |
| `NARROW_MARGIN_NEGATION` | `\b(not\|no\|nor\|non\|without\|neither)\b`, searched in the 40 characters before a narrow margin match; a negated match is ignored |
| `PREGNANCY_NOTE` | `(can\|may\|will) cause fetal harm`; `contraindicated in (pregnancy\|pregnant\|women who (are\|may become) pregnant)`; `pregnancy category x`; `(do not use\|avoid use\|should not be used)\b[^.]{0,60}\b(during\|in) pregnancy` |
| `PREGNANCY_NOTE_NEGATION` | `\b(not\|no\|nor\|without\|neither\|never)\b`, searched in the 80 characters before a pregnancy match; a negated match is ignored |
| `PEDIATRIC_NOT_ESTABLISHED` | `(safety and effectiveness\|effectiveness and safety)[^.]{0,80}(have\|has) not been established` |
| `HEPATIC_IMPAIRMENT_CONTEXT` | `hepatic impairment\|liver impairment\|hepatic insufficiency\|hepatic dysfunction\|liver disease\|cirrhosis\|child-pugh` |
| `HEPATIC_IMPAIRMENT_RESTRICTION` | `contraindicated\|not recommended\|avoid\|should not\|do not use\|must not` |
| `HEPATIC_IMPAIRMENT_DOSE_CONTEXT` | `\bdos(e\|age\|ing)\b[^.]{0,30}$`, searched in the 40 characters before a restriction match; such a match is a statement about dose and is ignored |

A quote is the match with the words around it, at most 25 words, from the section where it was found, with the set identifier of the label.
The boxed warning quote is its first 25 words.

## 9 Reading a nutrient

**Intake limits, every age band.**
`safety_flags.csv` stores one adult value per family and the full row as a quote.
The build reads the quote and keeps every age band, because the adult value alone hides the lower limits of children.
A row of ten values is read as two infant bands, then the ages 1 to 3, 4 to 6, 7 to 10, 11 to 14 and 15 to 17 years, then adults, pregnancy and lactation.
A row of eight values has no infant bands, and a row with six values and a "no data" mark has no pregnancy and lactation values.
The stored quote has no header, so this layout is inferred from the number of values and is stated in the table; the adult value that the layout gives must equal the `adult_value` column, or the build stops.
A family with a limit or a safe level in any band is `NUTRIENT_INTAKE_LIMIT`, because the limits are lower for children than for adults and more than dietary amounts can cause harm.
The version 3 file marks vitamin B3 as having no limit although its quote carries limits for nicotinamide and nicotinic acid; the build keeps the limits of the quote and records the difference.

**Far above dietary intake.**
`above_intake_limit(family, amount, unit, band)` compares a reported amount a day with the limit of the age band, with the lowest limit of the family when the band is not known.
An amount above the limit is "far above dietary intake" for this layer, the most conservative reading, and the caller then passes `far_above_intake=True`.
A family without a limit value cannot be compared, and its state stays "no intake reference" or "no hazard listed at dietary intake".

**Hazard notes.**
The notes of `rules_v5.HAZARD` are used word for word.
A note is tied to its library items by element, by family or by name (`nutrient_items_v5.csv.gz` lists every item and the key that tied it).
An item that is a metal (by the version 3 element vocabulary, as in `cofactors_v5`) without a note has the sentence `METAL_NO_NOTE`.

## 10 Order and the main list

The grade never reorders groups 1 and 2 or the symptom block: inside them the order stays the evidence level, the study design, the K1 score and the name.
Inside group 3 the order is the rank of the grade (S1 and S2 first, then S3), then the K1 score, then the name; `safety_sort_key(group, grade)` gives the rank and gives 0 for every row outside group 3.
Predicted S4 rows and the predicted rows that carry `LEAVES_MAIN_LIST` are not in the main list and are kept in the tables of excluded and removed leads.
No evidence row is removed by any rule of this file.

## 11 Fixed sentences

`sentences_v5.csv` has the columns `flag_id`, `kind` (grade, reason, note, state or disclaimer) and `sentence`.
`nutrient_hazards_v5.csv` has the curated notes word for word and the notes of `NOT_ABSORBED`, built from `rules_v5.py` and checked against it by a test.
The code of `grade_v5.py` contains no template, no f-string and no string formatting that makes a sentence; a test reads the code to check this and checks that every sentence it returns is a sentence of the tables.
A sentence never gives a dose, and no sentence says "safe" or "no warning".

## 12 Choices where the protocol is silent

Each choice is the more conservative reading.

1. A boxed warning counts whether it comes from the chosen label, from another single-substance label of the drug, or from the ChEMBL flag of the library.
2. A missing label, a missing intake reference and a missing gene annotation are cautions.
   A drug that is not in DILIrank is a note only, because the ranking covers only some medicines.
3. A predicted row of an excluded class is S4 and leaves the main list; an evidence row of that class is at least S3.
4. A predicted row leaves the main list when it has a boxed warning of any kind and any organ-matched caution (a label organ warning, `DILI_LIVER` or an organ-tied class rule).
5. "A warning for children" is a warning that names children as the group at risk or contraindicated.
   A statement that safety in children is "not established" is a note, because it is the absence of data and not a warning.
6. DILIrank classes most, less and ambiguous count as a liver concern for a gene with liver involvement; "no concern" is not a trigger and is never worded as "no warning".
7. A family with a limit or safe level is a hazard even when no curated note exists, and a nutrient with no family in the intake tables has no intake reference.
8. An item that is in both libraries and graded without a track takes the worse of the two grades.
9. The most recent label is a prescription label when one exists, because it carries the sections read here.
10. The organ "blood and clotting" is the whole blood branch of the ontology, and the terms of decreased liver function as well (section 14, change 1).
11. For a form that is recessive or dominant the matching diseases are used and all diseases when none matches; somatic-only diseases are dropped only for a form that the form table calls germline.
12. Only the hepatic impairment text is read from `use_in_specific_populations`, and no statement about a dose is read.
13. All rows of the drug library are graded, not only the rows that the CDG tables can show, because the label export holds every label and an evidence row may belong to an excluded class.
14. The label of a drug group is found by the names of all its forms, and the first of the two name levels at which a single-substance label exists is used.
15. An item of `NOT_ABSORBED` is S3 and not S4, because the notes say that the item is not taken up, not that it is toxic.

## 13 Files and how to rebuild

| File | What it is |
| --- | --- |
| `SAFETY_RULES_V5.md`, `README.md` | this file, and the index of the folder |
| `sentences_v5.csv`, `lexicon_v5.csv`, `class_table_v5.csv` | the fixed tables of sentences, lexicons and classes, written by hand |
| `fetch_v5.py` | the polite client and the retrieval of the sources into the work folder |
| `labels_v5.py`, `drugs_v5.py`, `organs_v5.py`, `nutrients_v5.py` | the readers of the labels, of the classes and the liver-injury ranking, of the phenotype annotations and of the nutrient tables |
| `build_safety_v5.py` | builds the committed tables (`--offline` rebuilds them from the work folder without the network) |
| `grade_v5.py` | the grade, a pure function of the committed tables |
| `drug_safety_v5.csv.gz`, `label_quotes_v5.csv.gz`, `dili_v5.csv.gz` | one row per library drug, the quotes of the label flags, the liver-injury ranking |
| `organ_flags_v5.csv`, `organ_terms_v5.csv.gz` | organs per gene and form, and the annotated terms behind them |
| `nutrient_items_v5.csv.gz`, `nutrient_limits_v5.csv`, `nutrient_hazards_v5.csv` | one row per library nutrient, the intake limits per age band, the curated notes |
| `sources_v5.json`, `build_report_v5.json` | the sources with their hashes, and the counts of the build |

The raw downloads stay in the work folder (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`) and never enter git.
The requests carry no name, no e-mail and no key; the client name is `generic-client`.
A refusal (401, 403 or a challenge page) is recorded and never worked around.

## 14 Changes after the first write

**Change 1 (30 Nov 2026, after the sources were retrieved and before any table of this layer was built).**
Three points of section 7 were made exact once the files could be opened.
First, the organ "blood and clotting" also counts the terms of decreased liver function, because the clotting factors are made in the liver.
The reason is a required example: the version 4 audit named an anticoagulant as the first lead of COG7, and the annotation of COG7 has no term of the blood branch, but it has decreased liver function; with the blood branch alone that example would not carry the clotting reason.
The extension makes more rows cautions and removes none.
Second, the inheritance of a disease is read from the inheritance rows of `genes_to_phenotype.txt`, which holds them, so `phenotype.hpoa` is not used.
Third, an annotation with a frequency count of zero patients is not an involvement, because the file lists such rows.

**Change 2 (30 Nov 2026, after the sources were retrieved and before any CDG list was built).**
Samples of the label quotes of each flag (and no grade of any gene or lead) showed four patterns that matched text that is not a warning, and each was made exact.
The pediatric patterns now need the hazard to be in children (fatal or life-threatening in children, or children who died), because "pediatric patients to reduce the risk of cardiovascular death" is an efficacy statement.
The narrow margin patterns now need the drug itself to be the subject ("has", "have", "is" or "are" a narrow therapeutic index), and the interactions and clinical pharmacology sections are no longer read for it, because the drug label of a CYP substrate says "drugs with a narrow therapeutic index" about other drugs.
The narrow margin patterns also skip "that have" and "which have", which speak of other drugs.
The pregnancy note ignores a match that follows a negation within 80 characters ("no evidence of teratogenicity"), and it no longer uses the words "teratogenic", "embryo-fetal toxicity" and "major congenital malformations", which stand in the headings and the study descriptions of labels that report no harm.
The hepatic impairment patterns no longer include statements about dose, and a restriction that stands right after the word dose ("dose adjustment is not recommended") is ignored, because "no dose adjustment is necessary" and "dose adjustment is not recommended" matched, and because the rules summarise warnings and imply no dose.
A sentence of the hepatic impairment text also ends at a section reference such as ( 8.7 ), which the highlights of a label put between its items.

**Change 3 (30 Nov 2026, after the first build and before any CDG list was built).**
The members of each class were listed (names only, no grade) and three ATC prefixes were found to be wider than their class: N03AG holds vigabatrin and tiagabine as well as valproate, M01AX holds glucosamine as well as non-steroidal anti-inflammatory agents, and B02BC holds adrenaline as a local hemostatic.
The prefixes are now N03AG01 and N03AG02, M01AA, M01AB, M01AC, M01AE, M01AG and M01AH, and B02A, B02BA, B02BD and B02BX.
The name stems and the pharmacologic classes of labels now apply only to a drug group with no ATC code (section 6), because a topical steroid carries the same name and the same class as a systemic one.

**Change 4 (30 Nov 2026, after the first build and before any CDG list was built).**
The drugs that the looser name levels had matched (names only, no grade) showed wrong matches: sodium phosphate with potassium phosphate, sodium iodide with potassium iodide, edetate disodium with calcium disodium edetate, strontium chloride Sr 89 with a homeopathic strontium nitrate, and D-glutamine with L-glutamine.
The level that dropped stereo descriptors is removed, and the level without salt words now needs exactly one of the two names to have salt words (section 8).
