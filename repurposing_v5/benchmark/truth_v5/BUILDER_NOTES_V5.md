# Notes on the block D builder (version 5)

This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.

These notes belong to `build_block_D_v5.py` and `build_drugbank_bridge_v5.py`, written on 30 Nov 2026 before the freeze of section 11 of `../PROTOCOL_V5.md`.
They list every place where the protocol is silent or ambiguous, the reading that was taken, and where the schema of DDIEM differs from what the protocol assumes.
Where a choice had to be made, the reading that gives fewer labels was taken, so that no label of block D is one that a stricter reading would not give.
Two choices are of another kind, because a stricter reading would stop the run for a reason that is not about the labels: where the evidence class is read (decision 1) and what counts as an identifier of a drug in the structure check (decision 14).
Both can only count a class or an identifier that is written in the file, and the structure check prints what it found.
The protocol is not changed by these notes; the owner decides whether any choice below needs a dated amendment before the freeze.

## 1 What is here

| File | What it is |
| --- | --- |
| `build_block_D_v5.py` | the builder of steps 1 to 10 of section 6.2, the only module that names block C |
| `build_drugbank_bridge_v5.py` | builds the table from DrugBank identifiers to library items from the public cross references of UniChem |
| `drugbank_bridge_v5.csv.gz` and `DRUGBANK_BRIDGE_V5.json` | the bridge table (4,095 rows, 2,967 DrugBank identifiers) and its record with the sha256 of the table |
| `fixtures/ddiem_synthetic_v5.rdf` | the synthetic file in the shape of `ddiem.shex`; every name, identifier, number and outcome in it is fabricated |
| `../../tests/test_v5_block_d.py` | the tests of both builders; no network, no row of block C, no DDIEM data row, and no block D file is written |

The real builder has not been run on real data.
No row of `data/ddiem-data.2021-07-04.rdf`, of the CSV export or of any other DDIEM data file was fetched or opened.
Only `ddiem.shex` and `ddiem.owl` were fetched, at the pinned commit, from `data/ddiem.shex` and `data/ddiem.owl` (the same two files that section 13 of the protocol records).
`ddiem.shex` has 1,970 bytes, git blob `56a5e8c4892f97c508ebf2b7017c73a6ad0e3b5a`, sha256 `559b89da199961d0abeccea13cb8cf778fd7cc40317db7f259c3e86b829a3899`.
`ddiem.owl` has 20,850 bytes, git blob `a7c59deda98fe581e891f190c9b55b6390ac51a6`, sha256 `e6e036af6c90a95a0f847da7f731213863851470d6dcb4379cb9105ffe098cd4`.

## 2 How it runs

The runner of the freeze calls `python -I build_block_D_v5.py --run` once, after `PROTOCOL_FROZEN_V5.json` exists (this is the command that `benchmark/freeze_and_score_sealed_D.py` uses); without `--run` nothing is built.
The command line has no option that changes the pin, the thresholds or the transport.
The builder refuses to start when the freeze record is absent or has no `frozen_utc`, and when any block D output exists (`sealed_D/truth_v5_sealed_D.csv`, the avoid file, the report, or `shared/SEALED_D_HASHES.txt`).
It reads and checks every local input before the download (libraries against `LIBRARY_V4_FROZEN.json`, the bridge table against its record, the complexes, the other label blocks), so a missing or changed input stops the run before any file is fetched.
It then downloads the pinned file, stops if the size or the git blob hash differs, parses it, prints the structure check, and writes the outputs only when the check passes.
When the structure check fails it writes only `sealed_D/block_D_report_v5.json` with the status `could_not_be_built` and the failed criteria, and a second run is refused, because an output then exists.
Exit codes of the command line: 0 built, 1 stopped (hash, input, a cluster identifier already in use), 2 refused, 3 structure check failed, 4 an unforeseen failure, 64 called without `--run`.
The runner copies the console of the builder into a committed record when the build fails, so an unforeseen failure prints its type and its place and never its message, which could name a gene or a drug; the full traceback goes to `block_D_crash_report.txt` in the work folder.
A network failure or a hash mismatch writes nothing, so the run can be repeated; the file is never replaced if it is already in the work folder.

## 3 Decisions where the protocol is silent or ambiguous

1. Where the evidence class sits.
   Step 6 says that a procedure "carries an evidence class", and `ddiem.shex` lists no evidence class at all (an `Evidence` has only a type, an identifier and a url).
   The only open type slot of the schema is `rdf:type IRI+` of a `Procedure`.
   The builder reads an ECO class from the `rdf:type` values of the procedure, from the `rdf:type` values of a linked evidence node, and from an exact ECO identifier written in the `dc:identifier` or `ddiem:url` of an evidence node.
   A procedure is clinical when any of these is `ECO:0007121` or `ECO:0006017`; every other class, listed as not clinical or not listed at all, is not clinical, and the unlisted ones are counted and printed by identifier.
   An ECO type on an evidence node is accepted, although the shape does not list it, because the protocol cannot be applied without it.
2. Which records are clinical records, and what is strict.
   A record is an evidence node, told apart by its identifier (an ECO identifier is never a key), else its url, else its own node.
   A record is a clinical record when it carries a clinical class itself, or when it carries no class and every class of its procedure is clinical (a procedure with a clinical and a non-clinical class places no record it cannot place).
   A pair is `positive_strict` when two or more distinct clinical records support it, pooled over all the positive procedures of the pair, and `positive_weak` otherwise.
3. Effect and failure.
   A recorded effect is at least one `obo:RO_0002212` link to a node typed `ddiem:Phenotype`.
   A "failed to contribute" statement is a non-empty literal of `ddiem:failedToContributeToCondition`.
   `obo:RO_0003304` (a literal, "contributes to condition") is read nowhere: the protocol does not name it, and a procedure with only that text is dropped as "no effect and no failure recorded".
   The schema has no property that links a disease to phenotypes, so the phenotype is "of the disease" only through the procedure.
4. Combination procedures.
   The shape of a combination procedure has no drug (`obo:RO_0000057` is absent), so no unit comes from it; the number is counted in the report.
   Its parts are procedures and make units when they name a disease.
5. `no_benefit` has the same gates as a positive.
   Step 8 does not repeat the class and evidence conditions, and the reading that follows step 7 is that the pair is the same pair.
   A failed-only procedure that is symptomatic, of a class that is not eligible, or not clinical gives no label.
6. Pair identity.
   A pair is a gene and a library item, after the groups of `equivalence_v4.csv` (salts, hydrates, anomers), because the frozen scorer treats a group as one item and would count two rows of one group twice.
   The row writes the smallest therapeutic identifier of the items that matched.
7. Procedures that disagree.
   When one pair has a positive procedure and a `no_benefit` procedure, the pair is dropped and counted (`pairs_dropped_because_procedures_disagree`).
   A procedure that is dropped for having both an effect and a failure takes no part.
8. Dietary exclusions.
   They go to `truth_v5_sealed_D_avoid_exploratory.csv` with the label `avoid_exploratory`, in the columns of the truth table, and are not scored.
   They need the same gates as a positive (clinical, an effect, no failure) and are mapped the same way.
   Its sha256 is in the report and not in `SEALED_D_HASHES.txt`, which holds one line, for the scored file, in the layout of `SEALED_C_HASHES.txt`.
9. Classes.
   The tree of `ddiem.owl` (21 classes) is in the builder; a class is "of class X" when X is it or one of its ancestors.
   Eligible: metabolite replacement (`DDIEM_0000011`), dietary supplementation (`DDIEM_0000010`), activity modification (`DDIEM_0000012`, with 0017, 0018 and 0019) and functional complementation (`DDIEM_0000021`, with 0015 and 0016).
   Symptomatic (0013) is not counted; a procedure that is eligible and also symptomatic or a dietary exclusion has a mixed class and is dropped.
   Every other class (gene therapy, surgical or physical, mitigation of dominant effects, the generic parents, no DDIEM class) is not eligible, and the numbers are in the report.
10. What leaves a disease out (step 4).
    A gene node is matched on its label (upper case, and its parts when the label has `;`, `,`, `/` or `|`, and without text in brackets), and on an HGNC, Ensembl or NCBI gene identifier in its `dc:identifier` or its node name.
    The sets are the gene column of dev_v4, of v3_B_regression and of block C, and for the 198 CDG genes the symbol, the previous symbols and the HGNC, Entrez and Ensembl identifiers; aliases are not used.
    A disease with one such gene is left out whole.
    The ten OMIM numbers are matched as whole numbers in the label, the identifiers, the node name and the comments of the disease.
11. Block C.
    Only `read_block_c_gene_and_cluster` opens it, with `usecols=("gene", "cluster_id")`, so that pandas loads and keeps these two columns and no other.
    The gene column is used for the exclusion, and the cluster column only to stop the run if a cluster identifier of block D is already used by any block.
    Genes that share a complex with a gene of another block are not left out (step 4 does not say so); the number of block D clusters in that case is reported.
12. Clusters (step 5).
    The graph holds every kept disease that has a gene, whether or not it has a label, and genes that share any ComplexPortal complex are joined, however large the complex.
    The identifier is `D5_CL` and a number, given by the smallest gene symbol of the cluster, so it cannot meet an identifier of the version 4 blocks.
13. Mapping (step 9).
    ChEBI, PubChem compound and DrugBank identifiers are read from `dc:identifier`, `ddiem:url` and the node name; a bare number, `PubChem:123` without compound or CID, and `cid=123` outside a PubChem url are not identifiers.
    Each kind that matches gives a set of items; the sets are reduced to equivalence groups and intersected; an empty intersection is `unmapped_identifier_conflict`, more than one group is `unmapped_identifier_ambiguous`.
    An identifier that matches never falls through to the name, so a name cannot repair a conflict.
    A DrugBank identifier uses the items that the bridge reached through ChEBI or PubChem when there are any, and the items reached only through the ChEMBL family otherwise.
    The name step compares the lower-cased name first exactly and then with leading cation words and trailing anion and hydrate words removed (a fixed list; a name that would keep only such words is left alone), to a library name; two items that are not one group make `unmapped_name_ambiguous`.
    The protocol also names ChEBI synonyms; the libraries hold no synonym column, so none is used.
14. The structure check (step 2).
    "Drugs with any identifier" counts a drug with a `dc:identifier` or with an identifier of the three kinds in its url or its node name, and the parts are printed.
    "Procedures that name a drug" and "procedures classed clinical" count the procedures of the `Procedure` shape that name a drug.
    A shape violation is any departure from the cardinalities and the kinds of value of `ddiem.shex`, with the ShEx rule that an `rdf:type` triple that no line of the shape matches is a violation; there is no tolerance (`max_shape_violations` is 0).
    Violations are counted by shape, predicate and reason, never by node.
    The check reads no outcome property into its model, and a test shows that cutting them from the file changes no count.
    The only relaxation is the ECO type on an evidence node (decision 1).
15. Output values.
    `mechanism_class` is `ddiem_` and the eligible group (`ddiem_metabolite_replacement`, and so on) because the protocol gives no mapping to the version 4 classes and none was invented.
    `evidence_level` holds the clinical ECO classes, `direction_of_disease_mechanism` is `unknown`, `origin_split` is `ddiem_2021_07_04`, `v4_split` is `sealed_D`, `v3_truth_id` is empty, and `truth_id` is `T5D_` and a number (`T5A_` in the avoid file).
    `disorder` is the DDIEM label, `intervention` the library name, and the flags are those of the library item (an item of both libraries has both flags).
    `source` names the commit and the clinical evidence identifiers; `quote` is the first 25 words of the procedure comment, or of the failure statement for `no_benefit`.
    The gene symbol is the `rdfs:label` of the gene node, because the schema does not say which property holds the symbol.
16. When the structure check stops the run.
    Section 6.3 gives the outcome "block D could not be built"; the builder writes the reason and nothing else, and refuses a second run.
17. The freeze record.
    The builder checks that it exists, is JSON and has a non-empty `frozen_utc`, which is what the scaffold test checks.
    It does not check that the record names this file; the runner of the freeze should record the sha256 of `build_block_D_v5.py`, and the report repeats that hash.
18. Tolerated types.
    `TOLERATED_EXTRA_TYPES` holds exactly one type, `owl:NamedIndividual`, which an OWL API export adds to every individual and which carries no information about a label.
    The schema lists no such type, and a strict reading would stop the one run over it; the owner decided before the freeze, and before any DDIEM data row was seen, to tolerate this one type (amendment 7 of the protocol).
    Any other extra type is still a shape violation and stops the run.
19. The bridge table comes from the bulk tables of UniChem and not from per-compound questions.
    The per-compound API was tried first; in a trial of 40 questions, 10 of the 50 attempts took about 33 seconds and ended in an HTTP 500, which would have made the 7,990 questions take hours.
    The three tables `src1src2.txt.gz`, `src2src7.txt.gz` and `src2src22.txt.gz` hold the same exact cross references (records with the same standard InChI) and are fetched with three requests.
    Nothing was sent to UniChem about any compound, DDIEM, any gene or any person, and the client name was `generic-client`.
    The record holds the url, size, sha256, date and fetch time of each file, and the sha256 of the two library files that the table was built from; the builder stops if either differs.

## 4 Where the schema differs from the protocol

- The protocol says that the evidence class is carried by a procedure; the schema has no evidence class and its `Evidence` shape allows only the type `ddiem:Evidence` (decision 1).
- The protocol reads a phenotype effect "of the disease"; the schema links a phenotype to a procedure only (decision 3).
- The protocol crosses a procedure with "the drugs it names"; a combination procedure names none (decision 4).
- The class of proteins is spelled `ddiem:ProtienOrEnzyme` in the schema, and the builder uses that spelling; a node of another spelling has no shape and is counted in `nodes_with_no_schema_type`, and no label uses proteins.
- The ten OMIM numbers of the protocol are exactly those in the comments of `ddiem.owl`: 261600, 248360, 611283, 227810, 234500, 602522, 232400, 606785, 608643 and 162300.
- The class names of step 7 exist in `ddiem.owl` as the protocol writes them, and the failure statement is `ddiem:failedToContributeToCondition`.

## 5 What the fixture covers

`fixtures/ddiem_synthetic_v5.rdf` has 25 diseases, 25 genes, 33 drugs, 66 procedures, 1 combination procedure, 76 evidence nodes, 5 phenotypes and 2 proteins.
It covers every class of step 7 and every child class, the symptomatic, dietary exclusion, mixed and not eligible classes, a procedure with no DDIEM class, every evidence class (clinical, animal, cell-based, curator inference, unlisted and none), the three places of an evidence class, strict and weak, failure alone, effect with failure, neither, a disease with a gene of each excluded set and of the CDG set by symbol, previous symbol and identifier, a disease with an excluded OMIM number in the identifier and one in the label, a disease with no gene, a procedure with no disease, two diseases that merge through a shared complex, and a drug mapped by each identifier type, by the exact name and by the stripped name, with every reason for a drug that does not map.
The expected rows and counts are written into the tests; they were derived by hand from the contents of the fixture and then compared with the builder, and the two differences that appeared were slips of the hand count, checked one by one.

## 6 What is left

- The runner `benchmark/freeze_and_score_sealed_D.py` was written by someone else; it hashes `build_block_D_v5.py` and the folder `fixtures` into the freeze record, but not the two inputs of the builder that belong to this folder, `drugbank_bridge_v5.csv.gz` and `DRUGBANK_BRIDGE_V5.json`.
  The builder checks the table against its record, so both files should be named in the freeze record, or a table and a record that are changed together would pass.
- The owner decides decision 18 (the tolerance of extra types) and decision 1 (the places of the evidence class) before the freeze.
- The real structure check can still stop the run for a reason that only the real file shows; that outcome is the one that section 6.3 names.
