# Library and universe inclusion rules (Stage A)

Written on 19 Nov 2026 before any library file was built and before any treatment source was read.
These rules use no treatment label.
`shared/truth_set.csv` is not read in Stage A.

## General identity rule

- A compound is identified by its standard InChIKey.
- Two records are the same intervention when the first 25 characters of the InChIKey (skeleton block plus stereo, charge and isotope block) are equal.
  The last character (protonation flag) is ignored, so an acid and its conjugate base or zwitterion are one intervention.
- Single-atom species (InChI without a connection layer, for example Zn, Zn2+, Fe2+, Fe3+) are collapsed by element, so that one metal or mineral is one intervention.
- `inchikey_connectivity` is the first 14 characters of the InChIKey.
- When records are merged, the kept name is, in order: the Human-GEM metabolite name, the ChEBI name of the lowest numeric ChEBI id with 3 stars, then any ChEBI name.
  For drugs, the ChEMBL preferred name of the parent, then the Repurposing Hub name.

## Gene universe (`gene_universe.csv`)

Members are the union of:

1. The 198 genes of `shared/cdg_gene_universe_v2.csv`.
2. Every gene of Human-GEM v2.1.1 (`genes.tsv`, cached in `metabolic/data/humangem_v2.1.1/`).
3. Genes associated with an inherited metabolic disorder in an open source:
   - Orphanet: every disorder in the Orphadata product 3 classification "Rare inborn errors of metabolism" (`en_product3_150.xml`), joined to Orphadata product 6 (`en_product6.xml`) gene associations of the types "Disease-causing germline mutation(s) in", "Disease-causing germline mutation(s) (loss of function) in", "Disease-causing germline mutation(s) (gain of function) in" and "Major susceptibility factor in"; only associations with status "Assessed".
   - MONDO: every gene linked by "has material basis in germline mutation in" (RO:0004003) to a descendant of "inborn error of metabolism" (MONDO:0019052) in the current MONDO release.
   - The gene column only of Table 1 of Hoytema van Konijnenburg et al. 2021 (PMC8042729); no treatment column is read in Stage A.
4. Symbols are mapped to HGNC (approved symbol, then previous symbol, then alias when unique) using the HGNC complete set; genes that cannot be mapped to an approved HGNC symbol are dropped and counted.
5. `default_direction`:
   - CDG genes: from `shared/cdg_gene_rescue_map.csv`, `desired_therapeutic_direction`.
     A row that asks to restore, correct or rescue function is `LoF`; a row that asks to reduce excess activity or not to activate the gene is `GoF`; a row marked unresolved, blocked or "resolve variant-level direction" is `unresolved`.
     A gene with rows in more than one class is `mixed`.
   - Other genes: `GoF` when every assessed Orphanet association of the gene is "(gain of function)"; `mixed` when both loss and gain of function associations exist; else `LoF`.
6. `imd_gene` is yes when rule 3 includes the gene.

## L_nutr (`L_nutr.csv`)

A ChEBI entity enters L_nutr when it satisfies at least one of:

- S1 (Human-GEM exchange): it is the ChEBI id of a Human-GEM v2.1.1 metabolite that takes part in an exchange reaction (a reaction with a single metabolite, the boundary form), as given in `metabolites.tsv` `metChEBIID`.
  Amendment A1 (made while building, before any treatment source was read): the metabolite must also take part in at least one reaction of an endogenous metabolic subsystem, that is, a subsystem other than "Exchange/demand reactions", "Transport reactions", "Pool reactions", "Artificial reactions", "Drug metabolism" and "Xenobiotics metabolism".
  Without this, Human-GEM drug exchanges (for example metformin and paracetamol) entered L_nutr.
- S2 (nutrient-type role): it has, through `RO:0000087 has role`, a role that is or descends (is_a) from one of nutrient (CHEBI:33284, which includes micronutrient, macronutrient and vitamin), mineral nutrient (CHEBI:167164), vitamin role (CHEBI:33229), provitamin (CHEBI:50188), nutraceutical (CHEBI:50733), cofactor (CHEBI:23357, which includes coenzyme).
- S3 (endogenous structural class): it is_a (transitively) amino acid (CHEBI:33709), nucleoside (CHEBI:33838), nucleobase (CHEBI:18282), monosaccharide (CHEBI:35381), ketone body (CHEBI:73693), fatty acid (CHEBI:35366), carnitine (CHEBI:17126) or O-acylcarnitine (CHEBI:17387), and it also has the role mammalian metabolite (CHEBI:75768) or a descendant of it (for example human metabolite), so that synthetic or plant-only class members are not included.

ChEBI has no "trace element" or "dietary supplement" role term in release 257, so these two roles are covered by mineral nutrient, micronutrient and nutraceutical; this is a documented deviation from the brief wording.

Amendment A2 (made while building, before any treatment source was read): a role asserted on an is_a ancestor class also counts (ChEBI puts many vitamin roles on classes such as "B vitamin"), but only when the entity is a mammalian metabolite (role CHEBI:75768 or a descendant, also inherited).
A role asserted on the entity itself or on its conjugate acid or base always counts.
Without the restriction, inherited roles pulled in hundreds of synthetic vitamin D analogues and inorganic salts.

Roles and classes are read from `chebi_lite.obo` release 257 (cached in `cofactors/data/chebi/`), and the conjugate acid or base of a qualifying entity (RO:0018033 and RO:0018034) also qualifies, because ChEBI often puts the role on only one charge form.

Restrictions:

- The entity must have a standard InChIKey in ChEBI `structures.tsv` (or, for S1, in Human-GEM `metInChI`, converted by ChEBI lookup only), and a PubChem CID (ChEBI database accession or UniChem ChEBI-to-PubChem mapping).
- Isotope-labelled entities (InChI with an isotopic layer) are excluded (amendment A3).
- Small molecule: monoisotopic or average mass at most 1500 Da when ChEBI gives a mass, and no polymer or macromolecule (entities with an R group or a star atom in the formula are excluded).
- Records are merged by the identity rule above.
- `families` lists the reasons a record qualified (for example `humangem_exchange;role:vitamin;class:amino_acid`).

## L_drug (`L_drug.csv`)

A compound enters L_drug when it is:

- in the Broad Drug Repurposing Hub latest public release (`repo-drug-annotation-20250818.txt` with `repo-sample-annotation-20250818.txt`) with clinical phase Launched, Phase 3, Phase 2/Phase 3, Phase 2, Phase 1/Phase 2 or Phase 1; or
- a ChEMBL (release current on the REST API) molecule of type "Small molecule" with `max_phase` at least 1, with a structure.

Rules:

- ChEMBL salts and other children are replaced by their parent (`molecule_hierarchy.parent_chembl_id`), which inherits the highest max_phase of its children.
- Repurposing Hub drugs are matched to ChEMBL parents by exact case-insensitive name first (amendment A4, because hub samples often carry the InChIKey of a salt form), then by InChIKey (first 25 characters, through the identity rule); unmatched hub drugs keep the InChIKey of the first listed sample with a well-formed InChIKey (some hub rows hold an InChI string in the InChIKey column and are skipped).
- PubChem CID from the Repurposing Hub sample file, else from UniChem ChEMBL-to-PubChem mapping.
  A compound without a CID is kept with an empty `pubchem_cid` and counted.
- Records are merged by the identity rule above.
- `max_phase` is the highest of ChEMBL max_phase and hub phase (Launched = 4, Phase 3 and Phase 2/Phase 3 = 3, Phase 2 and Phase 1/Phase 2 = 2, Phase 1 = 1).

## Disjointness

- Any L_drug record whose `inchikey_connectivity` equals the `inchikey_connectivity` of any L_nutr record is removed from L_drug (it is reachable through L_nutr).
- This is checked by a test.

## Freeze

- `LIBRARY_FROZEN.json` records counts, source versions, retrieval dates, SHA-256 of the three csv files, and UTC time.
- After the freeze message the three files are never changed.
