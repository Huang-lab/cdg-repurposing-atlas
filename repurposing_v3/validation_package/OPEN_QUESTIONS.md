# Open questions for a laboratory lead

Each item names a decision that this package cannot make from the literature.
Source ids resolve in `sources.csv`, quotes in `claim_traceability.csv`.

## Models and material

1. Which GFPT1-CMS patient myoblast lines are still available, and do any of them show a measurable baseline glycosylation deficit.
   The published glycomics of three patient lines found that "all samples exhibited broadly similar levels of branching" (S11), so the readout may have to be O-GlcNAcylation or a neuromuscular protein rather than N-glycan branching.
2. Build or buy the GNPNAT1 model.
   No human GNPNAT1-deficient line is described in the records read here, and the only functional model is rat chondrocyte knockdown (S50).
   Decide between a HAP1 or HEK293 knockout, a p.Glu76Lys knock-in (the recurrent variant, S50 and S52), and an iPSC-chondrocyte route that matches the skeletal phenotype.
3. Which CAD material to use: the published CAD-knockout U2OS assay (S01), patient fibroblasts, or the published patient iPSC line BCHNCi001-A (S53).
4. For the efavirenz arm, which SLC39A8 genotypes to model.
   A potentiator needs residual protein, so a complete loss-of-function genotype is the wrong test; this is inference and should be settled by measuring variant protein levels first.

## Doses and parameters with no published value

5. The in vitro galactose concentration used in Gfpt1-deficient C2C12 myoblasts: no published value found in the open text, so the range here is anchored on other systems (S12, S14).
6. The uracil concentration in the only uracil rescue record: no published value found (S04).
7. Cytotoxic ceilings in human myoblasts for GlcNAc, GlcN, galactose and Neu5Ac: no published value found; the tolerability pilot has to set them.
8. Between-line and between-passage variance for L-PHA mean fluorescence intensity and for nucleotide-sugar ratios in CDG patient fibroblasts: no published value found; the variance pilot replaces the assumed coefficient of variation of 20 percent used in the planning arithmetic.
9. Minimum biologically meaningful effect size.
   The thresholds in this package (50 percent for the nucleotide sugar, 30 percent for the functional readout, 70 percent of the uridine-rescued growth rate) are design choices, not literature values, and the laboratory lead should set them against assay variance once it is measured.

## Design decisions

10. Whether to keep the 25 mM glucose arm for the hexosamine pairs, given that the strongest bypass evidence came from glucose-free conditions (S08, S09) that no patient experiences.
11. Whether a rescue seen only in glucose-free medium should be published as a negative or as a mechanistic positive.
    This package treats it as a no-go, which is a conservative choice.
12. Which negative control replaces PMM2 plus mannose at the cell level.
    Mannose raises GDP-mannose in PMM-deficient fibroblasts from 2.3 to about 15.5 pmol per million cells (S27), so the pair is not negative in cells, while intravenous mannose failed in a patient (S30) and long-term oral mannose improved glycosylation in most of a 20-patient retrospective (S31).
13. Whether to add a combination arm (galactose plus GlcNAc for GFPT1, manganese plus galactose for the manganese pairs) in the first stage or defer it.
    This package defers it.
14. Whether to include a second cell background for every pair, so that a finding is not tied to one cell type.

## Sialic acid arms

15. Whether to run the Neu5Ac and ManNAc arms at all, given that they address a product rather than the deficit.
    Human experience is limited: oral sialic acid in NANS-CDG was tolerated but "In postnatally treated patients, there was no significant improvement" (S48), and oral ManNAc in a phase 1 study of a different disease used a 3 g single dose and 5 days of 1.5 g twice daily (S49).
    In cells, ManNAc failed where Neu5Ac worked, and only over 8 days (S47).

## Manganese

16. Whether the serum-lot comparison in `manganese_plan.md` should be run in all lines or only in a sentinel pair, given cost.
17. Whether to add a Golgi-targeted manganese sensor beyond GPP130 and TMEM165 abundance, since both are proxies and not compartment measurements.
18. What to do with the tier F pairs (B4GALT1, B4GALT7, GALNT2, LARGE1, MGAT2 with manganese, CAD with zinc, PGM1 with glucose-1,6-bisphosphate) if the step 2 screen shows that manganese is not limiting in those lines.
    This package assumes they stay unrun until step 2 says otherwise.

## Governance

19. Material transfer agreements and repository access for every patient line, and whether any line carries use restrictions that would block publication.
20. Who holds the blinding codes and where the pre-registered analysis plan is deposited before the first confirmatory plate.
21. Whether any result from this package would be shared with the patient organisations that supplied the cells, and in what form.
