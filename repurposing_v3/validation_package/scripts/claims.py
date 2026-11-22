# Build claim_traceability.csv and verify every quote verbatim against the saved source text.
# Usage: python3 -I scripts/claims.py  (run from the validation_package folder)
import csv, os, re, sys

# (statement id, section, sentence in the package, source id, verbatim quote)
C = [
("S01","1 GFPT1","Gfat1 T-cell knockout mice were rescued by drinking water containing 100 mM glucosamine plus 100 mM dimethyl-alpha-ketoglutarate for one month.","PMID:36456551","fed with regular water or water containing GlcN and DKG (100 mM each)"),
("S02","1 GFPT1","Thymic lobes were cultured ex vivo with 5 mM glucosamine.","PMID:36456551","cultured in complete DMEM supplemented with 5 mM GlcN alone or together with 10 mM DKG"),
("S03","1 GFPT1","GFAT1 deficiency lowers UDP-GlcNAc and raises oligomannose N-glycans and the UPR.","PMID:36456551","GFAT1 deficiency diminishes UDP-GlcNAc, increases oligomannose-type N-glycans, and increases unfolded protein response (UPR)"),
("S04","1 GFPT1","Myoblasts from three GFPT1 patients showed broadly similar N-glycan branching to controls.","PMID:26501342","all samples exhibited broadly similar levels of branching"),
("S05","1 GFPT1","The GFPT1 myoblast study compared two healthy controls, three GFPT1 patients and four other muscle-disease patients.","PMID:26501342","derived from two healthy controls, three GFPT1 patients, and four patients with other muscular diseases"),
("S06","1 GFPT1","Galactose rescued O-GlcNAcylation in Gfpt1-deficient C2C12 myoblasts and neuromuscular deficits in muscle-specific knockout mice.","PMID:40879313","galactose treatment in vitro activated the Leloir pathway and rescued protein O-GlcNAcylation in Gfpt1-deficient C2C12 myoblasts"),
("S07","1 GFPT1","GlcNAc lacks a cell-surface transporter and needs 40 to 80 mM to raise N-glycan branching in T cells.","PMID:30913278","concentrations of 40–80 mM are required to raise N-glycan branching in T cells in vitro"),
("S08","1 GFPT1","The T-cell GlcNAc titration used 0, 5, 10, 20, 40 and 80 mM for 5 days.","PMID:30913278","for 5 days with different concentrations of GlcNAc (0, 5, 10, 20, 40 and 80 mM)"),
("S09","1 GFPT1","Per- and bi-acetylated GlcNAc was toxic to T cells.","PMID:30913278","Per- and bi-acetylation of GlcNAc led to toxicity in T cells"),
("S10","1 GFPT1","L-PHA flow cytometry was the branching readout in the GlcNAc T-cell study.","PMID:30913278","Cells were collected on day 5 and analyzed by flow cytometry for L-PHA staining."),
("S11","1 GFPT1","A fungal gfa1 mutant grew optimally with 5 mM GlcN or 5 mM GlcNAc and no glucose.","PMID:40082985","Optimal growth of the mutant was observed when the medium contained 5 mM GlcN or 5 mM GlcNAc but no glucose"),
("S12","1 GFPT1","A plasma galactose peak of 0.7 mM was reached 50 minutes after an oral dose in PGM1-CDG.","PMID: