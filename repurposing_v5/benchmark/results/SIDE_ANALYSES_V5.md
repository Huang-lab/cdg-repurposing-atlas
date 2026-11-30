# Block D: the family check and the registered side analyses

This file is written by `benchmark/side_analyses_v5.py` from the tables of `benchmark/results/side_analyses/`; no number in it is typed by hand.
It describes what block D shows and changes no model, no score and no list.
Block D is small, so every interval is wide, and a rate near zero cannot be told from a rate of a few percent.
This work is for non-commercial research use only.

## The family check of section 4.6

A rule family leaves the main list only if it has at least 30 scored pairs on block D, a hit rate below 5 percent, and a one-sided exact test of a true rate of 5 percent or more gives p below 0.05.
- drug track, family direct: no pair on the labelled genes; stays in the main list.
- drug track, family indirect: 33 pairs, 0 true treatments (0.0 percent), p 0.184; stays in the main list.
- drug track, family reduce: 57 pairs, 2 true treatments (3.5 percent), p 0.4525; stays in the main list.
- drug track, family supply: 6 pairs, 1 true treatment (16.7 percent), p 0.9672; stays in the main list.
- nutrient track, family direct: no pair on the labelled genes; stays in the main list.
- nutrient track, family indirect: 30 pairs, 1 true treatment (3.3 percent), p 0.5535; stays in the main list.
- nutrient track, family supply: 8 pairs, 0 true treatments (0.0 percent), p 0.6634; stays in the main list.

No family leaves the main list.
A family stays also when it simply has too few pairs to be judged, so staying is not evidence that the family works.

## What the rules found on block D

- drug track: of 25 known treatments of the labelled genes of block D, the rules listed 3 and a rule above the bar listed 1.
  All 96 leads: 3 were a known treatment (3.1 percent); a random pick from the library would be one in 0.04 percent of cases, so a listed lead was a known treatment 76 times as often as a random pick.
  Leads above the bar: 1 of 6 were a known treatment (16.7 percent, 95 percent interval 3.0 percent to 56.4 percent).
  Leads below the bar: 2 of 90 (2.2 percent, 95 percent interval 0.6 percent to 7.7 percent).
  Of the leads above the bar, the generic metabolites that the lists leave out: 1 of 2; the others, which the lists show: 0 of 4.
- nutrient track: of 18 known treatments of the labelled genes of block D, the rules listed 1 and a rule above the bar listed 1.
  All 38 leads: 1 were a known treatment (2.6 percent); a random pick from the library would be one in 0.10 percent of cases, so a listed lead was a known treatment 26 times as often as a random pick.
  Leads above the bar: 1 of 25 were a known treatment (4.0 percent, 95 percent interval 0.7 percent to 19.5 percent).
  Leads below the bar: 0 of 13 (0.0 percent, 95 percent interval 0.0 percent to 22.8 percent).
  Of the leads above the bar, the generic metabolites that the lists leave out: 1 of 11; the others, which the lists show: 0 of 14.
The rules were built to list a few likely leads for each gene, and on unseen metabolic diseases they listed few, so most known treatments were not found by any rule.
Most leads are not in the database of known treatments, which is not the same as not working: the database lists what was reported, not everything that might help.

## Version 5 against version 4 on the pairs that both cover

The mean percentile rank is the place of a true treatment in the whole library (0 is the top, 0.5 is chance), so a negative difference favours version 5.
P1 is the registered model of version 5 and P2 is the same with a popularity tie-break; V4_genespec and V4_devonly are the version 4 ranker without and with its popularity term.
- drug track, P1 against V4_genespec: 21 pairs in 12 clusters, mean percentile 0.4302 against 0.4093, difference +0.0209 (95 percent interval -0.0035 to +0.0599).
- drug track, P2 against V4_devonly: 21 pairs in 12 clusters, mean percentile 0.2352 against 0.2714, difference -0.0362 (95 percent interval -0.1015 to +0.0092).
- nutrient track, P1 against V4_genespec: 16 pairs in 6 clusters, mean percentile 0.4693 against 0.4699, difference -0.0007 (95 percent interval -0.0016 to -0.0002).
- nutrient track, P2 against V4_devonly: 16 pairs in 6 clusters, mean percentile 0.0688 against 0.0997, difference -0.0309 (95 percent interval -0.1913 to +0.0070).

## The null that moves whole clusters

The scorer's gene shuffle treats the pairs of one cluster as independent, which makes its p value look smaller than the evidence allows.
This null moves the true treatments of a whole cluster to the genes of another cluster, so a cluster counts once.
- drug track, P1: mean percentile 0.4302 over 21 pairs in 12 clusters; the scorer's gene shuffle gave p 9.999e-05, the cluster null gives p 0.0011 (null mean 0.4933, 95 percent range 0.4539 to 0.5017).
- drug track, P2: mean percentile 0.2352 over 21 pairs in 12 clusters; the scorer's gene shuffle gave p 9.999e-05, the cluster null gives p 0.0037 (null mean 0.2786, 95 percent range 0.2593 to 0.2858).
- nutrient track, P1: mean percentile 0.4693 over 16 pairs in 6 clusters; the scorer's gene shuffle gave p 9.999e-05, the cluster null gives p 0.0359 (null mean 0.4918, 95 percent range 0.4693 to 0.506).
- nutrient track, P2: mean percentile 0.0688 over 16 pairs in 6 clusters; the scorer's gene shuffle gave p 0.07109, the cluster null gives p 0.2098 (null mean 0.0694, 95 percent range 0.0402 to 0.0817).

## The safety ordering, with clusters as the unit

Block D has no contraindicated pair, so the safety check cannot be made there; it is made on the development and block B labels, with each gene scored with its own cluster left out.
- drug track: 0.6328 (95 percent interval 0.5717 to 0.6931) from 427 true treatments and 137 contraindicated pairs in 126 clusters; 0.5 is chance.
- nutrient track: 0.5937 (95 percent interval 0.5208 to 0.6592) from 306 true treatments and 92 contraindicated pairs in 108 clusters; 0.5 is chance.

