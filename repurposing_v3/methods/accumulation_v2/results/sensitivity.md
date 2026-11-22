# Sensitivity analyses (dev benchmark)

Each row is a complete variant scored with the shared scorer (2,000 bootstrap resamples and permutations).
cls = dev rows of the declared mechanism class, all = every covered dev positive.

| variant | cls_covered_positives | cls_mpr | cls_mpr_ci_hi | cls_gain | cls_gain_jackknife_min | cls_gain_drop_top2 | cls_top10 | cls_verdict | all_covered_positives | all_mpr | all_mpr_ci_hi | all_gain | all_gain_jackknife_min | all_gain_drop_top2 | all_top10 | all_verdict | scored_pairs | genes_with_pairs |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| primary | 25 | 0.44 | 0.5 | 0.0576 | 0.0393 | 0.0205 | 0.12 | not validated | 73 | 0.4795 | 0.5 | 0.0202 | 0.0135 | 0.0069 | 0.0411 | not validated | 31 | 5 |
| tolerance_0.80 | 25 | 0.44 | 0.5 | 0.0576 | 0.0393 | 0.0205 | 0.12 | not validated | 73 | 0.4795 | 0.5 | 0.0202 | 0.0135 | 0.0069 | 0.0411 | not validated | 31 | 5 |
| tolerance_0.95 | 25 | 0.44 | 0.5 | 0.0576 | 0.0393 | 0.0205 | 0.12 | not validated | 73 | 0.4795 | 0.5 | 0.0202 | 0.0135 | 0.0069 | 0.0411 | not validated | 31 | 5 |
| depth_2 | 25 | 0.46 | 0.5 | 0.0389 | 0.0196 | -0.0012 | 0.08 | not validated | 73 | 0.4863 | 0.5 | 0.0135 | 0.0068 | -0.0002 | 0.0274 | not validated | 15 | 2 |
| depth_4 | 25 | 0.44 | 0.5 | 0.0576 | 0.0393 | 0.0205 | 0.12 | not validated | 73 | 0.4795 | 0.5 | 0.0202 | 0.0135 | 0.0069 | 0.0411 | not validated | 31 | 5 |
| relaxed_isozymes | 25 | 0.44 | 0.5 | 0.0576 | 0.0393 | 0.0205 | 0.12 | not validated | 73 | 0.4795 | 0.5 | 0.0202 | 0.0135 | 0.0069 | 0.0411 | not validated | 33 | 6 |
| forced_x0.5 | 25 | 0.44 | 0.5 | 0.0576 | 0.0393 | 0.0205 | 0.12 | not validated | 73 | 0.4795 | 0.5 | 0.0202 | 0.0135 | 0.0069 | 0.0411 | not validated | 30 | 4 |
| forced_x2 | 25 | 0.44 | 0.5 | 0.0576 | 0.0393 | 0.0205 | 0.12 | not validated | 73 | 0.4795 | 0.5 | 0.0202 | 0.0135 | 0.0069 | 0.0411 | not validated | 31 | 5 |
