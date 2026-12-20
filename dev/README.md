# dev/ -- analyses kept outside the main scripts

Do NOT delete this folder: the workflow uses five of its scripts.

Called by workflow/Snakefile (checked 2026-12-19, commit 5215bc9):

| script | rule(s) |
|---|---|
| baseline_comparison.py | table_s10_baseline |
| regional_null_calibration.py | table_s11_regional_null, regional_null_contrast_matched, table_s12_ablation_null |
| regional_empirical_table.py | regional_empirical_table |
| track_ablation.py | table_s12_track_ablation |
| replicate_stability.py | table_s13_replicate_stability |

The remaining scripts are run by hand or are scratch and superseded versions;
dev_README.md says which is which and what each load-bearing one produces.
Some contain hardcoded paths.
