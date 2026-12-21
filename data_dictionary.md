# How to read the candidate and prediction tables

The four CSV files at the repository root cover the two 100-round searches and a separate predictor comparison. All files use UTF-8, a header row, commas and a decimal point. A blank field means that a measurement or a link is unavailable. A numeric zero is a value. The [JSONL file](qualified_prediction_details.jsonl) has one full archived prediction record per line, in the same order as the qualifying CSV.

## Follow a candidate through selection

Start with [qualified_candidates.csv](qualified_candidates.csv). Each row describes one qualifying candidate in one task before grouping. Filter to `retained = 1` to reproduce [final_candidates.csv](final_candidates.csv) exactly. **The two files overlap.** Count rows in the first file or its filtered subset, never the sum of both files.

| Task | Qualified | Final | Final cyclic groups | Final acyclic groups |
| --- | ---: | ---: | ---: | ---: |
| H | 2,753 | 1,775 | 1,711 | 64 |
| T | 1,493 | 1,139 | 1,139 | 0 |
| Total across tasks | 4,246 | 2,914 | 2,850 | 64 |

Each task retains one representative per group. The two tasks share 56 cyclic groups. Counting each group once gives 2,794 distinct cyclic groups and 64 acyclic groups. The original [retention table](long_runs/retention.csv) also covers proposals and molecules outside the qualifying sets.

| Column in both candidate files | Meaning |
| --- | --- |
| `task` | H or T, the two searches in Fig. 4. |
| `candidate_code` | Opaque label for a candidate in this release. Join the two tables using `task` and this code. The number carries no rank or chemical meaning. |
| `group_id` | Opaque group label shared across tasks. Count distinct labels across tasks for the union. |
| `group_type` | `cyclic` groups use the archived cyclic Murcko scaffold. Each `acyclic` candidate forms its own group. |
| `first_seen_round` | First appearance of the candidate, numbered 1–100. The original archive starts at 0. Another member of the same group may have appeared earlier. |
| `qualified_in_group` | Number of qualifying candidates for this task and group before selection. This value repeats on each member. Sum it only over final rows. |
| `retained` | 1 for the archived final representative, 0 for other qualifying members. |
| `fig4_candidate_id` | Existing text identifier in [representative_candidates.csv](long_runs/representative_candidates.csv) for the 300 members of the shared groups. Preserve leading zeros. Blank elsewhere. |
| `fig4_size_rank` | Group index 1–56 in [representative_pairs.csv](long_runs/representative_pairs.csv). Only populated for those same 300 members. |
| `candidate_id` | First 16 hexadecimal characters of SHA-256 of the canonical isomeric SMILES. It connects the new tables to the original 300 candidate records. |
| `canonical_smiles` | The molecule's canonical isomeric SMILES in the archived search result. |
| `murcko_scaffold_smiles` | Canonical cyclic Murcko scaffold SMILES. Blank for an acyclic candidate. |
| `density_g_cm3`, `detonation_velocity_m_s`, `decomposition_temperature_degC` | Archived point predictions. Each row is one candidate, not an experiment. T records have all three values. The H search did not archive decomposition temperature. |
| `*_lower90_*`, `*_upper90_*` | Archived lower and upper 90% prediction bounds, in the same units as the point estimate. They are model outputs, not experimental uncertainty. |
| `*_applicability_distance`, `*_applicability_label`, `*_delivery_decision` | Model applicability information stored with each prediction. The complete nested records are in the JSONL file. |
| `minimum_standardised_margin` | Smaller normalised margin above the task's density and velocity or density and decomposition thresholds. |
| `predictor` | Predictor name recorded in the archived property output. |

The archives used seed 2900000000 (seed index 0) and study version 2.6.16.post1+long100-10k-returned. We checked the archive, summary and final-list digests for both tasks against [input_checksums.csv](input_checksums.csv). We reconstructed pre-group membership with the frozen study evaluator and checked each group size and selected member against the archived final lists. The CSVs and JSONL now provide molecular strings and individual predictions. The JSONL preserves each archived `performance_prediction`, `thermal_prediction` and `task_evidence` object. H thermal objects are null because that task did not save them. The evaluator and full search archives are outside this release.

## Read the property distributions

[property_distributions.csv](property_distributions.csv) contains one row per task, population and predicted property. These are computational predictions. Experimental measurements would be needed to establish performance.

| Column | Meaning |
| --- | --- |
| `task`, `population` | H or T and either `qualified` (all qualifying records) or `final` (the retained subset). Each candidate contributes once per applicable population. |
| `property`, `unit` | Predicted density in g/cm³, detonation velocity in m/s or decomposition temperature in °C (`degC`). The values come from archived point predictions. |
| `n_total`, `n_available`, `n_missing` | Size of the population, count with a recorded prediction and difference between those counts. |
| `status` | `observed` means the archive contains predictions. `not_recorded` marks the two H temperature rows. We left all seven statistics blank for those rows and made no new predictions. |
| `mean`, `sample_sd` | Arithmetic mean and sample standard deviation using the available values. The variance denominator is the available count minus one. |
| `p05`, `p25`, `median`, `p75`, `p95` | 5th, 25th, 50th, 75th and 95th percentiles. We linearly interpolate between sorted observations at zero-based position (n − 1) × probability. |

Summary values use up to ten significant digits. The individual predictions in the candidate CSVs allow readers to recalculate every statistic in this table.

## Interpret the predictor comparison

[prediction_validation.csv](prediction_validation.csv) contains **42 results** from a separate descriptor study. Each of seven endpoints has three paired random 80/20 splits and two kernel ridge regression fits. The same test rows were used for both arms of a given split. Hyperparameters were chosen on the training partition by three-fold cross-validation. The table uses the `all_rows` cohort from `retuned_metrics_combined.csv` listed in [input_checksums.csv](input_checksums.csv).

| Column | Meaning |
| --- | --- |
| `endpoint`, `endpoint_code` | Property name used in [paired_changes.csv](predictors/paired_changes.csv) and the source study's short code. |
| `error_unit` | Scale for absolute errors. Density uses g/cm³, velocity m/s, pressure GPa, enthalpy kJ/mol and temperature differences K. A temperature error of 1 K equals a difference of 1 °C. Impact sensitivity uses the log₁₀ energy scale, with energy expressed in joules. |
| `split` | Random seed 7, 42 or 66. These are separate train/test splits. |
| `arm` | `full` uses 99 descriptors. `estate_only` uses 70 electrotopological state descriptors. |
| `n_train`, `n_test`, `n_features` | Numbers of training observations, held-out observations and input descriptors. |
| `cv_r2` | Mean validation R² at the selected setting across three training folds. Dimensionless. |
| `test_r2` | Coefficient of determination on the held-out partition. Dimensionless. |
| `test_mae`, `test_rmse` | Mean absolute error and root mean squared error on the held-out partition, both on the stated error scale. |

These metrics describe random splits of the historical property datasets. They do not measure accuracy on the generated candidates or on an independent scaffold split. No experimental validation of those candidates or candidate-specific applicability limit follows from this comparison.

## Verify the release

Run the following commands from the repository root. [environment.yml](environment.yml) specifies the Python, NumPy and Matplotlib versions for public analysis and plotting. The environment covers the public checks and redraws only.

```sh
conda env create -f environment.yml
conda activate emdagent-source-data
python verify.py
python reproduce.py
```

The checks compare the two candidate tables, all 4,246 complete prediction records, group sizes, the 300 Fig. 4 records and their 112 final representatives. They recalculate the property distributions and reconcile all 21 paired changes in predictor performance. See [ANALYSIS.md](ANALYSIS.md) for details of the original analyses.
