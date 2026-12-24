# Analysis notes for EMDagent

The source index covers all 32 supplementary figures and 21 tables. For archived Figs. 1–31 and Tables 1–17, use supplementary_outputs.zip and supplementary_svg.zip. For Fig. 32 and Tables 18–21, see [supplement/](supplement/). The [panel index](main_figures/index.csv) maps Figs. 1–5 to the underlying data. Use source tables for calculations and display tables for the rounded values.

## Reproducing the revised analyses

[paper_analysis.py](paper_analysis.py) reads the archived run summaries and extended-search records. It recomputes the 12 CSVs in [analysis/](analysis/). Each file uses a header row and full policy identifiers. The display names are in [policy_means.csv](analysis/policy_means.csv).

### Figure 2 and Supplementary Table 20

The benchmark joins `benchmark/counts.csv`, `benchmark/group_sizes.csv` and `benchmark/library_by_seed.csv` on policy, task and seed index. For each acyclic record remove one singleton from that run's group sizes. The remaining sizes describe cyclic families. Breadth counts families. Depth divides qualifying cyclic molecules by breadth within each run. A family contributes once at threshold k if its size reaches k. Average within-run measurements over runs. The files preserve both the original group counts and the cyclic measures.

| File in analysis/ | Unit and calculation |
| --- | --- |
| run_statistics.csv | One row per policy, task and seed. The 960 rows include the threshold counts from two to eight. |
| policy_means.csv | One row per policy and task or per policy pooled over both tasks. HT means include 80 runs. |
| run_means_ci.csv | Task means with pointwise intervals for records, breadth and depth. |
| paired_changes.csv | EMDagent minus each comparator. HT averages H and T within seed. Breadth and depth share a 22-contrast correction. Equal-count coverage has its own 11-contrast correction. Both corrections are computed separately for H, T and HT. |
| matched_wins.csv | Count strict increases in breadth, depth and both. The combined denominator is 80 matched runs. |
| thresholds_77.csv | The 11 alternatives crossed with seven minimum family sizes. For each of the 40 seeds, average the two task differences before calculating the simultaneous interval. |
| multi_member_share.csv | Per-run percentage of cyclic families with two or more members. Changes use percentage points. The two comparators and two tasks form a family of four contrasts. |

For equal-count coverage, each matched run contributes a sample of size m, the smaller of the two qualifying cyclic molecule counts. For a pool of size n, the chance that a family of size s is represented is one minus the ratio of the binomial coefficients C(n−s, m) and C(n, m). Sum over families for the expected scaffold count.

The resampling unit is the seed. Keep both tasks and all policies paired. The pointwise intervals use the 2.5th and 97.5th percentiles of 10,000 paired resamples generated with NumPy seed 20261213. Simultaneous intervals use 50,000 draws. For each draw, divide each absolute change from its original mean by its original paired standard error. Take the largest standardised change across the contrast family. The 95th percentile of those maxima multiplies the original standard error to give each half-width. The 77 contrasts in Fig. 2h use multinomial counts with seed 20261223 and critical value 3.122499. The other simultaneous families in this script use index draws with seed 20261216.

### Figure 3

[decisions.csv](analysis/decisions.csv) reports the change on switching each decision to the model with the other decision fixed. The interaction compares the allocation effect under model-selected parents with its value under rule-selected parents. Figures 3c,d use within-seed task means and one correction across ten contrasts.

For Figs. 3e–g, add H and T within each seed. The main effect of each decision averages its effects over both settings of the other decision. Their difference equals the parent-only result minus the allocation-only result. Panel e counts records. Panel f counts scaffolds with at least three qualifying members. Panel g compares intact feedback with each variant. [seed_effects.csv](analysis/seed_effects.csv) gives all 40 paired changes per effect. [effect_summary.csv](analysis/effect_summary.csv) includes the mean, pointwise interval and sign counts. The displayed means use decimal rounding with ties rounded up.

### Figure 4 and Supplementary Fig. 32

[long_blocks.csv](analysis/long_blocks.csv) divides each trajectory into four consecutive blocks. In each block count one member for each newly qualifying scaffold. Additional members either join families that first qualified in that block or join older families. The first valid appearances in the archived logs can precede the first qualifying appearances. [family_history.csv](analysis/family_history.csv) records the cumulative counts for the family shown in Supplementary Fig. 32d.

Use the [supplement guide](supplement/README.md) for the two literature panels, the identity grouping and the prediction interval checks. The checks work on archived records. They do not retrain models, rerun searches or establish synthesis of the remaining candidates.

## Transfer learning

The one_transfer and two_transfer rows in transfer/by_seed.csv correspond to direct and two-stage transfer from the same pretrained model. The scratch rows record a separate baseline and do not enter Supplementary Figs. 1 and 2. The five sampling seeds were applied to one selected model per route. Failed attempts count in the denominators for Fig. 1. The two connected counts in transfer/alignment.csv use an independent RDKit parsing pass for the structural analysis in Fig. 2. The alignment.csv file contains pooled means and distances. The test_similarity.csv file gives the seed-level means. The test set was not used to select final checkpoints.

In Supplementary Fig. 1 the labels give counts out of 512 attempts for each route in each batch. Batch 1 through 5 correspond to seeds 20260911 through 20260915. In Supplementary Fig. 2a the pooled mean weights the batch means by the numbers of connected exports. Higher similarity indicates a closer match. Supplementary Fig. 2b gives the percentage reduction in the Wasserstein distance to the test distribution. For each descriptor we use 100 × (1 − two_transfer / one_transfer) from the unrounded alignment.csv fields. For example, the ring-count distance decreased by 32.3%. A positive reduction means the generated distribution moved closer to the test distribution. Use python draw_figures.py 1 2 to reproduce these panels.

The three rows in transfer/agent_match.csv contain the same SHA-256 digest read from the sampling results, the selection record and the frozen generator inventory. The provenance.csv file records hashes of the project files used to compile these summaries. The original model weights and molecule-level samples are not included.

Model and dataset references are given on S3. Their persistent links are https://proceedings.mlr.press/v267/qin25d.html, https://doi.org/10.1021/acs.jcim.8b00839 and https://pubmed.ncbi.nlm.nih.gov/37677147/.

## Checking the files

Run python verify.py in the repository root using the environment in requirements.txt. The script checks MANIFEST.sha256 first, verifies key counts and then recomputes all four scaffold-level comparisons and their percentile intervals. Use a fresh copy if generating new outputs. Rewriting a CSV may change its checksum. The archive contains aggregate results and analysis scripts.

Run python reproduce.py to check the 22 derived tables in a temporary directory. For a manual rebuild of the matched-run results, use a working copy of the benchmark folder and run python reanalyse.py, python audit.py and python decision.py in that order from that directory. The results were checked with Python 3.12.16 and NumPy 2.3.5. The input counts, group sizes, library memberships and resource windows come from the original matched-run analysis. Each row in counts.csv is one task, seed and policy. Each group contributes the smaller of its size and the cap in the sensitivity analysis. In group_sizes.csv, the number of integers gives the number of groups and their sum gives the qualified count. A blank list corresponds to zero groups. In the benchmark, HT denotes the sum of the two task counts within a seed. The seed is the unit for matched comparisons. The first round is shared across iterative policies.

To regenerate the long-run summary CSVs from the archived counts, use python tables.py in a copy of long_runs. This starts after structure parsing, fingerprint calculation, nearest-neighbour matching and fixed-size sampling expectations. It does not recompute individual structures. Running python draw_figures.py from this package redraws Figs. 1–31 and copies the original images for Fig. 32 to the redrawn directory. The archived figures were drawn with NumPy 2.3.5 and Matplotlib 3.10.6. Figure 31 also uses fontTools 4.60.1. Font substitution may affect spacing.

## Extended runs and Fig. 4

H and T each denote one full archive. HT in this folder denotes the union after removing duplicates across tasks. An entry contributes to the earliest round in which either task observed it. The historical calculation library of 1,551 molecules used in Supplementary Fig. 6 is distinct from the 1,788-molecule reference used for extended-run coverage. The latter corresponds to 1,789 rows and 740 distinct nonempty cyclic Murcko scaffolds. In the structural analysis, molecular identities use canonical isomeric keys and the scaffold comparison keeps stereochemical labels where present. The structural audit used RDKit 2025.09.2. Its source file checksums are recorded in long_runs/out.json. We excluded one unparsable T record.

The file out.json contains 96 by 96 bin counts for the principal component projections. The plot sums each block of two by two bins. The fit uses the 1,788 reference fingerprints. The fingerprints contain 2,048 bits and use Morgan radius two without chirality. In similarity.csv, ref_to_search and search_to_ref exchange the query and target sets. Counts include all nearest-neighbour similarities equal to or greater than the stated threshold. Sample-size expectations are archived in equal.json. They condition on the observed archives and are not independent replicates. The coverage plots and comparisons do not test performance relative to a matched million-proposal HTVS run.

## Composition of the quantum chemical dataset

Supplementary Table 4 summarises the 1,551 molecules linked by calculation-log checksum, the 1,062 molecules on recurring cyclic scaffolds, and the 531 molecules that have at least one partner on the same scaffold with identical heavy-atom and ring counts. Each molecule enters a column once. These sets are nested. The gap is the LUMO energy minus the HOMO energy. Dipole moments are in debye. Quartiles use linear interpolation at the 25th and 75th percentiles.

Supplementary Fig. 8a,b uses the number of non-hydrogen atoms and the ring count from RDKit. Panel c uses the percentage of molecules with one or more occurrences of each group. Each molecule can contribute to multiple groups. The five patterns distinguish carbon-, nitrogen- and oxygen-bound nitro groups, amino N–H sites and aromatic N-oxides. The amino pattern matches trivalent non-aromatic nitrogen with one or two hydrogens, excluding nitrogens bonded directly to a nitro nitrogen or carbonyl carbon. These are structural annotations, with no inferred electronic effect assigned to a group.

For panel d we used the same non-stereochemical cyclic scaffold keys and the same within-family matching rule as in Supplementary Table 7. For each of the five patterns we recorded presence and count. A family was classified as different_types if any eligible pair differed in the presence of at least one pattern. Otherwise it was classified as counts_only if any count differed and as same_profile if none did. A family contributes once to each comparison in which it has an eligible pair. The matched comparison uses only matched pairs, even within a family containing other pairs. The family identifier in family_profiles.csv is an arbitrary local index. Group positions and groups outside these five classes are not compared.

The four count files in quantum and descriptor_summary.csv reproduce the displayed results. The optional summarise.py script specifies how the aggregate data were calculated from the two upstream files named in its header. The upstream files are not included or needed for verify.py or draw_figures.py.

## Historical calculations and Fig. 5

The audit in library_audit.csv links 1,551 distinct rows by log checksum to 1,555 accepted calculations among 1,783 original logs. We used the non-stereochemical scaffold keys in the archived orbital analysis. Six paired comparisons use a separate set of calculations. The two input files for Supplementary Table 6 were joined on task and pair number before subtraction. The source file fingerprints are in input_checksums.csv. The rows report H minus T. The midpoint is half the sum of the two orbital energies and the gap is their difference. No enthalpy of formation is reported.

In comparisons.csv, same and cross are within-scaffold and between-scaffold directional agreement, and diff is their difference as a fraction. mid0, mid1, gap0 and gap1 are mean absolute differences in eV, with 0 denoting within-scaffold and 1 between-scaffold comparisons. mid and gap are relative reductions. contrast is the gap reduction minus the midpoint reduction. The NPZ file contains anonymised scaffold-pair averages and counts only. Its first four layers are availability, same-sign fraction, absolute midpoint difference and absolute gap difference. The full and matched arrays have the same scaffold order. Counts use the upper triangle including the diagonal. Matching requires the same heavy atom and ring counts. The 10,000 draws use whole scaffolds and seed 20261216. Rerunning the check does not require raw calculation logs.

## Training, model selection and molecular identity (S14–S16)

The training.csv file records the first six runtime metrics from each of 24 saved validation summaries. There were 128 sample rows per batch. The count fields recover the original integer numerators from the archived rates. For each accepted charge-aware output the runtime retained its largest component, deduplicated those components and compared them to the target training strings. That is the novelty definition in Fig. 16b. The epoch-59 values are single batches. The last column in Table 8 and all of Fig. 18 use the five additional samples per selected model. In the three-route comparison scratch denotes the fixed target training schedule with random initialisation. The by_seed.csv field relaxed_connected is the number of valid connected graphs after charge-aware decoding.

The export_check.csv rows were transcribed at source precision from the two full_smiles_export columns of offline_evaluation_v1/comparison.csv. Here the two_transfer column denotes the original two_transfers field. The archive associated the two complete exports with the last epoch by checking the non-empty fragment rows. The exported strings were reparsed with RDKit, with no largest-fragment substitution. Eligibility requires successful sanitisation, one component, zero net charge, no radical electrons and only the specified elements (C, H implicit, N, O, F, S, Cl, Br and I). Identities ignore stereochemistry and isotope labels. Exact comparison uses the union of 1,414 target and 33,698 intermediate training entries. It does not test membership in the whole pretraining corpus. Mean nearest-neighbour similarities use Morgan fingerprints of radius 2 and length 2,048 without chirality. The target validation set in Fig. 17 and the held-out test set in Fig. 2 are distinct.

## Descriptor ablation and attribution (S17–S18)

The property study predates the policy comparison. The split refits and the saved models used for attribution are separate analyses. No property model was replaced in the policy comparison. The first three endpoints in paired_changes.csv correspond to criteria used by H or T. The other four give context from the predictor study.

For each endpoint and split in retuned_metrics_combined.csv we paired the full and estate_only rows of the all_rows cohort. The file predictors/paired_changes.csv contains the signed changes and split sizes. The relative change is 100 times (MAE of the reduced model divided by MAE of the full model minus 1). R² loss is full R² minus reduced R². Each summary averages three paired changes. The file [prediction_validation.csv](prediction_validation.csv) provides the absolute scores for these 42 fits. See the [data dictionary](data_dictionary.md) for units, populations and limits on interpretation. Individual predictions for the historical predictor test datasets are excluded. The generated candidate predictions are in the candidate CSVs.

The file predictors/attribution_runs.csv gives sums of per-descriptor mean absolute SHAP values in the two groups for each run. For each property and each of the two seeds, we checked 32 by 99 recorded attributions against the descriptor summary. Pool the two group sums over runs before dividing the 29-descriptor sum by the total over 99 descriptors. The two observed shares define a range, not a confidence interval. Mean MAE changes in Fig. 20 come from the separate three-split study.

Run python verify.py to check the tables, directions of change, pooled shares and package files. Run python draw_figures.py 16 17 18 19 20 to rebuild the additional panels. Recreating the original training, raw predictions, molecule-level parsing and attribution arrays is outside this aggregate archive.

## Search comparisons and the two extended runs (S19–S23)

The 960 rows in benchmark/counts.csv represent 12 policies, 40 seed indices and two tasks. In Table 11 prediction attempts include initial and later attempts, with the full number of pooled attempts as the denominator. Figure 21 uses one observation per run. The half violins use Gaussian kernel density estimates (bandwidth factor 0.33), restricted to the observed range. The median and dots use the observations directly.

The member_counts.csv file expands the size summaries for the seven policies in Table 12 into frequencies aggregated over runs within each task. Count groups within each run before summing. At each threshold k in Fig. 22, divide the number of records in groups of at least k members by the total records for that task and policy. Six was chosen descriptively as one greater than the largest group in the HTVS runs. In Fig. 23 the positive direction is full policy minus comparator. All absolute differences are preserved in record_changes.csv. The seed order is fixed across both panels.

Each long-run trajectory consists of 100 rounds of 10,000 returns. The file long_runs/block_counts.csv uses non-overlapping 25-round intervals. The date of first observation of a retained scaffold is the first appearance of any member. The left panel of Fig. 24 counts unlisted scaffolds per 1,000 newly encountered distinct molecules. The right panel divides the number of newly encountered scaffolds ultimately retained by all newly encountered cyclic scaffolds in each interval and multiplies by 1,000. Joint observation in Fig. 25 follows from inclusion and exclusion within each frequency class.

## Electronic quantities and the composition of the archive (S24–S26)

The pair_values.csv file contains molecule-level quantities for the six case pairs only. The 12 rows were joined on pair number and task across the orbital and NICS summaries. Surface potentials are in kcal per mole. The optimisation and frequency checks are taken from the recorded outputs. Table 15 uses values rounded to two decimals. The differences in Table 6 use the underlying numbers at source precision.

The 1,551-molecule archive is separate. Recurring scaffolds use the same definitions as in Supplementary Tables 4 and 7. In size_bands.csv the size is measured before matching. All curves in Fig. 27a follow decreasing original family size with ties kept in the order of family_profiles.csv. For Fig. 28 we linked the 1,551 unique molecules by log digest, classified molecules by ring count and occurrence of the scaffold in that archive, and used NumPy linear quantiles at percentiles 5 through 95. The three populations are disjoint. Percentiles describe molecule distributions, with no family weighting. The class summaries cover all four descriptors. For Fig. 5e, main_figures/fig5e_orbitals.csv also provides the two anonymous orbital coordinates per observation.

Run `python verify.py` to check the 53 supplementary entries. Run `python draw_figures.py` to redraw Figs. 1–31 and copy the supplied Fig. 32 images.

## File integrity and boundaries

input_checksums.csv lists fingerprints of the upstream source files, including external archives and runs that are not redistributed. MANIFEST.sha256 checks the files included here. Verification and plotting use only the data supplied here. The archive provides aggregate data, coded candidate records, run summaries and the 12 case-pair records. The candidate tables include SMILES. The archive excludes raw calculation logs and model weights.

## Checks for the main text and Figs. 3–5

Run python verify_selection.py in the extracted directory. This check uses only the Python standard library. The existing verify.py also runs these checks. The archive contains coded candidate records and aggregate counts. It excludes complete calculation logs, prompts and provider credentials.

### Planning records for the matched experiments

benchmark/decision_rounds.csv contains one accepted plan for each transition of the 11 iterative policies. Round numbers 2–4 identify the round about to start. The first round was shared. Each of 80 runs per policy required three plans. HTVS did not plan a subsequent round. The identifiers arm, task and seed_index match benchmark/workload.csv.

A turn is a model response recorded in the accepted decision transcript. One response can contain multiple tool calls. A submitted plan that failed validation counted as a repair. A revised plan belonged to the same decision. The protocol permitted up to four repairs and 12 responses per decision. Failed transport attempts before a response do not count as turns. The client allowed up to eight transport attempts per turn. A failed decision could be resumed. We counted only the transcript associated with the saved plan. No plan in this audit used a substitute policy. A deterministic decision has no model turns. Across six policies that called the model, 1,440 accepted plans involved 3,535 responses and 28 rejected plan submissions. The full policy used 579 responses for 240 plans and required no repairs.

With fixed parent selection, the first 12 parents were chosen by task score, taking distinct scaffolds first and filling any vacancies in score order. The next 12 were chosen successively by their minimum Morgan fingerprint distance to those already chosen. The fixed allocation rule used the cumulative number of hits credited to each generator plus one, divided by its requests plus two. Requests were split in proportion to these two scores within the allowed limits. Fixed rules could therefore respond to feedback.

### One representative per task and scaffold

long_runs/representative_candidates.csv contains the 173 H and 127 T qualifying records on the 56 shared cyclic scaffolds. The two final lists match the fingerprints in long_runs/shared_summary.json. The two searches used seed index 0 and one million returns each. The smaller pilot runs are excluded. Candidate identifiers are the first 16 hexadecimal characters of the SHA-256 digest of the canonical isomeric SMILES in UTF-8. The strings and all archived individual predictions are now in qualified_candidates.csv and qualified_prediction_details.jsonl. Across the 300 records, equal structures have the same identifier in either task.

A standardised margin is the predicted value minus the task threshold, divided by the interquartile range stored for that property and task. In H, the scales for density and detonation velocity were 0.141 g cm⁻³ and 1,017.5 m s⁻¹. In T, the scales for density and decomposition temperature were 0.145 g cm⁻³ and 98.15 °C. The ranking score is the smaller of the two margins. The largest score wins. The next sort key, the largest standardised shortfall, is zero for all qualifying records. For equal scores the lexicographically first candidate identifier wins. The retained column records the actual endpoint selection. The density offset subtracts the lowest archived prediction for the same scaffold across both tasks. Subtracting T from H thus gives the original difference at the archived resolution of 0.01 g cm⁻³.

long_runs/representative_pairs.csv gives counts, numbers tied for first place, selected identifiers and all pairwise comparisons. H and T tied-at-top columns include the winner. The top score was shared on 5 scaffolds in H and 8 in T, with 3 in common. The 383 possible comparisons reuse molecules. They test sensitivity to representative selection within the two observed candidate sets.

The scaffold size rank is independent of the count rank in Fig. 4g. Count ranks in shared_counts.csv use decreasing combined counts, then decreasing H counts. Equal H and T counts within a tied block are interchangeable for the plot. For Fig. 5 we used increasing scaffold heavy-atom count, ring count and canonical scaffold string. The column scaffold_string_rank preserves the original lexicographic order. The strings can now be checked in the candidate tables. The ranks 1, 11, 21, 31, 41 and 56 map to pairs 1–6. quantum/six_pair_link.csv connects their 12 final candidate identifiers with the archived calculation logs and frontier orbital energies. The T2 and T6 rows use the corrected optimisation outputs for the original candidates. All 12 final calculations had zero imaginary frequencies.

### How often did the database contain a contrast as large as that in pair 4?

The 1,551-molecule database was analysed separately from the six examples. Each row of quantum/pair4_by_scaffold.csv refers to the same scaffold as the corresponding row of quantum/family_profiles.csv. The first count covers all distinct unordered pairs within that scaffold. The next count includes pairs with an absolute gap difference no greater than that of pair 4. The last count applies the additional requirement that the absolute midpoint difference be at least that of pair 4. We used the original energies in hartree before conversion and rounding. The cutoffs were 0.00288 hartree for the gap and 0.08699 hartree for the midpoint. Pair 4 was chosen for display after calculation. These descriptive cutoffs were not selection criteria for the six cases.

Among 14,208 pairs on 224 recurring scaffolds, 1,639 pairs on 104 scaffolds met the gap criterion. Seven pairs on four scaffolds met both criteria. One scaffold contributed 1,006 of the 1,639 pairs. These are overlapping pairs, so we report both pair counts and scaffold counts. The means in Fig. 5f–h use equal scaffold weights within scaffolds and equal weights for scaffold pairs between scaffolds. The counts above use no matching or weighting. The verification script checks the six case links and the sums of the released scaffold counts. Recomputing those counts from individual log files or repeating molecular generation requires the upstream data.

## Main figure data and precision

The [main figure index](main_figures/index.csv) covers every main panel. Task H denotes high energy density and T denotes heat resistance. Figure 1 illustrates the workflow. Figures 2 and 3 use 40 matched random seeds for both tasks. See the resampling details above for the pointwise and simultaneous intervals.

Figure 4 summarises two single trajectories. The H search made 1,289,985 requests and T made 1,198,660. Each returned 1,000,000 proposals. One T record did not parse. These one-off trajectories do not supply replicate-level uncertainty. Panels 4e,f compare archive predictions with measurements of crystal density and reported calculations of velocity. Supplementary Fig. 32a,b summarises the scaffold sets and retention among the 33,101 scaffolds encountered in both searches.

The two files added for Fig. 5e and 5g preserve the chart values from the Figure 5 source presentation identified in input_checksums.csv by SHA-256 starting with 81a587e9945b. The scatter data contain only the population and two energies, sorted within population. All 1,551 pairs of coordinates agree with the linked archive to within 1e-10 eV. For this historical set, the release omits molecular identities, scaffold strings and mappings between individual points and families. Figure 5a and 5b show spatial information. Supplementary Figs. 29 and 30 include the rendered maps. The released extrema and ring averages alone cannot regenerate the underlying spatial fields.

For Fig. 5g, the four series report cumulative percentages on a grid from 0 to 5.10 eV at intervals of 0.01 eV. Average within each scaffold or scaffold pair before giving each eligible scaffold or scaffold pair equal weight. For the redraw, show the original range up to 3 eV and use the full means in quantum/comparisons.csv. For each pair, take the orbital differences first. If dH and dL denote the differences in HOMO and LUMO energy, use abs(dL − dH) for the gap difference and abs((dL + dH) / 2) for the midpoint difference. An independent calculation from the linked archive reproduced all 2,044 cumulative percentages to within 1e-8 percentage points, including the zero bin. Computing gaps or midpoints before subtracting can change exact ties at zero because of floating-point rounding. The release preserves the original chart values.

For Fig. 5f and 5h, bootstrap intervals use the archived scaffold-level arrays and 10,000 draws with seed 20261216. A tie in either orbital counts in the denominator only. The anonymised arrays support the interval analyses without disclosing individual structures.


## Supplementary Figs. 29–31

The [map index](quantum/ppt_maps/media_index.csv) lists the 24 images and two colour keys from slides 6 and 7 of the Fig. 5 presentation. The drawing script places the original images in pair order, using the dimensions and labels in [layout.json](quantum/ppt_maps/layout.json). The verification script checks each label against [the recorded values](quantum/pair_values.csv). It does not recompute spatial fields.

For [the structure key](quantum/six_pair_structures.csv), each task and candidate identifier selects one row in final_candidates.csv. Pair numbers and size ranks follow quantum/six_pair_link.csv. Both members of a pair have the same cyclic Murcko scaffold. RDKit 2026.09.2 placed each member on the same two-dimensional scaffold template with a common bond length within each pair. Shading marks the scaffold bonds. These drawings show connectivity. The separately archived XYZ files contain the optimized three-dimensional geometries.

### Optimized coordinates of the six pairs

The [XYZ index](quantum/xyz_index.csv) joins Supplementary Fig. 31 and Supplementary Table 15 by pair and task. We extracted the real-atom lines from the archived Gaussian inputs for the NICS calculations. The input preparation script took the optimized coordinates from the checkpoint files and converted them from bohr to ångströms. We preserved the atom order and all nine decimal places, including hydrogens, and omitted every Bq probe. T2 and T6 use the corrected checkpoints.

For each structure, we matched the calculation log digest to quantum/six_pair_link.csv and the input digest to the NICS manifest. We checked atom identities and positions against the archived figure coordinates and elemental counts against the selected SMILES. The archived maximum difference between interatomic distances in the checkpoint and the final optimization log is reported in ångströms. These files describe the same 12 geometries used for the calculations. We performed no new optimization.

## Applicability and interval coverage (Supplementary Table 17)

For each task, [part a](predictors/applicability_counts.csv) counts the two properties used in screening. Both tasks use density. H uses detonation velocity and T uses decomposition temperature. The qualifying counts include the selected representatives. The domain label compares the mean distance to the five nearest training records in scaled descriptor space with the 95th and 99th percentiles of the corresponding training means, with each training record excluded from its own neighbour list. The tabulation uses archived labels. The separate reporting flags do not define qualification.

[Part b](predictors/interval_coverage.csv) concerns the fitted prediction models used for screening. It is separate from the 42 refits in prediction_validation.csv. For each property, the archived 20% test split (seed 66) was divided into calibration and validation subsets using seed 20260827. For n calibration records, the half-width is the absolute calibration error at ascending rank ceil(0.90 × (n + 1)), using one-based ranks. A validation observation is covered when its absolute prediction error is at most the half-width. The released aggregate counts allow verification of the reported coverage fractions. Individual historical residuals and fitting data are excluded. The calibration metadata and residual table are identified in input_checksums.csv.

The checks recompute the counts in part a, check the interval widths against the archived candidate tables, recalculate coverage from validation counts and compare both panels with the displayed values. The interval coverage estimates refer only to historical validation data.
