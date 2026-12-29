# EMDagent | Workflow, source data and analysis code

**An AI agent increases candidate yield and scaffold coverage in energetic molecule design**

This repository contains the public EMDagent 2.6.16.post1 workflow, the study results and the scripts used to analyse them. The two searches used predicted properties for screening. The literature comparison distinguishes measured properties, published calculations and values with unverified provenance.

[Main figures](main_figures/index.csv) · [Supplementary figures and tables](source_index.csv) · [Analysis methods](ANALYSIS.md) · [Data dictionary](data_dictionary.md)

## Choose a starting point

| Goal | Download or open | Environment |
| --- | --- | --- |
| Run the example offline | [Workflow source](framework/) or [small source ZIP](https://github.com/123Panlinhu/EMDagent/releases/download/workflow-v2.6.16.post1/EMDagent-workflow-2.6.16.post1-source.zip) | Python 3.11 |
| Run with STMG | [Workflow with weights](https://github.com/123Panlinhu/EMDagent/releases/download/workflow-v2.6.16.post1/EMDagent-workflow-2.6.16.post1-with-STMG.zip) or [weights only](https://github.com/123Panlinhu/EMDagent/releases/download/workflow-v2.6.16.post1/stmg.npz) | Python 3.11 |
| Check the paper's results | [Frozen data and analysis ZIP](https://github.com/123Panlinhu/EMDagent/archive/4a44106b3e513c86cfe129480a0d8597ea660130.zip) or [run the checks below](#run-the-checks) | Python 3.13 |

### Run the public example

Use a fresh Python 3.11 environment. In a repository checkout, first run `cd framework`. For either workflow ZIP, open the extracted `EMDagent-workflow` directory. Then run

```sh
python -m pip install -r requirements.txt
python -m emdagent
```

The default run uses scripted planning, a small sample deck and an RDKit example modifier. It executes four rounds of tool calls, plan validation, screening and feedback without an API key. The example uses a different screen and modifier from the paper. To use STMG or a live planner, follow the [workflow guide](framework/README.md). The [software release](https://github.com/123Panlinhu/EMDagent/releases/tag/workflow-v2.6.16.post1) includes the model weights and file checksums.

The remaining sections describe the study data and analysis. Use a separate environment for those scripts. To run `framework/verify_archive.py`, pass the extracted **frozen** data directory at commit [`4a44106`](https://github.com/123Panlinhu/EMDagent/tree/4a44106b3e513c86cfe129480a0d8597ea660130). That check expects the original data manifest.

## Trace a result

| Result | Inputs and calculations | View the result |
| --- | --- | --- |
| Fig. 1. Search design | [Decision rounds](benchmark/decision_rounds.csv) and [request counts](benchmark/counts.csv) | Schematic in the paper |
| Fig. 2. Yield, breadth and depth | [960 runs](analysis/run_statistics.csv), [paired changes](analysis/paired_changes.csv), [matched wins](analysis/matched_wins.csv) and [77 threshold comparisons](analysis/thresholds_77.csv) | [Fig. 2a–h](main_figures/Fig2.pdf) |
| Fig. 3. Parent selection and allocation | [Conditional changes](analysis/decisions.csv), [per-seed effects](analysis/seed_effects.csv), [means and intervals](analysis/effect_summary.csv) and [policy means](analysis/policy_means.csv) | [Fig. 3a–j](main_figures/Fig3.pdf) |
| Fig. 4. Two extended searches | [Eight 25-round intervals](analysis/long_blocks.csv), [literature sources](supplement/five_sources.csv), [shared counts](long_runs/shared_counts.csv) and [representative pairs](long_runs/representative_pairs.csv) | [Fig. 4a–h](main_figures/Fig4.pdf) |
| Fig. 5. Electronic properties | [Six pairs](quantum/pair_values.csv), [orbital coordinates](main_figures/fig5e_orbitals.csv), [distributions](main_figures/fig5g_distributions.csv) and [scaffold comparisons](quantum/comparisons.csv) | [Fig. 5c–h](main_figures/Fig5.pdf) and [maps for a,b](quantum/ppt_maps/) |
| Supplementary Figs. 1–31 and Tables 1–17 | [Source index](source_index.csv) | [PDFs and tables](supplementary_outputs.zip) and [SVGs](supplementary_svg.zip) |
| Supplementary Fig. 32 and Tables 18–21 | [Tables and field definitions](supplement/README.md) and [C1130 family history](analysis/family_history.csv) | [Fig. 32a–d](supplement/FigS32a-d.png) and [Fig. 32e](supplement/FigS32e.png) |

The current indexes cover 39 main panels, 32 supplementary figures and 21 supplementary tables. Paths are relative to the repository root. A vertical bar separates files. The paths starting with `figures/` or `display_values/` in the supplementary index refer to entries in `supplementary_outputs.zip`. Supplementary Fig. 32 and Tables 18–21 are stored separately in [supplement/](supplement/).

### Two experiments and three counting rules

- In the benchmark, each of 12 policies ran with 40 matched seeds in H and T. The 80 EMDagent runs produced 2,998 qualifying records, counting a molecule once per run. Acyclic records each form a group in Fig. 2a,b. The scaffold analyses in Fig. 2c–h exclude them.
- In Fig. 2h, each point counts the mean number of cyclic scaffolds per run with at least the indicated number of qualifying members. At three members, the means were 4.56 for EMDagent, 3.30 for fixed rules and 2.00 for HTVS. The plotted curves show three policies. The [full comparison](analysis/thresholds_77.csv) covers the 11 alternatives at seven thresholds.
- The extended searches in Fig. 4 yielded 4,246 qualifying records and 2,914 representatives. A retrospective review identified 20 records matching previously reported compounds. They map to 18 standard InChIKeys. The reference collection contains 13 of these identities. The other five were absent from the reference collection and the archived datasets examined. See the [identity grouping](supplement/table19c.csv), [comparison with reported values](supplement/table19d.csv) and [scope of the checks](supplement/README.md).

## Candidate data and prediction summaries

| File | What it contains |
| --- | --- |
| [Fig. 2a qualified records](benchmark/fig2a_qualified_records.csv) | All 2,998 full-arm records: task, seed, canonical SMILES, predicted density, detonation velocity and (for T) decomposition temperature, their 90% bounds and applicability labels, plus scaffold and screening descriptors. |
| [Fig. 2a prediction details](benchmark/fig2a_prediction_details.jsonl) | Matching per-record prediction, uncertainty, applicability, threshold and qualification objects. Proposal and agent decision logs are omitted. |
| [Fig. 2a source checksums](benchmark/fig2a_source_checksums.csv) | One row per run with its source archive and summary SHA-256 hashes and checked record/group totals. |
| [Qualified candidates](qualified_candidates.csv) | 4,246 molecules with canonical SMILES, predicted properties, 90% prediction intervals and selection status. Filter on `retained = 1` for the final subset. |
| [Final candidates](final_candidates.csv) | The same columns for 2,914 representatives, comprising 1,775 in H and 1,139 in T. |
| [Complete prediction records](qualified_prediction_details.jsonl) | Original archived prediction objects, applicability information and screening margins for all 4,246 candidates. |
| [Property distributions](property_distributions.csv) | Counts, means, sample standard deviations and percentiles by task and selection stage. H has no archived decomposition temperatures. |
| [Prediction validation](prediction_validation.csv) | Test scores for seven properties, three splits and two model configurations in the separate predictor study. |

Read the [data dictionary](data_dictionary.md) for units, missing values and the two experiment definitions. These are computational predictions, not measured properties.

## Run the checks

Run from the repository root with Python 3.13. The [reference packages](requirements.txt) are NumPy 2.3.5, Matplotlib 3.10.6 and fontTools 4.60.1. A [Conda environment](environment.yml) is also available. The checks run offline after setup.

```sh
python -m pip install -r requirements.txt
python verify.py
python benchmark/verify_fig2a.py
python reproduce.py
```

- [verify.py](verify.py) checks the manifest, indexes, study counts, prediction records and scaffold analyses. It runs [paper_analysis.py](paper_analysis.py) to compare the 12 current [analysis tables](analysis/) with calculations from the archived records. Run with assertions enabled.
- [verify_fig2a.py](benchmark/verify_fig2a.py) compares all 2,998 full-policy benchmark rows with their prediction records and reconciles the 80 run totals.
- [reproduce.py](reproduce.py) rebuilds the original 15 benchmark and seven extended-search tables in a temporary directory and compares them with the supplied tables.
- Use `python paper_analysis.py --output redrawn/tables` to write separate copies of the 12 additional tables. The default command checks the existing files in place without rewriting them.
- For the optional identity audit, install RDKit 2026.09.2 and NumPy in a separate Python 3.13 environment, then run `python check_identities.py`. It computes standard keys from the archived structures. The seven collection membership checks use supplied evidence because the underlying reference and model datasets are outside this release.

## View or redraw figures

```sh
python draw_main.py
python draw_figures.py
```

The PDFs for Figs. 2–4 in [main_figures/](main_figures/) preserve the manuscript artwork. The first command uses the analysis tables to render statistical panels for Figs. 2–4 and 5c–h as PDF and PNG files in `redrawn/main/`. The redraws use the same panel definitions with simplified layouts. In Fig. 4e,f the redraw shows the numerical comparisons. The archived PDF includes the molecular drawings.

The second command redraws Supplementary Figs. 1–31 in PDF, SVG and PNG and copies both original image files for Supplementary Fig. 32 to `redrawn/`. To select specific figures, use `python draw_figures.py 8 15 32`. Repeating a command replaces earlier output files with the same names.

## Follow the six pairs

In Supplementary Figs. 29–31, H appears above T for each pair. Find the label in the [structure key](quantum/six_pair_structures.csv), then look up its candidate code in [the selected records](final_candidates.csv). The same pair number and task identify the [calculated quantities](quantum/pair_values.csv) in Supplementary Table 15.

The [XYZ index](quantum/xyz_index.csv) links all 12 labels to the [optimized geometries](quantum/xyz/) used for the NICS calculations. Each file contains one molecule with explicit hydrogens. Coordinates are in ångströms. The files exclude magnetic shielding probes.

Run `python draw_figures.py 29 30 31` to assemble the three figures. The script uses the original [map images and colour keys](quantum/ppt_maps/) for Figs. 29 and 30 and the [archived vector drawings](quantum/structures/) for Fig. 31. It needs no chemistry software. To recreate the individual vector drawings from the archived SMILES, run `python quantum/prepare_structures.py` in a separate environment with RDKit 2026.09.2. This optional step writes to `redrawn/quantum/`.

## Data availability

The repository includes 960 matched runs across 12 policies, 40 seed indices and two tasks, together with counts for 2,640 accepted plans. The two extended searches each returned one million proposals over 100 rounds. The [retention table](long_runs/retention.csv) distinguishes requests, returns and unique molecules.

The release contains SMILES and archived per-molecule predictions for all 2,998 qualified records behind Fig. 2a. It also contains the separate Fig. 4 data: 4,246 qualifying records and their 2,914 selected representatives. Of the Fig. 4 qualifying candidates, 300 belong to 56 scaffolds retained by both tasks. These include 112 selected representatives. The six case pairs are separate from the historical collection of 1,551 molecules. Only anonymous orbital coordinates and summary statistics are supplied for the historical collection. Full search archives, spatial fields, raw quantum chemistry logs and the training datasets are excluded. See [analysis notes](ANALYSIS.md), [the data dictionary](data_dictionary.md) and [upstream checksums](input_checksums.csv) for definitions and provenance.

## Code availability

The [public workflow](framework/) includes the planner, tool interfaces, protocol checks, a fixed decision policy, the [MIT-licensed example modifier](framework/emdagent/modifiers.py) and STMG inference code. See the [model card](framework/MODEL.md) and [licensing and attribution](framework/NOTICE.md). The [release](https://github.com/123Panlinhu/EMDagent/releases/tag/workflow-v2.6.16.post1) provides the STMG inference weights.

All 12 policies in the study used the same proprietary modification engine and rule library. The institution retains the intellectual property rights to these components. Editors and reviewers can request confidential access through the handling editor. After publication, researchers may request controlled access from the corresponding authors under an academic collaboration agreement, subject to institutional approval. See [access arrangements](framework/ACCESS.md).

The archived data support statistical reanalysis. Repeating the original searches would also require the study modifier, property predictors, starting inputs and external services. The [Fig. 2a export script](benchmark/export_fig2a_records.py) documents how the molecular table was extracted with a separate frozen evaluator. The evaluator and its reference files are excluded. The optional [upstream aggregation script](quantum/summarise.py) needs two additional inputs described in its header. The checks and redraws above run without them. They do not retrain models or rerun quantum chemical calculations.

## Software note

The original statistical redraws used the scientific visualisation guidance from Kassis, T., Agarwal, V., He, Y., Patel, D. & Brueckner, A. M. (2026). [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065).
