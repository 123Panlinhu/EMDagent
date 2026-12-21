# EMDagent | Source data and analysis code

**An AI agent increases candidate yield and scaffold coverage in energetic molecule design**

This repository accompanies the EMDagent 2.6.16.post1 study. It lets readers check the published statistics, trace each figure and table to its inputs, and redraw the statistical panels on a CPU. The study reports computational screening results. The counts do not establish experimental performance or safety.

[Main figure index](main_figures/index.csv) · [Supplementary index](source_index.csv) · [Analysis methods](ANALYSIS.md) · [Supplementary figures and tables](supplementary_outputs.zip)

## Candidate data and prediction summaries

| File | What it contains |
| --- | --- |
| [Qualified candidates](qualified_candidates.csv) | 4,246 molecules with canonical SMILES, predicted properties, 90% prediction intervals and selection status. Filter on `retained = 1` for the final subset. |
| [Final candidates](final_candidates.csv) | The same columns for 2,914 representatives, comprising 1,775 in H and 1,139 in T. |
| [Complete prediction records](qualified_prediction_details.jsonl) | Original archived prediction objects, applicability information and screening margins for all 4,246 candidates. |
| [Property distributions](property_distributions.csv) | Counts, means, sample standard deviations and percentiles by task and selection stage. H has no archived decomposition temperatures. |
| [Prediction validation](prediction_validation.csv) | Test scores for seven properties, three splits and two model configurations in the separate predictor study. |

Read the [data dictionary](data_dictionary.md) for units, missing values and links to Fig. 4. Both candidate tables provide SMILES and predictions for individual molecules.

## Find a result

| Manuscript item | Available material | View a redraw |
| --- | --- | --- |
| Fig. 1 | Workflow schematic. The [index](main_figures/index.csv) identifies the budget and decision records. | Schematic in the manuscript |
| Fig. 2 | [Matched runs](benchmark/counts.csv) and [paired differences](benchmark/paired.csv) | [Fig. 2a–h](main_figures/Fig2.pdf) |
| Fig. 3 | [Decision contrasts](benchmark/factorial.csv), [policy totals](benchmark/policy_totals.csv) and [plan counts](benchmark/decision_rounds.csv) | [Fig. 3a–j](main_figures/Fig3.pdf) |
| Fig. 4 | [Round totals](long_runs/by_round.csv), [candidate scores](long_runs/representative_candidates.csv) and [selected pairs](long_runs/representative_pairs.csv) | [Fig. 4a–h](main_figures/Fig4.pdf) |
| Fig. 5 | [Six pairs](quantum/pair_values.csv), [orbital coordinates](main_figures/fig5e_orbitals.csv), [distributions](main_figures/fig5g_distributions.csv) and [scaffold comparisons](quantum/comparisons.csv) | [Fig. 5c–h](main_figures/Fig5.pdf) |
| Supplementary Figs. 1–28 and Tables 1–16 | [Index of all 44 items](source_index.csv), including [transfer](transfer/) and [predictor](predictors/) analyses | [PDF, SVG and tabulated values](supplementary_outputs.zip) |

Paths in both indexes start at the repository root. A vertical bar separates multiple files. The `figures/` and `display_values/` paths are inside `supplementary_outputs.zip`. The verification script reads that archive directly. For calculations, use the source tables in the repository. The display tables preserve the rounded values in the supplement.

## Run the checks

Use a fresh Python 3.13 environment. The reference run used Python 3.13.9, NumPy 2.3.5 and Matplotlib 3.10.6. For Conda, use [environment.yml](environment.yml) and the [setup instructions](data_dictionary.md#verify-the-release). For pip, run the commands below from the repository root. After installation, the checks and plots run offline without a GPU, model files or API credentials.

```sh
python -m pip install -r requirements.txt
python verify.py
python reproduce.py
```

- `verify.py` checks the [file digests](MANIFEST.sha256), both indexes, study counts, selected records and four scaffold-level interval analyses. A successful run ends with `All checks passed.` Use normal Python mode with assertions enabled.
- `reproduce.py` uses a temporary directory to recompute 15 benchmark tables and seven long-run tables. It compares the outputs with the archived CSVs, leaving the originals unchanged.
- `python verify_selection.py` uses only the Python standard library. It checks all SMILES identifiers and predictions against the full archived records, recalculates the property distributions, and checks candidate selection, predictor splits, planning totals, case pairing and historical aggregate counts.

## Redraw the figures

```sh
python draw_main.py
python draw_figures.py
```

The first command writes four PDFs and four PNGs to `redrawn/main/`. The second writes 28 supplementary figures in PDF, SVG and PNG to `redrawn/`. To redraw selected supplementary panels, pass their figure numbers, for example `python draw_figures.py 8 15`. Repeating a drawing command replaces the earlier plots in its output directory.

The main redraws use the numerical sources and retain the panel labels. Layouts, colours and some visual encodings differ from the manuscript. Figure 3e displays the observations and medians. Figure 1 is schematic. Figure 5a,b shows spatial maps. Only the corresponding summary measurements are included for those maps.

## Data availability

The repository includes 960 matched runs across 12 policies, 40 seed indices and two tasks, together with counts for 2,640 accepted plans. The two extended searches each returned one million proposals over 100 rounds. The [retention table](long_runs/retention.csv) distinguishes requests, returns and unique molecules.

The release contains SMILES and archived per-molecule predictions for all 4,246 qualifying records and their 2,914 selected representatives. Of the qualifying candidates, 300 belong to 56 scaffolds retained by both tasks. These include 112 selected representatives. The six case pairs are separate from the historical collection of 1,551 molecules. Only anonymous orbital coordinates and summary statistics are supplied for the historical collection. Full search archives, spatial fields, raw quantum chemistry logs and the training datasets are excluded. See [analysis notes](ANALYSIS.md) for definitions and [upstream checksums](input_checksums.csv) for provenance.

## Code availability

The Python scripts in this repository analyse archived results and draw figures. The release excludes the search engine, private generation rules, model weights and external service credentials. It cannot regenerate molecules, retrain the models or repeat the quantum chemical calculations. The optional [upstream aggregation script](quantum/summarise.py) requires two additional input files described in its header. The published checks and redraws work without them.

For questions about additional material or access conditions, contact the corresponding authors listed in the manuscript. No independent licence for redistribution of upstream data or models is granted here.

## Software note

The new statistical redraws used the scientific visualisation guidance from Kassis, T., Agarwal, V., He, Y., Patel, D. & Brueckner, A. M. (2026). [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065).
