# EMDagent | Public workflow

This companion to EMDagent 2.6.16.post1 demonstrates how a planner uses screening feedback to select parents and divide a fixed request budget. It includes the LangGraph decision loop, tool schemas, evidence checks, the fixed-rule baseline and a replaceable RDKit modifier.

**To check the paper's numbers**, use the [frozen data and analysis release](https://github.com/123Panlinhu/EMDagent/tree/4a44106b3e513c86cfe129480a0d8597ea660130). **To exercise the workflow**, run the example below. Its chemistry and screen differ from the study. Its outputs are demonstration results.

## Quick start

Use Python 3.11 in a clean environment. Run these commands from the directory containing this README. The first run after installation needs no network, API key, GPU or model file.

```sh
python -m pip install -r requirements.txt
python -m emdagent
python -m unittest discover -s tests -v
```

The default run uses scripted tool calls, a small independent sample deck and an example screen based on molecular weight and element counts. The application executes the actual planning graph, validates the plan and recomputes the screen and feedback every round. The scripted provider does not invoke a language model.

For the default seed in the reference environment, the four rounds made 64 requests, returned 64 proposals and produced 62 distinct molecules. Of these, 41 passed the example screen. Inspect `runs/example.json` for parent IDs, tool calls, accepted plans, source counts, duplicates, shortfalls and screening results. Choose a new `--output` path on repeat runs. The optional model test is skipped if its dependencies or weights are missing.

## Run with STMG or a live planner

Download the companion weight file `stmg.npz` and put it in `weights/` if it is not already there. The [model card](MODEL.md) gives the digest and scope. CPU sampling is slower than the small deck.

```sh
python -m pip install -r requirements-stmg.txt
python -m emdagent --stmg weights/stmg.npz --budget 4 --output runs/stmg.json
```

For live planning, set `DEEPSEEK_API_KEY` in the process environment. The live option sends the demonstration menu, screening feedback and tool results to DeepSeek. Calls may incur charges. The configured model name can be changed with `--model`. Omit `--stmg weights/stmg.npz` to use the small deck.

```sh
python -m emdagent --planner deepseek --stmg weights/stmg.npz --budget 4 --output runs/live.json
```

A live run uses at most 12 model turns for each new decision. The first round uses no model calls. Missing credentials or a rejected final plan stop the run. The program never substitutes scripted answers for a failed live request. Treat output files as research records and review their contents before sharing.

## What runs in each round

1. The first round uses 24 initial parents and splits the budget between two sources. Only the modifier receives the selected parents. The independent source receives a count and a seed.
2. The executor canonicalises proposals, tracks invalid and repeated draws and merges overlapping proposals. Each new molecule is screened once. Sources share credit when they return the same new molecule.
3. Before each further round, the planner can inspect selected candidates and check scaffold diversity. A plan must reference available evidence, use 24 distinct parents, respect the two-per-scaffold cap and account for the round budget.
4. The executor validates the plan, returns errors for repair, and advances only on acceptance. The example leaves unfilled modifier requests unused, as in the benchmark. The study's extended searches used a different top-up protocol.

The `--policy` choices are `full`, `deterministic`, `parent_only`, `allocation_only` and `single_pass`. The last mode pools all round budgets before screening. The fixed-rule policy selects 12 parents by score with scaffold priority and another 12 by fingerprint diversity. Its allocation uses smoothed hit rates. The fixed-rule **policy** is separate from the study's proprietary **modifier**. The archive covers all 12 policies. The public driver implements five demonstration modes.

## Replace the modifier

Implement [ParentModifier](emdagent/modifiers.py) and pass an instance to [run](emdagent/workflow.py). The method receives ordered, distinct parent SMILES, a nonnegative integer budget and a keyword-only seed. Return a list of at most that many distinct, connected, edited SMILES. A short list is valid. The adapter rejects invalid or duplicate results, unchanged parents and excess rows. It returns an empty list without calling the plugin for zero requests.

```python
from emdagent.demo import SampleDeck, ScriptedPlanner
from emdagent.modifiers import ExampleModifier
from emdagent.workflow import run

report = run(modifier=ExampleModifier(), independent=SampleDeck(),
             post_chat=ScriptedPlanner(), policy="full", rounds=4, budget=16, seed=42)
print(report["requested"], report["unique"], report["passes"])
```

The [example](emdagent/modifiers.py) adds one carbon atom to eligible sites on simple carbon/oxygen chains. It contains no study reaction table. For a different planner, pass a callable accepting `messages`, `tools` and `tool_choice` with the response format in [client.py](emdagent/client.py).

## Check the archived results

Download and extract the [matching source-data archive](https://github.com/123Panlinhu/EMDagent/archive/4a44106b3e513c86cfe129480a0d8597ea660130.zip). Point this check at the directory containing its `MANIFEST.sha256`. The checker uses only the standard library and validates the pinned manifest before reading data.

```sh
python verify_archive.py /path/to/extracted-data
```

For the full statistical checks and plots, switch to the extracted data directory and use its separate Python 3.13 environment. Keep the archive's own requirements separate from the workflow environment.

```sh
python -m pip install -r requirements.txt
python verify.py
python benchmark/verify_fig2a.py
python reproduce.py
python draw_main.py
python draw_figures.py
```

See [verification and access](ACCESS.md) and [licensing and attribution](NOTICE.md). The original study requires its proprietary modifier, property predictors, starting inputs and provider access. The example does not reproduce individual study trajectories or numerical yields.
