# STMG inference companion

STMG is the independent generator in the EMDagent study. The CPU adapter reads the model parameters and aggregate inference settings. It does not receive the selected parent structures or use a rule engine.

| Item | Reference |
| --- | --- |
| Model file | `weights/stmg.npz` |
| SHA-256 | `167ebab22bf72b2a0f5ca3809e61e2f548015436e385de28a0b4b07e60887783` |
| Parameters | 696 float32 arrays containing 16,272,087 values |
| Model settings | [spec.json](emdagent/stmg/spec.json) |
| Runtime used for the CPU check | CPython 3.11, PyTorch 2.7.1+cpu, NumPy 2.4.6, RDKit 2025.09.2 |
| Architecture | [DeFoG inference modules](emdagent/stmg/) with the [upstream licence](emdagent/stmg/LICENSE) |

## Provenance and validation

The inference file was exported from the path-redacted review checkpoint at epoch 44, step 2,025. All 696 neural network arrays were compared element by element with the review checkpoint. The archive is loaded with pickling disabled and a strict state-dictionary check. The model settings specify the architecture, vocabulary and aggregate sampling distributions. Neither file contains the training records, optimiser state, review application or private modifier.

The new archive and the original training checkpoint have different file formats and digests. [The published checkpoint index](https://github.com/123Panlinhu/EMDagent/blob/4a44106b3e513c86cfe129480a0d8597ea660130/transfer/checkpoints.csv) identifies the training checkpoint. The digest above applies only to the inference export.

In a CPU comparison using the same exported parameters, the original sampling routines and the public inference loop agreed on all nine test draws across seeds 12, 42 and 77. This small check does not establish identical results across platforms, batch sizes or library versions. The driver counts invalid draws as used requests. A fixed seed does not make an external language model deterministic.

## Scope

Use this file to exercise the independent generator in the workflow example. It contains no property predictors or training pipeline. Generated structures can be invalid. The demonstration score is a software test and provides no evidence of measured properties, feasibility or safety. See [terms](NOTICE.md).
