# Reading Supplementary Fig. 32 and Tables 18–21

[Source index](../source_index.csv) · [Main figure index](../main_figures/index.csv) · [Analysis code](../paper_analysis.py)

## Literature matches

Use `candidate_code` to link a row to [qualified_candidates.csv](../qualified_candidates.csv). In [five_sources.csv](five_sources.csv) and [five_membership.csv](five_membership.csv) this column is called `code`. The comparison was retrospective and did not aim to locate every published molecule. For the reference IDs in Table 19d, use Table 18b and its SI reference numbers. Reference entry 155 covers three records. The two additional reference entries 26 and 413 correspond to SI references 26 and 27, respectively.

| Item | Contents |
| --- | --- |
| Fig. 32a,b | The [overlap panels](FigS32a-d.png) use [retention counts](../long_runs/retention.csv) and [shared scaffold counts](../long_runs/shared_summary.json). The denominators differ between the qualifying sets and the 33,101 scaffolds encountered in both searches. |
| Fig. 32c,d | Five literature matches outside the reference collection, then the [C1130 scaffold by round](../analysis/family_history.csv). Each qualifying member contributes once at first appearance. |
| Fig. 32e | The [20 structures](FigS32e.png) follow [Table 19d](table19d.csv) in row order, from left to right. |
| Table 18a–d | [Overlap](table18a.csv), [11 exact reference matches](table18b.csv), [selected experimental evidence](table18c.csv) and [other family members by interval](table18d.csv). A citation in the original reference collection alone does not establish synthesis. |
| Table 18e–g | [Thermal observations](table18e.csv), [parent and training membership](table18f.csv) and [density evidence](table18g.csv). In part f an empty parent field indicates no match in either initial parent set. |
| Table 19a,b | [Five reported compounds](table19a.csv) and [their properties](table19b.csv). The [source notes](five_sources.csv) distinguish structure and property references. Four structures match directly. C1089 matches after tautomer normalisation. |
| Table 19c | [Grouping of the 20 records](table19c.csv) and [seven archived dataset comparisons per outside match](five_membership.csv). |
| Table 19d | [Predictions and published values](table19d.csv) for all 20 records. Source numbers are reference collection entry IDs. `Ext.` points to the five outside matches. Use [bibliographic entries](literature_references.csv) for the SI reference numbers. |

### Why 20 records represent 18 identities

The search retained distinct canonical isomeric SMILES. For the additional identity check, C0051, C0527 and C1591 shared a single standard InChIKey. All other records had distinct keys within this set. Count unique values of `identity_anchor_among_20` in Table 19c to obtain 18. The anchor is a candidate code representing a group, not the key itself.

Eleven records matched the reference collection by exact canonical SMILES. Four additional records matched by standard key alone. Those 15 records account for 13 reference identities. The five remaining records represent five identities absent from the seven datasets examined. Pretraining exposure was not assessed. The [benchmark check](five_benchmark.csv) covers only qualifying records in the 80 EMDagent runs.

### Reading property values

Column names include units. Empty property cells indicate unavailable or unverified values. Slashes preserve multiple observations and tildes indicate approximate values. The three flag columns in Table 19d reproduce the SI annotations. In Table 19b the two density entries for C0250 follow the order in the SI. Use the source notes to identify the temperature and conditions of each value.

| Flag | Meaning |
| --- | --- |
| C | The reporting authors calculated the velocity. |
| R | The database lists the value, but the method or compound assignment could not be verified. |
| * | The density method could not be confirmed. |

A blank flag does not establish a direct measurement. No direct experimental velocity was verified for these records. The pressure column transcribes source values only. Temperature observations include distinct thermal events. Consult Table 18e and the source notes before comparing values. For C0250, Table 19b preserves both published density entries. Figure 4f and Table 19d use the crystal density with a documented temperature. The other value has no confirmed measurement temperature or method.

## Statistical checks

- Table 20 includes [multi-member shares](table20a.csv), [decision effects](table20b.csv) and [coverage at matched counts](table20c.csv). Part d describes the procedure. The [77 simultaneous contrasts](../analysis/thresholds_77.csv) and [paired comparisons](../analysis/paired_changes.csv) retain additional precision.
- Table 21 compares [counts under both identifiers](table21a.csv) and [alternative screening rules](table21b.csv). The two sensitivity checks independently start with the original qualifying records. One keeps the earliest record per standard key and task, resolving ties by candidate code. The other applies the lower ends of the archived marginal prediction intervals. The two marginal intervals do not form a joint confidence bound.
- [check_identities.py](../check_identities.py) recomputes the standard-key grouping and sensitivity counts from the public candidate files. [paper_analysis.py](../paper_analysis.py) checks row links, archived membership labels, the prediction columns, and the family and policy statistics. The literature assignments, original training splits and initial-parent memberships are supplied evidence. Neither script independently establishes these external facts.
