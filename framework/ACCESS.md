# Verifying the study

The [public data release](https://github.com/123Panlinhu/EMDagent/tree/4a44106b3e513c86cfe129480a0d8597ea660130) supports the statistical checks below. The workflow example runs without the study modifier. The same modifier and fragment library were used across all 12 study policies. Their source and complete rules remain under institutional intellectual property protection.

## During peer review

Editors and reviewers may request confidential access through the handling editor. Identify the manuscript, figure or comparison to check, and whether code inspection, a run or both are needed. The authors will arrange access under confidentiality through the journal. A packaged run alone does not provide source inspection.

## After publication

Contact the corresponding authors, Siwei Song (ssw_sv@nwpu.edu.cn) and Qinghua Zhang (qinghuazhang@nwpu.edu.cn). Include the institutional affiliation, research question, material or verification task, intended users and intended outputs. Requests are reviewed individually. Controlled access is subject to institutional approval and an academic collaboration agreement. Terms for third-party models and services apply separately.

## What the archive covers

| Question | Evidence available without private code |
| --- | --- |
| Were the tasks and budgets matched? | 12 policies × 2 tasks × 40 seed indices in `benchmark/counts.csv`. |
| Did the iterative policies submit the expected number of plans? | 2,640 round summaries across 11 iterative policies, with counts of parents, requests, model turns and repairs. |
| Do the record totals agree with the predictions? | 2,998 qualifying records from the 80 full-policy runs and 4,246 qualifying records from the two extended searches. The benchmark file covers the full policy only. |
| Can the results be recalculated? | The archive recomputes 12 analysis tables and rebuilds 15 benchmark and seven extended-search tables from supplied records. Some upstream inputs are summaries. |
| Can every original image be regenerated? | Fig. 1 is a schematic. Statistical redraws cover Figs. 2–4 and 5c–h. Some panels reuse supplied coordinates or maps. The supplementary script redraws or assembles Figs. 1–31 and copies both source images for Fig. 32. |

Reported counts are computational screening results. The public data exclude full conversations, upstream training data and raw calculation grids. Reanalysis does not retrain the models or rerun the original molecular searches.
