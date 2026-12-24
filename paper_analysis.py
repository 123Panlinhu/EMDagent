"""Recompute the revised main panels and Supplementary Tables 18–21 from archived results.

The default is a read-only comparison with analysis/*.csv. Use --output to
export the computed tables to another folder. This program runs no models.
"""
import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
TASKS = "HT"
SEEDS = range(40)
POLICIES = {
    "full": "EMDagent", "htvs": "HTVS", "deterministic": "Fixed rules",
    "allocation_only": "Allocation only", "parent_only": "Parent only",
    "no_source_feedback": "Feedback removed", "permuted_source_feedback": "Feedback swapped",
    "random_random": "Random", "exp3_ucb": "EXP3/UCB", "ts_ei": "TS/EI",
    "ts_llm_parent": "TS/LLM", "ucb1_diversity": "UCB1/diversity",
}
OTHERS = sorted(set(POLICIES) - {"full"})
BASELINES = ["htvs", "deterministic"]
METRICS = ["records", "groups", "breadth", "depth", "multi_pct", "capped_at_3"]
METRICS += [f"families_ge_{k}" for k in range(2, 9)]


def read(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def indexed(name):
    rows = read(f"benchmark/{name}.csv")
    data = {(r["arm"], r["task"], int(r["seed_index"])): r for r in rows}
    expected = {(p, t, i) for p in POLICIES for t in TASKS for i in SEEDS}
    check(len(rows) == len(expected) and set(data) == expected, name)
    return data


def measure_runs(tables):
    sizes = indexed("group_sizes")
    counts = indexed("counts")
    library = indexed("library_by_seed")
    families = {}
    runs = []
    for key, row in sorted(sizes.items()):
        arm, task, seed = key
        groups = list(map(int, row["sizes"].split()))
        n, g = sum(groups), len(groups)
        count = counts[key]
        check((n, g) == (int(count["qualified"]), int(count["grouped"])), key)
        capped = sum(min(3, k) for k in groups)
        for _ in range(int(library[key]["acyclic_records"])):
            groups.remove(1)
        families[key] = tuple(groups)
        check(groups and min(groups) > 0, key)
        large = [sum(x >= threshold for x in groups) for threshold in range(2, 9)]
        runs.append(dict(arm=arm, task=task, seed=seed, records=n, groups=g, breadth=len(groups),
                         depth=sum(groups)/len(groups), multi_pct=100*large[0]/len(groups),
                         capped_at_3=capped, **dict(zip(METRICS[6:], large))))
    tables["run_statistics"] = runs
    # Each policy has 40 paired seed indices and two tasks in H, T order.
    mat = {p: np.array([[r[m] for m in METRICS] for r in runs if r["arm"] == p],
                       dtype=float).reshape(2, 40, -1).transpose(1, 0, 2) for p in POLICIES}
    tables["policy_means"] = [
        dict(arm=arm, label=POLICIES[arm], task=t, runs=40*len(t),
             **dict(zip(METRICS, v[:, [TASKS.index(x) for x in t]].mean(axis=(0, 1)))))
        for arm, v in mat.items() for t in ("H", "T", "HT")]
    return mat, families


def rarefied(sizes, sample):
    # Exact expected number of cyclic scaffolds without replacement.
    n = sum(sizes)
    den = math.comb(n, sample)
    return sum(1 - math.comb(n - size, sample)/den for size in sizes)


def simultaneous(x, resamples=None):
    """Columns are one simultaneous family. Each sampled row keeps all comparisons paired."""
    center = x.mean(axis=0)
    se = x.std(axis=0, ddof=1) / math.sqrt(len(x))
    check(np.all(se > 0), "zero standard error")
    if resamples is None:
        # Figure 2h used 50,000 paired multinomial count vectors (review_counts.py).
        # This separate draw stream preserves the original contrast limits.
        weights = np.random.default_rng(20261223).multinomial(40, np.full(40, 1/40), size=50000)
        maxima = np.abs(weights @ ((x-center)/se) / 40).max(axis=1)
    else:
        maxima = []
        for chunk in np.array_split(resamples, 50):
            z = (x[chunk].mean(axis=1) - center) / se
            maxima.append(np.max(np.abs(z), axis=1))
        maxima = np.concatenate(maxima)
    q = np.quantile(maxima, 0.95)
    return [dict(mean_difference=m, lower95=m-q*s, upper95=m+q*s, critical_value=q)
            for m, s in zip(center, se)]


def benchmark(tables):
    mat, families = measure_runs(tables)
    idx = np.random.default_rng(20261216).integers(0, 40, size=(50000, 40))
    boot = np.random.default_rng(20261213).integers(0, 40, size=(10000, 40))
    full = mat["full"]
    tables["run_means_ci"] = []
    for p, v in mat.items():
        for j, task in enumerate(TASKS):
            for m in (0, 2, 3):
                x = v[:, j, m]
                lo, hi = np.quantile(x[boot].mean(1), [.025, .975])
                tables["run_means_ci"].append(dict(arm=p, task=task, metric=METRICS[m],
                                                  mean=x.mean(), lower95=lo, upper95=hi))
    paired, wins = [], []
    for t in ("H", "T", "HT"):
        cols = [TASKS.index(k) for k in t]
        changes, matched = [], []
        for p in OTHERS:
            delta = (full - mat[p])[:, cols, 2:4]
            changes.append(delta.mean(axis=1))
            b, d = delta[..., 0] > 0, delta[..., 1] > 1e-12
            wins.append(dict(task=t, comparator=p, runs=b.size, broader=b.sum(),
                             deeper=d.sum(), both=(b & d).sum()))
            expected = np.zeros(40)
            for task in t:
                for i in SEEDS:
                    a, z = families["full", task, i], families[p, task, i]
                    size = min(sum(a), sum(z))
                    expected[i] += (rarefied(a, size) - rarefied(z, size))/len(t)
            matched.append(expected)
        raw = simultaneous(np.column_stack(changes), idx)
        rare = simultaneous(np.column_stack(matched), idx)
        for j, p in enumerate(OTHERS):
            for metric, stats in zip(("breadth", "depth", "equal_count_breadth"),
                                     [raw[2*j], raw[2*j+1], rare[j]]):
                paired.append(dict(task=t, comparator=p, metric=metric, **stats))
    tables["paired_changes"] = paired
    tables["matched_wins"] = wins
    # The 77 thresholds-by-comparator contrasts are one family, separate from the 22 above.
    targets = [(k, p) for k in range(2, 9) for p in OTHERS]
    ds = np.stack([full[:, :, k+4] - mat[p][:, :, k+4] for k, p in targets], axis=-1)
    limits = simultaneous(ds.mean(axis=1))
    tables["thresholds_77"] = [
        dict(min_members=k, comparator=p, EMDagent_mean=full[:, :, k+4].mean(),
             comparator_mean=mat[p][:, :, k+4].mean(), H_difference=x[:, 0].mean(),
             T_difference=x[:, 1].mean(), **ci)
        for (k, p), x, ci in zip(targets, ds.transpose(2, 0, 1), limits)]
    check(abs(limits[0]["critical_value"]-3.1224990) < 1e-7, "Table 20d simultaneous critical value")
    # Differences in shares of cyclic families with at least two members, in percentage points.
    targets = [(j, p) for j in range(2) for p in reversed(BASELINES)]
    ds = np.column_stack([full[:, j, 4] - mat[p][:, j, 4] for j, p in targets])
    tables["multi_member_share"] = [
        dict(task=TASKS[j], comparator=p, EMDagent_pct=full[:, j, 4].mean(),
             comparator_pct=mat[p][:, j, 4].mean(), **stats)
        for (j, p), stats in zip(targets, simultaneous(ds, idx))]
    fixed, parents, alloc = [mat[p] for p in ("deterministic", "parent_only", "allocation_only")]
    effects = {("Parents", "Rules"): parents-fixed, ("Parents", "Model"): full-alloc,
               ("Allocation", "Rules"): alloc-fixed, ("Allocation", "Model"): full-parents,
               ("Interaction", "-"): (full-parents)-(alloc-fixed)}
    ds = np.column_stack([x[:, :, 2:4].mean(axis=1) for x in effects.values()])
    limits = simultaneous(ds, idx)
    tables["decisions"] = [
        dict(decision=decision, other=other, metric=metric, **limits[2*j+k])
        for k, metric in enumerate(("breadth", "depth"))
        for j, (decision, other) in enumerate(effects)]
    # Fig. 3e,f,g count outcomes use the H + T sum within each matched seed.
    per_seed, summary = [], []
    for col in (0, 7):
        changes = {"Parents": (parents-fixed + full-alloc)/2,
                   "Allocation": (alloc-fixed + full-parents)/2,
                   "Difference": parents-alloc}
        if col == 0:
            changes.update({"Removed": full-mat["no_source_feedback"],
                            "Swapped": full-mat["permuted_source_feedback"]})
        for effect, x in changes.items():
            ab = x[:, :, col]
            v = ab.sum(axis=1)
            lo, hi = np.quantile(v[boot].mean(1), [.025, .975])
            summary.append(dict(metric=METRICS[col], effect=effect, mean=v.mean(),
                                lower95=lo, upper95=hi, positive=(v > 0).sum(),
                                zero=(v == 0).sum(), negative=(v < 0).sum()))
            per_seed.extend(dict(metric=METRICS[col], effect=effect, seed=i,
                                 H=ab[i, 0], T=ab[i, 1], H_plus_T=v[i]) for i in SEEDS)
    tables["seed_effects"] = per_seed
    tables["effect_summary"] = summary


def long_search(tables):
    rows = read("qualified_candidates.csv")
    counts = defaultdict(Counter)
    by_code = {r["candidate_code"]: r for r in rows}
    check(len(by_code) == len(rows) == 4246, "candidate IDs")
    for r in rows:
        if r["group_type"] == "cyclic":
            counts[r["task"], r["murcko_scaffold_smiles"]][int(r["first_seen_round"])] += 1
    blocks = []
    for row in read("long_runs/block_counts.csv"):
        task, a, b = row["task"], int(row["first"]), int(row["last"])
        first = same = old = grown = 0
        for (t, _), values in counts.items():
            if t != task:
                continue
            n = sum(count for rnd, count in values.items() if a <= rnd <= b)
            if n and min(values) < a:
                old += n
                grown += 1
            elif n:
                first += 1
                same += n-1
        blocks.append(dict(task=task, first=a, last=b, first_qualifying=first,
                           extra_same_block=same, extra_earlier_blocks=old,
                           earlier_families_growing=grown, cyclic_total=first+old+same,
                           first_valid=int(row["retained_first_seen"])))
    tables["long_blocks"] = blocks
    target = by_code["C1130"]
    seq = counts[target["task"], target["murcko_scaffold_smiles"]]
    tables["family_history"] = [
        dict(task=target["task"], anchor="C1130", round=i, new_members=seq[i],
             cumulative=sum(seq[j] for j in range(1, i+1))) for i in range(1, 101)]
    check((min(seq), max(seq), sum(seq.values())) == (3, 76, 19), "Fig. S32d")
    ids = read("supplement/table19c.csv")
    exact = {r["candidate_code"] for r in ids if int(r["exact_reference_match"])}
    ext = {r["candidate_code"] for r in ids if not int(r["standard_key_in_reference"])}
    check(len(exact) == 11 and exact == {r["candidate_code"] for r in
          read("supplement/table18b.csv")}, "Table 18b")
    check(len(ext) == 5 and ext == {r["candidate_code"] for r in
          read("supplement/table19a.csv")}, "Table 19a")
    twenty = {r["candidate_code"]: r for r in ids}
    for row in read("supplement/table18b.csv"):
        x = by_code[row["candidate_code"]]
        n = sum(r["group_type"] == "cyclic" and r["murcko_scaffold_smiles"] ==
                x["murcko_scaffold_smiles"] for r in rows)
        check(n == int(row["family_size"]), "Table 18b family size")
    for row in read("supplement/table18a.csv"):
        task = row["task"]
        sub = [r for r in rows if task in ("Pooled", r["task"])]
        verified = [r for r in sub if r["candidate_code"] in exact]
        actual = [len(sub), sum(r["group_type"] == "cyclic" for r in sub),
                  len(verified), sum(int(r["retained"]) for r in verified)]
        check(actual == [int(row[k]) for k in ("qualifying","cyclic","exact_matches","retained_matches")],
              "Table 18a counts")
    flags = {r["candidate_code"]: r for r in read("supplement/table19a.csv")}
    sources = read("supplement/five_sources.csv")
    check(len(sources) == 5 and {r["code"] for r in sources} == ext, "external sources")
    for source in sources:
        code = source["code"]
        check(source["task"] == twenty[code]["task"] and source["first_round"] == twenty[code]["first_round"]
              and source["structure_doi"] == flags[code]["structure_doi"], ("Table 19a", code))
        if code in ("C4132","C0250"):
            for key, field in [("density_model_g_cm3", "density_g_cm3"),
                               ("velocity_model_m_s", "detonation_velocity_m_s")]:
                check(abs(float(source[key])-float(by_code[code][field])) < .005001, (code, key))
    labels = {}
    for r in ids:
        x = by_code[r["candidate_code"]]
        check((r["task"], r["first_round"], r["retained"]) ==
              (x["task"], x["first_seen_round"], x["retained"]), "Table 19c link")
        label, flag = r["identity_anchor_among_20"], int(r["standard_key_in_reference"])
        check(labels.setdefault(label, flag) == flag, "reference assignment")
    check((len(ids), len(labels), sum(labels.values())) == (20, 18, 13), "Table 19c counts")
    evidence = read("supplement/five_membership.csv")
    check(len(evidence) == 35 and {r["code"] for r in evidence} == ext, "membership rows")
    for code in ext:
        part = [r for r in evidence if r["code"] == code]
        check(len({r["collection"] for r in part}) == 7 and
              all(r["same_standard_key"] == r["same_canonical"] == "0" for r in part),
              "archived membership check")
    props = read("supplement/table19d.csv")
    check(len(props) == 20 and {r["candidate_code"] for r in props} ==
          {r["candidate_code"] for r in ids}, "Table 19d codes")
    for r in props:
        src = by_code[r["candidate_code"]]
        check(src["task"] == r["task"], "Table 19d task")
        for field, original in [("density_predicted_g_cm3", "density_g_cm3"),
                                ("velocity_predicted_m_s", "detonation_velocity_m_s"),
                                ("temperature_predicted_degC", "decomposition_temperature_degC")]:
            if r[field] or src[original]:
                check(abs(float(r[field]) - float(src[original])) <= .005001,
                      ("Table 19d", r["candidate_code"], field))
    for row in read("supplement/table18d.csv")[:-1]:
        codes = row["exact_matches"].split(", ")
        scaffold = by_code[codes[0]]["murcko_scaffold_smiles"]
        match = [r for r in rows if r["murcko_scaffold_smiles"] == scaffold]
        check(set(codes) == {r["candidate_code"] for r in match} & exact, "Table 18d group")
        bins = Counter((int(r["first_seen_round"])-1)//25 for r in match
                       if r["candidate_code"] not in exact)
        for j in range(4):
            check(bins[j] == int(row[f"block_{25*j+1:02}_{25*j+25:02}"]), "Table 18d block")


def compare_rounded(tables):
    # Match the displayed 95% intervals to rounding precision, including half-unit ties.
    import re
    def match(value, a):
        observed = [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", value)]
        expected = [a[k] for k in ["mean_difference", "lower95", "upper95"]]
        check(len(observed) == 3 and np.allclose(observed, expected, rtol=0, atol=.005001),
              (value, expected))
    for row, stats in zip(read("supplement/table20a.csv"), tables["multi_member_share"], strict=True):
        check(row["task"] == stats["task"] and row["comparator"] == POLICIES[stats["comparator"]],
              "Table 20a grouping")
        match(row["difference_pp_with_95ci"], stats)
        for f, m in [("EMDagent_percent", "EMDagent_pct"), ("comparator_percent", "comparator_pct")]:
            check(abs(float(row[f]) - stats[m]) <= .005001, "Table 20a percentage")
    for row, j in zip(read("supplement/table20b.csv"), [0, 2, 1, 3, 4], strict=True):
        match(row["breadth_change_with_95ci"], tables["decisions"][j])
        match(row["depth_change_with_95ci"], tables["decisions"][j+5])
    for row in read("supplement/table20c.csv"):
        for t, field in zip(("H", "T", "HT"), ("H_with_95ci", "T_with_95ci", "mean_with_95ci")):
            stats = next(x for x in tables["paired_changes"] if x["task"] == t
                         and x["metric"] == "equal_count_breadth"
                         and POLICIES[x["comparator"]] == row["comparator"])
            match(row[field], stats)


def formatted(x):
    if isinstance(x, (float, np.floating)):
        return format(float(x), ".10g")
    return str(x)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Export a fresh set of CSVs instead of checking.")
    args = parser.parse_args()
    tables = {}
    benchmark(tables)
    long_search(tables)
    compare_rounded(tables)
    for name, rows in tables.items():
        data = [{k: formatted(v) for k, v in r.items()} for r in rows]
        if args.output is not None:
            args.output.mkdir(parents=True, exist_ok=True)
            with (args.output / (name+".csv")).open("w", encoding="utf-8", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(data)
        else:
            old = read("analysis/"+name+".csv")
            check(len(old) == len(data), name+" length")
            for i, (a, b) in enumerate(zip(old, data)):
                check(a.keys() == b.keys(), name+" columns")
                for key, val in a.items():
                    if val != b[key]:
                        check(math.isclose(float(val), float(b[key]), rel_tol=1e-8, abs_tol=1e-8),
                              (name, i, key, val, b[key]))
    print("Exported" if args.output else "Verified", len(tables), "analysis tables.")
    print("Checked 960 runs, 77 threshold comparisons, eight blocks and 20 matched records.")
    print("Reference membership uses supplied evidence. Run check_identities.py for RDKit grouping.")


if __name__ == "__main__":
    main()
