"""Export the 80 full-arm runs behind Fig. 2a from archived post1 results.

Usage on the cluster:
  python export_fig2a_records.py --root /path/to/ncs_post1_gates_20261207/runs \
      --source /path/to/ncs_gates_frozen_source_20261207 --out /tmp/fig2a

This script reads only the full-arm final archives. It omits the agent's
proposal and rule logs from the public release.
"""

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path


FIELDS = [
    "task", "seed_index", "master_seed", "candidate_id", "canonical_smiles",
    "sources", "first_round", "murcko_scaffold", "uniqueness_unit",
    "density_g_cm3", "density_lower90_g_cm3", "density_upper90_g_cm3",
    "density_applicability_distance", "density_applicability_label",
    "density_delivery_decision", "detonation_velocity_m_s",
    "detonation_velocity_lower90_m_s", "detonation_velocity_upper90_m_s",
    "detonation_velocity_applicability_distance",
    "detonation_velocity_applicability_label",
    "detonation_velocity_delivery_decision",
    "decomposition_temperature_degC", "decomposition_lower90_degC",
    "decomposition_upper90_degC", "decomposition_applicability_distance",
    "decomposition_applicability_label", "decomposition_delivery_decision",
    "reference_max_tanimoto", "sa_score", "sa_score_ems_percentile",
    "bertz_complexity", "bertz_complexity_ems_percentile",
    "prediction_status", "song_predictor", "song_model_bundle_hash",
]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def qualified(row):
    q = row.get("qualification") or {}
    return (
        row.get("attribute_hit") is True
        and not q.get("hard_rejection_reasons")
        and q.get("synthesis_proxy_status") == "within_ems_reference_proxy_range"
    )


def flatten(row, task, seed_index, master_seed):
    performance = row["performance_prediction"]
    props = performance["energetic_properties"]
    density = props["density"]
    velocity = props["detonation_velocity"]
    thermal = row.get("thermal_prediction") or {}
    thermal_ad = thermal.get("applicability") or {}
    thermal_property_ad = (thermal_ad.get("properties") or {}).get("DECOMPOSITION") or {}
    q = row["qualification"]
    return {
        "task": task,
        "seed_index": seed_index,
        "master_seed": master_seed,
        "candidate_id": row["candidate_id"],
        "canonical_smiles": row["canonical_smiles"],
        "sources": "|".join(row.get("sources") or []),
        "first_round": row["first_round"],
        "murcko_scaffold": q.get("murcko_scaffold"),
        "uniqueness_unit": row["uniqueness_unit"],
        "density_g_cm3": density["prediction"],
        "density_lower90_g_cm3": density["lower_90"],
        "density_upper90_g_cm3": density["upper_90"],
        "density_applicability_distance": density["applicability"].get("distance"),
        "density_applicability_label": density["applicability"].get("label"),
        "density_delivery_decision": density["applicability"].get("delivery_decision"),
        "detonation_velocity_m_s": velocity["prediction"],
        "detonation_velocity_lower90_m_s": velocity["lower_90"],
        "detonation_velocity_upper90_m_s": velocity["upper_90"],
        "detonation_velocity_applicability_distance": velocity["applicability"].get("distance"),
        "detonation_velocity_applicability_label": velocity["applicability"].get("label"),
        "detonation_velocity_delivery_decision": velocity["applicability"].get("delivery_decision"),
        "decomposition_temperature_degC": thermal.get("decomposition_temperature_degC"),
        "decomposition_lower90_degC": thermal.get("decomposition_lower90_degC"),
        "decomposition_upper90_degC": thermal.get("decomposition_upper90_degC"),
        "decomposition_applicability_distance": thermal_property_ad.get("distance"),
        "decomposition_applicability_label": thermal_property_ad.get("label"),
        "decomposition_delivery_decision": thermal_property_ad.get("delivery_decision"),
        "reference_max_tanimoto": q.get("reference_max_tanimoto"),
        "sa_score": q.get("sa_score"),
        "sa_score_ems_percentile": q.get("sa_score_ems_percentile"),
        "bertz_complexity": q.get("bertz_complexity"),
        "bertz_complexity_ems_percentile": q.get("bertz_complexity_ems_percentile"),
        "prediction_status": performance.get("status"),
        "song_predictor": (performance.get("song_provenance") or {}).get("predictor"),
        "song_model_bundle_hash": (performance.get("song_provenance") or {}).get("model_bundle_hash"),
    }


def export(root, out, source):
    sys.path.insert(0, str(source))
    from ems_agent import evaluation
    protocol = json.loads((source / "config.json").read_text(encoding="utf-8"))
    out.mkdir(parents=True, exist_ok=True)
    csv_path = out / "fig2a_qualified_records.csv"
    jsonl_path = out / "fig2a_prediction_details.jsonl"
    provenance_path = out / "fig2a_source_checksums.csv"
    total = Counter()
    groups = Counter()
    provenance = []
    with csv_path.open("w", newline="", encoding="utf-8") as csv_stream, jsonl_path.open(
        "w", encoding="utf-8"
    ) as json_stream:
        writer = csv.DictWriter(csv_stream, fieldnames=FIELDS)
        writer.writeheader()
        for task in ("H", "T"):
            seeds = sorted((root / task).glob("seed_*"))
            if len(seeds) != 40:
                raise ValueError(f"Expected 40 seeds for {task}, found {len(seeds)}")
            for seed_index, seed_dir in enumerate(seeds):
                master_seed = int(seed_dir.name.removeprefix("seed_"))
                final = seed_dir / "full" / "final"
                summary_path = final / "summary.json"
                archive_path = final / "archive.jsonl"
                summary = json.loads(summary_path.read_text(encoding="utf-8"))
                if summary["task"] != task or summary["master_seed"] != master_seed:
                    raise ValueError(f"Summary identity mismatch: {final}")
                run_count = 0
                run_groups = set()
                run_smiles = set()
                with archive_path.open(encoding="utf-8") as stream:
                    hits = [row for line in stream if line.strip()
                            if (row := json.loads(line)).get("attribute_hit") is True]
                evidence = evaluation.assess_pool(source, protocol, hits)["evidence"]
                evidence_by_id = {item["candidate_id"]: item for item in evidence}
                for row in hits:
                        row["qualification"] = evidence_by_id[row["candidate_id"]]
                        if not qualified(row):
                            continue
                        row["uniqueness_unit"] = evaluation.uniqueness_key(row["canonical_smiles"])
                        smiles = row["canonical_smiles"]
                        if smiles in run_smiles:
                            raise ValueError(f"Duplicate SMILES within run: {final}: {smiles}")
                        run_smiles.add(smiles)
                        run_count += 1
                        run_groups.add(row["uniqueness_unit"])
                        writer.writerow(flatten(row, task, seed_index, master_seed))
                        public_detail = {
                            "task": task,
                            "seed_index": seed_index,
                            "master_seed": master_seed,
                            "candidate_id": row["candidate_id"],
                            "canonical_smiles": smiles,
                            "sources": row.get("sources"),
                            "first_round": row.get("first_round"),
                            "performance_prediction": row.get("performance_prediction"),
                            "thermal_prediction": row.get("thermal_prediction"),
                            "task_evidence": row.get("task_evidence"),
                            "qualification": row.get("qualification"),
                            "uniqueness_unit": row.get("uniqueness_unit"),
                        }
                        json_stream.write(json.dumps(public_detail, ensure_ascii=False) + "\n")
                expected = summary["qualified_molecules_before_uniqueness"]
                expected_groups = summary["qualified_unique_candidates"]
                if run_count != expected or len(run_groups) != expected_groups:
                    raise ValueError(
                        f"Count mismatch {final}: {run_count}/{len(run_groups)} "
                        f"vs {expected}/{expected_groups}"
                    )
                total[task] += run_count
                groups[task] += len(run_groups)
                provenance.append({
                    "task": task,
                    "seed_index": seed_index,
                    "master_seed": master_seed,
                    "qualified_records": run_count,
                    "groups": len(run_groups),
                    "archive_sha256": digest(archive_path),
                    "summary_sha256": digest(summary_path),
                })
    if total != {"H": 1805, "T": 1193} or groups != {"H": 652, "T": 419}:
        raise ValueError(f"Grand totals mismatch: records={total}, groups={groups}")
    with provenance_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(provenance[0]))
        writer.writeheader()
        writer.writerows(provenance)
    print(json.dumps({"records": total, "groups": groups, "runs": len(provenance)}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True,
                        help="Frozen source directory containing config.json and ems_agent")
    args = parser.parse_args()
    export(args.root, args.out, args.source)
