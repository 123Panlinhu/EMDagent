"""Check the public Fig. 2a molecular records against the summary table."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
BENCHMARK = ROOT / "benchmark"


def csv_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


rows = csv_rows(BENCHMARK / "fig2a_qualified_records.csv")
with (BENCHMARK / "fig2a_prediction_details.jsonl").open(encoding="utf-8") as stream:
    details = [json.loads(line) for line in stream if line.strip()]
provenance = csv_rows(BENCHMARK / "fig2a_source_checksums.csv")
counts = csv_rows(BENCHMARK / "counts.csv")

assert len(rows) == len(details) == 2998
assert len(provenance) == 80
expected = {
    (r["task"], int(r["seed_index"])): (int(r["qualified"]), int(r["grouped"]))
    for r in counts if r["arm"] == "full"
}
assert len(expected) == 80

by_run = defaultdict(list)
for row, detail in zip(rows, details):
    key = (row["task"], int(row["seed_index"]))
    assert key in expected
    assert row["task"] == detail["task"]
    assert int(row["seed_index"]) == detail["seed_index"]
    assert int(row["master_seed"]) == detail["master_seed"]
    assert row["candidate_id"] == detail["candidate_id"]
    assert row["canonical_smiles"] == detail["canonical_smiles"]
    assert row["uniqueness_unit"] == detail["uniqueness_unit"]
    assert row["murcko_scaffold"] == (detail["qualification"]["murcko_scaffold"] or "")
    assert detail["task_evidence"]["strict_hit"] is True
    assert detail["qualification"]["hard_rejection_reasons"] == []
    assert detail["qualification"]["synthesis_proxy_status"] == "within_ems_reference_proxy_range"
    performance = detail["performance_prediction"]
    assert row["prediction_status"] == performance["status"] == "OK"
    assert row["song_predictor"] == performance["song_provenance"]["predictor"]
    assert row["song_model_bundle_hash"] == performance["song_provenance"]["model_bundle_hash"]
    props = performance["energetic_properties"]
    for name, prefix in (("density", "density"), ("detonation_velocity", "detonation_velocity")):
        prop = props[name]
        unit = "g_cm3" if name == "density" else "m_s"
        for source, target in (("prediction", f"{prefix}_{unit}"),
                               ("lower_90", f"{prefix}_lower90_{unit}"),
                               ("upper_90", f"{prefix}_upper90_{unit}")):
            assert float(row[target]) == prop[source]
        for source, target in (("distance", "applicability_distance"),
                               ("label", "applicability_label"),
                               ("delivery_decision", "delivery_decision")):
            value = prop["applicability"][source]
            observed = row[f"{prefix}_{target}"]
            assert (float(observed) == value) if source == "distance" else (observed == value)
    thermal = detail["thermal_prediction"]
    if row["task"] == "H":
        assert thermal is None
        assert not row["decomposition_temperature_degC"]
    else:
        assert thermal is not None
        for source in ("decomposition_temperature_degC", "decomposition_lower90_degC",
                       "decomposition_upper90_degC"):
            assert float(row[source]) == thermal[source]
        ad = thermal["applicability"]["properties"]["DECOMPOSITION"]
        assert float(row["decomposition_applicability_distance"]) == ad["distance"]
        assert row["decomposition_applicability_label"] == ad["label"]
        assert row["decomposition_delivery_decision"] == ad["delivery_decision"]
    by_run[key].append(row)

totals = Counter()
groups = Counter()
for source in provenance:
    key = (source["task"], int(source["seed_index"]))
    members = by_run[key]
    assert len(members) == int(source["qualified_records"]) == expected[key][0]
    assert len({r["canonical_smiles"] for r in members}) == len(members)
    group_count = len({r["uniqueness_unit"] for r in members})
    assert group_count == int(source["groups"]) == expected[key][1]
    assert all(int(r["master_seed"]) == int(source["master_seed"]) for r in members)
    assert len(source["archive_sha256"]) == len(source["summary_sha256"]) == 64
    totals[key[0]] += len(members)
    groups[key[0]] += group_count

assert totals == {"H": 1805, "T": 1193}
assert groups == {"H": 652, "T": 419}
print("Fig. 2a checked: 2,998 records and 1,071 within-run groups across 80 full-arm runs.")
