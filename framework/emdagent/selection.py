"""Candidate ranking and source accounting, independent of experiment directories."""
from __future__ import annotations
import hashlib
import math
from typing import Any
from collections import Counter
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

def candidate_id(smiles: str) -> str:
    return hashlib.sha256(smiles.encode("utf-8")).hexdigest()[:16]


def canonical_smiles(value: str) -> str | None:
    if not isinstance(value, str) or not value.strip():
        return None
    molecule = Chem.MolFromSmiles(value.strip())
    if molecule is None or molecule.GetNumAtoms() == 0:
        return None
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def scaffold_key(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None or molecule.GetNumAtoms() == 0:
        return "INVALID"
    scaffold = MurckoScaffold.GetScaffoldForMol(molecule)
    if scaffold.GetNumAtoms() == 0:
        return "ACYCLIC:" + smiles
    return Chem.MolToSmiles(scaffold, canonical=True, isomericSmiles=True)


def quality_key(row: dict[str, Any]) -> tuple[float, float, str]:
    evidence = row["task_evidence"]
    return (
        -float(evidence["minimum_normalized_margin"]),
        float(evidence["maximum_normalized_deficit"]),
        str(row["candidate_id"]),
    )


def maxmin_select(candidates: list[dict[str, Any]], count: int, initial: list[dict[str, Any]] | None = None) -> list[dict[str, Any]]:
    remaining = {row["candidate_id"]: row for row in candidates}
    selected = list(initial or [])
    output: list[dict[str, Any]] = []
    fingerprints = {
        row["candidate_id"]: MORGAN.GetFingerprint(Chem.MolFromSmiles(row["canonical_smiles"]))
        for row in candidates + selected
    }
    while remaining and len(output) < count:
        if not selected:
            chosen = sorted(remaining.values(), key=quality_key)[0]
        else:
            def key(row: dict[str, Any]) -> tuple[float, tuple[float, float, str]]:
                fingerprint = fingerprints[row["candidate_id"]]
                maximum_similarity = max(
                    DataStructs.TanimotoSimilarity(fingerprint, fingerprints[item["candidate_id"]])
                    for item in selected
                )
                return (maximum_similarity, quality_key(row))
            chosen = min(remaining.values(), key=key)
        output.append(chosen)
        selected.append(chosen)
        remaining.pop(chosen["candidate_id"])
    return output


def select_unique_scaffold_quality(rows: list[dict[str, Any]], count: int) -> list[dict[str, Any]]:
    selected = []
    seen = set()
    ordered = sorted(rows, key=quality_key)
    for row in ordered:
        scaffold = scaffold_key(row["canonical_smiles"])
        if scaffold in seen:
            continue
        seen.add(scaffold)
        selected.append(row)
        if len(selected) == count:
            return selected
    selected_ids = {row["candidate_id"] for row in selected}
    selected.extend(row for row in ordered if row["candidate_id"] not in selected_ids and len(selected) < count)
    return selected


def deterministic_parent_plan(pool: list[dict[str, Any]], allocation: dict[str, int]) -> dict[str, Any]:
    exploit = select_unique_scaffold_quality(pool, 12)
    exploit_ids = {row["candidate_id"] for row in exploit}
    diversity = maxmin_select([row for row in pool if row["candidate_id"] not in exploit_ids], 12, exploit)
    parents = exploit + diversity
    if len(parents) != 24:
        raise ValueError("deterministic parent policy could not select 24 parents")
    return {
        "allocation": allocation,
        "parent_ids": [row["candidate_id"] for row in parents],
        "strategy_codes": ["PROPERTY_EXPLOITATION", "SCAFFOLD_EXPLORATION"],
        "reason": "Frozen 12 exploitation plus 12 Morgan-MaxMin diversity policy.",
        "selection_authority": "deterministic_baseline2_policy",
        "fallback_used": False,
    }


def merge_new_candidates(
    rule_rows: list[dict[str, Any]],
    tu_smiles: list[str],
    existing_smiles: set[str],
    round_index: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    current: dict[str, dict[str, Any]] = {}
    invalid = Counter()
    within_duplicates = Counter()
    historical_duplicates = Counter()
    seen_by_source: dict[str, set[str]] = {"rule": set(), "t_u": set()}
    values_by_source = {
        "rule": [(str(row.get("smiles", "")), row) for row in rule_rows],
        "t_u": [(str(value), None) for value in tu_smiles],
    }
    for source in ("rule", "t_u"):
        for raw_index, (raw_smiles, metadata) in enumerate(values_by_source[source]):
            canonical = canonical_smiles(raw_smiles)
            if canonical is None:
                invalid[source] += 1
                continue
            if canonical in seen_by_source[source]:
                within_duplicates[source] += 1
            seen_by_source[source].add(canonical)
            if canonical in existing_smiles:
                historical_duplicates[source] += 1
                continue
            row = current.setdefault(canonical, {
                "candidate_id": candidate_id(canonical),
                "canonical_smiles": canonical,
                "sources": [],
                "first_round": round_index,
                "source_occurrences": [],
            })
            if source not in row["sources"]:
                row["sources"].append(source)
            occurrence = {"source": source, "raw_index": raw_index, "round_index": round_index}
            if metadata is not None:
                occurrence["parent_scaffolds"] = metadata.get("parent_scaffolds", [])
                occurrence["operation"] = metadata.get("operation", {})
            row["source_occurrences"].append(occurrence)
    rows = sorted(current.values(), key=lambda row: row["candidate_id"])
    for row in rows:
        row["sources"].sort()
    return rows, {
        "raw_rows_by_source": {"rule": len(rule_rows), "t_u": len(tu_smiles)},
        "invalid_by_source": {source: invalid[source] for source in ("rule", "t_u")},
        "within_source_duplicates": {source: within_duplicates[source] for source in ("rule", "t_u")},
        "historical_duplicates": {source: historical_duplicates[source] for source in ("rule", "t_u")},
        "cross_source_new_overlap": len((seen_by_source["rule"] & seen_by_source["t_u"]) - existing_smiles),
        "new_unique_parseable": len(rows),
    }


def cumulative_source_state(round_summaries: list[dict[str, Any]]) -> dict[str, Any]:
    state = {
        source: {"requested": 0, "strict_hit_credit": 0.0, "proximity_credit": 0.0}
        for source in ("t_u", "rule")
    }
    for summary in round_summaries:
        for source in state:
            item = summary["reward"][source]
            state[source]["requested"] += int(item["requested"])
            state[source]["strict_hit_credit"] += float(item["strict_hit_credit"])
            state[source]["proximity_credit"] += float(item["proximity_credit"])
    for source, item in state.items():
        requested = item["requested"]
        item["strict_hit_yield"] = item["strict_hit_credit"] / requested if requested else 0.0
        item["proximity_yield"] = item["proximity_credit"] / requested if requested else 0.0
    return state


def source_reward(rows, allocation):
    rewards = {source: {"requested": allocation[source], "strict_hit_credit": 0.0, "proximity_credit": 0.0}
               for source in ("rule", "t_u")}
    for row in rows:
        task = row["task_evidence"]
        if not task["prediction_complete"]:
            continue
        share = 1 / len(row["sources"])
        for source in row["sources"]:
            rewards[source]["strict_hit_credit"] += share * float(row["attribute_hit"])
            rewards[source]["proximity_credit"] += share * math.exp(-float(task["maximum_normalized_deficit"]))
    for reward in rewards.values():
        requested = reward["requested"]
        reward["strict_hit_yield"] = reward["strict_hit_credit"] / requested if requested else 0.0
        reward["proximity_yield"] = reward["proximity_credit"] / requested if requested else 0.0
    return rewards


def deterministic_allocation(state, budget=1024, rule_min=0, rule_max=None):
    rule_max = budget if rule_max is None else rule_max
    scores = {source: (row["strict_hit_credit"] + 1) / (row["requested"] + 2)
              for source, row in state.items()}
    rule = round(budget * scores["rule"] / sum(scores.values()))
    rule = max(rule_min, min(rule_max, rule))
    return {"rule": rule, "t_u": budget - rule}
