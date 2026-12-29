"""Visible facts and checked references; action choices remain with the model."""

import copy
import hashlib
import json
import math
import operator
from collections import Counter

METRICS = (
    "property_hit_yield_per_request",
    "new_prediction_yield_per_request",
    "proximity_yield_per_request",
)
RELATIONS = {"gt": operator.gt, "ge": operator.ge, "lt": operator.lt,
             "le": operator.le, "eq": operator.eq}


def decorate_payload(payload):
    payload["generator_semantics"] = {
        "all_selected_parents_are_consumed_by": "rule",
        "stmg_uses_selected_parents": False,
        "a_parent_origin_does_not_change_its_consumer": True,
    }
    payload["metric_definitions"] = {
        "property_hit_yield_per_request": "Property-hit credit divided by requests; a screening proxy, not final qualification.",
        "new_prediction_yield_per_request": "Credit for new unique candidates entering prediction divided by requests; not the property-hit rate.",
        "proximity_yield_per_request": "Property-threshold proximity credit divided by requests; not final qualification.",
    }
    payload["fact_table"] = {
        "mechanism:parent_roles": {"kind": "mechanism", **payload["generator_semantics"]}
    }
    payload["source_yield_table"] = []
    state = payload.get("cumulative_source_state")
    if state is not None:
        history = payload["source_capacity_history"]
        for source in ("rule", "t_u"):
            item = state[source]
            requested = item["requested"]
            new_credit = sum(row["new_prediction_credit"] for row in history if row["source"] == source)
            fact = {
                "kind": "source_metrics", "scope": "cumulative_before_decision",
                "generator": source, "requested": requested,
                "property_hit_credit": item["strict_hit_credit"],
                "new_prediction_credit": new_credit,
                "property_hit_yield_per_request": item["strict_hit_yield"],
                "new_prediction_yield_per_request": new_credit / requested if requested else 0.0,
                "proximity_yield_per_request": item["proximity_yield"],
            }
            fact_id = "source:cumulative:" + source
            payload["fact_table"][fact_id] = fact
            payload["source_yield_table"].append({"fact_id": fact_id, **fact})
    for row in payload.get("recent_source_feedback", []):
        fact_id = "source:last_round:" + row["generator"]
        fact = {"kind": "source_metrics", "scope": "last_completed_round", **row}
        payload["fact_table"][fact_id] = fact
        row["fact_id"] = fact_id
    for row in payload["decision_pool"]:
        if "sources" in row:
            row["origin_sources"] = row.pop("sources")
        row["fact_id"] = "parent:" + row["candidate_id"]
    return payload


def final_selection_record(ids, candidate_scaffolds):
    counts = Counter(candidate_scaffolds[cid] for cid in ids)
    return {
        "scope": "submitted_parent_ids", "parent_ids": list(ids),
        "parent_set_sha256": hashlib.sha256(json.dumps(sorted(ids)).encode()).hexdigest(),
        "selected_scaffold_count": len(counts),
        "max_scaffold_multiplicity": max(counts.values(), default=0),
    }


def catalogue_from_prompt(prompt):
    payload = json.loads(prompt.split("\n", 1)[1])
    catalogue = copy.deepcopy(payload["fact_table"])
    for row in payload["decision_pool"]:
        catalogue[row["fact_id"]] = {
            "kind": "candidate", **{k: copy.deepcopy(v) for k, v in row.items() if k != "fact_id"}
        }
    return catalogue


def register_tool_result(name, ids, result, catalogue):
    result = copy.deepcopy(result)
    if name == "INSPECT_PARENT_POOL":
        for row in result["evidence"]:
            fact_id = "inspection:" + row["candidate_id"]
            catalogue[fact_id] = {"kind": "inspection", **row}
            row["fact_id"] = fact_id
    elif not result.get("masked"):
        digest = hashlib.sha256(json.dumps(sorted(ids)).encode()).hexdigest()[:16]
        fact_id = "diversity:" + digest
        result["candidate_ids"] = list(ids)
        catalogue[fact_id] = {"kind": "diversity", **result}
        result["fact_id"] = fact_id
    return result


def split_explanation(arguments, catalogue):
    """Resolve factual records and comparisons without prescribing an allocation."""
    args = dict(arguments)
    hypothesis = args.pop("decision_hypothesis", None)
    refs = args.pop("evidence_refs", None)
    claims = args.pop("evidence_claims", None)
    if "reason" in args or not isinstance(hypothesis, str) or not hypothesis.strip() or len(hypothesis) > 600:
        raise ValueError("provide a nonempty decision_hypothesis of at most 600 characters")
    if (not isinstance(refs, list) or not 1 <= len(refs) <= 8
            or any(not isinstance(ref, str) for ref in refs) or len(set(refs)) != len(refs)):
        raise ValueError("provide 1-8 distinct evidence_refs")
    if not set(refs) <= set(catalogue):
        raise ValueError("evidence_refs contain unavailable or masked facts")
    recent = {ref for ref in catalogue if ref.startswith("source:last_round:")}
    if not recent <= set(refs):
        raise ValueError("cite the visible last-round source facts before choosing the next allocation")
    if not isinstance(claims, list) or len(claims) > 4:
        raise ValueError("evidence_claims must contain at most four numeric comparisons")
    verified = []
    keys = {"left_fact_id", "metric", "relation", "right_fact_id"}
    for claim in claims:
        if not isinstance(claim, dict) or set(claim) != keys:
            raise ValueError("comparison fields must be left_fact_id, metric, relation, right_fact_id")
        left, right = claim["left_fact_id"], claim["right_fact_id"]
        metric, relation = claim["metric"], claim["relation"]
        if left not in refs or right not in refs or metric not in METRICS or relation not in RELATIONS:
            raise ValueError("comparison must cite available source facts and a declared metric/relation")
        a, b = catalogue[left], catalogue[right]
        if (a.get("kind") != "source_metrics" or b.get("kind") != "source_metrics"
                or a.get("scope") != b.get("scope")):
            raise ValueError(
                f"compare source metrics from the same scope; {left}: "
                f"kind={a.get('kind')!r}, scope={a.get('scope')!r}; {right}: "
                f"kind={b.get('kind')!r}, scope={b.get('scope')!r}. "
                "Revise the cited fact IDs so both scopes match."
            )
        x, y = a[metric], b[metric]
        if (type(x) not in (int, float) or type(y) not in (int, float)
                or not math.isfinite(x) or not math.isfinite(y)):
            raise ValueError("comparison values must be finite numbers")
        if not RELATIONS[relation](x, y):
            raise ValueError(
                f"numeric comparison contradicts the cited metric; {left}.{metric}={x!r}; "
                f"{right}.{metric}={y!r}; relation={relation!r} is false. "
                "Revise this comparison."
            )
        verified.append({**claim, "left_value": x, "right_value": y, "holds": True})
    args["reason"] = hypothesis
    record = {
        "decision_hypothesis": hypothesis,
        "evidence_refs": list(refs),
        "verified_evidence": [{"fact_id": ref, "fact": copy.deepcopy(catalogue[ref])} for ref in refs],
        "verified_comparisons": verified,
        "reason_evidence_status": "references_and_numeric_comparisons_checked_hypothesis_unverified",
    }
    return args, record
