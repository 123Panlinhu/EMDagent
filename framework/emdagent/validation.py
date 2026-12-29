"""Binding budget and parent-selection validation."""
from __future__ import annotations
import json
from collections import Counter
from typing import Any
from .errors import PolicyError

def validate_plan(
    arguments: dict[str, Any], candidate_ids: set[str], parent_count: int,
    mode: str, fixed_allocation: dict[str, int] | None = None,
    candidate_scaffolds: dict[str, str] | None = None,
    candidate_smiles: dict[str, str] | None = None,
    max_parents_per_scaffold: int = 2,
    budget: int = 1024,
    rule_min: int = 0,
    rule_max: int | None = None,
) -> dict[str, Any]:
    rule_max = budget if rule_max is None else rule_max
    if mode not in ("full", "allocation_only", "parent_only"):
        raise PolicyError("unknown decision mode")
    expected = {"strategy_codes", "reason"}
    if mode != "parent_only":
        expected.add("rule_requested")
    if mode != "allocation_only":
        expected.add("parent_ids")
    if not isinstance(arguments, dict) or set(arguments) != expected:
        raise PolicyError("plan fields do not match this arm's frozen schema")
    if mode == "parent_only":
        if fixed_allocation is None:
            raise PolicyError("fixed allocation is missing")
        allocation = fixed_allocation
    else:
        rule = arguments["rule_requested"]
        if type(rule) is not int or not rule_min <= rule <= rule_max:
            raise PolicyError(f"rule_requested must be an integer from {rule_min} to {rule_max}")
        allocation = {"rule": rule, "t_u": budget - rule}
    parent_ids: list[str] = []
    if mode != "allocation_only":
        parent_ids = arguments["parent_ids"]
        if not isinstance(parent_ids, list) or len(parent_ids) != parent_count or len(set(parent_ids)) != parent_count:
            raise PolicyError(f"plan must contain exactly {parent_count} unique parent IDs")
        if any(not isinstance(value, str) or not value for value in parent_ids):
            raise PolicyError("parent IDs must be nonempty strings")
        unknown = sorted(set(parent_ids) - candidate_ids)
        if unknown:
            raise PolicyError("plan contains unknown parent IDs: " + ",".join(unknown[:5]))
        if candidate_scaffolds is None or candidate_smiles is None:
            raise PolicyError("parent metadata missing")
        if len({candidate_smiles[parent_id] for parent_id in parent_ids}) != parent_count:
            raise PolicyError("parent molecules must be distinct")
        scaffold_counts = Counter(candidate_scaffolds[parent_id] for parent_id in parent_ids)
        if max(scaffold_counts.values()) > max_parents_per_scaffold:
            overfull = {
                scaffold: [parent_id for parent_id in parent_ids
                           if candidate_scaffolds[parent_id] == scaffold]
                for scaffold, count in scaffold_counts.items()
                if count > max_parents_per_scaffold
            }
            raise PolicyError(
                f"no scaffold_key may contribute more than {max_parents_per_scaffold} parents; "
                f"overfull scaffold groups and selected parent IDs: {json.dumps(overfull, ensure_ascii=False)}. "
                "Replace excess IDs with IDs from unused scaffold groups."
            )
    codes = arguments["strategy_codes"]
    allowed_codes = {
        "PROPERTY_EXPLOITATION", "SCAFFOLD_EXPLORATION", "STRUCTURE_RISK_AVOIDANCE",
        "SYNTHESIS_PROXY_SUPPORT", "SOURCE_REALLOCATION", "FAILED_FAMILY_REPAIR",
    }
    if not isinstance(codes, list) or not codes or len(codes) != len(set(codes)) or not set(codes) <= allowed_codes:
        raise PolicyError("invalid strategy_codes")
    reason = arguments["reason"]
    if not isinstance(reason, str) or not reason.strip():
        raise PolicyError("reason must be nonempty")
    return {
        "allocation": allocation, "parent_ids": parent_ids, "strategy_codes": codes,
        "reason": reason.strip()[:1200].rstrip(),
        "selection_authority": "llm_" + mode, "fallback_used": False,
    }
