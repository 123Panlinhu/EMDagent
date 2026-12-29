"""Public driver for the study planner, with swappable proposal sources and screen."""
from collections import Counter
import json
import random
from typing import Protocol

from . import demo, facts, selection
from .graph import decide
from .modifiers import ParentModifier, invoke
from .validation import validate_plan


class IndependentSource(Protocol):
    def sample(self, budget: int, *, seed: int) -> list[str]:
        """Return one slot for each independent draw, including unsuccessful draws."""
        ...


POLICIES = ("full", "deterministic", "parent_only", "allocation_only", "single_pass")


def _menu(rows):
    ordered = sorted(rows, key=selection.quality_key)
    groups, seen, menu = Counter(), set(), []
    for row in ordered:
        text = row["canonical_smiles"]
        if text in seen or not row["task_evidence"]["eligible"]:
            continue
        group = selection.scaffold_key(text)
        if groups[group] >= 2:
            continue
        groups[group] += 1
        seen.add(text)
        menu.append(row)
        if len(menu) == 48:
            break
    if len(menu) < 24:
        raise ValueError("fewer than 24 distinct eligible parents under the scaffold cap")
    return menu


def _feedback(rows, counts, reward):
    entries = []
    for name, item in reward.items():
        credit = sum(1 / len(r["sources"]) for r in rows if name in r["sources"])
        n = item["requested"]
        entries.append({"generator": name, "requested": n, "returned": counts["raw_rows_by_source"][name],
                        "invalid": counts["invalid_by_source"][name],
                        "within_source_duplicates": counts["within_source_duplicates"][name],
                        "historical_duplicates": counts["historical_duplicates"][name],
                        "new_prediction_credit": credit, "property_hit_credit": item["strict_hit_credit"],
                        "new_prediction_yield_per_request": credit / n if n else 0,
                        "property_hit_yield_per_request": item["strict_hit_yield"],
                        "proximity_yield_per_request": item["proximity_yield"]})
    return entries


def _choose(history, pool, budget, policy, post_chat, independent_name):
    ids = {r["candidate_id"]: r["canonical_smiles"] for r in pool}
    groups = {i: selection.scaffold_key(s) for i, s in ids.items()}
    state = selection.cumulative_source_state(history)
    fixed = selection.deterministic_allocation(state, budget)
    if policy == "deterministic":
        plan = selection.deterministic_parent_plan(pool, fixed)
        validate_plan({"parent_ids": plan["parent_ids"], "rule_requested": fixed["rule"],
                       "reason": plan["reason"], "strategy_codes": plan["strategy_codes"]},
                      set(ids), 24, "full", None, groups, ids, budget=budget)
        return plan, {"status": "PASS", "turns": 0, "tool_counts": {}}
    feedback = [dict(entry) for entry in history[-1]["feedback"]]
    payload = facts.decorate_payload({
        "mode": policy, "budget": budget, "round": len(history) + 1,
        "source_names": {"rule": "parent modifier", "t_u": independent_name},
        "demo_screen": "Connected neutral C/O examples with oxygen and molecular weight from 70 to 130.",
        "decision_pool": [demo.visible(row) for row in pool],
        "cumulative_source_state": state, "recent_source_feedback": feedback,
        "source_capacity_history": [dict(item, source=item["generator"]) for rnd in history
                                    for item in rnd["feedback"]],
        "scaffold_groups": {g: [i for i in ids if groups[i] == g] for g in sorted(set(groups.values()))},
        "fixed_allocation": fixed if policy == "parent_only" else None,
    })
    request = {"mode": policy, "candidate_ids": sorted(ids), "candidate_smiles": ids,
               "candidate_scaffolds": groups, "source_budget": budget, "parent_count": 24,
               "max_parents_per_scaffold": 2, "maximum_turns": 12, "invalid_plan_repairs": 4,
               "fixed_allocation": payload["fixed_allocation"],
               "user_prompt": "Plan the next demonstration round from the supplied evidence.\n" +
                              json.dumps(payload, separators=(",", ":"), allow_nan=False)}
    plan, audit = decide(request, post_chat, lambda: {"evidence": [demo.visible(r) for r in pool]},
                         parent_selector=lambda a: selection.deterministic_parent_plan(pool, a)["parent_ids"])
    if isinstance(post_chat, demo.ScriptedPlanner):
        plan["selection_authority"] = "scripted_" + policy
    return plan, audit


def run(*, modifier: ParentModifier, independent: IndependentSource, post_chat=None,
        policy="full", rounds=4, budget=16, seed=42):
    """Execute a small, end-to-end demonstration. No archived arm is silently substituted."""
    if policy not in POLICIES or any(type(x) is not int or x < 1 for x in (budget, rounds)):
        raise ValueError("unknown policy, invalid round count or invalid budget")
    if policy not in ("deterministic", "single_pass") and rounds > 1 and post_chat is None:
        raise ValueError("choose an explicit chat provider or ScriptedPlanner")
    if policy == "single_pass":
        budget, rounds = budget * rounds, 1
    rng = random.Random(seed)
    initial = demo.initial_pool()
    history, archive = [], {}
    for index in range(rounds):
        if not index:
            pool = initial
            plan = {"allocation": {"rule": budget // 2, "t_u": budget - budget // 2},
                    "parent_ids": [r["candidate_id"] for r in pool], "selection_authority": "initial"}
            audit = {"status": "PASS", "turns": 0, "tool_counts": {}}
        else:
            pool = _menu([*initial, *archive.values()])
            plan, audit = _choose(history, pool, budget, policy, post_chat, type(independent).__name__)
        lookup = {row["candidate_id"]: row["canonical_smiles"] for row in pool}
        parents = tuple(lookup[i] for i in plan["parent_ids"])
        allocation = plan["allocation"]
        rule_seed, tu_seed = rng.randrange(2**31), rng.randrange(2**31)
        changed = invoke(modifier, parents, allocation["rule"], seed=rule_seed)
        draws = independent.sample(allocation["t_u"], seed=tu_seed) if allocation["t_u"] else []
        if (not isinstance(draws, list) or len(draws) != allocation["t_u"] or
                any(not isinstance(s, str) for s in draws)):
            raise ValueError("independent generator must return one string per requested draw")
        new, counts = selection.merge_new_candidates(
            [{"smiles": s} for s in changed], draws, set(archive), index + 1)
        rows = [demo.screen(row) for row in new]
        archive.update((r["canonical_smiles"], r) for r in rows)
        reward = selection.source_reward(rows, allocation)
        history.append({"round": index + 1, "plan": plan, "audit": audit,
                        "menu": [demo.visible(r) for r in pool],
                        "seeds": {"rule": rule_seed, "t_u": tu_seed},
                        "requested": sum(allocation.values()), "returned": len(changed) + len(draws),
                        "modifier_shortfall": allocation["rule"] - len(changed),
                        "counts": counts, "reward": reward, "feedback": _feedback(rows, counts, reward),
                        "passes": sum(r["attribute_hit"] for r in rows)})
    return {"scope": "workflow demonstration with a descriptor screen", "policy": policy, "seed": seed,
            "planner": type(post_chat).__name__ if policy not in ("single_pass", "deterministic") else "none",
            "modifier": type(modifier).__name__, "independent": type(independent).__name__,
            "requested": sum(r["requested"] for r in history), "returned": sum(r["returned"] for r in history),
            "unique": len(archive), "passes": sum(r["attribute_hit"] for r in archive.values()),
            "rounds": history, "records": list(archive.values())}
