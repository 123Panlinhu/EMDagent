"""The actual model/tool decision loop, implemented as a LangGraph StateGraph."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any, Optional
from typing_extensions import TypedDict

from langgraph.graph import END, START, StateGraph
from langgraph.checkpoint.sqlite import SqliteSaver

from . import facts
from .errors import PolicyError
from .storage import digest
from .validation import validate_plan

EVIDENCE_TOOLS = ("INSPECT_PARENT_POOL", "ANALYZE_PARENT_DIVERSITY")
STRATEGIES = ["PROPERTY_EXPLOITATION", "SCAFFOLD_EXPLORATION", "STRUCTURE_RISK_AVOIDANCE",
              "SYNTHESIS_PROXY_SUPPORT", "SOURCE_REALLOCATION", "FAILED_FAMILY_REPAIR"]


class DecisionState(TypedDict, total=False):
    input_digest: str
    messages: list[dict[str, Any]]
    catalogue: dict[str, Any]
    response: dict[str, Any]
    transcript: list[dict[str, Any]]
    usage: dict[str, int]
    tool_counts: dict[str, int]
    evidence_queries: list[list[Any]]
    evidence_executed: int
    evidence_attempts: int
    plan_only: bool
    repairs: int
    turns: int
    plan: Optional[dict[str, Any]]
    status: str


def tool_schemas(mode, budget=1024, rule_min=0, rule_max=None):
    rule_max = budget if rule_max is None else rule_max
    subset = {"type": "object", "properties": {"candidate_ids": {
        "type": "array", "items": {"type": "string"}}},
        "required": ["candidate_ids"], "additionalProperties": False}
    properties = {}
    if mode != "parent_only":
        properties["rule_requested"] = {
            "type": "integer", "description": f"Any integer from {rule_min} through {rule_max} inclusive."}
        if (budget, rule_min, rule_max) != (1024, 0, 1024):
            properties["rule_requested"].update(minimum=rule_min, maximum=rule_max)
    if mode != "allocation_only":
        properties["parent_ids"] = {"type": "array", "items": {"type": "string"}}
    properties.update({
        "strategy_codes": {"type": "array", "items": {"type": "string", "enum": STRATEGIES}},
        "decision_hypothesis": {"type": "string", "maxLength": 600, "description":
            "Proposed tradeoff or future hypothesis; not a verified factual record. Cite facts instead of restating numbers."},
        "evidence_refs": {"type": "array", "items": {"type": "string"}, "minItems": 1, "maxItems": 8,
            "description": "Fact IDs visible in the prompt or successful optional tool results."},
        "evidence_claims": {"type": "array", "maxItems": 4, "description":
            "Optional numeric source comparisons; use [] when making none. Values are resolved and checked by the executor.",
            "items": {"type": "object", "properties": {
                "left_fact_id": {"type": "string"},
                "metric": {"type": "string", "enum": list(facts.METRICS)},
                "relation": {"type": "string", "enum": list(facts.RELATIONS)},
                "right_fact_id": {"type": "string"},
            }, "required": ["left_fact_id", "metric", "relation", "right_fact_id"],
                "additionalProperties": False}},
    })
    plan = {"type": "object", "properties": properties, "required": list(properties),
            "additionalProperties": False}
    return [{"type": "function", "function": {"name": name,
             "description": description, "parameters": parameters}}
            for name, description, parameters in [
                (EVIDENCE_TOOLS[0], "Inspect chosen candidate IDs; optional and repeatable.", subset),
                (EVIDENCE_TOOLS[1], "Count scaffold groups for chosen candidate IDs; optional and repeatable.", subset),
                ("PLAN_NEXT_ROUND", "Select source budget and 24 rule parents with scaffold balance.", plan)]]


def system_instructions(mode, budget=1024, rule_min=0, rule_max=None):
    rule_max = budget if rule_max is None else rule_max
    instructions = (
        f"You are the planner in benchmark arm {mode}. Use only supplied current-route evidence."
        " Predictions are screening evidence only. The independent source (t_u) samples unconditionally and never uses chosen parent IDs;"
        " selected parents affect only rule generation."
    )
    if mode != "parent_only":
        instructions += (
            f" Choose rule_requested as any integer from {rule_min} through {rule_max}."
            f" The executor computes t_u_requested={budget}-rule_requested. No three-bin menu applies."
        )
    else:
        instructions += " The source allocation is fixed by the executor; do not propose source counts."
    if mode != "allocation_only":
        instructions += (
            " Choose exactly 24 parent IDs from the supplied pool. Use 24 distinct molecules and at most two parents"
            " per scaffold_key; preferably use 24 different scaffold groups when available. Consult scaffold_groups"
            " to count before submitting. If a plan is rejected, replace IDs from the named overfull groups with IDs"
            " from unused groups. Maximize expected distinct qualified offspring, not the parents' own strict-hit count."
            " Consider the displayed descriptor evidence, source history and scaffold coverage."
            " Do not choose only the highest-scoring parents."
        )
    else:
        instructions += " Do not choose parents; the executor applies the frozen deterministic selector."
    instructions += (
        " Explain the source tradeoff, especially when allocating more requests to the source with lower observed"
        " strict-hit yield. Do not request QC. Give a concise decision_hypothesis under 600 characters."
        " You may inspect any candidate subset and check its scaffold diversity in any order, repeat these tools only"
        " for a different candidate subset, or submit PLAN_NEXT_ROUND directly when the supplied evidence suffices."
        " Submit the final plan only after reading results of any tools you chose. Do not state a numeric scaffold count"
        " in the reason unless you have checked it. Distinguish observed source counts from hypotheses about their causes"
        " or future recovery. The executor records the actual scaffold count. The study-specific final assessment is unavailable"
        " online. A molecule's origin_sources describes where it was first obtained, not which generator consumes it as a"
        " parent. Every selected parent ID is passed to the RULE generator, including parents originally obtained from t_u."
        " The t_u source is unconditional and never uses selected parent IDs. property_hit_yield_per_request and"
        " new_prediction_yield_per_request are different metrics; read source_yield_table. Cite 1-8 visible fact IDs in"
        " evidence_refs. Put any numeric source comparisons in evidence_claims using the exact metric. Use evidence_claims=[]"
        " if you make no numeric comparison. Fact checks do not choose your allocation. Keep decision_hypothesis separate from"
        " verified facts; citation alone does not establish causal benefit. When recent_source_feedback is visible, cite both"
        " source:last_round fact IDs and weigh the last round's new-candidate yield, property-hit yield, duplicates and return"
        " shortfall against cumulative history. A cumulative lead alone is not evidence of next-round recovery. You may retain"
        " or change any allocation; explain a retained source after decline as a hypothesis, and consider whether replacing"
        " parents changes capacity. Scaffold statistics in free text must describe the final submitted parent IDs, never a"
        " larger queried subset. The executor binds final_selection_facts to those IDs; use that record instead of repeating"
        " scaffold counts."
    )
    if mode == "allocation_only":
        instructions += (
            " The deterministic selector, not you, chooses the final parents. A diversity query of any other subset does not"
            " describe that final selection."
        )
    return instructions + (
        " Do not put numeric claims or comparisons in decision_hypothesis. Exact candidate IDs from the visible menu are"
        " identifiers and may be cited. Use evidence_claims for numerical comparisons; the executor resolves those values."
    )


def initial_state(request):
    budget = request.get("source_budget", 1024)
    rule_min = request.get("rule_request_min", 0)
    rule_max = request.get("rule_request_max", budget)
    return {
        "input_digest": digest(request),
        "messages": [{"role": "system", "content": system_instructions(
            request.get("mode", "full"), budget, rule_min, rule_max)},
                     {"role": "user", "content": request["user_prompt"]}],
        "catalogue": facts.catalogue_from_prompt(request["user_prompt"]),
        "transcript": [], "usage": {key: 0 for key in ("prompt_tokens", "completion_tokens", "total_tokens")},
        "tool_counts": {}, "evidence_queries": [], "evidence_executed": 0,
        "evidence_attempts": 0, "plan_only": False, "repairs": 0, "turns": 0,
        "plan": None, "status": "RUNNING",
    }


def build_policy_graph(request, post_chat, inspect, parent_selector=None, checkpointer=None):
    mode = request.get("mode", "full")
    budget = request.get("source_budget", 1024)
    rule_min = request.get("rule_request_min", 0)
    rule_max = request.get("rule_request_max", budget)
    schemas = tool_schemas(mode, budget, rule_min, rule_max)
    candidate_ids = set(request["candidate_ids"])
    maximum_turns = request.get("maximum_turns", 12)
    repair_limit = request.get("invalid_plan_repairs", 4)
    optional_limit = min(4, maximum_turns - 1)

    def model(state):
        response = post_chat(messages=state["messages"],
                             tools=schemas[-1:] if state["plan_only"] else schemas,
                             tool_choice="required" if state["plan_only"] else "auto")
        usage = {key: state["usage"][key] + int(response.get("usage", {}).get(key, 0))
                 for key in state["usage"]}
        return {"response": response, "messages": state["messages"] + [response["message"]], "usage": usage}

    def tools(state):
        response = state["response"]
        calls = response.get("calls") or []
        names = [call["function"]["name"] for call in calls]
        mixed_plan = "PLAN_NEXT_ROUND" in names and len(names) > 1
        messages = list(state["messages"])
        catalogue = dict(state["catalogue"])
        counts = Counter(state["tool_counts"])
        seen = list(state["evidence_queries"])
        executed, attempts, repairs = state["evidence_executed"], state["evidence_attempts"], state["repairs"]
        plan, records, repeated = None, [], False
        for call, name in zip(calls, names):
            args = None
            counts[name] += 1
            if name in EVIDENCE_TOOLS:
                attempts += 1
            try:
                raw = call["function"]["arguments"]
                args = json.loads(raw) if isinstance(raw, str) else raw
                if not isinstance(args, dict):
                    raise ValueError("arguments must be an object")
                if name in EVIDENCE_TOOLS:
                    if set(args) != {"candidate_ids"} or not isinstance(args.get("candidate_ids"), list):
                        raise PolicyError("candidate_ids array required")
                    ids = args["candidate_ids"]
                    if (not 1 <= len(ids) <= len(candidate_ids) or any(not isinstance(cid, str) for cid in ids)
                            or len(ids) != len(set(ids))):
                        raise PolicyError("provide distinct candidate IDs from the menu")
                    if not set(ids) <= candidate_ids:
                        raise PolicyError("unknown candidate ID")
                    query = [name, sorted(ids)]
                    repeated = repeated or query in seen
                    if state["plan_only"] or executed >= optional_limit or query in seen:
                        result = {"ok": False,
                                  "error": "Evidence phase closed or query repeated; submit PLAN_NEXT_ROUND"}
                    else:
                        seen.append(query)
                        executed += 1
                        if name == EVIDENCE_TOOLS[0]:
                            by_id = {row["candidate_id"]: row for row in inspect()["evidence"]}
                            result = {"ok": True, "candidate_count": len(ids),
                                      "evidence": [by_id[cid] for cid in ids]}
                        elif request.get("mask_diversity_result"):
                            result = {"ok": True, "candidate_count": len(ids), "masked": True}
                        else:
                            groups = {}
                            for cid in ids:
                                groups.setdefault(request["candidate_scaffolds"][cid], []).append(cid)
                            result = {"ok": True, "candidate_count": len(ids), "scaffold_count": len(groups),
                                      "repeated_groups": [members for members in groups.values() if len(members) > 1]}
                        result = facts.register_tool_result(name, ids, result, catalogue)
                elif name == "PLAN_NEXT_ROUND":
                    if mixed_plan:
                        result = {"ok": False, "error": "Read optional tool results before submitting a plan"}
                    else:
                        hypothesis = args.get("decision_hypothesis")
                        if isinstance(hypothesis, str):
                            args = {**args, "decision_hypothesis": hypothesis[:600]}
                        legacy, explanation = facts.split_explanation(args, catalogue)
                        plan = validate_plan(legacy, candidate_ids, request.get("parent_count", 24), mode,
                                             request.get("fixed_allocation"), request["candidate_scaffolds"],
                                             request["candidate_smiles"], request.get("max_parents_per_scaffold", 2),
                                             budget, rule_min, rule_max)
                        if mode == "allocation_only":
                            selected = parent_selector(plan["allocation"])
                            validate_plan({**legacy, "parent_ids": selected}, candidate_ids,
                                          request.get("parent_count", 24), "full", None,
                                          request["candidate_scaffolds"], request["candidate_smiles"],
                                          request.get("max_parents_per_scaffold", 2),
                                          budget, rule_min, rule_max)
                            plan["parent_ids"] = selected
                        selected_facts = facts.final_selection_record(plan["parent_ids"], request["candidate_scaffolds"])
                        plan.update(explanation)
                        plan["final_selection_facts"] = selected_facts
                        plan["selected_scaffold_count"] = selected_facts["selected_scaffold_count"]
                        plan["max_scaffold_multiplicity"] = selected_facts["max_scaffold_multiplicity"]
                        result = {"ok": True, "accepted": True,
                                  "selected_scaffold_count": selected_facts["selected_scaffold_count"]}
                else:
                    result = {"ok": False, "error": "Unknown tool"}
            except (PolicyError, ValueError, TypeError, KeyError) as exc:
                if name == "PLAN_NEXT_ROUND":
                    repairs += 1
                    plan = None
                detail = str(exc)
                if request.get("mask_diversity_result") and "scaffold" in detail.lower():
                    detail = "Selected parents violate the parent selection contract."
                result = {"ok": False, "error": type(exc).__name__, "detail": detail}
            records.append({"tool_name": name, "arguments": args, "tool_result": result})
            messages.append({"role": "tool", "tool_call_id": call["id"],
                             "content": json.dumps(result, ensure_ascii=False, separators=(",", ":"))})
        turns = state["turns"] + 1
        plan_only = state["plan_only"] or repeated or attempts >= optional_limit
        if plan_only and not state["plan_only"]:
            action = ("your own allocation; the executor selects parents" if mode == "allocation_only" else
                      "your own parent IDs; the executor fixes the allocation" if mode == "parent_only" else
                      "your own allocation and parent IDs")
            messages.append({"role": "user", "content":
                             "Evidence collection is complete. Submit PLAN_NEXT_ROUND with " + action +
                             ". No evidence tools remain available."})
        if not calls:
            messages.append({"role": "user", "content":
                             "Submit PLAN_NEXT_ROUND when ready; evidence tools are optional."})
        status = "PASS" if plan is not None else "NEEDS_RETRY" if turns >= maximum_turns or repairs > repair_limit else "RUNNING"
        transcript = state["transcript"] + [{"turn_index": state["turns"], "calls": records,
            "plan_accepted": plan is not None, "response_id": response.get("response_id"),
            "served_model": response.get("model"), "finish_reason": response.get("finish_reason")}]
        return {"messages": messages, "catalogue": catalogue, "tool_counts": dict(counts),
                "evidence_queries": seen, "evidence_executed": executed, "evidence_attempts": attempts,
                "repairs": repairs, "turns": turns, "plan": plan, "status": status,
                "plan_only": plan_only, "transcript": transcript}

    graph = StateGraph(DecisionState)
    graph.add_node("model", model)
    graph.add_node("tools", tools)
    graph.add_edge(START, "model")
    graph.add_edge("model", "tools")
    graph.add_conditional_edges("tools", lambda state: "model" if state["status"] == "RUNNING" else END)
    return graph.compile(checkpointer=checkpointer)


def decide(request, post_chat, inspect, *, checkpoint=None, parent_selector=None):
    initial = initial_state(request)

    def invoke(saver=None):
        graph = build_policy_graph(request, post_chat, inspect, parent_selector, saver)
        config = {"configurable": {"thread_id": "decision"},
                  "recursion_limit": 2 * request.get("maximum_turns", 12) + 3}
        snapshot = graph.get_state(config) if saver else None
        if snapshot and snapshot.values:
            if snapshot.values["input_digest"] != initial["input_digest"]:
                raise ValueError("checkpoint contains a different decision input; use a separate output")
            if snapshot.values.get("status") == "PASS":
                return snapshot.values
            if snapshot.next:
                return graph.invoke(None, config)
        return graph.invoke(initial, config)

    if checkpoint is None:
        state = invoke()
    else:
        checkpoint = Path(checkpoint)
        checkpoint.parent.mkdir(parents=True, exist_ok=True)
        with SqliteSaver.from_conn_string(str(checkpoint)) as saver:
            state = invoke(saver)
    audit = {key: state[key] for key in ("status", "turns", "repairs", "usage", "transcript", "tool_counts")}
    audit.update({"framework": "langgraph", "optional_evidence_executed": state["evidence_executed"],
                  "optional_evidence_attempts": state["evidence_attempts"], "api_key_stored": False})
    if state["status"] != "PASS":
        raise PolicyError("no valid plan within the decision budget", audit)
    return state["plan"], audit
