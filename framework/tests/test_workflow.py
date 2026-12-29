import json
import os
import unittest
from unittest.mock import patch

import httpx

from emdagent import demo, selection
from emdagent.client import ChatClient
from emdagent.errors import PolicyError, ProviderError
from emdagent.modifiers import ExampleModifier, invoke
from emdagent.workflow import POLICIES, run


def example(**kw):
    return run(**{"modifier": ExampleModifier(), "independent": demo.SampleDeck(),
                  "post_chat": demo.ScriptedPlanner(), **kw})


class Stub:
    def __init__(self, result):
        self.result = result

    def modify(self, parents, budget, *, seed):
        return self.result


class ModifierTests(unittest.TestCase):
    def test_typed_contract(self):
        parents = demo.PARENTS
        self.assertEqual(len(parents), 24)
        got = invoke(ExampleModifier(), parents, 12, seed=23)
        self.assertEqual(len(got), 12)
        self.assertEqual(got, invoke(ExampleModifier(), parents, 12, seed=23))
        self.assertFalse(set(got) & set(parents))
        self.assertEqual(len(set(got)), len(got))

    def test_invalid_inputs(self):
        for parents, n in [(["CCC"], True), (["CC"], -1), (["CO", "OC"], 1),
                           (["C.C"], 1), ([""], 1), (["bad"], 1), ("CC", 2)]:
            with self.subTest(parents=parents, n=n), self.assertRaises((ValueError, TypeError)):
                invoke(ExampleModifier(), parents, n, seed=1)

    def test_invalid_returns(self):
        for value in (["CO", "OC"], ["CN", "CO", "CCC"], ["CC"], ["C.C"], ["bad"], None, "CO"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                invoke(Stub(value), ["CC"], 2, seed=1)

    def test_zero_budget_exhausted_stream_and_empty_list(self):
        self.assertEqual(invoke(Stub(None), demo.PARENTS, 0, seed=0), [])
        self.assertEqual(invoke(Stub(None), [], 12, seed=0), [])
        self.assertEqual(invoke(ExampleModifier(), ["CC"], 10, seed=0), ["CCC"])
        self.assertEqual(invoke(ExampleModifier(), ["C1CCCCC1"], 4, seed=1), [])

    def test_history_and_joint_credit(self):
        new, totals = selection.merge_new_candidates(
            [{"smiles": "CCC"}, {"smiles": "CCO"}], ["OCC", "CCO", "", "CCC"], {"CCC"}, 2)
        self.assertEqual(totals["invalid_by_source"]["t_u"], 1)
        self.assertEqual(totals["within_source_duplicates"]["t_u"], 1)
        self.assertEqual(totals["cross_source_new_overlap"], 1)
        self.assertEqual(totals["historical_duplicates"], {"rule": 1, "t_u": 1})
        self.assertEqual(len(new), 1)
        self.assertEqual(new[0]["sources"], ["rule", "t_u"])


class LoopTests(unittest.TestCase):
    def test_real_decision_graph_is_repeatable(self):
        with patch("httpx.Client.post", side_effect=AssertionError("offline run contacted network")):
            result = example()
            self.assertEqual(result, example())
        self.assertEqual(result["requested"], 64)
        self.assertEqual(len(result["rounds"]), 4)
        for row in result["rounds"][1:]:
            self.assertEqual(row["audit"]["status"], "PASS")
            self.assertEqual(row["audit"]["tool_counts"],
                             {"INSPECT_PARENT_POOL": 1, "ANALYZE_PARENT_DIVERSITY": 1, "PLAN_NEXT_ROUND": 1})
            self.assertEqual(len(set(row["plan"]["parent_ids"])), 24)
            self.assertEqual(row["plan"]["selection_authority"], "scripted_full")
            self.assertEqual(row["requested"], 16)
            self.assertEqual(row["plan"]["fallback_used"], False)
            self.assertAlmostEqual(sum(f["property_hit_credit"] for f in row["feedback"]), row["passes"])
            self.assertAlmostEqual(sum(f["new_prediction_credit"] for f in row["feedback"]),
                                   row["counts"]["new_unique_parseable"])
        self.assertTrue(any(r["sources"] != ["initial"] for r in result["rounds"][1]["menu"]))

    def test_policies_share_round_one(self):
        first = example(rounds=2, budget=7)["rounds"][0]
        for policy in POLICIES:
            with self.subTest(policy=policy):
                result = example(policy=policy, rounds=2, budget=7)
                self.assertEqual(result["requested"], 14)
                if policy != "single_pass":
                    self.assertEqual(result["rounds"][0], first)
                else:
                    self.assertEqual(len(result["rounds"]), 1)

    def test_shortfall_never_reassigned_in_benchmark(self):
        result = example(modifier=Stub([]), budget=8, rounds=2)
        self.assertEqual(result["rounds"][0]["modifier_shortfall"], 4)
        self.assertEqual(result["rounds"][0]["returned"], 4)
        self.assertEqual(result["rounds"][0]["counts"]["raw_rows_by_source"]["t_u"], 4)

    def test_wrong_independent_return_length(self):
        class Short:
            def sample(self, budget, *, seed):
                return []
        with self.assertRaisesRegex(ValueError, "one string"):
            example(independent=Short())

    def test_rejected_plan_can_be_repaired(self):
        class Once:
            def __init__(self):
                self.invalid = True

            def __call__(self, **kwargs):
                reply = demo.ScriptedPlanner()(**kwargs)
                call = reply["calls"][0]
                if call["function"]["name"] == "PLAN_NEXT_ROUND" and self.invalid:
                    self.invalid = False
                    args = json.loads(call["function"]["arguments"])
                    args["rule_requested"] = 500
                    call["function"]["arguments"] = json.dumps(args)
                    call["id"] = "bad-plan"
                return reply
        result = example(post_chat=Once(), rounds=2)
        self.assertEqual(result["rounds"][1]["audit"]["repairs"], 1)
        self.assertEqual(result["rounds"][1]["requested"], 16)

    def test_bad_parent_lists_and_unknown_evidence_stop(self):
        for failure in ("duplicate", "unknown", "evidence"):
            def provider(**kw):
                resp = demo.ScriptedPlanner()(**kw)
                fn = resp["calls"][0]["function"]
                if fn["name"] == "PLAN_NEXT_ROUND":
                    args = json.loads(fn["arguments"])
                    if failure == "duplicate":
                        args["parent_ids"][1] = args["parent_ids"][0]
                    elif failure == "unknown":
                        args["parent_ids"][1] = "out-of-pool"
                    else:
                        args["evidence_refs"].append("not-in-catalogue")
                    fn["arguments"] = json.dumps(args)
                return resp
            with self.subTest(failure=failure), self.assertRaises(PolicyError):
                example(post_chat=provider, rounds=2)

    def test_live_transport_contract_without_network_or_real_key(self):
        requests = []
        def reply(request):
            requests.append(request)
            payload = json.loads(request.content)
            fixture = demo.ScriptedPlanner()(**{k: payload[k] for k in ("messages", "tools", "tool_choice")})
            return httpx.Response(200, json={"choices": [{"message": fixture["message"]}], "model": "test"})
        provider = ChatClient({"model": "test", "base_url": "https://example.invalid"},
                              transport=httpx.MockTransport(reply))
        with patch.dict(os.environ, {"DEEPSEEK_API_KEY": "fake-in-memory-token"}):
            result = example(post_chat=provider, rounds=2)
        self.assertEqual(len(requests), 3)
        self.assertNotIn("fake-in-memory-token", json.dumps(result))
        with patch.dict(os.environ, {"DEEPSEEK_API_KEY": ""}), self.assertRaises(ProviderError):
            example(post_chat=provider, rounds=2)

    def test_no_silent_provider_fallback(self):
        with self.assertRaises(ValueError):
            example(post_chat=None)


if __name__ == "__main__":
    unittest.main()
