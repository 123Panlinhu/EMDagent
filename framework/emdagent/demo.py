"""Lightweight examples used to exercise the workflow without any network calls."""
import json
import random

from rdkit import Chem
from rdkit.Chem import Descriptors

from .modifiers import canonical
from .selection import candidate_id, scaffold_key

PARENTS = tuple(canonical(s) for s in (
    "CC", "CCC", "CCCC", "CC(C)C", "CC(C)(C)C", "CCCCC",
    "CCO", "CCCO", "CCCCO", "CC(O)C", "CCC(O)C", "CC(C)CO",
    "CCOC", "CCOCC", "COCCC", "COC(C)C", "COCCCC", "CCOCCC",
    "OCCO", "OCCCO", "OCCCCO", "OCC(O)C", "OCCOC", "OCCOCC",
))


class SampleDeck:
    """Draw independently from a small built-in deck. Repeats are intentional."""
    deck = tuple(dict.fromkeys(canonical("C" * i + mid + "C" * j)
                               for i in range(1, 7) for j in range(1, 6)
                               for mid in ("O", "C(O)", "C(C)", "OC(C)", "COCOC")))

    def sample(self, budget, *, seed):
        return random.Random(seed).choices(self.deck, k=budget)


def descriptors(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    weight = Descriptors.MolWt(mol)
    oxygens = sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms())
    eligible = (len(Chem.GetMolFrags(mol)) == 1 and
                all(a.GetSymbol() in ("C", "O") and not a.GetFormalCharge() and
                    not a.GetNumRadicalElectrons() for a in mol.GetAtoms()))
    margin = min((weight - 70) / 70, (130 - weight) / 130, oxygens - 1)
    if not eligible:
        margin = min(-1.0, margin)
    return {"eligible": eligible, "mol_weight": round(weight, 3), "oxygens": oxygens,
            "strict_hit": margin >= 0, "prediction_complete": True,
            "minimum_normalized_margin": margin, "maximum_normalized_deficit": max(-margin, 0.0)}


def screen(row):
    evidence = descriptors(row["canonical_smiles"])
    return dict(row, task_evidence=evidence, attribute_hit=evidence["strict_hit"])


def initial_pool():
    return [screen({"canonical_smiles": s, "candidate_id": candidate_id(s),
                    "sources": ["initial"], "first_round": 0}) for s in PARENTS]


def visible(row):
    return {"candidate_id": row["candidate_id"], "canonical_smiles": row["canonical_smiles"],
            "scaffold_key": scaffold_key(row["canonical_smiles"]), "sources": row["sources"],
            **row["task_evidence"]}


def _call(name, args, index):
    tool = {"id": "fixture-" + str(index), "type": "function",
            "function": {"name": name, "arguments": json.dumps(args)}}
    return {"message": {"role": "assistant", "content": None, "tool_calls": [tool]},
            "model": "scripted-fixture", "calls": [tool], "finish_reason": "tool_calls"}


class ScriptedPlanner:
    """A deterministic provider double for testing the actual model/tool graph."""
    def __call__(self, *, messages, tools, tool_choice):
        payload = json.loads(messages[1]["content"].split("\n", 1)[1])
        menu = payload["decision_pool"]
        ids = [item["candidate_id"] for item in menu[:24]]
        replies = [json.loads(m["content"]) for m in messages if m["role"] == "tool"]
        if not replies:
            return _call("INSPECT_PARENT_POOL", {"candidate_ids": ids[:3]}, 1)
        if len(replies) == 1:
            return _call("ANALYZE_PARENT_DIVERSITY", {"candidate_ids": ids}, 2)
        args = {"decision_hypothesis": "Keep complementary sources and test the leading parents.",
                "strategy_codes": ["SCAFFOLD_EXPLORATION", "SOURCE_REALLOCATION"],
                "evidence_refs": ["source:last_round:rule", "source:last_round:t_u",
                                  replies[0]["evidence"][0]["fact_id"], replies[1]["fact_id"]],
                "evidence_claims": []}
        fields = tools[-1]["function"]["parameters"]["properties"]
        if "parent_ids" in fields:
            args["parent_ids"] = ids
        if "rule_requested" in fields:
            recent = payload["fact_table"]
            # This heuristic only drives the offline test. Live planning uses the model's own choices.
            delta = (recent["source:last_round:rule"]["property_hit_yield_per_request"] -
                     recent["source:last_round:t_u"]["property_hit_yield_per_request"])
            args["rule_requested"] = round(payload["budget"] * (0.5 + 0.25 * delta))
        return _call("PLAN_NEXT_ROUND", args, 3)
