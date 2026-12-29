"""Run from the repository root with python -m emdagent."""
import argparse
import os
from pathlib import Path
import sys

from .client import ChatClient
from .demo import SampleDeck, ScriptedPlanner
from .modifiers import ExampleModifier
from .storage import write_json
from .workflow import run, POLICIES


def main():
    parser = argparse.ArgumentParser(description="Run the public EMDagent demonstration")
    parser.add_argument("--planner", choices=["scripted", "deepseek"], default="scripted")
    parser.add_argument("--model", default="deepseek-flash", help="model name for the live provider")
    parser.add_argument("--policy", choices=POLICIES, default="full")
    parser.add_argument("--stmg", type=Path, metavar="WEIGHTS.npz", help="replace the demonstration deck with STMG")
    parser.add_argument("--seed", default=42, type=int)
    parser.add_argument("--rounds", default=4, type=int)
    parser.add_argument("--budget", default=16, type=int, help="requests per round")
    parser.add_argument("--output", type=Path, default=Path("runs/example.json"))
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output already exists, choose a new --output path")
    if args.output.suffix.lower() != ".json":
        parser.error("choose a .json output path")
    provider = ScriptedPlanner()
    if args.planner == "deepseek":
        if args.policy in ("single_pass", "deterministic") or args.rounds < 2:
            parser.error("live planning requires an iterative LLM policy with at least two rounds")
        if not os.environ.get("DEEPSEEK_API_KEY"):
            parser.error("set DEEPSEEK_API_KEY for live planning, or omit --planner deepseek for offline mode")
        print("Live planning sends demonstration data to DeepSeek and may incur charges.", file=sys.stderr)
        provider = ChatClient({"model": args.model, "base_url": "https://api.deepseek.com",
                               "transport_attempts_per_turn": 1})
    source = SampleDeck()
    if args.stmg is not None:
        import torch
        from .stmg.inference import STMG
        torch.set_num_threads(min(4, torch.get_num_threads()))
        source = STMG(args.stmg)
    result = run(modifier=ExampleModifier(), independent=source, post_chat=provider,
                 budget=args.budget, rounds=args.rounds, policy=args.policy, seed=args.seed)
    write_json(args.output, result)
    print("Workflow demo |", result["planner"], "|", result["independent"], "|", result["policy"])
    for row in result["rounds"]:
        print("Round {round} | requests {requested} | returned {returned} | passed {passes}".format(**row))
    print(f'Unique candidates {result["unique"]} | passed the example screen {result["passes"]}')
    print("Saved", args.output)


if __name__ == "__main__":
    main()
