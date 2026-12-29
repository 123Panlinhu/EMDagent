import importlib.util
import os
from pathlib import Path
import tempfile
import unittest

path = Path(os.getenv("STMG_WEIGHTS", "weights/stmg.npz"))


@unittest.skipUnless(path.is_file() and importlib.util.find_spec("torch") and importlib.util.find_spec("scipy"),
                     "optional STMG weights and runtime required")
class InferenceTests(unittest.TestCase):
    def test_weights_replay_and_integration(self):
        import torch
        from emdagent.demo import ScriptedPlanner
        from emdagent.modifiers import ExampleModifier
        from emdagent.stmg.inference import STMG
        from emdagent.workflow import run

        old_threads = torch.get_num_threads()
        self.addCleanup(torch.set_num_threads, old_threads)
        torch.set_num_threads(min(old_threads, 3))
        with tempfile.TemporaryDirectory() as d:
            empty = Path(d) / "wrong.npz"
            empty.write_bytes(b"bad file")
            with self.assertRaisesRegex(ValueError, "digest"):
                STMG(empty)
        before = torch.random.get_rng_state()
        model = STMG(path)
        first = model.sample(3, seed=42)
        self.assertEqual(len(first), 3)
        self.assertTrue(any(first))
        self.assertEqual(first, model.sample(3, seed=42))
        self.assertTrue(torch.equal(before, torch.random.get_rng_state()))
        self.assertEqual(model.sample(0, seed=1), [])
        result = run(modifier=ExampleModifier(), independent=model, post_chat=ScriptedPlanner(),
                     policy="full", rounds=2, budget=4)
        self.assertEqual(result["independent"], "STMG")
        self.assertEqual(result["requested"], 8)
        self.assertEqual(result["rounds"][1]["audit"]["status"], "PASS")
