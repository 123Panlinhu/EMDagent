"""Inference-only CPU adapter. The model receives a budget and a seed, never parents."""
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import torch
from rdkit import rdBase

from .decode import build_molecule, mol2smiles
from .extra_features import ExtraFeatures
from .extra_features_molecular import ExtraMolecularFeatures
from .flow_matching_utils import sample_discrete_feature_noise
from .noise_distribution import NoiseDistribution
from .rate_matrix import RateMatrixDesigner
from .steps import SamplingSteps
from .time_distorter import TimeDistorter
from .transformer_model import GraphTransformer


class STMG(SamplingSteps):
    def __init__(self, path):
        spec = json.loads(Path(__file__).with_name("spec.json").read_text(encoding="utf8"))
        net = spec.pop("network")
        settings = spec.pop("sampling")
        self.sha256 = spec.pop("weights_sha256")
        self.device = torch.device("cpu")
        self.cfg = SimpleNamespace(dataset=SimpleNamespace(**settings))
        self.steps = settings["sample_steps"]
        self.decoder = spec["atom_decoder"]
        self.node_counts = torch.distributions.Categorical(torch.tensor(spec.pop("node_probs")))
        for name in ("node_types", "edge_types"):
            spec[name] = torch.tensor(spec[name])
        info = SimpleNamespace(**spec)
        self.extra_features = ExtraFeatures(net["extra_features"], net["rrwp_steps"], info)
        self.domain_features = ExtraMolecularFeatures(info)
        self.noise_dist = NoiseDistribution(net["transition"], info)
        self.limit_dist = self.noise_dist.get_limit_dist()
        self.distortion = settings["time_distortion"]
        self.timer = TimeDistorter(self.distortion, self.distortion)
        self.rate_matrix_designer = RateMatrixDesigner(
            settings["rdb"], settings["rdb_crit"], settings["eta"], settings["omega"], self.limit_dist
        )
        with torch.random.fork_rng(devices=[]):
            self.model = GraphTransformer(
                net["n_layers"], info.input_dims, net["hidden_mlp_dims"], net["hidden_dims"],
                info.output_dims, torch.nn.ReLU(), torch.nn.ReLU()
            )
        with Path(path).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != self.sha256:
                raise ValueError("STMG weight digest differs from the release manifest")
            stream.seek(0)
            with np.load(stream, allow_pickle=False) as arrays:
                self.model.load_state_dict({k: torch.from_numpy(arrays[k]) for k in arrays.files}, strict=True)
        self.model.eval()

    def _batch(self, size):
        n = self.node_counts.sample((size,))
        mask = torch.arange(int(n.max())).unsqueeze(0) < n.unsqueeze(1)
        state = sample_discrete_feature_noise(self.limit_dist, mask)
        for step in range(self.steps):
            tick = torch.full((size, 1), step, dtype=state.y.dtype)
            t = self.timer.sample_ft(tick / self.steps, self.distortion)
            s = self.timer.sample_ft((tick + 1) / self.steps, self.distortion)
            state, _ = self.sample_p_zs_given_zt(t, s, state.X, state.E, state.y, mask)
        graphs = state.mask(mask, collapse=True)
        out = []
        with rdBase.BlockLogs():
            for i, width in enumerate(n.tolist()):
                try:
                    mol = build_molecule(graphs.X[i, :width], graphs.E[i, :width, :width], self.decoder)
                    text = mol2smiles(mol)
                except (RuntimeError, ValueError):
                    text = None
                # Preserve one slot per draw so that invalid draws count towards the budget.
                out.append(text or "")
        return out

    @torch.inference_mode()
    def sample(self, budget: int, *, seed: int) -> list[str]:
        if type(budget) is not int or budget < 0:
            raise ValueError("expected a non-negative integer budget")
        with torch.random.fork_rng(devices=[]):
            torch.random.default_generator.manual_seed(seed)
            return [s for start in range(0, budget, 8)
                    for s in self._batch(min(8, budget - start))]
