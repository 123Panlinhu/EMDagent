# SPDX-License-Identifier: MIT
"""Public extension point. No study rule definitions or dependencies live here."""
from itertools import islice
from typing import Protocol, Sequence

from rdkit import Chem, rdBase


class ParentModifier(Protocol):
    def modify(self, parents: Sequence[str], budget: int, *, seed: int) -> list[str]:
        """Return at most budget distinct, canonical proposals from the ordered parents."""
        ...


def canonical(text: str) -> str:
    if not isinstance(text, str) or not text or any(c.isspace() for c in text):
        raise ValueError("expected one SMILES string without whitespace")
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text)
    if not mol or not mol.GetNumAtoms() or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("expected a valid connected molecule")
    return Chem.MolToSmiles(mol, canonical=True)


def invoke(modifier: ParentModifier, parents: Sequence[str], budget: int, *, seed: int) -> list[str]:
    """Validate both sides of the public API. Only the planner fixes the parent count."""
    if type(budget) is not int or budget < 0 or type(seed) is not int:
        raise ValueError("budget must be a nonnegative integer and seed must be an integer")
    if isinstance(parents, (str, bytes)):
        raise TypeError("pass a sequence of SMILES, not one string")
    inputs = tuple(canonical(p) for p in parents)
    if len(set(inputs)) != len(inputs):
        raise ValueError("duplicate parent molecules")
    if not budget or not inputs:
        return []
    result = modifier.modify(inputs, budget, seed=seed)
    if not isinstance(result, list) or len(result) > budget:
        raise ValueError("modifier must return a list within the request budget")
    clean = [canonical(item) for item in result]
    if len(set(clean)) != len(clean):
        raise ValueError("modifier returned duplicate molecules")
    if set(inputs).intersection(clean):
        raise ValueError("modifier returned an unchanged input")
    return clean


class ExampleModifier:
    """One illustration on simple carbon/oxygen chains. This is not the study engine."""

    @staticmethod
    def _edits(parent):
        mol = Chem.MolFromSmiles(parent)
        if mol.GetRingInfo().NumRings() or any(
            a.GetSymbol() not in ("C", "O") or a.GetFormalCharge() or a.GetNumRadicalElectrons()
            for a in mol.GetAtoms()
        ) or any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()):
            return
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() != 6 or not atom.GetNumImplicitHs():
                continue
            graph = Chem.RWMol(mol)
            end = graph.AddAtom(Chem.Atom("C"))
            graph.AddBond(atom.GetIdx(), end, Chem.BondType.SINGLE)
            if Chem.SanitizeMol(graph, catchErrors=True) == Chem.SanitizeFlags.SANITIZE_NONE:
                yield Chem.MolToSmiles(graph)

    def modify(self, parents, budget, *, seed):
        # Take one distinct edit from each parent per pass. This example is deterministic.
        def proposals():
            seen = set(parents)
            streams = [self._edits(p) for p in parents]
            while streams:
                active = []
                for stream in streams:
                    item = next((s for s in stream if s not in seen), None)
                    if item is not None:
                        active.append(stream)
                        seen.add(item)
                        yield item
                streams = active

        return list(islice(proposals(), budget))
