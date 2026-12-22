"""Prepare the twelve archived 2D depictions for Supplementary Fig. 31.
Optional regeneration with RDKit 2026.09.2. Input structures are read verbatim
from the frozen candidate table. No molecular search or predictions are run.
By default the script writes only to redrawn/quantum/.
"""
from pathlib import Path
import argparse
import csv
import hashlib
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.Scaffolds import MurckoScaffold

root=Path(__file__).resolve().parents[1]
def records(name):
    with (root/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def build(out):
    out.mkdir(parents=True,exist_ok=True)
    layers=out/'structures'
    layers.mkdir(exist_ok=True)
    selected=records('quantum/six_pair_link.csv')
    candidates=records('final_candidates.csv')
    rank_index={r['size_rank']:r for r in records('long_runs/representative_pairs.csv')}
    assert len(selected)==12
    assert len(set(r['candidate_id'] for r in selected))==12
    assert [(int(r['pair']),r['task']) for r in selected]==[(i,t) for i in range(1,7) for t in 'HT']
    rows=[]
    ref={}
    rotations=[0,0,0,0,0,0]
    for r in selected:
        pair=int(r['pair'])
        task=r['task']
        label=task+r['pair']
        rid=r['candidate_id']
        rank=rank_index[r['size_rank']]
        assert rank[task+'_id']==rid and int(rank['figure5_pair'])==pair
        entry,=[u for u in candidates if u['task']==task and u['candidate_id']==rid]
        assert entry['retained']=='1' and entry['fig4_size_rank']==r['size_rank']
        assert entry['fig4_candidate_id']==rid
        smi=entry['canonical_smiles']
        assert hashlib.sha256(smi.encode()).hexdigest()[:16]==rid
        mol=Chem.MolFromSmiles(smi)
        scaffold=entry['murcko_scaffold_smiles']
        assert MurckoScaffold.MurckoScaffoldSmiles(mol=mol,includeChirality=False)==scaffold
        if pair not in ref:
            template=Chem.MolFromSmiles(scaffold)
            rdDepictor.Compute2DCoords(template)
            ref[pair]=(scaffold,template,entry['group_id'])
        archived,template,gid=ref[pair]
        assert scaffold==archived and gid==entry['group_id']
        assert template.GetNumHeavyAtoms()==int(rank['scaffold_heavy_atoms'])
        match=dict(rdDepictor.GenerateDepictionMatching2DStructure(mol,template))
        assert len(match)==template.GetNumAtoms()
        for si,mi in match.items():
            assert (template.GetConformer().GetAtomPosition(si)-mol.GetConformer().GetAtomPosition(mi)).Length()<1e-6
        hb=[mol.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()],match[b.GetEndAtomIdx()]).GetIdx() for b in template.GetBonds()]
        assert len(hb)==template.GetNumBonds()
        # Share the orientation of the scaffold across each H/T pair.
        drawer=rdMolDraw2D.MolDraw2DSVG(600,454)
        opt=drawer.drawOptions()
        opt.padding=0.04
        opt.rotate=rotations[pair-1]
        opt.fixedBondLength=[38.65,45.9,52.3,43.9,44.7,38.4][pair-1]
        opt.fixedFontSize=32
        opt.bondLineWidth=3.0
        opt.multipleBondOffset=.157
        opt.singleColourBonds=True
        opt.useBWAtomPalette()
        opt.updateAtomPalette({7:(.085,.24,.56),8:(.71,.14,.095)})
        opt.fillHighlights=True
        opt.continuousHighlight=True
        opt.highlightBondWidthMultiplier=10
        opt.setHighlightColour((.69,.87,.85))
        opt.standardColoursForHighlightedAtoms=True
        drawer.DrawMolecule(mol,highlightAtoms=[],highlightBonds=hb)
        drawer.FinishDrawing()
        p,q=drawer.GetDrawCoords(match[0]),drawer.GetDrawCoords(match[next(v.GetIdx()for v in template.GetAtomWithIdx(0).GetNeighbors())])
        assert abs(((p.x-q.x)**2+(p.y-q.y)**2)**.5-1.5*opt.fixedBondLength)<.01
        svg=drawer.GetDrawingText()
        name='structures/'+label+'.svg'
        (out/name).write_text(svg,encoding='ascii',newline='\n')
        rows.append(dict(pair=pair,task=task,label=label,size_rank=r['size_rank'],candidate_code=entry['candidate_code'],
                         candidate_id=rid,group_id=gid,canonical_smiles=smi,murcko_scaffold_smiles=scaffold,
                         drawing='quantum/'+name))
    with (out/'six_pair_structures.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print('Checked and placed 12 selected molecules on six shared scaffolds.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=root/'redrawn'/'quantum')
    build(p.parse_args().out)

