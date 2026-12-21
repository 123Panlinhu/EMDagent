"""Aggregate the linked quantum archive. Only aggregate data are distributed.
Optional local rebuild with the upstream inputs:
python summarise.py molecule_level_dataset.csv records.csv OUTPUT_FOLDER
"""
import numpy as np
import csv, sys, itertools
from collections import Counter, defaultdict
from pathlib import Path

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def run(archive, mapping, dest):
    dest.mkdir(exist_ok=True,parents=True)
    def save(name, header, values):
        with (dest / (name+'.csv')).open('w',newline='',encoding='utf-8-sig')as f:
            writer=csv.writer(f)
            writer.writerow(header)
            writer.writerows(values)
    selected={x['log_sha256'] for x in read(mapping)}
    x=[r for r in read(archive) if r['sha256'] in selected]
    assert len(x)==len(selected)==len({t['canonical_smiles']for t in x})==1551
    keys=['carbon_nitro_count','amino_count','nitramine_count','n_oxide_count','nitrate_ester_count']
    def profile(r):
        return tuple(int(r[k]) for k in keys)
    def types(r):
        return tuple(bool(v) for v in profile(r))
    def size(r):
        return (int(r['heavy_atom_count']),int(r['ring_count']))
    groups=defaultdict(list)
    for r in x:
        if size(r)[1]>0:
            groups[r['murcko_scaffold']].append(r)
    recurring=[members for members in groups.values() if len(members)>1]
    repeat=[r for members in recurring for r in members]
    assert (len(groups),len(recurring),len(repeat))==(643,224,1062)
    matched={}
    summaries=[]
    for j,members in enumerate(recurring,1):
        allpairs=list(itertools.combinations(members,2))
        pairs=[(a,b) for a,b in allpairs if size(a)==size(b)]
        within={t['sha256']:t for ab in pairs for t in ab}
        matched.update(within)
        def classify(pairs):
            if not pairs:return 'ineligible'
            if any(types(a)!=types(b) for a,b in pairs):return 'different_types'
            if any(profile(a)!=profile(b) for a,b in pairs):return 'counts_only'
            return 'same_profile'
        summaries.append([j,len(members),len(allpairs),classify(allpairs),len(within),len(pairs),classify(pairs)])
    save('family_profiles',['family','members','pairs','all_class','matched_members','matched_pairs','matched_class'],summaries)
    save('family_classes',['comparison','families','different_types','counts_only','same_profile'],
         [[label,sum(row[pos]!='ineligible'for row in summaries)]+[sum(row[pos]==k for row in summaries)for k in ['different_types','counts_only','same_profile']]for label,pos in [('All',3),('Matched',6)]])
    sizes=Counter(size(r)[0]for r in x)
    rings=Counter(size(r)[1]for r in x)
    save('structural_counts',['descriptor','value','molecules'],
         [(k,i,counts[i])for k,counts in [('heavy_atoms',sizes),('rings',rings)] for i in range(min(counts),max(counts)+1)])
    save('group_counts',['motif','none','one','two_or_more','any','occurrences'],
         [[k,sum(v==0 for v in arr),sum(v==1 for v in arr),sum(v>1 for v in arr),sum(v>0 for v in arr),sum(arr)]for k in keys for arr in [[int(r[k])for r in x]]])
    assert len(matched)==531
    measures=['heavy_atom_count','n_N','n_O','homo_eV','lumo_eV','gap_eV','dipole_debye']
    colnames=['All molecules','Recurring scaffolds','Size-matched pairs']
    labels=['Heavy atoms','N atoms','O atoms','HOMO (eV)','LUMO (eV)','HOMO–LUMO gap (eV)','Dipole moment (D)']
    quant=[];display=[]
    for metric,label in zip(measures,labels):
        fmt='.0f' if metric in measures[:3] else '.2f'
        row=[label]
        for name,pop in zip(colnames,[x,repeat,list(matched.values())]):
            values=np.asarray([float(r[metric])for r in pop])
            assert np.isfinite(values).all()
            q=np.quantile(values,[0,.25,.5,.75,1],method='linear')
            quant.append([metric,name,len(pop),*q])
            lo,mid,hi=[format(v,fmt).replace('-','−')for v in q[1:4]]
            row.append(f'{mid} ({lo}, {hi})')
        display.append(row)
    save('descriptor_summary',['descriptor','population','n','min','q1','median','q3','max'],quant)
    save('composition_display',['Measure']+[s+' (n = '+v+')'for s,v in zip(['All molecules','Recurring','Size-matched'],['1,551','1,062','531'])],display)
if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
