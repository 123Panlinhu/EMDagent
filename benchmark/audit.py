"""Recalculate workload and elapsed time using de-identified run summaries."""
from pathlib import Path
import csv, numpy as np
D=Path(__file__).resolve().parent
def read(n):
    with (D/(n+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def save(n,data):
    with (D/(n+'.csv')).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def sample(x):
    return np.percentile(x,[2.5,97.5])
rng=np.random.default_rng(20261217)
# Start from the archived random stream at the workload analysis.
rng.bit_generator.state = {'bit_generator': 'PCG64', 'state': {'state': 137932114485296184178866734710216479486, 'inc': 121950055938374774243281695843871738193}, 'has_uint32': 0, 'uinteger': 3002641966}
def k(r):return r['task'],int(r['seed_index']),r['arm']
ref={k(r):r for r in read('counts')}
w=read('workload')
assert len(ref)==len(w)==len(set(k(r) for r in w))==960
assert all(all(r[h]==v for h,v in ref[k(r)].items()) for r in w)
arms=list(dict.fromkeys(r['arm'] for r in w))
for t in 'HT':
    for i in range(40):
        assert len({z['initial_attempts'] for z in w if k(z)[:2]==(t,i) and z['arm']!='htvs'})==1
records=[];paired=[]
draw=rng.integers(0,40,size=(20000,40))
for task in ['H','T','HT']:
    block={}
    for arm in arms:
        selected=[r for r in w if r['task'] in task and r['arm']==arm]
        def sums(field):
            return np.bincount([int(r['seed_index']) for r in selected],weights=[int(r[field]) for r in selected],minlength=40).astype(int)
        q=sums('qualified')
        p=sums('initial_attempts')+sums('later_attempts')
        assert (p>0).all() and (p>=q).all()
        tok=sums('prompt')+sums('completion')
        block[arm]=np.stack([q,p,tok],axis=1)
        records.append(dict(task=task,arm=arm,runs=len(selected),qualified=q.sum(),attempts=p.sum(),first=sums('initial_attempts').sum(),
                         prompt=sums('prompt').sum(),completion=sums('completion').sum(),tokens=tok.sum(),turns=sums('turns').sum(),
                         tokens_per_run=tok.sum()/len(selected),per_1000=1000*q.sum()/p.sum(),tokens_per_record=tok.sum()/q.sum()))
    def ratio(z):return z[...,0]*1000/z[...,1]
    f=block['full']
    for arm,z in block.items():
        if arm=='full':continue
        lo,hi=sample(ratio(f[draw].sum(axis=1))-ratio(z[draw].sum(axis=1)))
        delta=f.sum(axis=0)-z.sum(axis=0)
        paired.append(dict(task=task,comparator=arm,net_records=delta[0],net_attempts=delta[1],net_tokens=delta[2],
                        delta_per_1000=ratio(f.sum(axis=0))-ratio(z.sum(axis=0)),low=lo,high=hi,
                        extra_tokens_per_net_record=delta[2]/delta[0] if delta[0]>0 and delta[2]>=0 else ''))
save('workload_summary',records);save('workload_contrasts',paired)
windows=read('timing_windows')
W={k(r):r for r in windows}
assert len(W)==len(windows)==937
assert all(k(r) in ref for r in windows)
times=[];parts=[]
def trow(kind,label,vals,n_h):
    y=np.asarray(vals)/60
    l,med,h=np.percentile(y,[25,50,75])
    times.append(dict(comparison=kind,measure=label,n=len(y),task_H=n_h,median_min=med,q1_min=l,q3_min=h,positive=int((y>0).sum())))
for g in ['feedback','factorial','hybrid','htvs_gpu','htvs_cpu']:
    jobs={(r['task'],r['seed_index']):int(r['block_seconds']) for r in windows if r['block']==g}
    trow('scheduler',g,list(jobs.values()),sum(t=='H' for t,i in jobs))
for t in 'HT':
    for i in range(40):
        a=W.get((t,i,'full')); b=W.get((t,i,'deterministic'))
        if not (a and b):continue
        p=float(a['common_seconds']);f=float(a['stage_seconds']);d=float(b['stage_seconds'])+p
        assert 0<p<min(f,d)
        parts.append(dict(task=t,seed_index=i,common_s=p,full_s=f,fixed_s=d,paired_diff_s=f-d,
                          same_resources=int(a['node']==b['node'] and a['cpus']==b['cpus'])))
assert len(parts)==74
for kind in ['matched','same_node_cpus']:
    z=[r for r in parts if kind=='matched' or r['same_resources']]
    for label in ['common_s','full_s','fixed_s','paired_diff_s']:
        trow(kind,label,[r[label] for r in z],sum(r['task']=='H' for r in z))
save('time_pairs',parts);save('time_summary',times)
print('Checked 960 run summaries and 74 paired time windows.')
