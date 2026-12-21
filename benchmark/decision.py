"""Paired sensitivity analyses for the decision policies.
Uses group sizes and workload counts only. Requires no molecular data.
"""
from pathlib import Path
import csv
import numpy as np

D = Path(__file__).resolve().parent
def read(name):
    with (D / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with (D / (name + '.csv')).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def key(r):
    return r['arm'], r['task'], int(r['seed_index'])

size = {key(r): tuple(map(int,r['sizes'].split())) for r in read('group_sizes')}
runs = {key(r): r for r in read('workload')}
assert len(runs)==len(size)==960 and runs.keys()==size.keys()
for k,lst in size.items():
    assert len(lst)==int(runs[k]['grouped']) and sum(lst)==int(runs[k]['qualified'])
    assert all(n>0 for n in lst)
ids = np.random.default_rng(20261213).integers(0,40,(10000,40))
def count(arm, cap):
    return np.array([[sum(min(n,cap) if cap else n for n in size[arm,t,i])
                      for t in 'HT'] for i in range(40)])
def wins(v):
    return {'wins':int((v>0).sum()),'ties':int((v==0).sum()),'losses':int((v<0).sum())}
def interval(x):
    return np.quantile(x,[0.025,0.975])

caps = []
part = []
for limit in (1,2,3,5,10,0):
    p,a,f,b = [count(arm,limit) for arm in ('parent_only','allocation_only','full','deterministic')]
    diff = p-a
    delta = diff.sum(axis=1)
    lo,hi = interval(delta[ids].mean(axis=1))
    caps.append(dict(cap=limit or 'all',parent=int(p.sum()),allocation=int(a.sum()),
        H=int(diff[:,0].sum()),T=int(diff[:,1].sum()),net=int(delta.sum()),
        mean=float(delta.mean()),lo=lo,hi=hi,**wins(delta)))
    if limit==1:
        group_delta=delta.copy()
    if limit in (1,0):
        num=(p-b).sum(axis=1)
        den=(f-b).sum(axis=1)
        draws=den[ids].sum(axis=1)
        valid=draws!=0
        lo,hi=interval(100*num[ids].sum(axis=1)[valid]/draws[valid])
        part.append(dict(outcome='groups' if limit else 'records',fixed=b.sum(),full=f.sum(),parent=p.sum(),
            numerator=int(num.sum()),denominator=int(den.sum()),retained=100*num.sum()/den.sum(),
            lo=lo,hi=hi,undefined=int((~valid).sum())))
extra=delta-group_delta
lo,hi=interval(extra[ids].mean(axis=1))
joint=[dict(more_on_both=int(((delta>0)&(group_delta>0)).sum()),
    net_records=delta.sum(),net_groups=group_delta.sum(),net_additional=extra.sum(),
    mean_additional=extra.mean(),lo=lo,hi=hi)]
for field in ('initial_attempts','later_attempts','prompt','completion','qualified','grouped'):
    def total(arm):
        return sum(int(r[field]) for k,r in runs.items() if k[0]==arm)
    joint[0]['net_'+field]=total('parent_only')-total('allocation_only')
assert joint[0]['net_records']==joint[0]['net_qualified']
assert joint[0]['net_groups']==joint[0]['net_grouped']
assert joint[0]['net_initial_attempts']==0
write('decision_caps',caps)
write('decision_retained',part)
write('decision_joint',joint)
print('Rebuilt decision comparisons using 40 matched seed indices.')

