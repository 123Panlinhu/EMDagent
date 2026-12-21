"""Reproduce the EMDagent matched-run analyses. No molecular inputs or external services."""
from pathlib import Path
import csv
import numpy as np

D = Path(__file__).resolve().parent
def write(name, results):
    with (D / name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=results[0])
        w.writeheader()
        w.writerows(results)

with (D / 'counts.csv').open(encoding='utf-8-sig') as f:
    records = list(csv.DictReader(f))
columns = ('requests','returns','qualified','grouped')
raw = {(r['arm'], r['task'], int(r['seed_index'])): np.array([int(r[k]) for k in columns]) for r in records}
arms = sorted({r['arm'] for r in records})
N = 40
assert len(records) == len(raw) == 960 and len(arms) == 12
assert all(n == 4096 and n >= r >= q >= g >= 0 for n,r,q,g in raw.values())
def block(a,task):
    return np.stack([sum(raw[a,t,i] for t in task) for i in range(N)])

# Draw each matched seed as a unit. Each draw retains both tasks and all arms.
point = np.random.default_rng(20261213).integers(0,N,size=(10000,N))
second = np.random.default_rng(20261216).integers(0,N,size=(50000,N))
def ci(boot):
    return np.quantile(boot,[0.025,0.975],axis=0)
def summary(y):
    lo,hi=ci(y[point].mean(axis=1))
    omit=(y.sum()-y)/(len(y)-1)
    return dict(mean=y.mean(),low=lo,high=hi,positive=int((y>0).sum()),ties=int((y==0).sum()),
                negative=int((y<0).sum()),leave1_min=omit.min(),leave1_max=omit.max())

totals, paired, decision, parts, ratios, joint = [], [], [], [], [], []
for task in ['H','T','HT']:
    data={a:block(a,task) for a in arms}
    f,g,p,u=[data[a][:,2:] for a in ['full','deterministic','parent_only','allocation_only']]
    for a,x in data.items():
        n,r,q,h=x.sum(axis=0)
        totals.append(dict(task=task,arm=a,requests=n,returns=r,records=q,groups=h,additional=q-h,
                     records_per_seed=q/N,groups_per_seed=h/N,records_per_1000=1000*q/r,groups_per_1000=1000*h/r))
        if a=='full':continue
        dq,dh=(f-x[:,2:]).T
        joint.append(dict(task=task,comparator=a,both_higher=int(((dq>0)&(dh>0)).sum()),
                  records_higher_only=int(((dq>0)&(dh<=0)).sum()),groups_higher_only=int(((dq<=0)&(dh>0)).sum()),
                  neither_higher=int(((dq<=0)&(dh<=0)).sum())))
        for key,y in [('records',dq),('groups',dh),('additional',dq-dh)]:
            paired.append(dict(task=task,comparator=a,metric=key,**summary(y)))
    # Factorial comparisons on additive counts per matched seed.
    for name,y in [('parents_vs_fixed',p-g),('allocation_vs_fixed',u-g),('parents_vs_allocation',p-u),
                   ('full_vs_parents',f-p),('full_vs_allocation',f-u),('interaction',f-p-u+g),
                   ('average_parent_effect',((p-g)+(f-u))/2),('average_allocation_effect',((u-g)+(f-p))/2)]:
        for k,col in enumerate(('records','groups')):
            decision.append(dict(task=task,contrast=name,metric=col,**summary(y[:,k])))
    h=data['htvs'][:,2:]
    base=f-h
    for label,num,den in [('additional_fraction_vs_htvs',base[:,0]-base[:,1],base[:,0]),
                          ('parent_only_gain_fraction',(p-g)[:,0],(f-g)[:,0]),
                          ('gain_vs_htvs',base[:,0],h[:,0]),('gain_vs_fixed',(f-g)[:,0],g[:,0])]:
        a,b=num[point].sum(axis=1),den[point].sum(axis=1)
        ok=b!=0
        lo,hi=ci(100*a[ok]/b[ok])
        omit=100*(num.sum()-num)/(den.sum()-den)
        ratios.append(dict(task=task,estimand=label,numerator=num.sum(),denominator=den.sum(),
                    percent=100*num.sum()/den.sum(),low_percent=lo,high_percent=hi,
                    leave1_min=omit.min(),leave1_max=omit.max(),excluded_zero_denominators=int((~ok).sum())))
    if task=='HT':
        # A single simultaneous family of 11 policy comparisons x 2 outcomes.
        names=[(a,c) for a in arms if a!='full' for c in ('records','groups')]
        diff=np.column_stack([f-data[a][:,2:] for a in arms if a!='full'])
        centre=diff.mean(axis=0)
        se=diff.std(axis=0,ddof=1)/np.sqrt(N)
        assert (se>0).all()
        sample=np.concatenate([diff[chunk].mean(axis=1) for chunk in np.array_split(second,50)])
        peak=np.max(np.abs((sample-centre)/se),axis=1)
        cutoff=np.quantile(peak,0.95)
        for (a,c),mean,err in zip(names,centre,se):
            parts.append(dict(comparator=a,metric=c,mean=mean,se=err,critical_value=cutoff,
                           simultaneous_low=mean-cutoff*err,simultaneous_high=mean+cutoff*err))
for filename, rows in [('policy_totals',totals),('paired',paired),('factorial',decision),
       ('simultaneous',parts),('ratios',ratios),('joint_counts',joint)]:
    write(filename+'.csv',rows)
print("Verified 960 matched run summaries. Wrote six CSV files.")

# Size sensitivity uses frequencies only. No structures or molecular identifiers are needed.
with (D/'group_sizes.csv').open(encoding='utf-8-sig') as f:
    sizes = {(r['arm'],r['task'],int(r['seed_index'])):[int(z) for z in r['sizes'].split()] for r in csv.DictReader(f)}
assert set(sizes)==set(raw)
for k,v in sizes.items():
    assert len(v)==raw[k][3] and sum(v)==raw[k][2] and all(y>=1 for y in v)
capdata=[]
for task in ('H','T','HT'):
    for cap in (1,2,3,5,10,0):
        score={a:np.array([sum((min(z,cap) if cap else z) for t in task for z in sizes[a,t,j]) for j in range(N)]) for a in arms}
        for a in arms:
            capdata.append(dict(task=task,cap=cap or 'all',arm=a,pooled=int(score[a].sum()),
                               **summary(score['full']-score[a])))
write('group_cap.csv',capdata)
with (D/'library_by_seed.csv').open(encoding='utf-8-sig') as f:
    entry={(r['arm'],r['task'],int(r['seed_index'])):r for r in csv.DictReader(f)}
assert set(entry)==set(raw)
labels=['qc','other','acyclic']
for k,r in entry.items():
    assert all(sum(int(r[g+'_'+col]) for g in labels)==int(r[col])==raw[k][j+2]
            for j,col in enumerate(('records','groups')))
with (D/'library_totals.csv').open(encoding='utf-8-sig') as f:
    libsummary={(r['arm'],r['task'].replace('H_plus_T','HT')):r for r in csv.DictReader(f)}
effect=[]
for task in ('H','T','HT'):
    for label in labels:
        for outcome in ('records','groups','extra'):
            field=label+'_'+outcome
            vals={a:np.array([sum(int(entry[a,t,i][field]) for t in task) for i in range(N)]) for a in arms}
            for a in arms:
                assert vals[a].sum()==int(libsummary[a,task][field])
                effect.append(dict(task=task,stratum=label,metric=outcome,arm=a,pooled=int(vals[a].sum()),
                                  **summary(vals['full']-vals[a])))
write('library_contrasts.csv',effect)
print('Group sizes and library counts agree with all run totals. Wrote two additional CSV files.')

