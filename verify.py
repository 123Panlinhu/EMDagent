"""Verify SI aggregates in place and reproduce the 4 scaffold-level interval analyses.
Use Python 3 with NumPy. This script reads local summaries only.
"""
from pathlib import Path
from zipfile import ZipFile
import io
import csv,hashlib,json,numpy as np
root=Path(__file__).resolve().parent
if not __debug__:
 raise RuntimeError("Verification uses assertions. Run Python without -O or -OO.")
def read(name):
 if name.startswith('display_values/'):
  with ZipFile(root/'supplementary_outputs.zip') as archive:
   return list(csv.DictReader(io.StringIO(archive.read(name).decode('utf-8-sig'))))
 with (root/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def get(name):return json.loads((root/name).read_text(encoding='utf-8-sig'))
manifest = (root/'MANIFEST.sha256').read_text(encoding='utf-8').splitlines()
for line in manifest:
 chk,name=line.split('  ',1)
 assert hashlib.sha256((root/name).read_bytes()).hexdigest()==chk,name
print(f"Checked {len(manifest)} file digests.")
counts={(a['arm'],a['task'],int(a['seed_index'])):(int(a['qualified']),int(a['grouped']))for a in read('benchmark/counts.csv')}
assert len(counts)==960
def val(i,policy):return np.sum([counts[policy,k,i]for k in 'HT'],axis=0)
pairs=[]
for i in range(40):
 y=val(i,'parent_only')-val(i,'allocation_only')
 w=val(i,'full')-val(i,'htvs')
 pairs.append([i,*w,*y])
assert np.array_equal(np.array(pairs),np.loadtxt(root/'benchmark/seed_contrasts.csv',skiprows=1,delimiter=','))
assert sum(t[1]>0 and t[2]>0 for t in pairs)==27
assert sum(t[3]>0 and t[4]>0 for t in pairs)==30
times=read('benchmark/time_pairs.csv')
assert len(times)==74 and sum(int(t['same_resources']) for t in times)==16
assert abs(np.median([float(t['paired_diff_s'])/60 for t in times])-2.09)<.005
raw=get('long_runs/out.json')
groups=read('long_runs/retained_first_seen.csv')
for row in read('long_runs/retention.csv'):
 k=row['task']
 assert raw[k]['n']==int(row['unique_molecules'])
 assert raw['metadata'][k]['returned']==int(row['returns'])==1000000
 assert sum(int(r['scaffolds_retained'])for r in groups if r['task']==k)==int(row['retained_cyclic'])
 assert sum(int(r['scaffolds_retained'])for r in groups if r['task']==k and int(r['round'])>75)=={'H':214,'T':181}[k]
for k in ('H','T','HT'):
 block=[t for t in read('long_runs/by_25_rounds.csv') if t['set']==k]
 assert sum(int(r['added_absent']) for r in block)==raw[k]['unlisted_sc']
 assert sum(int(r['added_unique']) for r in block)==raw[k]['n']
assert raw['HT']['listed_sc']==431 and raw['ref']['scaffolds']==740 and raw['HT']['n']==886337
assert raw['HT']['sc_cum'][-1]-raw['HT']['known_sc_cum'][-1]==366257
assert raw['HT']['ref_to_search']['counts'][50]==1644 and raw['HT']['search_to_ref']['counts'][50]==81003
s=get('long_runs/shared_summary.json')['shared']
assert s['only_h']+s['only_t']+s['pair']==s['union']==1394
assert s['union']+s['neither']==s['rings']==33101
c=read('long_runs/shared_counts.csv')
assert len(c)==s['pair']==56 and sum(max(int(r['H_records']),int(r['T_records']))>1 for r in c)==37
for name,n in [('H_records',173),('T_records',127)]: assert sum(int(r[name]) for r in c)==n
e=read('quantum/pair_differences.csv')
assert len(e)==6
for r in e:
 h,l=float(r['d_HOMO_eV']),float(r['d_LUMO_eV'])
 assert abs((h+l)/2-float(r['d_mid_eV']))<1e-7
 assert abs(l-h-float(r['d_gap_eV']))<1e-7
assert min(e,key=lambda r:abs(float(r['d_gap_eV'])))['pair']=='4'
print('Benchmark, trajectories and paired differences verified.')
data=np.load(root/'quantum/scaffold_means.npz',allow_pickle=False)
ref=read('quantum/comparisons.csv')
rng=np.random.default_rng(20261216)
sizes=data['members']
def stat(x):
 return np.r_[x[0],np.quantile(x[1:],[.025,.975])]
for subset,keep,name,count in [
 ('All recurring',sizes>=2,'full','counts'),
 ('Largest omitted',sizes<max(sizes),'full','counts'),
 ('Three or more',sizes>=3,'full','counts'),
 ('Size and rings matched',np.diag(data['matched'][0])==1,'matched','matched_counts')]:
 mat=data[name][:,keep][:,:,keep]
 total=data[count][keep][:,keep]
 n=int(keep.sum())
 boot=rng.multinomial(n,[1/n]*n,size=10000).astype(float)
 boot=np.vstack((np.ones(n),boot))
 def weight(a):
  r=a.copy();np.fill_diagonal(r,0)
  return boot @ np.diag(a),np.sum((boot @ r)*boot,axis=1)
 d1,d2=weight(mat[0])
 def means(g):
  a,b=weight(g);return a/d1,b/d2
 i,j=means(mat[1]); b,c=means(mat[2]); f,g=means(mat[3])
 x=1-f/g;y=1-b/c
 ans=dict(same=i,cross=j,diff=i-j,mid0=b,mid1=c,gap0=f,gap1=g,mid=y,gap=x,contrast=x-y)
 subsetrows=[r for r in ref if r['subset']==subset]
 assert len(subsetrows)==len(ans)
 for r in subsetrows:
  assert int(r['scaffolds'])==n and int(r['within_pairs'])==np.trace(total)
  assert int(r['between_pairs'])==total.sum()-np.trace(total)
  assert int(r['distinct_scaffold_pairs'])==int(d2[0]/2)
  assert np.allclose(stat(ans[r['metric']]),[float(r[k])for k in ['estimate','lower_95','upper_95']],atol=1e-8,rtol=0)
 print(subset,'verified')
index=read('source_index.csv')
expected_exhibits = {f'Supplementary Fig. {i}' for i in range(1, 33)}
expected_exhibits.update(f'Supplementary Table {i}' for i in range(1, 22))
assert len(index) == 53 and {r['exhibit'] for r in index} == expected_exhibits
with ZipFile(root/'supplementary_outputs.zip') as outputs, ZipFile(root/'supplementary_svg.zip') as vectors:
 assert vectors.testzip() is None and len(vectors.namelist())==31
 assert outputs.testzip() is None and len(outputs.namelist())==63
 for r in index:
  for colname in ['source_files','display_values']:
   for path in r[colname].split(' | '):
    if path: assert (root/path).is_file() or path in outputs.namelist(),path
 for n in range(1,32):
  for ext,archive in [('pdf',outputs),('svg',vectors)]:
   assert archive.getinfo('figures/FigS%02d.'%n+ext).file_size>1000
digests=read('transfer/agent_match.csv')
assert len(digests)==3 and len({r['sha256'] for r in digests})==1
assert digests[0]['sha256']==next(x['sha256'] for x in read('transfer/checkpoints.csv')if x['route']=='two_transfer')
for r in read('transfer/splits.csv'):
 assert sum(int(r[k])for k in ['train','validation','test'])==int(r['total'])
metrics={}
for route,m,n,o in [('one_transfer',1156,1099,1139),('two_transfer',1397,1335,1362)]:
 rows=[x for x in read('transfer/by_seed.csv')if x['route']==route]
 assert len(rows)==5 and all(int(r['attempts'])==512 for r in rows)
 assert [sum(int(r[k]) for r in rows)for k in ['attempts','valid','connected']]==[2560,m,n]
 metrics[route]={x['sample_seed']:int(x['valid']) for x in rows}
 means=[x for x in read('transfer/test_similarity.csv')if x['route']==route]
 aln=next(x for x in read('transfer/alignment.csv')if x['route']==route)
 assert len(means)==5 and sum(int(r['rdkit_connected']) for r in means)==o==int(aln['rdkit_connected'])
 assert int(aln['test_n'])==177
 assert abs(sum(int(r['rdkit_connected'])*float(r['nearest_test_mean']) for r in means)/o-float(aln['sample_to_test']))<1e-6
increments=[metrics['two_transfer'][k]-metrics['one_transfer'][k] for k in sorted(metrics['one_transfer'])]
assert increments==[43,56,38,49,55]
print('Five sampling pairs, two validity definitions, test similarity and model digests verified.')
rows=read('long_runs/shared_counts.csv')
members=[(int(r['H_records']),int(r['T_records']))for r in rows]
assert len(members)==56 and [sum(t) for t in zip(*members)]==[173,127]
assert [sum(((x>1),(y>1))==k for x,y in members)for k in [(0,0),(1,0),(0,1),(1,1)]]==[19,15,5,17]
assert get('long_runs/shared_summary.json')['shared']['delta']==dict(positive=56,zero=0,negative=0,median=0.11,q1=0.09,q3=0.13)
print('Shared families, table and figure sources and all 31 PDFs and 31 SVGs verified.')


# Molecular composition and the family comparison for Supplementary Fig. 8.
from collections import Counter
drows=read('quantum/structural_counts.csv')
groups=read('quantum/group_counts.csv')
families=read('quantum/family_profiles.csv')
summary=read('quantum/family_classes.csv')
q=read('quantum/descriptor_summary.csv')
display=read('display_values/composition.csv')
assert len(groups)==5 and len(families)==224 and len(summary)==2
for k in ['heavy_atoms','rings']:
 dist=[r for r in drows if r['descriptor']==k]
 assert sum(int(r['molecules'])for r in dist)==1551
 if k=='heavy_atoms':
  counts=np.repeat([int(r['value'])for r in dist],[int(r['molecules'])for r in dist])
  assert np.array_equal(np.percentile(counts,[0,25,50,75,100]),[5,14,18,24,64])
 else:assert int(dist[0]['molecules'])==70
for r in groups:
 assert int(r['one'])+int(r['two_or_more'])==int(r['any'])==1551-int(r['none'])
 assert int(r['occurrences'])>=int(r['one'])+2*int(r['two_or_more'])
for r in families:
 n=int(r['members'])
 assert n>=2 and int(r['pairs'])==n*(n-1)//2
 assert 0<=int(r['matched_members'])<=n
 assert (int(r['matched_pairs'])==0)==(r['matched_class']=='ineligible')
 assert int(r['matched_pairs'])<=int(r['pairs'])
assert [sum(int(r[k]) for r in families)for k in ['members','pairs','matched_members','matched_pairs']]==[1062,14208,531,1279]
for k,row in zip(['all_class','matched_class'],summary):
 hist=Counter(r[k] for r in families)
 assert sum(hist[t] for t in ['different_types','counts_only','same_profile'])==int(row['families'])
 assert all(hist[t]==int(row[t]) for t in ['different_types','counts_only','same_profile'])
for name,fld in [('All recurring','pairs'),('Size and rings matched','matched_pairs')]:
 line=next(r for r in read('quantum/comparisons.csv')if r['subset']==name)
 assert int(line['within_pairs'])==sum(int(r[fld])for r in families)
 assert int(line['scaffolds'])==sum(int(r[fld])>0 for r in families)
assert len(q)==21 and len(display)==7
for j,row in enumerate(display):
 for i,cell in enumerate(list(row.values())[1:]):
  a=q[3*j+i];assert int(a['n'])==[1551,1062,531][i]
  vals=[float(a[key])for key in ['min','q1','median','q3','max']]
  assert vals==sorted(vals) and np.isfinite(vals).all()
  lo,mid,hi=[format(v,'.0f' if j<3 else '.2f').replace('-','−')for v in vals[1:4]]
  assert cell==f'{mid} ({lo}, {hi})'
print('Structural distributions, 224 families, 85 matched families and 21 descriptor summaries verified.')

# Supplementary Figs. 16-20 and Tables 8-10
def near(x,y):
 assert abs(float(x)-float(y))<1e-8,(x,y)
training=read('transfer/training.csv')
selected=read('transfer/selected_epochs.csv')
t8=read('display_values/sampling_design.csv')
t9=read('display_values/three_routes.csv')
seeds=read('transfer/by_seed.csv')
cross=read('transfer/export_check.csv')
assert (len(training),len(selected),len(t8),len(t9),len(seeds),len(cross))==(24,2,2,3,15,15)
for j,key in enumerate(['scratch','one_transfer','two_transfer']):
 runs=[r for r in seeds if r['route']==key]
 assert [int(r['sample_seed']) for r in runs]==list(range(20260911,20260916))
 totals=[sum(int(r[k])for r in runs)for k in ['valid','connected','relaxed','relaxed_connected']]
 assert list(t9[j].values())[1:]==[f'{v:,} ({100*v/2560:.2f})'for v in totals]
 if j==0:continue
 logs=[r for r in training if r['route']==key]
 assert [int(t['epoch'])for t in logs]==list(range(4,60,5)) and all(int(t['attempts'])==128 for t in logs)
 assert [int(logs[-1][t])for t in ['valid','connected','relaxed','unique_relaxed','novel_target']]==[[54,49,59,59,58],[65,62,72,72,72]][j-1]
 assert max(logs,key=lambda t:int(t['valid']))['epoch']==['49','44'][j-1]
 choice=selected[j-1]
 assert choice['sha256']==next(t for t in read('transfer/checkpoints.csv') if t['route']==key)['sha256']
 at=next(t for t in logs if t['epoch']==choice['epoch'])
 assert list(t8[j-1].values())[1:]==[logs[-1]['valid']+'/128',choice['epoch'],at['valid']+'/128',f'{totals[0]:,}/2,560']
 ex={r['metric']:float(r[key])for r in cross}
 assert [ex[f]for f in ['requested_rows','valid_export_count','connected_export_count','eligible_export_count','unique_eligible_count','novel_common_union_count','unique_nonempty_scaffolds']]==[[128,58,53,49,49,47,45],[128,66,63,55,55,54,52]][j-1]
 near(ex['novel_common_union_count']/128,ex['eligible_unique_novel_yield'])
def changes(k):
 a,b=[[int(r[k])for r in seeds if r['route']==name]for name in ['one_transfer','two_transfer']]
 return [v-u for u,v in zip(a,b)]
assert changes('connected')==[40,52,37,56,51]
assert changes('relaxed_connected')==[28,53,33,53,40]
dd=read('predictors/paired_changes.csv')
grp=read('predictors/group_summary.csv')
sr=read('predictors/attribution_runs.csv')
tbl=read('display_values/descriptor_changes.csv')
assert (len(dd),len(sr),len(grp),len(tbl))==(21,14,7,7)
assert sum(float(x['mae_change_pct'])>0 for x in dd)==20
assert sum(float(x['r2_loss'])>0 for x in dd)==19
assert [(x['endpoint'],x['split'])for x in dd if float(x['mae_change_pct'])<0]==[('Density','66')]
for a,b in zip(grp,tbl):
 end=a['endpoint']
 rows=[r for r in dd if r['endpoint']==end]
 runs=[r for r in sr if r['endpoint']==end]
 assert [r['split']for r in rows]==['7','42','66'] and [r['seed']for r in runs]==['20260928','20260929']
 x=[float(r['mae_change_pct']) for r in rows]
 y=[float(r['r2_loss'])for r in rows]
 near(np.mean(x),a['mean_mae_change_pct']);near(np.mean(y),a['mean_r2_loss'])
 assert list(b.values())==[end,f"{int(rows[0]['n_train']):,}",f"{int(rows[0]['n_test']):,}",f'{np.mean(x):.1f}',f'{np.mean(y):.3f}',str(sum(v>0 for v in x))+'/3']
 u=np.array([[float(r[f]) for f in ['selected_sum','estate_sum']]for r in runs])
 for j,r in enumerate(runs):near(100*u[j,0]/u[j,:].sum(),r['selected_share_pct'])
 near(100*u[:,0].sum()/u.sum(),a['selected_share_pct'])
 near(100*u[:,1].sum()/u.sum(),a['estate_share_pct'])
print('Verified 24 training batches, two export summaries, three routes, 21 paired comparisons and 14 attribution runs.')

# Supplementary Figures 21 to 28
def fmt(n):return f"{int(n):,}"
def table_rows(key):
 return [list(x.values()) for x in read('display_values/'+key+'.csv')]
source_counts={(a['arm'],a['task'],int(a['seed_index'])):(int(a['qualified']),int(a['grouped']))for a in read('benchmark/counts.csv')}
def bc(t,a):
 return [source_counts[(a,t,i)][0]for i in range(40)]
names={'htvs':'HTVS','deterministic':'Fixed rules','allocation_only':'Allocation only','parent_only':'Parent only','no_source_feedback':'Feedback removed','permuted_source_feedback':'Feedback swapped','random_random':'Random','exp3_ucb':'EXP3/UCB','ts_ei':'TS/EI','ts_llm_parent':'TS/LLM','ucb1_diversity':'UCB1/diversity','full':'EMDagent'}
wk=read('benchmark/workload.csv')
changes2=read('benchmark/record_changes.csv')
assert len(changes2)==880
rows11=[]
for task in 'HT':
 for arm in ['htvs','deterministic','full']:
  block=[x for x in wk if x['arm']==arm and x['task']==task]
  assert len(block)==40 and sum(int(x['requests'])for x in block)==163840
  y=sum(bc(task,arm))
  att=sum(int(x['initial_attempts'])+int(x['later_attempts']) for x in block)
  assert y==sum(int(x['qualified'])for x in block)
  rows11.append([task,names[arm],fmt(sum(int(x['returns'])for x in block)),fmt(att),fmt(y),fmt(sum(source_counts[arm,task,i][1] for i in range(40))),f'{1000*y/att:.2f}'])
 for arm in names:
  if arm=='full':continue
  rr=[x for x in changes2 if x['task']==task and x['policy']==names[arm]]
  assert [int(x['seed_index'])for x in rr]==list(range(40))
  assert [int(x['difference'])for x in rr]==list(np.array(bc(task,'full'))-bc(task,arm))
assert table_rows('baseline_stages')==rows11
assert [np.median(bc(t,a))for t in 'HT' for a in ('htvs','deterministic','full')]==[25,33,43,14,12.5,29]
ss=read('benchmark/group_sizes.csv')
cc=read('benchmark/member_counts.csv')
for tblrow,arm in zip(table_rows('family_sizes'),['htvs','deterministic','allocation_only','parent_only','full','ts_llm_parent','exp3_ucb']):
 pooled=[]
 for task in 'HT':
  vals=[int(s) for r in ss if r['task']==task and r['arm']==arm for s in r['sizes'].split()]
  rr=[q for q in cc if q['task']==task and q['arm']==arm]
  assert [int(q['groups'])for q in rr]==[vals.count(i)for i in range(1,max(vals)+1)]
  assert all(int(q['records'])==int(q['members'])*int(q['groups']) for q in rr)
  assert sum(vals)==sum(bc(task,arm))
  pooled.extend(vals)
 assert tblrow==[names[arm]]+[fmt(z)for z in [len(pooled),pooled.count(1),sum(2<=x<=3 for x in pooled),sum(4<=x<=5 for x in pooled),sum(x>=6 for x in pooled),sum(x for x in pooled if x>=6)]]
 if arm in ('full','ts_llm_parent'):
  assert sum(x for x in pooled if x>=6)==1153
  assert sum(x for x in pooled if x>=10)==(641 if arm=='full'else 638)
blocks=read('long_runs/block_counts.csv')
rounds=read('long_runs/by_round.csv')
ret=read('long_runs/retained_first_seen.csv')
assert len(blocks)==8
for b0,r0 in zip(blocks,table_rows('new_by_block')):
 t=b0['task'];aa=int(b0['first']);bb=int(b0['last'])
 entries=[x for x in rounds if x['set']==t and aa<=int(x['round'])<=bb]
 assert len(entries)==25
 h=[sum(int(x[k])for x in entries) for k in ['added_unique','added_exact','added_listed','added_absent']]
 kept=sum(int(x['scaffolds_retained'])for x in ret if x['task']==t and aa<=int(x['round'])<=bb)
 assert int(b0['retained_first_seen'])==kept
 assert abs(1000*h[3]/h[0]-float(b0['per_1000']))<1e-5
 assert [int(b0['unique_added']),int(b0['absent_added'])]==[h[0],h[3]]
 assert r0==[t,str(aa)+'–'+str(bb)]+[fmt(x) for x in h+[kept]]
freq=read('long_runs/by_frequency.csv')
parts=read('long_runs/reference_intersections.csv')
for x in parts:
 a0=[p for p in freq if p['reference_molecules_per_scaffold']==x['size']]
 hh,tt,uu=[int(r['recovered_scaffolds']) for r in a0]
 total=int(a0[0]['reference_scaffolds'])
 assert [int(x[k])for k in ['h_only','shared','t_only','missed']]==[uu-tt,hh+tt-uu,uu-hh,total-uu]
 near(float(x['recovery_pct']),100*uu/total)
share=table_rows('archive_overlap')
for r1,key in zip(share,['valid_unique','exact_matches','generated_scaffolds','matched_scaffolds','absent_scaffolds']):
 hh,tt,uu=[int(x[key])for x in read('long_runs/summary.csv')]
 assert r1[1:]==[fmt(uu-tt),fmt(hh+tt-uu),fmt(uu-hh),fmt(uu)]
hs,ts=[int(x['retained_cyclic'])for x in read('long_runs/retention.csv')]
joint=len(read('long_runs/shared_counts.csv'))
assert share[-1][1:]==[fmt(hs-joint),fmt(joint),fmt(ts-joint),fmt(hs+ts-joint)]
qa=read('quantum/pair_values.csv');assert len(qa)==12
for a0,r0 in zip(qa,table_rows('six_pair_values')):
 fields=['homo_eV','lumo_eV','gap_eV','ESP_min_kcal_mol','ESP_max_kcal_mol','mean_NICS_1zz_ppm','dipole_D']
 assert int(a0['imaginary_modes'])==0 and float(a0['minimum_cm_1'])>0 and int(a0['opt_criteria_met'])==4
 assert r0==[a0['pair']+' '+a0['task']]+['%.2f'%float(a0[k]) if float(a0[k])>=0 else ('%.2f'%float(a0[k])).replace('-','−')for k in fields]
 assert abs(float(a0['gap_eV'])-(float(a0['lumo_eV'])-float(a0['homo_eV'])))<1e-6
for k,x in enumerate(read('quantum/pair_differences.csv')):
 h0,t0=qa[2*k:2*k+2]
 assert h0['task']=='H'and t0['task']=='T' and h0['pair']==t0['pair']==x['pair']
 for f,g0 in zip(fields[:6],['d_HOMO_eV','d_LUMO_eV','d_gap_eV','d_ESP_min_kcal_mol','d_ESP_max_kcal_mol','d_NICS_ppm']):
  assert abs(float(h0[f])-float(t0[f])-float(x[g0]))<1e-6
fa=read('quantum/family_profiles.csv')
for r,bnd,(lo,hi)in zip(table_rows('family_bands'),read('quantum/size_bands.csv'),[(2,2),(3,4),(5,9),(10,19),(20,999)]):
 a0=[x for x in fa if lo<=int(x['members'])<=hi]
 assert all(int(x['pairs'])==int(x['members'])*(int(x['members'])-1)//2 for x in a0)
 def sm(n):return sum(int(x[n])for x in a0)
 u=[len(a0),sm('members'),sm('pairs'),sum(int(x['matched_pairs'])>0 for x in a0),sm('matched_members'),sm('matched_pairs')]
 assert r==[bnd['size']]+list(map(fmt,u)) and u==list(map(int,list(bnd.values())[1:]))
qrows=read('quantum/class_quantiles.csv')
qs=read('quantum/class_summary.csv')
assert len(qrows)==228 and len(qs)==12
for a0 in qs:
 assert int(a0['n'])=={'Acyclic':70,'Singleton':419,'Recurring':1062}[a0['population']]
 subset=[v for v in qrows if (v['population'],v['descriptor'])==(a0['population'],a0['descriptor'])]
 assert [int(v['percentile'])for v in subset]==list(range(5,100,5))
 vals=[float(v['value'])for v in subset]
 assert vals==sorted(vals)
 for k,y in zip(['q1','median','q3'],[4,9,14]):near(a0[k],vals[y])
 if a0['population']=='Recurring':
  old=next(r for r in read('quantum/descriptor_summary.csv') if r['descriptor']==a0['descriptor']and r['population']=='Recurring scaffolds')
  for key in ('q1','median','q3'):near(a0[key],old[key])
print('Verified 880 matched differences, group sizes, both 100-round runs, archive overlaps, 12 quantum records, family weights and 228 percentiles.')

# Check the values in the two transfer panels directly against the aggregate files.
for route,v,c in [('one_transfer',[232,231,223,230,240],[220,221,213,215,230]),('two_transfer',[275,287,261,279,295],[260,273,250,271,281])]:
    trrows=sorted([r for r in read('transfer/by_seed.csv') if r['route']==route],key=lambda r:int(r['sample_seed']))
    assert [int(r['sample_seed']) for r in trrows]==list(range(20260911,20260916))
    assert [int(r['valid']) for r in trrows]==v and [int(r['connected']) for r in trrows]==c
    assert all(int(r['attempts'])==512 for r in trrows)
    sl=[r for r in read('transfer/test_similarity.csv')if r['route']==route]
    av=sum(float(r['nearest_test_mean'])*int(r['rdkit_connected']) for r in sl)/sum(int(r['rdkit_connected'])for r in sl)
    target=next(r for r in read('transfer/alignment.csv') if r['route']==route)
    assert abs(av-float(target['sample_to_test']))<1e-10
transfer_values={r['route']:r for r in read('transfer/alignment.csv')}
assert [round(100*(1-float(transfer_values['two_transfer'][k])/float(transfer_values['one_transfer'][k])),1) for k in ('rings','logP','heavy_atoms','molecular_weight','TPSA')]==[32.3,25.7,17.5,11.7,0.8]
print('Verified the 20 counts, pooled similarities and five distance reductions in Figs. 1 and 2.')

import runpy
runpy.run_path(str(root / 'verify_selection.py'))

# Check the release-specific panel index and the archived Fig. 5 charts.
main_index = read('main_figures/index.csv')
assert [r['panel'] for r in main_index] == [f'{i}{c}' for i,n in enumerate([5,8,10,8,8],1) for c in 'abcdefghij'[:n]]
for entry in main_index:
 if entry['redraw_script']:
  assert (root / entry['redraw_script']).is_file()
 for path in entry['source_files'].split(' | '):
  if path:
   assert (root / path).is_file(),path
scatter=read('main_figures/fig5e_orbitals.csv')
assert Counter(row['population'] for row in scatter)=={'recurring':1062,'other':489}
for category,label in [('all','All molecules'),('recurring','Recurring scaffolds')]:
 selected=[r for r in scatter if category=='all' or r['population']==category]
 for field in ['homo_eV','lumo_eV','gap_eV']:
  a=[float(r[field]) if field!='gap_eV' else float(r['lumo_eV'])-float(r['homo_eV']) for r in selected]
  expected=next(r for r in read('quantum/descriptor_summary.csv') if r['population']==label and r['descriptor']==field)
  assert np.allclose(np.quantile(a,[0,.25,.5,.75,1]),[float(expected[k]) for k in ['min','q1','median','q3','max']],atol=1e-10,rtol=0)
rows=read('main_figures/fig5g_distributions.csv')
grid=np.array([float(r['absolute_difference_eV']) for r in rows])
assert len(rows)==511 and np.allclose(grid,np.arange(511)/100)
for label,metric in [('gap','gap'),('midpoint','mid')]:
 for side,number in [('within','0'),('between','1')]:
  cdf=np.array([float(r[f'{label}_{side}_pct']) for r in rows])/100
  assert 0<=cdf[0]<=1 and np.all(np.diff(cdf)>=-1e-12) and np.isclose(cdf[-1],1)
  mean=next(float(r['estimate']) for r in read('quantum/comparisons.csv')
            if r['subset']=='All recurring' and r['metric']==metric+number)
  # Left and right sums bound the full-range mean on the archived grid.
  assert np.sum(1-cdf[1:])*.01<=mean<=np.sum(1-cdf[:-1])*.01
print('Checked the main figure index, 1,551 orbital points and four 511-point curves.')
# Confirm the labels, archived maps and candidate identities in Supplementary Figs. 29–31.
panels = get('quantum/ppt_maps/layout.json')
entries = read('quantum/ppt_maps/media_index.csv')
media = {row['file'] for row in entries}
assert len(media) == len(entries) == 26
for row in entries:
 path = root/'quantum/ppt_maps'/row['file']
 assert hashlib.sha256(path.read_bytes()).hexdigest() == row['sha256'], path
def by_pair(name):
 records = read(name)
 lookup = {(r['pair'], r['task']):r for r in records}
 assert len(lookup) == len(records) == 12
 return lookup
links = by_pair('quantum/six_pair_link.csv')
measurements = by_pair('quantum/pair_values.csv')
structures = by_pair('quantum/six_pair_structures.csv')
candidates = read('final_candidates.csv')
ranking = {r['size_rank']:r for r in read('long_runs/representative_pairs.csv')}
assert len({r['candidate_id'] for r in structures.values()}) == 12
for i,rank in enumerate([1,11,21,31,41,56],1):
 pair = str(i)
 for task in 'HT':
  r = structures[pair,task]
  assert r['label'] == task+pair and r['size_rank'] == str(rank)
  assert r['drawing'] == 'quantum/structures/'+r['label']+'.svg' and (root/r['drawing']).is_file()
  link = links[pair,task]
  assert r['size_rank'] == link['size_rank']
  assert r['candidate_id'] == link['candidate_id'] == ranking[str(rank)][task+'_id']
  assert ranking[str(rank)]['figure5_pair'] == pair
  matched, = [p for p in candidates if p['candidate_id']==r['candidate_id'] and p['task']==task]
  assert matched['retained'] == '1' and matched['fig4_size_rank']==r['size_rank']
  for field in ['candidate_code','canonical_smiles','group_id','murcko_scaffold_smiles']:
   assert r[field] == matched[field], (r['label'],field)
  vals = measurements[pair,task]
  labels = {'esp':f"{float(vals['ESP_min_kcal_mol']):.1f} to {float(vals['ESP_max_kcal_mol']):+.1f}",
            'nics':f"{float(vals['mean_NICS_1zz_ppm']):.2f}"}
  for kind,expected in labels.items():
   key = f'{i:02d}'+task
   cell = panels[kind][key]
   assert cell['image'] == key+kind+'.png' and cell['image'] in media
   assert cell['label'] == expected.replace('-','−'), (key,kind,cell['label'],expected)
 for field in ['group_id','murcko_scaffold_smiles']:
  assert structures[pair,'H'][field] == structures[pair,'T'][field]
print('Checked 12 candidate structures and the source files and labels for 24 maps.')


# Supplementary Table 17 and the optimized geometries for the six pairs.
def check_prediction_and_geometry_tables():
 from collections import Counter
 import math
 subsets = {'Qualifying':read('qualified_candidates.csv'), 'Selected':read('final_candidates.csv')}
 traits = {'DENSITY':('density','density_g_cm3','g cm⁻³'),
           'DV':('detonation_velocity','detonation_velocity_m_s','m s⁻¹'),
           'DECOMPOSITION':('decomposition','decomposition_temperature_degC','°C')}
 counts = read('predictors/applicability_counts.csv')
 shown = read('display_values/table17a.csv')
 assert len(counts)==len(shown)==8
 expected={(setname,task,key) for setname in subsets for task in 'HT'
           for key in ('DENSITY','DV' if task=='H' else 'DECOMPOSITION')}
 for r,printed in zip(counts,shown):
  group,task,key=r['population'],r['task'],r['property_code']
  expected.remove((group,task,key))
  subset=[s for s in subsets[group] if s['task']==task]
  n=len(subset)
  assert n==int(r['n'])
  field=traits[key][0]
  for col,labels in [('applicability_label',['reliable','borderline','extrapolated']),
                     ('delivery_decision',['reliable_prediction','degraded_warning','reject_delivery'])]:
   found=Counter(s[field+'_'+col] for s in subset)
   assert set(found)<=set(labels)
   assert all(found[label]==int(r[label]) for label in labels)
  reliable=int(r['reliable'])
  assert list(printed.values())==[group,task,r['property'],f'{n:,}',f'{reliable:,} ({100*reliable/n:.1f}%)',r['borderline'],r['extrapolated']]
 assert not expected
 intervals=read('predictors/interval_coverage.csv')
 display=read('display_values/table17b.csv')
 assert len(display)==len(intervals)==3
 assert {r['property_code'] for r in intervals}==set(traits)
 for r,printed in zip(intervals,display):
  prop,point,unit=traits[r['property_code']]
  total,covered=int(r['validation_n']),int(r['covered_n'])
  level=float(r['nominal_coverage'])
  assert level==.9 and math.ceil((int(r['calibration_n'])+1)*level)==int(r['calibration_rank'])
  assert 0<=covered<=total and abs(covered/total-float(r['observed_coverage']))<1e-12
  hw=float(r['half_width'])
  for side,sign in [('lower',-1),('upper',1)]:
   col=next(k for k in subsets['Qualifying'][0] if k.startswith(prop+'_'+side+'90'))
   for s in subsets['Qualifying']:
    if s[point]:
     assert abs(float(s[col])-float(s[point])-sign*hw)<1e-8
    else: assert r['property_code']=='DECOMPOSITION' and s['task']=='H' and not s[col]
  assert list(printed.values())==[r['property'],r['calibration_n'],f"{hw:.2f} {unit.replace(' ',' ')}",f'{covered}/{total}',f'{100*covered/total:.1f}%']
 xyz=by_pair('quantum/xyz_index.csv')
 assert set(xyz)==set(links)
 assert {r['file'] for r in xyz.values()}=={f"quantum/xyz/{r['label']}.xyz" for r in structures.values()}
 for pair,r in xyz.items():
  assert all(r[key]==structures[pair][key] for key in ('label','candidate_id','candidate_code'))
  assert r['output_sha256']==links[pair]['output_sha256'] and r['unit']=='angstrom'
  assert r['file']==f"quantum/xyz/{r['label']}.xyz"
  raw=(root/r['file']).read_bytes()
  assert hashlib.sha256(raw).hexdigest()==r['xyz_sha256']
  lines=raw.decode('ascii').splitlines()
  assert int(lines[0])==int(r['atoms'])==len(lines)-2
  assert lines[1].split()[:4]==[r[s] for s in ('label','candidate_code','candidate_id','formula')]
  assert 'charge='+r['charge'] in lines[1] and 'multiplicity='+r['multiplicity'] in lines[1]
  elements=Counter()
  for line in lines[2:]:
   atom,*coords=line.split()
   assert atom in {'C','H','N','O'} and len(coords)==3 and all(math.isfinite(float(x)) for x in coords)
   elements[atom]+=1
  assert ''.join(el+(str(n) if n>1 else '') for el,n in sorted(elements.items()))==r['formula']
 print('Checked Supplementary Table 17 against the candidate records and coverage totals, and validated all 12 XYZ files.')
check_prediction_and_geometry_tables()


# Compare the complete printed version of Supplementary Table 5 with the source counts.
coverage_rows=read('display_values/search_coverage.csv')
task_counts={r['task']:r for r in read('long_runs/retention.csv')}
archive_counts={r['set']:r for r in read('long_runs/summary.csv')}
measures=['requests','returns','valid_unique','generated_scaffolds','exact_matches','matched_scaffolds',
          'ref_cyclic_on_matched_scaffolds','absent_scaffolds','qualifying_records','retained_cyclic','retained_acyclic']
assert len(coverage_rows)==len(measures)
for printed,field in zip(coverage_rows,measures):
 for key,col in [('H','Task H'),('T','Task T'),('HT','Pooled')]:
  if key=='HT' and field=='retained_cyclic':
   count=sum(int(task_counts[task][field]) for task in 'HT')-len(read('long_runs/shared_counts.csv'))
  elif field in archive_counts[key]:
   count=int(archive_counts[key][field])
  elif key!='HT':
   count=int(task_counts[key][field])
  else:
   count=None
  assert printed[col]==('—' if count is None else f'{count:,}'), (field,key)
print('Verified all 11 rows of Supplementary Table 5.')
import subprocess
import sys
subprocess.run([sys.executable, '-B', str(root / 'paper_analysis.py')], check=True)
print('Verified the indexes for 39 main panels, 32 supplementary figures and 21 tables.')
print('All checks passed.')
