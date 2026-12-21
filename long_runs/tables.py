from pathlib import Path
import numpy as np
import csv, json
B=Path(__file__).resolve().parent
j,e=[json.loads((B/name).read_text(encoding="utf-8-sig")) for name in ['out.json','equal.json']]
R=j['ref']
M,S,C=R['unique'],R['scaffolds'],R['ring_molecules']
assert (M,S,C)==(1788,740,1713)
def csvout(name,labels,rows):
 with (B/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f)
  w.writerow(labels.split())
  for row in rows:
   assert len(row)==len(labels.split())
   w.writerow([round(x,7) if isinstance(x,(float,np.floating)) else x for x in row])
summary=[]; hist=[]; trajectory=[]; size=[]; freq=[]; neigh=[]; quart=[]
for k in ['ref','H','T','HT']:
 q=j[k];N=M if k=='ref' else q['n']
 overlap=[]
 for field in ['size_dist','ring_dist']:
  a,b=[np.array(w[field]) for w in [R,q]]
  assert sum(a)==M and sum(b)==N
  t=min(len(a),len(b))
  overlap.append(100*np.minimum(a[:t]/M,b[:t]/N).sum())
  hist.extend([[k,field,i,v,100*v/N] for i,v in enumerate(b)])
 assert np.array(j['pca']['Reference' if k=='ref' else k]).sum()==N
 if k=='ref': continue
 L=q['listed_sc'];U=q['unlisted_sc'];E=q['reference_matches'];F=q['matched_reference_mass']
 nc=N-q['n_acyclic'];fu=q['on_unlisted']
 assert q['nscaf']==L+U and nc==q['on_listed']+fu and E+q['unlisted']==N
 assert (e[k]['n'],e[k]['reference_sc'],e[k]['exact'],e[k]['reference_members'])==(N,L,E,q['on_listed'])
 assert [g[-1] for g in [q['mol_cum'],q['ref_cum'],q['sc_cum'],q['known_sc_cum']]]==[N,E,L+U,L]
 assert sum(r['found'] for r in e[k]['by_frequency'])==L and sum(r['n'] for r in e[k]['by_frequency'])==S
 assert e[k]['expected'][-1]['reference_neighbors']==[q['ref_to_search']['counts'][x] for x in [50,60,70,80,90]]
 if k in ['H','T']:
  f=j['metadata'][k]
  assert f['rows']-f['invalid']-f['duplicates_after_recoding']==N==f['prior_n'] and f['prior_sc']==L+U
 summary.append([k,N,M,E,100*E/M,N-E,S,L,100*L/S,C,F,100*F/C,L+U,U,100*U/(L+U),nc,q['on_listed'],fu,100*fu/nc,100*fu/N,q['n_acyclic'],*overlap])
 prev=[0]*5
 for i in range(100):
  cur=[q['mol_cum'][i],q['ref_cum'][i],q['sc_cum'][i],q['known_sc_cum'][i],q['sc_cum'][i]-q['known_sc_cum'][i]]
  diff=[x-y for x,y in zip(cur,prev)];assert min(diff)>=0
  trajectory.append([k,i+1,*cur,*diff])
  prev=cur
  if (i+1)%25==0:
   v=[sum(z[t] for z in trajectory[-25:]) for t in [-5,-4,-3,-2,-1]]
   quart.append([k,i-23,i+1,*v,1000*v[4]/v[0]])
 for field,den in [('ref_to_search',M),('search_to_ref',N)]:
  count=q[field]['counts']
  assert len(count)==101 and count[0]==q[field]['n']==den and max(np.diff(count))<=0
  neigh.extend([[k,field,t/100,c,den,c*100/den] for t,c in enumerate(count)])
 for b in e[k]['expected']:
  v=b['reference_neighbors']
  size.append([k,N,b['size'],b['exact_molecules'],b['scaffolds'],100*b['scaffolds']/S,*v,*[100*x/M for x in v]])
 for cat,b in zip(['1','2','3_to_5','6_plus'],e[k]['by_frequency']):
  freq.append([k,cat,b['n'],b['found'],b['found']*100/b['n'],b['mass']])
csvout('summary','set valid_unique reference_unique exact_matches exact_recovery_pct absent_molecules reference_scaffolds matched_scaffolds scaffold_recovery_pct reference_cyclic_molecules ref_cyclic_on_matched_scaffolds ref_cyclic_on_matched_pct generated_scaffolds absent_scaffolds absent_scaffolds_pct generated_cyclic cyclic_on_listed cyclic_on_absent cyclic_on_absent_pct_of_cyclic cyclic_on_absent_pct_of_all generated_acyclic heavy_atom_overlap_pct ring_count_overlap_pct',summary)
csvout('by_round','set round cumulative_unique cumulative_exact cumulative_scaffolds cumulative_listed cumulative_absent added_unique added_exact added_scaffolds added_listed added_absent',trajectory)
csvout('by_25_rounds','set first_round last_round added_unique added_exact added_scaffolds added_listed added_absent added_absent_per_1000_added_unique',quart)
csvout('by_frequency','set reference_molecules_per_scaffold reference_scaffolds recovered_scaffolds recovery_pct reference_molecules',freq)
csvout('histograms','set feature value count percent_of_set',hist)
csvout('similarity','set direction minimum_tanimoto matched denominator percent',neigh)
csvout('sample_size','set population_size draw_size expected_exact expected_matched_scaffolds expected_scaffold_recovery_pct exp_n_050 exp_n_060 exp_n_070 exp_n_080 exp_n_090 exp_pct_050 exp_pct_060 exp_pct_070 exp_pct_080 exp_pct_090',size)
print(quart[-4:])

