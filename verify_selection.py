"""Check the anonymised counts accompanying Figs. 3–5. Python 3, standard library."""
from pathlib import Path
from decimal import Decimal as D
from collections import defaultdict, Counter
from itertools import product
from statistics import median
import csv
import hashlib
import json
import math
import re
import statistics

if not __debug__:
    raise RuntimeError("Run Python without -O or -OO so that checks are enabled.")

root = Path(__file__).resolve().parent
def read(name):
    with (root / name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

# One validated plan per transition. The number of language model turns can differ.
logs = read('benchmark/decision_rounds.csv')
runs = defaultdict(list)
for r in logs:
    runs[r['task'],r['seed_index'],r['arm']].append(r)
    assert int(r['parents'])==24 and int(r['requests'])==1024
    assert int(r['plan_submissions'])-int(r['repairs'])==int(int(r['turns'])>0)
    assert not int(r['fallback'])
assert len(logs)==2640 and len(runs)==880
for r in read('benchmark/workload.csv'):
    plan = runs.get((r['task'],r['seed_index'],r['arm']),[])
    assert sorted(int(x['round']) for x in plan)==([] if r['arm']=='htvs' else [2,3,4])
    for key in ('turns','repairs'):
        assert sum(int(x[key]) for x in plan)==int(r[key])
agents = [r for r in logs if int(r['turns'])]
assert len(agents)==1440 and sum(int(r['repairs']) for r in agents)==28
assert sum(int(r['turns']) for r in agents)==3535
print('Verified 2,640 plans and 3,535 model turns across 11 iterative policies.')

# Rank is assigned separately for the quantum analysis. Fig. 4g orders the counts.
sc = read('long_runs/representative_pairs.csv')
cand = read('long_runs/representative_candidates.csv')
assert len(sc)==56 and len(cand)==300

def check_candidate_tables():
    qualified = read('qualified_candidates.csv')
    final = read('final_candidates.csv')
    assert len(qualified) == 4246 and len(final) == 2914
    assert len(set(q['candidate_code'] for q in qualified)) == len(qualified)
    assert final == [q for q in qualified if q['retained'] == '1']
    by_group = defaultdict(list)
    by_task = defaultdict(set)
    for q in qualified:
        task, group = q['task'], q['group_id']
        assert task in ('H','T') and q['retained'] in ('0','1')
        assert re.fullmatch(r'C[0-9]{4}', q['candidate_code'])
        assert re.fullmatch(r'G[0-9]{4}', group)
        assert q['group_type'] in ('cyclic','acyclic')
        assert 1 <= int(q['first_seen_round']) <= 100
        by_group[task, group].append(q)
        by_task[task].add(group)
    assert len(by_group) == len(final)
    for rows in by_group.values():
        assert sum(int(q['retained']) for q in rows) == 1
        assert all(int(q['qualified_in_group']) == len(rows) for q in rows)
        assert len({q['group_type'] for q in rows}) == 1
        if rows[0]['group_type'] == 'acyclic':
            assert len(rows) == 1
    shared = by_task['H'] & by_task['T']
    assert len(shared) == 56 and len(by_task['H'] | by_task['T']) == 2858
    indexed = {}
    for q in qualified:
        if q['group_id'] in shared:
            assert q['group_type'] == 'cyclic'
            key = (q['task'], q['fig4_candidate_id'])
            assert key not in indexed
            indexed[key] = (q['fig4_size_rank'], q['retained'])
        else:
            assert not q['fig4_candidate_id'] and not q['fig4_size_rank']
    assert indexed == {(r['task'],r['candidate_id']):(r['size_rank'],r['retained']) for r in cand}
    ranks = {g:{r['fig4_size_rank'] for t in 'HT' for r in by_group[t,g]} for g in shared}
    assert all(len(v) == 1 for v in ranks.values())
    assert set.union(*ranks.values()) == {str(i) for i in range(1,57)}
    sizes = Counter((r['task'],pop) for pop,rows in [('qualified',qualified),('final',final)] for r in rows)
    for r in read('long_runs/retention.csv'):
        t = r['task']
        assert sizes[t,'qualified'] == int(r['qualifying_records'])
        assert sizes[t,'final'] == int(r['retained_groups'])
        for kind in ('cyclic','acyclic'):
            assert sum(q['task']==t and q['group_type']==kind for q in final) == int(r['retained_'+kind])
    table = read('property_distributions.csv')
    units = {'density':'g/cm^3','detonation_velocity':'m/s','decomposition_temperature':'degC'}
    assert len(table) == 12
    assert {(r['task'],r['population'],r['property']) for r in table} == set(product('HT',('qualified','final'),units))
    for r in table:
        n = sizes[r['task'],r['population']]
        assert r['unit'] == units[r['property']] and int(r['n_total']) == n
        assert int(r['n_available']) + int(r['n_missing']) == n
        stats = [r[col] for col in ('mean','sample_sd','p05','p25','median','p75','p95')]
        if r['task'] == 'H' and r['property'] == 'decomposition_temperature':
            assert r['status']=='not_recorded' and int(r['n_missing'])==n and not any(stats)
        else:
            assert r['status']=='observed' and int(r['n_available'])==n
            values = list(map(float,stats))
            assert all(map(math.isfinite,values)) and values[1] >= 0
            assert values[2:] == sorted(values[2:])
    print('Verified 4,246 qualifying rows, 2,914 representatives, 300 Fig. 4 links and 12 distribution rows.')

def check_predictor_splits():
    rows = read('prediction_validation.csv')
    results = {(r['endpoint'],r['split'],r['arm']):r for r in rows}
    changes = read('predictors/paired_changes.csv')
    assert len(results) == len(rows) == 42 and len(changes) == 21
    assert {r['split'] for r in rows} == {'7','42','66'}
    assert len({r['endpoint'] for r in rows}) == 7
    assert len({(r['endpoint'],r['split']) for r in changes}) == 21
    for change in changes:
        name, seed = change['endpoint'], change['split']
        full, reduced = (results[name,seed,a] for a in ('full','estate_only'))
        assert full['error_unit'] == reduced['error_unit'] and full['endpoint_code'] == reduced['endpoint_code']
        for r, n in [(full,99),(reduced,70)]:
            assert int(r['n_features']) == n
            assert all(r[k] == change[k] for k in ('n_train','n_test'))
            assert all(math.isfinite(float(r[k])) for k in ('cv_r2','test_r2','test_mae','test_rmse'))
            assert float(r['test_rmse']) >= float(r['test_mae']) > 0
        mae_delta = 100 * (float(reduced['test_mae']) / float(full['test_mae']) - 1)
        r2_loss = float(full['test_r2']) - float(reduced['test_r2'])
        assert math.isclose(mae_delta,float(change['mae_change_pct']),abs_tol=1e-10)
        assert math.isclose(r2_loss,float(change['r2_loss']),abs_tol=1e-10)
    print('Verified 42 predictor fits against 21 paired comparisons.')

def check_full_predictions():
    qualified = read('qualified_candidates.csv')
    final = read('final_candidates.csv')
    with (root/'qualified_prediction_details.jsonl').open(encoding='utf-8') as f:
        details = [json.loads(line) for line in f]
    assert len(details) == len(qualified) == 4246
    property_keys = {
        'density': ('density_g_cm3','density_lower90_g_cm3','density_upper90_g_cm3'),
        'detonation_velocity': ('detonation_velocity_m_s','detonation_velocity_lower90_m_s','detonation_velocity_upper90_m_s'),
    }
    for row, detail in zip(qualified, details):
        assert all(row[k] == detail[k] for k in ('task','candidate_code','candidate_id','canonical_smiles','group_id'))
        assert int(row['retained']) == detail['retained']
        assert hashlib.sha256(row['canonical_smiles'].encode()).hexdigest()[:16] == row['candidate_id']
        assert row['fig4_candidate_id'] in ('',row['candidate_id'])
        if row['group_type'] == 'cyclic':
            assert row['murcko_scaffold_smiles']
        else:
            assert not row['murcko_scaffold_smiles']
        performance = detail['performance_prediction']
        assert performance['canonical_smiles'] == row['canonical_smiles']
        assert performance['status'] == 'OK'
        assert row['predictor'] == performance['song_provenance']['predictor']
        for name, (point, low, high) in property_keys.items():
            item = performance['energetic_properties'][name]
            scope = item['applicability']
            assert float(row[point]) == item['prediction']
            assert float(row[low]) == item['lower_90'] and float(row[high]) == item['upper_90']
            assert float(row[name+'_applicability_distance']) == scope['distance']
            assert row[name+'_applicability_label'] == scope['label']
            assert row[name+'_delivery_decision'] == scope['delivery_decision']
        thermal = detail['thermal_prediction']
        if row['task'] == 'H':
            assert thermal is None
            assert not any(row[k] for k in row if k.startswith('decomposition_'))
        else:
            assert thermal is not None
            scope = thermal['applicability']
            assert float(row['decomposition_temperature_degC']) == thermal['decomposition_temperature_degC']
            assert float(row['decomposition_lower90_degC']) == thermal['decomposition_lower90_degC']
            assert float(row['decomposition_upper90_degC']) == thermal['decomposition_upper90_degC']
            assert float(row['decomposition_applicability_distance']) == scope['distance']
            assert row['decomposition_applicability_label'] == scope['label']
            assert row['decomposition_delivery_decision'] == scope['delivery_decision']
        assert float(row['minimum_standardised_margin']) == detail['task_evidence']['minimum_normalized_margin']
    assert [r for r in qualified if r['retained']=='1'] == final
    values_by = {
        'density':'density_g_cm3',
        'detonation_velocity':'detonation_velocity_m_s',
        'decomposition_temperature':'decomposition_temperature_degC',
    }
    for summary in read('property_distributions.csv'):
        rows = (qualified if summary['population']=='qualified' else final)
        values = sorted(float(r[values_by[summary['property']]])
                        for r in rows if r['task']==summary['task'] and r[values_by[summary['property']]])
        assert len(values) == int(summary['n_available'])
        if not values:
            continue
        def percentile(fraction):
            position = fraction*(len(values)-1)
            lower = int(position)
            return values[lower]+(position-lower)*(values[min(lower+1,len(values)-1)]-values[lower])
        expected = [statistics.mean(values),statistics.stdev(values),
                    *[percentile(p) for p in (.05,.25,.5,.75,.95)]]
        actual = [float(summary[k]) for k in ('mean','sample_sd','p05','p25','median','p75','p95')]
        assert all(math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-7)
                   for a,b in zip(expected,actual))
    print('Verified every published SMILES and prediction against the archived detail records and summary values.')

check_candidate_tables()
check_predictor_splits()
check_full_predictions()
assert [int(x['size_rank']) for x in sorted(sc,key=lambda r:tuple(int(r[k]) for k in
    ['scaffold_heavy_atoms','scaffold_rings','scaffold_string_rank']))]==list(range(1,57))
assert sorted(int(r['scaffold_string_rank']) for r in sc)==list(range(1,57))
assert Counter(r['task'] for r in cand)=={'H':173,'T':127}
assert len({(r['candidate_id'],r['task'])for r in cand})==300
figure=[(int(r['H_records']),int(r['T_records']))for r in read('long_runs/shared_counts.csv')]
assert sorted([(int(r['H_count']),int(r['T_count'])) for r in sc],key=lambda u:(-sum(u),-u[0]))==figure
groups=defaultdict(list)
for c in cand:
    groups[c['size_rank'],c['task']].append(c)
delta=[]
all_delta=[]
ties=0
matches=0
case={}
for s in sc:
    k=s['size_rank']
    records=[]
    winners=[]
    tie=False
    for t in 'HT':
        members=groups[k,t]
        assert len(members)==int(s[t+'_count'])
        score=lambda x:D(x['min_standardised_margin'])
        assert min(map(score,members))>0
        win=min(members,key=lambda x:(-score(x),x['candidate_id']))
        n=sum(score(y)==score(win) for y in members)
        assert n==int(s[t+'_tied_at_top'])
        tie |= n>1
        assert [y for y in members if int(y['retained'])]==[win]
        assert win['candidate_id']==s[t+'_id']
        winners.append(win)
        records.append(members)
        if s['figure5_pair']:
            case[s['figure5_pair'],t]=k,win['candidate_id']
    ties+=int(tie)
    dif=lambda h,t: D(h['density_offset_g_cm3'])-D(t['density_offset_g_cm3'])
    delta.append(dif(*winners))
    assert delta[-1]==D(s['H_minus_T_g_cm3'])
    same=sum(h['candidate_id']==t['candidate_id'] for h,t in product(*records))
    matches+=same
    assert same==int(s['identical_pairs'])
    diff=[dif(h,t)for h,t in product(*records)]
    all_delta.extend(diff)
    assert (len(diff),sum(d>0 for d in diff),diff.count(0),sum(d<0 for d in diff))==tuple(
        int(s[col]) for col in ['all_pairs','H_higher','equal_density','T_higher'])
assert sum(a==b==1 for a,b in figure)==19 and ties==10
assert matches==0 and len(all_delta)==383 and sum(d>0 for d in all_delta)==380 and min(all_delta)==0
assert min(delta)>0 and median(delta)==D('0.11')
assert [int(case[str(j),'H'][0]) for j in range(1,7)]==[1,11,21,31,41,56]
print('Verified 112 selected records on 56 scaffolds, 383 pairings and 6 case selections.')

units=read('quantum/six_pair_link.csv')
assert len(units)==len(case)==12
levels={}
for r in units:
    key=(r['pair'],r['task'])
    assert case[key]==(r['size_rank'],r['candidate_id'])
    h,l=D(r['HOMO_hartree']),D(r['LUMO_hartree'])
    levels[key]=(l-h,(l+h)/2)
diffs={p:tuple(abs(a-b) for a,b in zip(levels[p,'H'],levels[p,'T'])) for p in '123456'}
for r in read('quantum/pair_differences.csv'):
    for x,name in zip(diffs[r['pair']],('d_gap_eV','d_mid_eV')):
        assert abs(x*D('27.211386245988')-abs(D(r[name])))<D('0.000001')
assert min(diffs,key=lambda p:diffs[p][0])=='4'
assert diffs['4']==(D('0.00288'),D('0.08699'))
# This check aggregates released scaffold summaries. Molecular log files are not required.
freq=read('quantum/pair4_by_scaffold.csv')
families=read('quantum/family_profiles.csv')
assert len(freq)==len(families)==224
for a,b in zip(freq,families):
    assert (a['family'],a['members'],a['all_pairs'])==(b['family'],b['members'],b['pairs'])
    assert 0<=int(a['also_midpoint_at_least_pair4'])<=int(a['gap_at_most_pair4'])<=int(a['all_pairs'])
def total(field):
    counts=[int(r[field]) for r in freq]
    return sum(counts),sum(v>0 for v in counts)
assert total('all_pairs')==(14208,224)
assert total('gap_at_most_pair4')==(1639,104)
assert total('also_midpoint_at_least_pair4')==(7,4)
print('Verified pair 4 thresholds and scaffold totals for the separate 1,551-molecule archive.')
