"""Paired comparisons under controlled spread and shape changes."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import json
import math
import random
import sys

import boot
import correction as c
import distributions
import guard
import guard_study
import relative
import tail_adjustment as tail
import taltech as t

FREEZE = 'f885543893d2fb42d3dce09660eec63b079a9e66'
NEW_SEED = 20261217
RECHECK_SEED = 20261218
RECHECK_N = 200000
BASES = ('raw','auto','midpoint','relative')
METHODS = (*BASES,'robust')
HASHES = {
    'src/tail_adjustment.py': '72b9a9d090b05315102579fe164ab4bb5d918372fc181bb4f370c64b4547852f',
    'src/distributions.py': 'a6d5104c9a51c3897dbbbba0994bab242c73bf5280288f37936ccbfe55219b26',
    'src/relative.py': '3a083b981b770dfe75bc068cdd2ff198d769e3d938ab90bdc259da82918b4308',
    'src/guard.py': 'b53290f05a66f247419d8da332ab933751bb06a976fa26309c28cd8d0f65646b',
    'validation/DISTRIBUTION_PLAN.md': 'c86632f475014163d84e4b83584bf38611273a245de2374bff5800315cad928a',
}


def verify():
    lock = guard.verify()
    for name, expected in HASHES.items():
        t.check_hash(boot.ROOT/name, expected)
    return lock


def evaluate(panel, truth, ref, target, n, seed, check_shift=False):
    rng = random.Random(seed)
    source = tail.history()
    model, bounds = guard.policy(ref,target)
    units = [[relative.ticks(z) for z in row] for row in panel]
    counts = Counter()
    sse = {key:0. for key in METHODS}
    paired = {key:boot.PairedLoss() for key in BASES}
    max_delta = 0.
    for _ in range(n):
        boards, slots = boot.draw(rng,len(panel))
        path = [units[b][j] for b,j in zip(boards,slots)]
        old = c.observe((panel[b][j] for b,j in zip(boards,slots)),target)
        _, auto, mid, d0 = guard.decide(model,bounds,old)
        x = relative.observe_ticks(path,target)
        _, rel, d = relative.decide(model,x)
        a = tail.decide(path[:x.boards],x,ref,source)
        if check_shift:
            step = 2*relative.SCALE
            moved = [v+step for v in path]
            x2 = relative.observe_ticks(moved,target)
            a2 = tail.decide(moved[:x2.boards],x2,ref,source)
            counts['changed'] += x.boards != x2.boards or a != a2
            max_delta = max(max_delta,abs((x2.mean-a2.shift)-(x.mean-a.shift)-2))

        # No population reference or panel name participates in the decision.
        e0 = old.mean-truth
        e = x.mean-truth
        errors = (e0,e0-d0 if auto=='apply' else e0,e0-d0 if mid=='apply' else e0,
                  e-d if rel=='apply' else e,e-a.shift)
        loss = errors[-1]**2
        for name,err in zip(METHODS,errors):
            value = err*err
            sse[name] += value
            counts[name] += abs(err)>target
            if name != 'robust':
                paired[name].add(value-loss)
        counts[x.boards] += 1
        counts['different_stop'] += x.boards!=old.boards
        counts[a.reason] += 1
        counts['partial'] += 0<a.weight<1
        counts['mid_count'] += mid=='apply'
        counts['rel_count'] += rel=='apply'
        if a.weight:
            counts['improved'] += abs(errors[-1])<abs(e)
            counts['harmed'] += abs(errors[-1])>abs(e)
        if rel=='apply' and not a.weight:
            counts['prevented'] += abs(errors[3])>abs(e)
            counts['missed'] += abs(errors[3])<abs(e)
        if rel!='apply' and a.weight:
            counts['restored'] += abs(errors[-1])<abs(e)
            counts['new_harm'] += abs(errors[-1])>abs(e)
    used = counts['upper']+counts['lower']
    row = dict(target_rmse_pp=target,trials=n,seed=seed,
               n24=counts[24],n36=counts[36],n48=counts[48],
               mean_boards=sum(k*counts[k] for k in boot.CHECKS)/n,
               different_stop=counts['different_stop'])
    for key in METHODS:
        row[key+'_rmse_pp'] = math.sqrt(sse[key]/n)
        row[key+'_exceed_pct'] = 100*counts[key]/n
    for key in BASES:
        gain, mcse = paired[key].stats(n)
        row[key+'_minus_robust_mse_pp2'] = gain
        row[key+'_mcse_pp2'] = mcse
    row.update(midpoint_count=counts['mid_count'],relative_count=counts['rel_count'],
               applied=used,applied_pct=100*used/n,
               harm_if_applied_pct=100*counts['harmed']/used if used else None)
    for key in ('partial','improved','harmed','prevented','missed','restored','new_harm',*tail.LABELS):
        row[key] = counts[key]
    if check_shift:
        row.update(changed_plus2=counts['changed'],max_translation_error_pp=max_delta)
    return row


def run_case(job):
    meta, panel, truth, target, n, seed = job
    values = evaluate(panel,truth,meta['reference'],target,n,seed,meta['family']=='original' and seed!=RECHECK_SEED)
    return dict(**meta,**values)


def judge(a,b):
    return 'win' if a+1e-12<b else 'loss' if b+1e-12<a else 'tie'


def summarize(tables):
    for family,rows in tables.items():
        for subset in ('all',.4):
            selected = [r for r in rows if subset=='all' or r['target_rmse_pp']==subset]
            for method in BASES:
                tally = Counter(judge(r['robust_rmse_pp'],r[method+'_rmse_pp']) for r in selected)
                yield dict(family=family,target=subset,against=method,conditions=len(selected),
                           trials=sum(r['trials'] for r in selected),
                           wins=tally['win'],ties=tally['tie'],losses=tally['loss'])


def compare_prior(rows):
    prior = {(r['panel'],int(r['reference']),float(r['target_rmse_pp'])):r
             for r in t.read_csv(t.OUT/'relative.csv')}
    recovery = []
    for r in rows:
        ref = prior[r['panel'],r['reference'],r['target_rmse_pp']]
        for k in ['n24','n36','n48','midpoint_count','relative_count',*(s+'_rmse_pp' for s in BASES)]:
            if not math.isclose(float(ref[k]), r[k], rel_tol=0, abs_tol=1e-12):
                raise ValueError(f"이전 실험과 다릅니다. {r['panel']} {k}")
        if judge(r['relative_rmse_pp'],r['midpoint_rmse_pp'])=='loss':
            item = {k:r[k] for k in ('panel','reference','target_rmse_pp','midpoint_rmse_pp',
                                    'relative_rmse_pp','robust_rmse_pp')}
            recovery.append(dict(**item,vs_relative=judge(r['robust_rmse_pp'],r['relative_rmse_pp']),
                                 vs_midpoint=judge(r['robust_rmse_pp'],r['midpoint_rmse_pp'])))
    return recovery


def run_jobs(jobs):
    computed = [None]*len(jobs)
    with ProcessPoolExecutor(max_workers=5) as pool:
        futures = {pool.submit(run_case,job):i for i,job in enumerate(jobs)}
        for i, future in enumerate(as_completed(futures),1):
            computed[futures[future]] = future.result()
            if i%50==0 or i==len(jobs):
                print(f'{i}/{len(jobs)} 조건 완료', file=sys.stderr,flush=True)
    return computed


def recheck_jobs(jobs, rows):
    """Post-hoc precision check only. Never change the rule or primary tables."""
    selected = {}
    for family in ('original','variance','shape'):
        indices = [i for i,r in enumerate(rows) if r['family']==family
                   and (family!='original' or r['seed']==boot.SEED)]
        for i in indices:
            r = rows[i]
            if judge(r['robust_rmse_pp'],r['relative_rmse_pp'])=='loss':
                selected[i] = ['relative_loss']
        for key in ('midpoint','raw'):
            i = max(indices,key=lambda j: rows[j]['robust_rmse_pp']-rows[j][key+'_rmse_pp'])
            if judge(rows[i]['robust_rmse_pp'],rows[i][key+'_rmse_pp'])=='loss':
                selected.setdefault(i,[]).append('worst_'+key)
    for i in sorted(selected):
        meta, panel, truth, target, _, _ = jobs[i]
        yield dict(**meta,selection='+'.join(selected[i])),panel,truth,target,RECHECK_N,RECHECK_SEED


def export():
    lock = verify()
    jobs, audit = [], []
    for name,panel,y,ref in guard_study.panels(lock):
        for data,truth,record in distributions.cases(panel,y,ref):
            audit.append(dict(panel=name,reference=ref,**record))
            if data is None:
                continue
            family = record['family']
            meta = dict(panel=name,reference=ref,family=family,scenario=record['scenario'])
            for target in lock['targets']:
                if family == 'original':
                    jobs.append((meta,data,truth,target,50000,boot.SEED))
                n = 50000 if family=='original' or target==.4 else 10000
                jobs.append((meta,data,truth,target,n,NEW_SEED))
    computed = run_jobs(jobs)
    tables = {k:[] for k in ('original','repeat','variance','shape')}
    for r in computed:
        family = r['family']
        tables['repeat' if family=='original' and r['seed']==NEW_SEED else family].append(r)
    recovery = compare_prior(tables['original'])
    recheck = run_jobs(list(recheck_jobs(jobs,computed)))
    verify()
    out = t.OUT/'robust'
    out.mkdir(exist_ok=True)
    for name,rows in dict(**tables,summary=list(summarize(tables)),audit=audit,recovery=recovery).items():
        (out/(name+'.csv')).write_bytes(t.csv_bytes(rows))
    if recheck:
        (out/'recheck.csv').write_bytes(t.csv_bytes(recheck))
    meta = dict(freeze=FREEZE,hashes=HASHES,source='XMC2015',calibration=asdict(tail.history()))
    (out/'calibration.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf8')


if __name__ == '__main__':
    export()
