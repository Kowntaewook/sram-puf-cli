"""Paired replay of the locked tail study with a fixed subset of 62 prior losses."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import hashlib
import json
import math
import random
import sys

import balanced_adjustment as balanced
import boot
import correction
import distributions
import guard
import guard_study
import relative
import robust_study as prior
import round_adjustment as rule
import tail_adjustment as tail
import taltech as t

FREEZE = 'c531589bcfbe26649be2d95679a5b21f8c9eca12'
REVISION = '272821cae894bc742c3160aaf236da4805fc3078'
OUT = t.OUT/'round'
SECOND_HASHES = {
    'src/balanced_adjustment.py':'7f555a30f673d5367de0e6344f7fccab38a73694f03b6b783be3f5f62f6b61cd',
    'validation/BALANCED_PLAN.md':'5356d2029723fb96e8c848819715eaf38278c9bdc18676c9d1a8547d57b74d1b',
}
HASHES = {
    'src/round_adjustment.py':'d98407b79e7676665b982348d4cab226db2e7d97982f4a664b1abc9a0390e7a8',
    'validation/ROUND_PLAN.md':'afa3777eba9ba2d27e6ffda8d094c78da5d8203cac30a097c1c051191eebb7ce',
    'src/robust_study.py':'21972dfdbad5cd734a3f4809233a6f203efa430ea247127cadc8aab6af51da1c',
    'results/robust/variance.csv':'9cef0235a629473c2023c6f15e0646a441e82636a00c88952522a29f3689b7ed',
    'results/robust/shape.csv':'02282ac0c9d6b9e702388476929d77c55045d15f80dfffa9d5d4486c102532dd',
    'results/robust/original.csv':'f6611f80df60be6faf37dadb293a964de9f8d9a51bcb4a98938acf0d6b698987',
}
METHODS = ('raw','midpoint','robust','base','round')
PARTS = ('neither','tail_only','mid_only','both')
REPEAT, EXTRA = 20261219, 20261220


def verify():
    lock = prior.verify()
    for path,sha in {**HASHES,**SECOND_HASHES}.items():
        t.check_hash(boot.ROOT/path,sha)
    return lock


def key(r):
    return r['panel'],int(r['reference']),r['scenario'],float(r['target_rmse_pp'])


def baseline():
    rows = {}
    for name in ('original','variance','shape'):
        for r in t.read_csv(t.OUT/'robust'/(name+'.csv')):
            rows[key(r)] = r
    lost = {k for k,r in rows.items() if r['family']!='original' and
            prior.judge(float(r['robust_rmse_pp']),float(r['midpoint_rmse_pp']))=='loss'}
    if len(lost)!=62 or len(rows)!=372:
        raise ValueError('기준 표와 비교 조건이 달라졌습니다.')
    return rows,lost


def extra_cases(panel,additional=False):
    original = [v for row in panel for v in row]
    size = len(panel[0])
    start = distributions.moments(original)
    for strength in ((.2,.325) if additional else (0.,.125,.375)):
        changed = [v+strength*abs(v-start.mean) for v in original]
        m = distributions.moments(changed)
        for factor in ((1.,.7,.95) if additional else (1.,.6,.875)):
            if factor==1 and strength==0:
                continue
            values = [start.mean+factor*start.sd*(v-m.mean)/m.sd for v in changed]
            check = distributions.moments(values)
            if abs(start.mean-check.mean)>1e-11 or abs(factor*start.sd-check.sd)>1e-11:
                raise ValueError('추가 변환의 평균이나 분산이 설계와 다릅니다.')
            valid = check.minimum>=0 and check.maximum<=200/3
            record = dict(family='combined' if strength and factor!=1 else 'upper' if strength else 'scale',
                          scenario=f's{factor:g}_u{strength:g}',sd_factor=factor,upper_factor=strength,
                          mean_pct=check.mean,sd_pp=check.sd,skew=check.skew,kurtosis=check.kurtosis,
                          min_pct=check.minimum,max_pct=check.maximum,
                          status='included' if valid else 'outside_score_range')
            data = [values[i:i+size] for i in range(0,len(values),size)] if valid else None
            yield data,record


@lru_cache(maxsize=2)
def assignments(size,seed,n):
    rng = random.Random(seed)
    return [tuple(zip(*boot.draw(rng,size))) for _ in range(n)]


def evaluate(meta,panel,truth):
    target,ref,n = meta['target_rmse_pp'],meta['reference'],meta['trials']
    model,bounds = guard.policy(ref,target)
    history,excess = tail.history(),rule.excess()
    units = [[relative.ticks(v) for v in row] for row in panel]
    sse = [0.]*len(METHODS)
    over = [0]*len(METHODS)
    pairs = [boot.PairedLoss() for _ in METHODS[:-1]]
    counts,loss = Counter(),Counter()
    moved_check = meta['family']=='original'
    max_error = 0.
    second_error = second_sse = 0.
    second = Counter()
    comparison = [boot.PairedLoss() for _ in METHODS]
    for positions in assignments(len(panel),meta['seed'],n):
        path = [units[b][j] for b,j in positions]
        x = relative.observe_ticks(path,target)
        prefix = path[:x.boards]
        a = tail.decide(prefix,x,ref,history)
        change = rule.decide(prefix,x,ref,history,excess,a)
        final = balanced.refine(prefix,x,ref,history,change)
        old = correction.observe((panel[b][j] for b,j in positions),target)
        _,_,action,d = guard.decide(model,bounds,old)
        mid = action=='apply'
        counts[x.boards] += 1
        counts['stop_diff'] += x.boards!=old.boards
        counts[change.reason] += 1
        if moved_check:
            moved = [v+2*relative.SCALE for v in path]
            x2 = relative.observe_ticks(moved,target)
            c2 = rule.decide(moved[:x2.boards],x2,ref,history,excess)
            f2 = balanced.refine(moved[:x2.boards],x2,ref,history,c2)
            second['changed_plus2'] += (x.boards!=x2.boards or f2!=final)
            second_error = max(second_error,abs((x2.mean-f2.shift)-(x.mean-final.shift)-2))
            counts['changed_plus2'] += (x.boards!=x2.boards or c2!=change)
            max_error = max(max_error,abs((x2.mean-c2.shift)-(x.mean-change.shift)-2))

        # Scoring starts here. The population reference is withheld from all policies.
        raw = old.mean-truth
        e = x.mean-truth
        e_mid = raw-d if mid else raw
        e_tail = e-a.shift
        e_new = e-change.shift
        errors = (raw,e_mid,e_tail,e-change.baseline,e_new)
        new_loss = e_new*e_new
        error = e-final.shift
        loss_final = error*error
        second_sse += loss_final
        second['exceed'] += abs(error)>target
        second[final.reason] += 1
        if final.shift:
            second['applied'] += 1
            second['helped'] += abs(error)<abs(e)
            second['harmed'] += abs(error)>abs(e)
        for i,err in enumerate(errors):
            squared = err*err
            comparison[i].add(squared-loss_final)
            sse[i] += squared
            over[i] += abs(err)>target
            if i<len(pairs):
                pairs[i].add(squared-new_loss)
        if change.shift:
            counts['applied'] += 1
            counts['helped'] += abs(e_new)<abs(e)
            counts['harmed'] += abs(e_new)>abs(e)
        if meta['prior_loss']:
            part = PARTS[2*int(mid)+int(bool(a.weight))]
            counts[part] += 1
            loss[part] += e_tail*e_tail-e_mid*e_mid
            if part=='mid_only':
                counts['mid_only_no_tail'] += a.reason=='no_tail'
                counts['mid_only_helped'] += abs(e_mid)<abs(raw)
            if part=='tail_only':
                counts['tail_only_lower'] += a.reason=='lower'
                counts['tail_only_harmed'] += abs(e_tail)>abs(e)
    row = dict(meta)
    for b in boot.CHECKS:
        row['n'+str(b)] = counts[b]
    row.update(mean_boards=sum(b*counts[b] for b in boot.CHECKS)/n,stop_diff=counts['stop_diff'])
    for i,name in enumerate(METHODS):
        row[name+'_rmse_pp'] = math.sqrt(sse[i]/n)
        row[name+'_exceed_pct'] = 100*over[i]/n
        if i<len(pairs):
            gain,se = pairs[i].stats(n)
            row[name+'_minus_round_mse_pp2'] = gain
            row[name+'_mcse_pp2'] = se
    row.update(applied=counts['applied'],helped=counts['helped'],harmed=counts['harmed'])
    for label in rule.LABELS:
        row['n_'+label] = counts[label]
    row.update(changed_plus2=counts['changed_plus2'] if moved_check else None,
               max_translation_error_pp=max_error if moved_check else None)
    detail = None
    if meta['prior_loss']:
        detail = dict(meta,dominant=max(PARTS,key=lambda p:loss[p]),loss_mse_pp2=sum(loss.values())/n)
        for part in PARTS:
            detail[part+'_n'] = counts[part]
            detail[part+'_mse_pp2'] = loss[part]/n
        for k in ('mid_only_no_tail','mid_only_helped','tail_only_lower','tail_only_harmed'):
            detail[k] = counts[k]
    updated = dict(meta)
    for k in ('n24','n36','n48','mean_boards','stop_diff'):
        updated[k] = row[k]
    for i,name in enumerate(METHODS):
        updated[name+'_rmse_pp'] = row[name+'_rmse_pp']
        updated[name+'_exceed_pct'] = row[name+'_exceed_pct']
        gain,se = comparison[i].stats(n)
        updated[name+'_minus_balanced_mse_pp2'] = gain
        updated[name+'_mcse_pp2'] = se
    updated.update(balanced_rmse_pp=math.sqrt(second_sse/n),balanced_exceed_pct=100*second['exceed']/n,
                   applied=second['applied'],helped=second['helped'],harmed=second['harmed'])
    for label in balanced.LABELS:
        updated['n_'+label] = second[label]
    updated.update(changed_plus2=second['changed_plus2'] if moved_check else None,
                   max_translation_error_pp=second_error if moved_check else None)
    return row,detail,updated


def run(job):
    return evaluate(*job)


def jobs(lock,previous,lost,audit):
    for name,panel,y,ref in guard_study.panels(lock):
        for data,truth,record in distributions.cases(panel,y,ref):
            if data is None:
                continue
            for target in lock['targets']:
                meta = dict(panel=name,reference=ref,family=record['family'],
                            scenario=record['scenario'],target_rmse_pp=target)
                k = key(meta)
                orig = previous[k]
                for sample,seed,n in [('main',int(orig['seed']),int(orig['trials'])),
                                      ('repeat',REPEAT,50000 if k in lost else 10000)]:
                    yield dict(**meta,prior_loss=int(k in lost),sample=sample,seed=seed,trials=n),data,truth
        if ref==9:
            for data,r in (*extra_cases(panel),*extra_cases(panel,True)):
                fresh = r['upper_factor'] in (.2,.325)
                audit.append(dict(panel=name,**r))
                if data is None:
                    continue
                truth = correction.nine_mean(data)
                for target in lock['targets']:
                    yield dict(panel=name,reference=ref,family=r['family'],scenario=r['scenario'],
                               target_rmse_pp=target,prior_loss=0,sample='fresh' if fresh else 'extra',
                               seed=20261221 if fresh else EXTRA,trials=10000),data,truth


def validate(row,previous):
    if row['stop_diff'] or row['changed_plus2']:
        raise ValueError('종료 또는 평균 이동 검산에 실패했습니다.')
    if row['sample']=='main':
        old = previous[key(row)]
        for k in ('n24','n36','n48','raw_rmse_pp','midpoint_rmse_pp','robust_rmse_pp'):
            if not math.isclose(row[k],float(old[k]),rel_tol=0,abs_tol=1e-12):
                raise ValueError(f'기존 결과와 다릅니다. {key(row)} {k}')


def summaries(rows,method='round'):
    samples = ('main','repeat','extra','fresh') if method=='balanced' else ('main','repeat','extra')
    for sample in samples:
        data = [r for r in rows if r['sample']==sample]
        if sample in ('extra','fresh'):
            subsets = [(k,[r for r in data if r['family']==k]) for k in ('scale','upper','combined')
                       if any(r['family']==k for r in data)]
        else:
            changed = [r for r in data if r['family']!='original']
            subsets = [('original',[r for r in data if r['family']=='original']),
                       ('changed',changed),('prior62',[r for r in changed if r['prior_loss']]),
                       ('other278',[r for r in changed if not r['prior_loss']]),
                       ('reduced',[r for r in changed if r['scenario'] in ('sd_0.5','sd_0.75')]),
                       ('upper',[r for r in changed if r['scenario']=='upper']),
                       ('chip_upper',[r for r in changed if r['scenario']=='chip_upper'])]
        for subset,group in subsets:
            for m in (METHODS if method=='balanced' else METHODS[:-1]):
                if m=='base':
                    selected = [r for r in group if r['reference']==9]
                else:
                    selected = group
                diffs = [r[method+'_rmse_pp']-r[m+'_rmse_pp'] for r in selected]
                tally = Counter(prior.judge(d,0) for d in diffs)
                yield dict(sample=sample,subset=subset,against=m,conditions=len(selected),
                           wins=tally['win'],ties=tally['tie'],losses=tally['loss'],
                           mean_delta_pp=math.fsum(diffs)/len(selected),max_delta_pp=max(diffs),
                           total_excess_mse_pp2=math.fsum(max(0.,-r[m+'_minus_'+method+'_mse_pp2'])
                                                        for r,d in zip(selected,diffs) if d>1e-12))


def export():
    lock = verify()
    previous,lost = baseline()
    rows,causes,audit,final = [],[],[],[]
    tasks = list(jobs(lock,previous,lost,audit))
    print(len(tasks),'조건',sum(m['trials'] for m,_,_ in tasks),'시행',file=sys.stderr,flush=True)
    with ProcessPoolExecutor(max_workers=7) as pool:
        for i,(row,detail,updated) in enumerate(pool.map(run,tasks),1):
            validate(row,previous)
            validate(updated,previous)
            final.append(updated)
            if row['sample']!='fresh':
                rows.append(row)
            if detail and row['sample']=='main':
                causes.append(detail)
            if i%100==0 or i==len(tasks):
                print(f'{i}/{len(tasks)}',file=sys.stderr,flush=True)
    verify()
    OUT.mkdir(exist_ok=True)
    original_audit = [r for r in audit if r['upper_factor'] not in (.2,.325)]
    tables = dict(causes=causes,audit=original_audit,summary=list(summaries(rows)))
    for sample in ('main','repeat','extra'):
        tables[sample] = [r for r in rows if r['sample']==sample]
    blobs = {name+'.csv':t.csv_bytes(data) for name,data in tables.items()}
    meta = dict(freeze=FREEZE,hashes=HASHES,source='XMC2015',upper_excess_pp=rule.excess())
    blobs['spec.json'] = (json.dumps(meta,indent=2)+'\n').encode('utf8')
    for line in (boot.ROOT/'validation/round_first.sha256').read_text().splitlines():
        sha,name = line.split()
        if hashlib.sha256(blobs[name]).hexdigest()!=sha:
            raise ValueError('첫 후보의 결과가 다릅니다. '+name)
    # Keep only the combined tables on disk. The above hashes reproduce the first run.
    output = dict(audit=audit,causes=causes,summary=list(summaries(final,'balanced')),
                  first_summary=tables['summary'])
    for sample in ('main','repeat','extra','fresh'):
        output[sample] = [r for r in final if r['sample']==sample]
    for name,data in output.items():
        (OUT/(name+'.csv')).write_bytes(t.csv_bytes(data))
    meta.update(revision=REVISION,revision_hashes=SECOND_HASHES)
    (OUT/'spec.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    export()
