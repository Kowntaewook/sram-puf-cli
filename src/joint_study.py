"""Same-permutation comparisons of the two frozen rules. Only this module scores truth."""
from array import array
from collections import Counter, defaultdict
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
import joint_adjustment as rule
import joint_refinement as final
import relative
import robust_study as prior
import round_adjustment as rank
import round_study as rs
import tail_adjustment as tail
import taltech as t

FREEZE = '32f9386b37022cccdbd772752b7e39870946e7cd'
HASHES = {
    'src/joint_adjustment.py':'3635284515f09802894dca2b6b83358510a850f0ecb4efdcecaf77d2b0e1f1be',
    'validation/JOINT_PLAN.md':'e89b632c2e54e28463bee2d5ae00d1a2ba25d543706bb08fecf5c09d7a70fd29',
    'src/round_study.py':'5a3b6efef6986137f324542c49049f0b4c445b93d072be3aa5831be019a03b33',
    'results/round/main.csv':'e72b0352430cdc46779a8444e283f6ef6372b81f25ed670c4613623547d561a5',
    'results/round/extra.csv':'89f4360901f5abf8ade79c2bd0e3d73cdb3be859787279904bbae69d2982b031',
    'results/round/fresh.csv':'6a1880d4580294571390c8ad442a42516fc99262f7e556424ee7677db7a6c1f7',
}
REVISION = 'dbb1a543dac70e734e836265b191ce34e9477b51'
REVISED = {
    'src/joint_refinement.py':'7b75db86717178a66b464d4adde5ce3288d42311abf84f5dd0624f472fee0859',
    'validation/JOINT_REFINEMENT.md':'3a87c9e13a3bf3988c03de7aea342a6e52a182c6ae605aa4c773851deb4e2258',
    'validation/joint_first.sha256':'7a3dd45a6a206460824506a20ec99f6e38d89498d027514ebd7a8f08f764da4f',
}
OUT = t.OUT/'joint'
METHODS = ('raw','midpoint','balanced','scores','joint')
FIRST = ('main','repeat','extra','fresh','new')
SAMPLES = FIRST+('confirm','holdout')
FOCUS = ('prior7','new22')
key = rs.key


def verify():
    lock = rs.verify()
    for path,expected in {**HASHES,**REVISED}.items():
        t.check_hash(boot.ROOT/path,expected)
    return lock


def baseline():
    old,groups = {},{}
    for sample in ('main','extra','fresh'):
        for r in t.read_csv(rs.OUT/(sample+'.csv')):
            k = key(r)
            old[sample,k] = r
            if sample!='main':
                continue
            if r['family']=='original':
                group = 'original'
            elif prior.judge(float(r['balanced_rmse_pp']),float(r['midpoint_rmse_pp']))=='loss':
                group = 'prior7' if int(r['prior_loss']) else 'new22'
            elif float(r['balanced_exceed_pct'])>float(r['midpoint_exceed_pct']):
                group = 'exceed23'
            else:
                group = 'other'
            groups[k] = group
    if Counter(groups.values())!=dict(original=32,prior7=7,new22=22,exceed23=23,other=288):
        raise ValueError('고정된 비교 집합이 달라졌습니다.')
    return old,groups


def new_cases(panel,holdout=False):
    v = [x for row in panel for x in row]
    start = distributions.moments(v)
    size = len(panel[0])
    for a in ((-.275,.08) if holdout else (-.15,.30)):
        moved = [x+a*abs(x-start.mean) for x in v]
        m = distributions.moments(moved)
        for b in ((.8,1.075) if holdout else (.65,.825,1.15)):
            new = [start.mean+b*start.sd*(x-m.mean)/m.sd for x in moved]
            check = distributions.moments(new)
            if abs(start.mean-check.mean)>1e-11 or abs(b*start.sd-check.sd)>1e-11:
                raise ValueError('평균 또는 표준편차가 설계와 다릅니다.')
            valid = check.minimum>=0 and check.maximum<=200/3
            record = dict(scenario=f's{b:g}_u{a:g}',sd_factor=b,upper_factor=a,
                          mean_pct=check.mean,sd_pp=check.sd,min_pct=check.minimum,max_pct=check.maximum,
                          status='included' if valid else 'outside_score_range')
            data = [new[i:i+size] for i in range(0,len(new),size)] if valid else None
            yield data,record


def jobs(lock,groups,audit,more):
    for meta,data,y in rs.jobs(lock,*rs.baseline(),[]):
        if meta['sample']=='repeat':
            continue
        group = groups[key(meta)] if meta['sample']=='main' else 'additional'
        meta = dict(meta,group=group)
        yield meta,data,y
        if meta['sample']=='main':
            for sample,seed in (('repeat',20261222),('confirm',20261224)):
                yield dict(meta,sample=sample,seed=seed,trials=50000 if group in FOCUS else 10000),data,y
    yield from additional(lock,audit,False)
    yield from additional(lock,more,True)


def additional(lock,audit,holdout):
    for name,panel,_,ref in guard_study.panels(lock):
        if ref!=9:
            continue
        for data,r in new_cases(panel,holdout):
            audit.append(dict(panel=name,**r))
            if data is None:
                continue
            truth = correction.nine_mean(data)
            for target in lock['targets']:
                yield dict(panel=name,reference=ref,family='combined',scenario=r['scenario'],
                           target_rmse_pp=target,prior_loss=0,sample='holdout' if holdout else 'new',
                           seed=20261225 if holdout else 20261223,
                           trials=10000,group='additional'),data,truth


# The recorded assignment identifies where physical position 1 was placed.
# No scores are used to reconstruct this permutation.
def design_slot(columns):
    mask = tuple(0 in boot.TRIPLES[i] for i in columns[:len(boot.BLOCK)])
    return rank.MASKS.index(mask)


@lru_cache(maxsize=4)
def assignments(size,seed,n):
    rng = random.Random(seed)
    width = len(boot.TRIPLES)
    paths = []
    for _ in range(n):
        boards,cols = boot.draw(rng,size)
        paths.append((array('H',(width*b+j for b,j in zip(boards,cols))),design_slot(cols)))
    return paths


def paired(diffs,saved,created,n):
    gain,se = diffs.stats(n)
    rate = (saved-created)/n
    rate_se = math.sqrt(max(0.,(saved+created)/n-rate**2)/(n-1))
    return dict(gain_pp2=gain,mcse_pp2=se,saved=saved,created=created,
                gain_pp=100*rate,mcse_pp=100*rate_se)


def estimate(path,ref,target,source,excess,slot):
    x = relative.observe_ticks(path,target)
    prefix = path[:x.boards]
    initial = rank.decide(prefix,x,ref,source,excess)
    old = balanced.refine(prefix,x,ref,source,initial)
    proposal,blind = rule.candidates(prefix,x,ref,source,excess,old,slot)
    revised = final.refine(prefix,x,ref,source,proposal)
    limited = revised if proposal is blind else final.refine(prefix,x,ref,source,blind)
    return x,old,((proposal,blind),(revised,limited))


def evaluate(job):
    meta,panel,truth = job
    n,target,ref = meta['trials'],meta['target_rmse_pp'],meta['reference']
    source,excess = tail.history(),rank.excess()
    model,bounds = guard.policy(ref,target)
    floats = [x for row in panel for x in row]
    units = list(map(relative.ticks,floats))
    focus = meta['sample']=='main' and meta['group'] in FOCUS
    check = meta['family']=='original'
    states = [([0.]*len(METHODS),[0]*len(METHODS),Counter(),
               [(i,boot.PairedLoss()) for i in (1,2)],Counter(),Counter(),defaultdict(Counter))
              for _ in range(2)]
    max_error = [0.,0.]
    for indexes,slot in assignments(len(panel),meta['seed'],n):
        path = [units[i] for i in indexes]
        x,old,versions = estimate(path,ref,target,source,excess,slot)
        obs = correction.observe((floats[i] for i in indexes),target)
        _,_,action,d = guard.decide(model,bounds,obs)
        if obs.boards!=x.boards:
            raise ValueError('비교 대상의 종료 대수가 다릅니다.')
        if check:
            moved = [v+2*relative.SCALE for v in path]
            x2,_,moved_versions = estimate(moved,ref,target,source,excess,slot)
            if x.boards!=x2.boards or versions!=moved_versions:
                raise ValueError('평균 이동 후 판정이 달라졌습니다.')
            for z,pair in enumerate(versions):
                for p in pair:
                    err = abs((x2.mean-p.shift)-(x.mean-p.shift)-2)
                    max_error[z] = max(max_error[z],err)

        raw,e = obs.mean-truth,x.mean-truth
        mid = raw-d if action=='apply' else raw
        for z,(a,b) in enumerate(versions):
            totals,over,counts,comparisons,saved,created,details = states[z]
            counts[x.boards] += 1
            counts[a.reason] += 1
            before,after = e-old.shift,e-a.shift
            errors = raw,mid,before,e-b.shift,after
            bad = abs(after)>target
            for i,err in enumerate(errors):
                totals[i] += err*err
                over[i] += abs(err)>target
            for i,diff in comparisons:
                comparator = errors[i]
                diff.add(comparator*comparator-after*after)
                if (abs(comparator)>target)!=bad:
                    (created if bad else saved)[i] += 1
            if focus:
                g = details[x.boards,old.reason]
                g['n'] += 1
                g['mid'] += mid
                g['old'] += before
                g['new'] += after
                g['loss'] += before*before-mid*mid
                g['gain'] += before*before-after*after
                g['old_under'] += before < -target <= mid <= target
                g['old_over'] += -target <= mid <= target < before
                g['old_saved'] += abs(before)<=target<abs(mid)
                g['new_saved'] += abs(after)<=target<abs(before)
                g['new_created'] += abs(before)<=target<abs(after)
    results = []
    for z,(totals,over,counts,comparisons,saved,created,details) in enumerate(states):
        row = dict(meta,n24=counts[24],n36=counts[36],n48=counts[48])
        for i,name in enumerate(METHODS):
            row[name+'_rmse_pp'] = math.sqrt(totals[i]/n)
            row[name+'_exceed_pct'] = 100*over[i]/n
        for i,diff in comparisons:
            for label,value in paired(diff,saved[i],created[i],n).items():
                row[METHODS[i]+'_'+label] = value
        row.update(n_scheduled=counts['scheduled'],n_central=counts['central'],
                   max_translation_error_pp=max_error[z] if check else None)
        causes = []
        for (stop,reason),g in sorted(details.items()):
            k = g['n']
            causes.append(dict(group=meta['group'],panel=meta['panel'],scenario=meta['scenario'],
                               target_rmse_pp=target,boards=stop,reason=reason,trials=n,count=k,
                               midpoint_bias_pp=g['mid']/k,balanced_bias_pp=g['old']/k,joint_bias_pp=g['new']/k,
                               loss_vs_midpoint_pp2=g['loss']/n,gain_vs_balanced_pp2=g['gain']/n,
                               old_created_low=g['old_under'],old_created_high=g['old_over'],
                               old_saved=g['old_saved'],joint_saved=g['new_saved'],joint_created=g['new_created']))
        if z:
            row.update(n_late=counts['late'],n_capped=counts['capped'])
        results.append((row,causes))
    return results


def validate(row,old):
    n = row['trials']
    if sum(row['n'+str(k)] for k in boot.CHECKS)!=n or (row['max_translation_error_pp'] or 0)>1e-12:
        raise ValueError('종료 또는 이동 검산 실패')
    if row['sample'] in ('main','extra','fresh'):
        expected = old[row['sample'],key(row)]
        for k in ('seed','trials','n24','n36','n48',*(m+t for m in METHODS[:3]
                                                     for t in ('_rmse_pp','_exceed_pct'))):
            if abs(row[k]-float(expected[k]))>1e-12:
                raise ValueError(f'기준표 불일치 {key(row)} {k}')
    for name in ('midpoint','balanced'):
        gain = row[name+'_rmse_pp']**2-row['joint_rmse_pp']**2
        rate = row[name+'_exceed_pct']-row['joint_exceed_pct']
        if abs(gain-row[name+'_gain_pp2'])>1e-12 or abs(rate-row[name+'_gain_pp'])>1e-12:
            raise ValueError('대응 비교 검산 실패')


def outcomes(r,method='joint',against='midpoint'):
    rmse = prior.judge(r[method+'_rmse_pp'],r[against+'_rmse_pp'])
    excess = prior.judge(r[method+'_exceed_pct'],r[against+'_exceed_pct'])
    change = {rmse,excess}
    if rmse==excess:
        label = {'win':'both_win','tie':'tie','loss':'both_loss'}[rmse]
    elif 'tie' in change:
        label = 'one_win' if 'win' in change else 'one_loss'
    else:
        label = 'mixed'
    return rmse,excess,label


def subsets(sample,rows):
    if sample not in ('main','repeat','confirm'):
        yield 'all',rows
        return
    changed = [r for r in rows if r['group']!='original']
    for group in ('original',*FOCUS,'exceed23','other'):
        yield group,[r for r in rows if r['group']==group]
    yield 'focus29',[r for r in changed if r['group'] in FOCUS]
    yield 'rest311',[r for r in changed if r['group'] not in FOCUS]
    yield 'changed',changed


def summary(sample,subset,rows,method,against):
    n = len(rows)
    rmse,exceed,joint = map(Counter,zip(*(outcomes(r,method,against) for r in rows)))
    def mean(name):
        return math.fsum(r[name] for r in rows)/n
    a,b = method+'_rmse_pp',against+'_rmse_pp'
    x,y = method+'_exceed_pct',against+'_exceed_pct'
    return dict(sample=sample,subset=subset,method=method,against=against,conditions=n,
                rmse_pp=mean(a),reference_rmse_pp=mean(b),
                exceed_pct=mean(x),reference_exceed_pct=mean(y),
                rmse_wins=rmse['win'],rmse_losses=rmse['loss'],
                exceed_wins=exceed['win'],exceed_losses=exceed['loss'],
                both_win=joint['both_win'],one_win=joint['one_win'],tie=joint['tie'],
                mixed=joint['mixed'],one_loss=joint['one_loss'],both_loss=joint['both_loss'],
                zero_before=sum(r[y]==0 for r in rows),
                zero_kept=sum(r[y]==0 and r[x]==0 for r in rows),
                max_rmse_loss_pp=max(max(0.,r[a]-r[b]) for r in rows),
                max_exceed_loss_pp=max(max(0.,r[x]-r[y]) for r in rows),
                excess_mse_pp2=math.fsum(r[a]**2-r[b]**2 for r in rows if r[a]>r[b]+1e-12))


def summaries(tables,first=False):
    comparisons = [('balanced','midpoint'),('scores','midpoint'),('scores','balanced'),
                   ('joint','scores'),('joint','midpoint'),('joint','balanced')]
    if not first:
        comparisons.append(('joint','initial'))
    for sample in FIRST if first else SAMPLES:
        for subset,rows in subsets(sample,tables[sample]):
            for method,against in comparisons:
                yield summary(sample,subset,rows,method,against)


def focus_table(tables,causes):
    """One line per frozen condition, with its largest signed MSE contribution."""
    loss = defaultdict(Counter)
    for part in causes:
        k = key(dict(part,reference=9))
        loss[k][part['reason']] += part['loss_vs_midpoint_pp2']
    check = {key(r):r for r in tables['confirm']}
    for r in sorted(tables['main'],key=lambda r:(r['group']!='prior7',key(r))):
        if r['group'] not in FOCUS:
            continue
        k = key(r)
        reason,amount = loss[k].most_common(1)[0]
        row = dict(group=r['group'],panel=r['panel'],scenario=r['scenario'],
                   target_rmse_pp=r['target_rmse_pp'],leading_reason=reason,
                   leading_loss_pp2=amount)
        for sample,case in (('main',r),('confirm',check[k])):
            for method in ('midpoint','balanced','joint'):
                for metric in ('_rmse_pp','_exceed_pct'):
                    row[sample+'_'+method+metric] = case[method+metric]
            for ref in ('midpoint','balanced'):
                row[sample+'_vs_'+ref] = outcomes(case,against=ref)[2]
        yield row


def export(tables,causes,audit,more=None):
    first = more is None
    for rows in tables.values():
        rows.sort(key=key)
    causes.sort(key=lambda r:(r['group'],r['panel'],r['scenario'],r['target_rmse_pp'],r['boards'],r['reason']))
    tables.update(causes=causes,audit=audit,summary=list(summaries(tables,first)))
    meta = dict(freeze=FREEZE,hashes=HASHES,anchor_position=1,source='XMC2015')
    if not first:
        tables['holdout_audit'] = more
        tables['focus29'] = list(focus_table(tables,causes))
        meta.update(revision=REVISION,revision_hashes=REVISED)
    blobs = {name+'.csv':t.csv_bytes(rows) for name,rows in tables.items()}
    blobs['spec.json'] = (json.dumps(meta,indent=2)+'\n').encode('utf8')
    if first:
        manifest = boot.ROOT/'validation/joint_first.sha256'
        for line in manifest.read_text().splitlines():
            expected,name = line.split()
            if hashlib.sha256(blobs[name]).hexdigest()!=expected:
                raise ValueError('첫 비교 결과와 달라졌습니다. '+name)
    else:
        OUT.mkdir(exist_ok=True)
        for name,blob in blobs.items():
            (OUT/name).write_bytes(blob)


def run():
    lock = verify()
    old,groups = baseline()
    audit,more,causes,early = [],[],[],[]
    tasks = list(jobs(lock,groups,audit,more))
    tasks.sort(key=lambda j:(len(j[1]),j[0]['seed'],j[0]['trials']))
    print(len(tasks),'조건',sum(meta['trials'] for meta,_,_ in tasks),'회',file=sys.stderr,flush=True)
    initial = {sample:[] for sample in FIRST}
    tables = {sample:[] for sample in SAMPLES}
    with ProcessPoolExecutor(max_workers=7) as pool:
        for i,((one,base),(row,detail)) in enumerate(pool.map(evaluate,tasks),1):
            validate(one,old)
            validate(row,old)
            if one['sample'] in FIRST:
                initial[one['sample']].append(one)
                early.extend(base)
            for m,label in (('joint','initial'),('scores','initial_scores')):
                for suffix in ('_rmse_pp','_exceed_pct'):
                    row[label+suffix] = one[m+suffix]
            for a,b in zip(detail,base,strict=True):
                a['initial_bias_pp'] = b['joint_bias_pp']
            tables[row['sample']].append(row)
            causes.extend(detail)
            if i%50==0 or i==len(tasks):
                print(f'{i}/{len(tasks)}',file=sys.stderr,flush=True)
    verify()
    export(initial,early,audit)
    export(tables,causes,audit,more)


if __name__=='__main__':
    run()
