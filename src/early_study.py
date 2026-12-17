"""Paired replay of the frozen 24-board rule with independently fixed loss sets."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys

import boot
import correction
import distributions
import early_adjustment as rule
import guard
import guard_study
import joint_study as prior
import relative
import round_adjustment as rank
import tail_adjustment as tail
import taltech as t

FREEZE = '5f49709fa9987216920abefb7e00b5e4703c1380'
HASHES = {
    'src/early_adjustment.py': '6b15e4c7c548d50bd97e309def5f3af98ded91c7986d7a5138d4548e4b93ab30',
    'validation/EARLY_PLAN.md': '5e65c72c985ad89eb43ecd95ebd0a5702305d732d689e40eff9e198983539286',
    'src/joint_study.py': 'f21d7f15f5c1bc573d2f647bd4adac5e3e51a0835415d351bb1b71cb51c343c3',
    'results/joint/main.csv': '10550d1d4fb1968c586c34ed246255429138757eccd120c231d4f5afeda72f05',
    'results/joint/repeat.csv': '33445e3a0e77898ac50cee341f28e40f077bfc4aee9120001739d1eb7a7fe028',
    'results/joint/confirm.csv': '5a45879ad2ee892f56c3109e270a4943f0aa292822a779326bbd28473a20215b',
    'results/joint/extra.csv': 'ad8743b8452890f118a4f284aa21f13d03f75fdb0fd16d2526c03f5f3e93b03f',
    'results/joint/fresh.csv': 'e1cf66ec78d8ed6c64188fe2c31aa7e9807a6c0de712e99fd50426d883ac12bd',
    'results/joint/new.csv': '072e6f5075410546acf3bd97a82502ebc8e88576230751e88798556a6263fbce',
    'results/joint/holdout.csv': 'effa180cd9fe18a453ce156f5b077f0d9cc2412f01b5d2f890c3c420c5943277'
}
OUT = t.OUT/'early'
SAMPLES = prior.SAMPLES+('check','stress','precision')
REPLAYS = ('main','repeat','confirm','check','precision')
METHODS = ('midpoint','joint','body','early')
key = prior.key


def verify():
    lock = prior.verify()
    for path,sha in HASHES.items():
        t.check_hash(boot.ROOT/path,sha)
    return lock


def baseline():
    old = {}
    flags = {}
    for sample in prior.SAMPLES:
        for row in t.read_csv(prior.OUT/(sample+'.csv')):
            k = key(row)
            old[sample,k] = row
            if sample!='main':
                continue
            changed = row['family']!='original'
            rmse = changed and float(row['joint_rmse_pp'])>float(row['midpoint_rmse_pp'])+1e-12
            exceed = changed and float(row['joint_exceed_pct'])>float(row['midpoint_exceed_pct'])
            focus = row['group'] in prior.FOCUS
            flags[k] = dict(rmse17=int(rmse),exceed23=int(exceed),focus29=int(focus))
    tally = tuple(sum(f[tag] for f in flags.values()) for tag in ('rmse17','exceed23','focus29'))
    union = sum(bool(f['rmse17'] or f['exceed23']) for f in flags.values())
    if tally!=(17,23,29) or union!=38 or sum(any(f.values()) for f in flags.values())!=64:
        raise ValueError('기준표의 열세 및 기존 29개 목록이 다릅니다.')
    return old,flags


def stress_cases(panel):
    values = [v for row in panel for v in row]
    size = len(panel[0])
    start = distributions.moments(values)
    for a in (-.2,.175,.35):
        reshaped = [x+a*abs(x-start.mean) for x in values]
        m = distributions.moments(reshaped)
        for b in (.9,1.1):
            flat = [start.mean+b*start.sd*(v-m.mean)/m.sd for v in reshaped]
            chk = distributions.moments(flat)
            if abs(chk.mean-start.mean)>1e-11 or abs(chk.sd-b*start.sd)>1e-11:
                raise ValueError('새 변환의 평균 또는 표준편차를 확인해 주세요.')
            ok = chk.minimum>=0 and chk.maximum<=200/3
            data = [flat[i:i+size] for i in range(0,len(flat),size)] if ok else None
            record = dict(scenario=f's{b:g}_u{a:g}',sd_factor=b,upper_factor=a,
                          mean_pct=chk.mean,sd_pp=chk.sd,min_pct=chk.minimum,max_pct=chk.maximum,
                          status='included' if ok else 'outside_score_range')
            yield data,record


def jobs(lock,flags,audit):
    _,groups = prior.baseline()
    other = dict(rmse17=0,exceed23=0,focus29=0)
    for m,p,y in prior.jobs(lock,groups,[],[]):
        tags = flags[key(m)] if m['sample'] in REPLAYS else other
        # Do not reuse the old "exceed23" label for the current loss set.
        meta = dict(panel=m['panel'],reference=m['reference'],scenario=m['scenario'],
                    family=m['family'],target_rmse_pp=m['target_rmse_pp'],
                    sample=m['sample'],seed=m['seed'],trials=m['trials'],**tags)
        yield meta,p,y
        if meta['sample']=='main':
            n = 50000 if any(tags.values()) else 10000
            yield dict(meta,sample='check',seed=20261226,trials=n),p,y
            # Extra sensitivity analysis after the planned replays. Equal counts throughout.
            yield dict(meta,sample='precision',seed=20261228,trials=50000),p,y
    for name,panel,_,ref in guard_study.panels(lock):
        if ref!=9:
            continue
        for data,record in stress_cases(panel):
            audit.append(dict(panel=name,**record))
            if data is None:
                continue
            y = correction.nine_mean(data)
            for target in lock['targets']:
                yield dict(panel=name,reference=ref,scenario=record['scenario'],family='combined',
                           target_rmse_pp=target,sample='stress',seed=20261227,trials=10000,**other),data,y


def estimate(path,ref,target,source,excess,slot):
    x,_,(_, (a,_)) = prior.estimate(path,ref,target,source,excess,slot)
    b,control = rule.revise(path[:x.boards],x,ref,source,excess,slot,a)
    return x,a,b,control


def attribute(g,mid,before,after,target):
    g['n'] += 1
    g['loss'] += before*before-mid*mid
    g['gain'] += before*before-after*after
    g['old_error'] += before
    g['new_error'] += after
    g['under'] += before < -target <= mid <= target
    g['over'] += -target <= mid <= target < before
    g['saved'] += abs(before)<=target<abs(mid)
    g['fixed'] += abs(after)<=target<abs(before)
    g['created'] += abs(before)<=target<abs(after)


def evaluate(job):
    meta,panel,truth = job
    n,target,ref = meta['trials'],meta['target_rmse_pp'],meta['reference']
    history,excess = tail.history(),rank.excess()
    model,bounds = guard.policy(ref,target)
    values = [v for row in panel for v in row]
    units = list(map(relative.ticks,values))
    sums,over = [0.]*len(METHODS),[0]*len(METHODS)
    losses = [boot.PairedLoss(),boot.PairedLoss()]
    saved,created = [0,0],[0,0]
    counts = Counter()
    breakdown = defaultdict(Counter)
    explain = meta['sample']=='main' and (meta['rmse17'] or meta['exceed23'])
    translate = meta['family']=='original'
    maximum = 0.
    for indices,slot in prior.assignments(len(panel),meta['seed'],n):
        path = [units[i] for i in indices]
        x,a,b,control = estimate(path,ref,target,history,excess,slot)
        obs = correction.observe((values[i] for i in indices),target)
        _,_,action,d = guard.decide(model,bounds,obs)
        if obs.boards!=x.boards or not rule.in_range(x,b.shift):
            raise ValueError('종료 또는 관측 범위 검산에 실패했습니다.')
        counts[x.boards] += 1
        counts[b.reason] += 1
        if translate:
            moved = [v+2*relative.SCALE for v in path]
            x2,_,b2,c2 = estimate(moved,ref,target,history,excess,slot)
            if x2.boards!=x.boards or b2!=b or c2!=control:
                raise ValueError('2%p 이동 후 판정이 달라졌습니다.')
            maximum = max(maximum,abs((x2.mean-b2.shift)-(x.mean-b.shift)-2))

        # Scoring starts here. No policy sees truth or the group flags.
        raw = x.mean-truth
        mid = obs.mean-truth
        if action=='apply':
            mid -= d
        before,after = raw-a.shift,raw-b.shift
        errors = mid,before,raw-control,after
        for i,e in enumerate(errors):
            sums[i] += e*e
            over[i] += abs(e)>target
        for i,diff in enumerate(losses):
            old = errors[i]
            diff.add(old*old-after*after)
            if abs(old)<=target<abs(after):
                created[i] += 1
            elif abs(after)<=target<abs(old):
                saved[i] += 1
        if explain:
            attribute(breakdown[x.boards,a.reason],mid,before,after,target)

    row = dict(meta,n24=counts[24],n36=counts[36],n48=counts[48])
    for i,name in enumerate(METHODS):
        row[name+'_rmse_pp'] = math.sqrt(sums[i]/n)
        row[name+'_exceed_pct'] = 100*over[i]/n
    for i,diff in enumerate(losses):
        for label,value in prior.paired(diff,saved[i],created[i],n).items():
            row[METHODS[i]+'_'+label] = value
    row.update(n_unconfirmed=counts['unconfirmed'],n_supported=counts['supported'],
               n_bound=counts['bound'],max_translation_error_pp=maximum if translate else None)
    parts = []
    for (boards,reason),g in sorted(breakdown.items()):
        parts.append(dict(panel=meta['panel'],reference=ref,scenario=meta['scenario'],target_rmse_pp=target,
                          boards=boards,reason=reason,count=g['n'],trials=n,
                          loss_vs_midpoint_pp2=g['loss']/n,gain_vs_joint_pp2=g['gain']/n,
                          joint_bias_pp=g['old_error']/g['n'],early_bias_pp=g['new_error']/g['n'],
                          joint_created_low=g['under'],joint_created_high=g['over'],joint_saved=g['saved'],
                          early_saved=g['fixed'],early_created=g['created']))
    return row,parts


def validate(r,old):
    if sum(r['n'+str(k)] for k in boot.CHECKS)!=r['trials'] or (r['max_translation_error_pp'] or 0)>1e-12:
        raise ValueError('시행 수 또는 이동 오차가 허용 범위를 벗어났습니다.')
    if r['sample'] in prior.SAMPLES:
        previous = old[r['sample'],key(r)]
        for k in ('seed','trials','n24','n36','n48','midpoint_rmse_pp','midpoint_exceed_pct',
                  'joint_rmse_pp','joint_exceed_pct'):
            if abs(r[k]-float(previous[k]))>1e-12:
                raise ValueError(f'기존 표 불일치 {key(r)} {k}')
    for m in METHODS[:2]:
        loss = r[m+'_rmse_pp']**2-r['early_rmse_pp']**2
        delta = r[m+'_exceed_pct']-r['early_exceed_pct']
        if abs(loss-r[m+'_gain_pp2'])>1e-12 or abs(delta-r[m+'_gain_pp'])>1e-12:
            raise ValueError('짝지은 비교 합계 오류')


def subsets(sample,rows):
    if sample not in REPLAYS:
        yield 'all',rows
        return
    changed = [r for r in rows if r['family']!='original']
    yield 'original',[r for r in rows if r['family']=='original']
    yield 'changed',changed
    for tag in ('rmse17','exceed23','focus29'):
        yield tag,[r for r in changed if r[tag]]
    yield 'union38',[r for r in changed if r['rmse17'] or r['exceed23']]
    yield 'rest302',[r for r in changed if not (r['rmse17'] or r['exceed23'])]


def summaries(tables):
    for sample in SAMPLES:
        for subset,rows in subsets(sample,tables[sample]):
            for method,against in (('joint','midpoint'),('body','midpoint'),
                                   ('early','midpoint'),('early','joint')):
                yield prior.summary(sample,subset,rows,method,against)


def transition(row):
    """Compare the two estimates to the same midpoint in this sample."""
    before = prior.outcomes(row,'joint')
    after = prior.outcomes(row,'early')
    def change(x,y):
        if x=='loss':
            return 'retained' if y=='loss' else 'resolved'
        return 'new' if y=='loss' else 'clear'
    return dict(rmse_change=change(before[0],after[0]),exceed_change=change(before[1],after[1]))


def transitions(tables):
    for sample in SAMPLES:
        for subset,rows in subsets(sample,tables[sample]):
            changes = [transition(r) for r in rows]
            out = dict(sample=sample,subset=subset,conditions=len(rows))
            for metric in ('rmse','exceed'):
                freq = Counter(r[metric+'_change'] for r in changes)
                for name in ('resolved','retained','new','clear'):
                    out[metric+'_'+name] = freq[name]
            yield out


def focus_table(tables,parts):
    mse,net = defaultdict(Counter),defaultdict(Counter)
    for p in parts:
        k = key(p)
        mse[k][p['reason']] += p['loss_vs_midpoint_pp2']
        net[k][p['reason']] += p['joint_created_low']+p['joint_created_high']-p['joint_saved']
    check = {key(r):r for r in tables['check']}
    for r in tables['main']:
        if not (r['rmse17'] or r['exceed23'] or r['focus29']):
            continue
        k = key(r)
        row = {f:r[f] for f in ('panel','reference','scenario','target_rmse_pp','rmse17','exceed23','focus29')}
        for tag,label,groups in (('rmse17','loss_pp2',mse),('exceed23','net_exceed',net)):
            value = max(groups[k].values()) if r[tag] else None
            reason = '|'.join(sorted(s for s,v in groups[k].items() if v==value)) if r[tag] else None
            row[tag+'_reason'],row[label] = reason,value
        for sample,case in (('main',r),('check',check[k])):
            for name in ('midpoint','joint','early'):
                for metric in ('_rmse_pp','_exceed_pct'):
                    row[sample+'_'+name+metric] = case[name+metric]
            for against in ('midpoint','joint'):
                vals = prior.outcomes(case,'early',against)
                row[sample+'_rmse_vs_'+against],row[sample+'_exceed_vs_'+against] = vals[:2]
        yield row


def reports(tables):
    return dict(summary=list(summaries(tables)),transitions=list(transitions(tables)),
                focus=list(focus_table(tables,tables['causes'])))


def run():
    lock = verify()
    old,flags = baseline()
    audit,parts = [],[]
    tasks = list(jobs(lock,flags,audit))
    tasks.sort(key=lambda j:(len(j[1]),j[0]['seed'],j[0]['trials']))
    print(len(tasks),'조건',sum(m['trials'] for m,_,_ in tasks),'회',file=sys.stderr,flush=True)
    tables = {sample:[] for sample in SAMPLES}
    with ProcessPoolExecutor(max_workers=7) as pool:
        for i,(row,detail) in enumerate(pool.map(evaluate,tasks),1):
            validate(row,old)
            tables[row['sample']].append(row)
            parts.extend(detail)
            if i%100==0 or i==len(tasks):
                print(f'{i}/{len(tasks)}',file=sys.stderr,flush=True)
    verify()
    for rows in tables.values():
        rows.sort(key=key)
    parts.sort(key=lambda r:(key(r),r['boards'],r['reason']))
    tables.update(causes=parts,audit=audit)
    tables.update(reports(tables))
    OUT.mkdir(exist_ok=True)
    for name,rows in tables.items():
        (OUT/(name+'.csv')).write_bytes(t.csv_bytes(rows))
    spec = dict(freeze=FREEZE,hashes=HASHES)
    (OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run()
