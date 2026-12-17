"""Paired transfer evaluation with frozen cohorts and a shared stop per draw."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys

import boot
import correction
import distributions
import evidence
import evidence_study as old
import guard
import guard_study
import joint_study as paired
import relative
import taltech as t
import transfer_adjustment as rule

FREEZE = '674812dd489f8e11be880744b697f35499c45ea5'
HASHES = {
    'src/transfer_adjustment.py': '194286fdf558e618bff769f2fb7f34aab687e11f1d9efd73ccb11370aad8235c',
    'validation/TRANSFER_PLAN.md': '6c75315502842cbdc0aedd666a6a0047bda2d933ac40f72ba49f779b7c31ee40',
    'src/evidence_study.py': 'd4bca48c8f47176e154b49f309fc82cbb962b859f4dc543f9b3ca1d5ad3fb116',
    'results/evidence/main.csv': '139548e1c75af3912b9f00f24f215a0bc54a3410d9c52d4c5be037db98b1e551',
    'results/evidence/repeat.csv': '3f41ebbb045cc588e3e54388abc94c05af18b5a38b6daa42af8bfd9b291cfbcf',
    'results/evidence/extra.csv': '277e171637169c2f11b43d91f6be7866ab4c6c074540486c2d2b70bda8b35ef5',
    'results/evidence/fresh.csv': 'f9d36bf6aea7907bfb7c73f3c76abd785a5eb57aed1b5a0cffc1fa81d149c75d',
    'results/evidence/new.csv': '3018fe48847f528633d13ba2dbbbe8f12d80fbf082ea07dacf93879503a8fdd5',
    'results/evidence/confirm.csv': '7e1221ae7ab7c35d0b5f4bbb090c081f017f649a2cbceb1ec7c3f2ca2f540ce8',
    'results/evidence/holdout.csv': '6210f321ef0a1e41e72ef29f10916baa31a58d09955c0b0025305cf6079e738d',
    'results/evidence/check.csv': '8a62133df7d7a6baf6c5e22c6fd294a007d5e4c49fc70d9e0283e0df4e957fd2',
    'results/evidence/stress.csv': '4ee0db5e2a83ef0ecc4ad35cf9d5372d03458889e63bc5c0a923b86570b86730',
    'results/evidence/precision.csv': 'e0136f3270a890aa7778a0c2f73f4c3c9c968e29a1d59b1940c53ac384c29fce',
    'results/evidence/replica.csv': '8eebd2cd5555991c7d2c2d9c44e91cb93d38c20fdaa3968d8f66f9e8bbeb72c4',
    'results/evidence/recheck.csv': '53844fc6843e573b21261a9481e9b77383bdeddd2648c843ce774f1b741f0349',
    'results/evidence/curve.csv': '7a7cd5e3399339f532172c8a9c2537e246eeb0b316c5681c71d5632e4ffb97ca'
}
OUT = t.OUT/'transfer'
SAMPLES = old.SAMPLES+('replay','asymmetry','radial','p6')
MAIN = old.MAIN+('replay',)
STRESS = old.STRESS+('asymmetry',)
METHODS = ('midpoint','early','evidence','body','rounds','transfer')
BRANCHES = ('discordant','constrained','separated')
key = old.key


def verify():
    lock = old.verify()
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return lock


def baseline():
    records = {(s,key(r)):r for s in old.SAMPLES for r in evidence.read(s)}
    flags = {}
    for (s,k),r in records.items():
        if s=='main' and r['family']!='original':
            rmse,exceed,_ = paired.outcomes(r,'evidence','early')
            flags[k] = dict(regressed194=int(rmse=='loss'),rate34=int(exceed=='loss'))
    if (len(flags)!=340 or sum(f['regressed194'] for f in flags.values())!=194
            or sum(f['rate34'] for f in flags.values())!=34):
        raise ValueError('고정 목록이 다릅니다.')
    return records,flags


def curves(panel):
    values = [v for row in panel for v in row]
    p = distributions.moments(values)
    size = len(panel[0])
    for a in (-.6,.6):
        z = [(x-p.mean)/p.sd for x in values]
        raw = [u+a*u/(1+abs(u)) for u in z]
        q = distributions.moments(raw)
        for b in (.9,1.1):
            flat = [p.mean+b*p.sd*(u-q.mean)/q.sd for u in raw]
            chk = distributions.moments(flat)
            if abs(chk.mean-p.mean)>1e-11 or abs(chk.sd-b*p.sd)>1e-11:
                raise ValueError('평균 또는 표준편차 오류')
            include = chk.minimum>=0 and chk.maximum<=200/3
            data = [flat[i:i+size] for i in range(0,len(flat),size)] if include else None
            yield data,dict(scenario=f's{b:g}_r{a:g}',a=a,b=b,mean_pct=chk.mean,sd_pp=chk.sd,
                            min_pct=chk.minimum,max_pct=chk.maximum,
                            status='included' if include else 'outside_score_range')


def jobs(lock,flags,audit):
    empty = dict(regressed194=0,rate34=0)
    for m,p,y in old.jobs(lock,old.baseline()[1],[]):
        s = m['sample']
        meta = dict(m,**(flags.get(key(m),empty) if s in MAIN else empty))
        yield meta,p,y
        if s in ('main','stress'):
            name,seed = ('replay',20270101) if s=='main' else ('asymmetry',20270102)
            yield dict(meta,sample=name,seed=seed,trials=20000),p,y
        # Follow-up after replay. Keep it separate from the preplanned samples.
        if s=='main' and m['panel']=='SRAM_1024x32_m16' and m['family']!='original':
            n = 500000 if m['scenario']=='sd_2' else 100000
            yield dict(meta,sample='p6',seed=20270104,trials=n),p,y
    for name,p,_,ref in guard_study.panels(lock):
        if ref!=9:
            continue
        for data,info in curves(p):
            audit.append(dict(panel=name,**info))
            if data is None:
                continue
            truth = correction.nine_mean(data)
            for target in lock['targets']:
                yield dict(panel=name,reference=9,scenario=info['scenario'],family='radial',
                           target_rmse_pp=target,sample='radial',seed=20270103,trials=10000,
                           rmse17=0,exceed23=0,focus29=0,main7=0,stress8=0,stress10=0,**empty),data,truth


def predict(path,reference,target,slot):
    x,a,b,_,_ = old.predict(path,reference,target,slot)
    c = rule.revise(path[:x.boards],x,reference,slot,a,b,rule.tail.history().width)
    return x,a,b,c


class Score:
    def __init__(self,meta):
        self.meta = meta
        self.target = meta['target_rmse_pp']
        self.n = meta['trials']
        self.policy = guard.policy(meta['reference'],self.target)
        self.explain = meta['sample']=='main' and meta['regressed194']
        self.parts = defaultdict(Counter)
        self.counts = Counter()
        self.sums = [0.]*len(METHODS)
        self.over = [0]*len(METHODS)
        self.losses = [boot.PairedLoss() for _ in METHODS[:3]]
        self.saved,self.created = [0]*3,[0]*3

    def add(self,obs,pred,truth):
        x,a,b,c = pred
        target = self.target
        _,_,action,d = guard.decide(*self.policy,obs)
        raw = x.mean-truth
        mid = obs.mean-truth
        if action=='apply':
            mid -= d
        before,prior,after = raw-a.shift,raw-b.shift,raw-c.shift
        body,rounds = (prior,after) if a.reason in rule.previous.ACTIVE else (after,prior)
        errors = mid,before,prior,body,rounds,after
        self.counts[x.boards] += 1
        self.counts[b.reason] += 1
        self.counts[c.reason,True] += 1
        for i,err in enumerate(errors):
            self.sums[i] += err*err
            self.over[i] += abs(err)>target
        for i,loss in enumerate(self.losses):
            prev = errors[i]
            loss.add(prev*prev-after*after)
            if abs(prev)<=target<abs(after):
                self.created[i] += 1
            elif abs(after)<=target<abs(prev):
                self.saved[i] += 1
        if self.explain and b.reason in BRANCHES:
            g = self.parts[b.reason]
            g['n'] += 1
            g['loss'] += prior*prior-before*before
            g['change'] += (abs(prior)>target)-(abs(before)>target)
            g['gain'] += prior*prior-after*after
            g['saved'] += (abs(prior)>target)-(abs(after)>target)

    def finish(self):
        n,c,m = self.n,self.counts,self.meta
        row = dict(m,n24=c[24],n36=c[36],n48=c[48])
        for i,name in enumerate(METHODS):
            row[name+'_rmse_pp'] = math.sqrt(self.sums[i]/n)
            row[name+'_exceed_pct'] = 100*self.over[i]/n
        for i,loss in enumerate(self.losses):
            for label,v in paired.paired(loss,self.saved[i],self.created[i],n).items():
                row[METHODS[i]+'_'+label] = v
        for reason in BRANCHES:
            row['n_'+reason] = c[reason]
        for reason in ('spread','release','taper'):
            row['n_'+reason] = c[reason,True]
        parts = []
        if self.explain:
            for reason in BRANCHES:
                g = self.parts[reason]
                case = {k:m[k] for k in ('sample','panel','reference','scenario','target_rmse_pp')}
                case.update(reason=reason,count=g['n'],trials=n,loss_vs_early_pp2=g['loss']/n,
                            extra_exceedances=g['change'],recovered_pp2=g['gain']/n,
                            net_saved=g['saved'])
                parts.append(case)
            loss = math.fsum(g['loss_vs_early_pp2'] for g in parts)
            delta = row['evidence_rmse_pp']**2-row['early_rmse_pp']**2
            if abs(loss-delta)>1e-12 or sum(g['extra_exceedances'] for g in parts)!=self.over[2]-self.over[1]:
                raise ValueError('기존 열세의 분기별 기여도 오류')
        return row,parts


def evaluate(batch):
    cases,panel,truth = batch
    scores = [Score(m) for m in cases]
    flat = [v for row in panel for v in row]
    units = list(map(relative.ticks,flat))
    ref = cases[0]['reference']
    seed = cases[0]['seed']
    for j,(indices,slot) in enumerate(paired.assignments(len(panel),seed,max(s.n for s in scores))):
        path = [units[i] for i in indices]
        pred = None
        for score in scores:
            if j>=score.n:
                continue
            # Sorted from most permissive to strictest. Reuse a stop only when
            # the stricter test passes there too. The midpoint model is target-specific.
            if pred is None or pred[0].se>score.target or obs.se>score.target:
                pred = predict(path,ref,score.target,slot)
                obs = correction.observe((flat[i] for i in indices),score.target)
                x,a,b,c = pred
                if obs.boards!=x.boards or not rule.early.in_range(x,c.shift):
                    raise ValueError('종료 또는 관측 범위 검산 오류')
            score.add(obs,pred,truth)
    return [s.finish() for s in scores]


def validate(r,records):
    if r['n24']+r['n36']+r['n48']!=r['trials']:
        raise ValueError('시행 수가 맞지 않습니다.')
    if r['sample'] in old.SAMPLES:
        prior = records[r['sample'],key(r)]
        for k in ('seed','trials','n24','n36','n48','midpoint_rmse_pp','midpoint_exceed_pct',
                  'early_rmse_pp','early_exceed_pct','evidence_rmse_pp','evidence_exceed_pct',
                  'n_discordant','n_constrained','n_separated'):
            if abs(r[k]-prior[k])>1e-12:
                raise ValueError(f'기존 결과 불일치 {key(r)} {k}')
    for m in METHODS[:3]:
        delta = r[m+'_rmse_pp']**2-r['transfer_rmse_pp']**2
        rate = r[m+'_exceed_pct']-r['transfer_exceed_pct']
        if abs(delta-r[m+'_gain_pp2'])>1e-12 or abs(rate-r[m+'_gain_pp'])>1e-12:
            raise ValueError('짝지은 차이의 합계 오류')


def subsets(sample,rows):
    if sample in MAIN:
        yield 'original',[r for r in rows if r['family']=='original']
        pool = [r for r in rows if r['family']!='original']
        yield 'changed',pool
        for name in ('regressed194','rate34','focus29','main7','rmse17','exceed23'):
            yield name,[r for r in pool if r[name]]
    else:
        pool = rows
        yield 'all',pool
        if sample=='p6':
            return
        if sample in STRESS:
            for name in ('stress8','stress10'):
                yield name,[r for r in rows if r[name]]
            yield 'union15',[r for r in rows if r['stress8'] or r['stress10']]
    yield 'without-xmc',[r for r in pool if r['panel']!='XMC2016']


def transition(row,against='early'):
    before = paired.outcomes(row,'evidence',against)
    after = paired.outcomes(row,'transfer',against)
    def change(a,b):
        if a=='loss':
            return 'retained' if b=='loss' else 'resolved'
        return 'new' if b=='loss' else 'clear'
    return dict(rmse_change=change(before[0],after[0]),exceed_change=change(before[1],after[1]))


def complete_parts(rows,parts):
    """Include changes on paths outside the three evidence interventions."""
    by_key = defaultdict(list)
    for p in parts:
        by_key[key(p)].append(p)
    for row in rows:
        if not row['regressed194']:
            continue
        branch = by_key[key(row)]
        if {p['reason'] for p in branch}!=set(BRANCHES) or len(branch)!=3:
            raise ValueError('분기 기록을 확인해 주세요.')
        other = dict(branch[0],reason='other',loss_vs_early_pp2=0.,extra_exceedances=0,
                     count=row['trials']-sum(p['count'] for p in branch),
                     recovered_pp2=row['evidence_gain_pp2']-math.fsum(p['recovered_pp2'] for p in branch),
                     net_saved=row['evidence_saved']-row['evidence_created']-sum(p['net_saved'] for p in branch))
        yield from branch
        yield other


def focus_table(tables):
    parts = defaultdict(list)
    for p in tables['causes']:
        parts[key(p)].append(p)
    replay = {key(r):r for r in tables['replay']}
    for r in tables['main']:
        if not r['regressed194']:
            continue
        row = {k:r[k] for k in ('panel','reference','scenario','target_rmse_pp','rate34','focus29')}
        details = parts[key(r)]
        top = max(details,key=lambda p:p['loss_vs_early_pp2'])
        row.update(leading=top['reason'],leading_loss_pp2=top['loss_vs_early_pp2'])
        for prefix,case in (('main_',r),('replay_',replay[key(r)])):
            for method in ('early','evidence','transfer'):
                for metric in ('_rmse_pp','_exceed_pct'):
                    row[prefix+method+metric] = case[method+metric]
            for label,v in transition(case).items():
                row[prefix+label] = v
        yield row


def by_panel(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r['panel']].append(r)
    return groups


def sensitivity(sample,subset,rows):
    """Only reweight evaluation results. No panel label enters prediction."""
    groups = by_panel(rows)
    def average(values):
        return math.fsum(values)/len(values)
    def weighted(name,blocks):
        result = dict(sample=sample,subset=subset,weighting=name,units=len(blocks),
                      conditions=sum(len(b) for b in blocks))
        for method in ('early','evidence','transfer'):
            for suffix in ('_rmse_pp','_exceed_pct'):
                col = method+suffix
                result[col] = average([average([r[col] for r in block]) for block in blocks])
        return result
    yield weighted('panel',list(groups.values()))
    families = defaultdict(list)
    for panel,cases in groups.items():
        families['RF' if panel.startswith('RF_') else panel].extend(cases)
    yield weighted('group',list(families.values()))
    if len(groups)>1:
        for panel in sorted(groups):
            yield weighted('omit_'+panel,[[r] for r in rows if r['panel']!=panel])


def reports(tables):
    summaries,changes,panels,weights = [],[],[],[]
    for sample in SAMPLES:
        for group,rows in subsets(sample,tables[sample]):
            for against in METHODS[:3]:
                summaries.append(paired.summary(sample,group,rows,'transfer',against))
            for against in ('early','midpoint'):
                out = dict(sample=sample,subset=group,against=against,conditions=len(rows))
                data = [transition(r,against) for r in rows]
                for metric in ('rmse','exceed'):
                    freq = Counter(r[metric+'_change'] for r in data)
                    for name in ('resolved','retained','new','clear'):
                        out[metric+'_'+name] = freq[name]
                changes.append(out)
            if group not in ('changed','original','all','without-xmc'):
                continue
            for method in ('body','rounds'):
                summaries.append(paired.summary(sample,group,rows,method,'evidence'))
            weights.extend(sensitivity(sample,group,rows))
            if group!='without-xmc':
                for panel,block in sorted(by_panel(rows).items()):
                    for against in ('evidence','early'):
                        result = paired.summary(sample,group,block,'transfer',against)
                        panels.append(dict(panel=panel,**result))
    return dict(summary=summaries,transitions=changes,focus=list(focus_table(tables)),
                panels=panels,weights=weights)


def run():
    records,flags = baseline()
    audit,parts = [],[]
    tasks = list(jobs(verify(),flags,audit))
    work = old.batches(tasks)
    print(len(work),len(tasks),sum(m['trials'] for m,_,_ in tasks),file=sys.stderr,flush=True)
    tables = {s:[] for s in SAMPLES}
    with ProcessPoolExecutor(max_workers=7) as pool:
        for i,group in enumerate(pool.map(evaluate,work),1):
            for row,detail in group:
                validate(row,records)
                tables[row['sample']].append(row)
                parts.extend(detail)
            if i%25==0 or i==len(work):
                print(f'{i}/{len(work)}',file=sys.stderr,flush=True)
    verify()
    for rows in tables.values():
        rows.sort(key=key)
    parts.sort(key=lambda r:(r['sample'],key(r),r['reason']))
    tables.update(audit=audit,causes=list(complete_parts(tables['main'],parts)))
    tables.update(reports(tables))
    OUT.mkdir(exist_ok=True)
    for name,rows in tables.items():
        (OUT/(name+'.csv')).write_bytes(t.csv_bytes(rows))
    spec = dict(freeze=FREEZE,hashes=HASHES)
    (OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run()
