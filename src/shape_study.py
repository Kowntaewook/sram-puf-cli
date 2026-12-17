"""Frozen paired comparisons for the final stopped-score adjustment."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
import sys

import boot
import compact_study
import correction
import distributions
import relative
import route
import route_study as old
import shape_adjustment as rule
import taltech as t

FREEZE = 'b281acd154b28889fef065251cd3c80f9b6c9a73'
HASHES = {
    'src/shape_adjustment.py':'4b20d88691ec0c6f97380961476849f328362bed893eec88bd9105ff4f1c4366',
    'validation/SHAPE_PLAN.md':'c123f611de68e3b8b13fa7be7908720258c0147b8307c68a37425b2d023a5193',
    'src/route_adjustment.py':'c6e522ed40d8bf7ab30e2391e5a9466207841d21d21bda12e5d28666ffe2f421',
    'src/route_study.py':'8dd60d64a1864fdba84863a2c0380f4ffcad6d0479b778404cc32e6183c8f75f',
    'results/route/conditions.csv':'5b5da91a5acefa2c35c434bbcb55db86bfea2137a73c9265306d7260de913529'
}
OUT = t.OUT/'shape'
SEEDS = dict(main=20270204,stress=20270205,peaks=20270206,atan=20270207,power=20270208)
METHODS = (*old.METHODS,'shape')
TOL,BLOCKS = old.TOL,old.BLOCKS
GROUPS = old.policy.GROUPS


def verify():
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return old.verify()


def baseline():
    saved = {}
    focus = defaultdict(list)
    for r in route.read('conditions'):
        k = r['subset'],old.key(r)
        stage = 'dev' if r['sample']=='fresh' else r['sample']
        saved[stage,r['lane'],k] = r
        if stage!='dev' or r['lane']!='holdout' or r['reference']!=9:
            continue
        if r['subset']=='changed' and r['group']=='STM32':
            if r['route_rmse_pp']-r['compact_rmse_pp']>TOL:
                focus[k].append('rmse7')
            if r['route_exceed_pct']-r['compact_exceed_pct']>TOL:
                focus[k].append('rate4')
        elif r['subset'] in ('peaks','atan') and r['route_rmse_pp']-r['full_rmse_pp']>TOL:
            focus[k].append('extra9')
    if (len(focus)!=18 or Counter(k for labels in focus.values() for k in labels)
            !=dict(rmse7=7,rate4=4,extra9=9)):
        raise ValueError('기존 열세 7개, 4개, 9개를 확인해 주세요.')
    return saved,dict(focus)


def power_panel(panel,power):
    values = [v for row in panel for v in row]
    m = distributions.moments(values)
    raw = [math.copysign(abs((x-m.mean)/m.sd)**power,x-m.mean) for x in values]
    q = distributions.moments(raw)
    v = [m.mean+m.sd*(x-q.mean)/q.sd for x in raw]
    check = distributions.moments(v)
    if abs(m.mean-check.mean)>1e-11 or abs(m.sd-check.sd)>1e-11:
        raise ValueError('새 변환의 평균·표준편차가 다릅니다.')
    if check.minimum<0 or check.maximum>200/3:
        return None
    n = len(panel[0])
    return [v[i:i+n] for i in range(0,len(v),n)]


def jobs():
    verify()
    _,focus = baseline()
    for stage,lane,source,mask,p6,batch in old.jobs():
        ctx = lane,source,mask,focus,p6
        if stage!='fresh':
            yield stage,ctx,batch
            continue
        yield 'dev',ctx,batch
        cases,panel,y = batch
        m = cases[0]
        fresh = [dict(case,seed=SEEDS[m['sample']]) for case in cases]
        yield 'fresh',ctx,(fresh,panel,y)
        if m['sample']=='main' and m['family']=='original':
            for exponent in (.9,1.1):
                data = power_panel(panel,exponent)
                if data is not None:
                    cases2 = [dict(case,sample='power',scenario=f'power{exponent:g}',family='power',
                                   seed=SEEDS['power']) for case in cases]
                    yield 'fresh',ctx,(cases2,data,correction.nine_mean(data))


class Score:
    def __init__(self,sample,ctx,m):
        self.lane,_,self.mask,focus,p6 = ctx
        self.sample = sample
        self.subset = m['sample'] if m['sample']!='main' else (
            'original' if m['family']=='original' else 'changed')
        self.k = self.subset,old.key(m)
        self.panel,self.ref,self.scenario,self.target = self.k[1]
        self.group = old.policy.PANELS[self.panel]
        self.flags = focus.get(self.k,())
        self.p6 = self.k[1] in p6
        self.n,self.seed = m['trials'],m['seed']
        if self.n%BLOCKS:
            raise ValueError('동일한 크기의 블록이 필요합니다.')
        self.size = self.n//BLOCKS
        self.blocks = [[[0.,0] for _ in METHODS] for _ in range(BLOCKS)]
        self.stops = dict.fromkeys(boot.CHECKS,0)
        self.actions = Counter()
        self.detail = defaultdict(Counter)
        self.changes = Counter()

    def add(self,j,pred,prefix,routed,proposal,y):
        x,_,c,_,sel,_,offer = pred
        target = self.target
        ref,reason = rule.route.full.finish(x,sel,offer,target)
        prev,action = rule.route.full.finish(x,sel,routed,target)
        new,choice = rule.finish(prefix,x,sel,routed,proposal,target)
        comp = sel.shift if reason in self.mask else ref
        raw = x.mean-y
        errors = raw-c.shift,raw-ref,raw-comp,raw-prev,raw,raw-new
        self.stops[x.boards] += 1
        for b,e in zip(self.blocks[j//self.size],errors):
            b[0] += e*e
            b[1] += abs(e)>target
        if choice in rule.ACTIONS:
            self.actions[choice] += 1
        if new!=prev:
            diff = (abs(errors[-1])>target)-(abs(errors[3])>target)
            if diff:
                self.changes['created' if diff>0 else 'saved'] += 1
        if self.flags and self.lane=='holdout':
            base = comp if self.subset=='changed' else ref
            if prev!=base or new!=prev:
                d = self.detail[reason,action,choice]
                d['n'] += 1
                d['low'] += rule.route.counts(prefix)[0]
                lo,hi = min(prefix),max(prefix)
                d['high'] += sum(4*(hi-v)<=hi-lo for v in prefix)
                before = raw-base
                for name,e in (('route',errors[3]),('shape',errors[-1])):
                    d[name+'_sq'] += e*e-before*before
                    diff = (abs(e)>target)-(abs(before)>target)
                    if diff:
                        d[name+('_created' if diff>0 else '_saved')] += 1
                d['upper'] += errors[3]>target and abs(before)<=target
                d['lower'] += errors[3]<-target and abs(before)<=target
                d['mean_move'] += base-prev

    def finish(self):
        self.total = {k:(math.fsum(b[i][0] for b in self.blocks),sum(b[i][1] for b in self.blocks))
                      for i,k in enumerate(METHODS)}
        self.scores = {k:self.score(k) for k in METHODS}
        if self.total['shape'][1]-self.total['route'][1]!=self.changes['created']-self.changes['saved']:
            raise ValueError('신규 초과와 해소 건수가 맞지 않습니다.')
        return self

    def score(self,name,omit=None):
        sq,num = self.total[name]
        n = self.n
        if omit is not None:
            a,b = self.blocks[omit][METHODS.index(name)]
            sq -= a
            num -= b
            n -= self.size
        return math.sqrt(sq/n),100*num/n


def evaluate(job):
    sample,ctx,(cases,panel,y) = job
    scores = [Score(sample,ctx,m) for m in cases]
    units = [relative.ticks(v) for row in panel for v in row]
    draws = old.paired.assignments(len(panel),scores[0].seed,max(r.n for r in scores))
    for j,(indices,slot) in enumerate(draws):
        path = [units[i] for i in indices]
        pred = None
        for row in scores:
            if j>=row.n:
                continue
            if pred is None or pred[0].se>row.target:
                pred = compact_study.predict(path,row.ref,row.target,slot,ctx[1])
                x,_,_,_,sel,_,offer = pred
                prefix = path[:x.boards]
                routed = rule.route.choose(prefix,x,slot,sel,offer)
                proposal = rule.candidate(prefix,x,slot,sel,offer,routed)
            row.add(j,pred,prefix,routed,proposal,y)
    return [r.finish() for r in scores]


def run(workers):
    tasks = list(jobs())
    results = []
    print('batches',len(tasks),flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,group in enumerate(pool.map(evaluate,tasks),1):
            results.extend(group)
            if i%100==0:
                print(i,len(tasks),flush=True)
    return results


if __name__=='__main__':
    from shape_report import write
    write(run(int(sys.argv[1]) if len(sys.argv)>1 else 4))
