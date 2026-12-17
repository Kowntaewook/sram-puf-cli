"""Paired evaluation of the frozen routing rule with no post-stop inputs."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
import sys

import boot
import compact
import compact_policy as policy
import compact_study as old
import correction
import distributions
import joint_study as paired
import relative
import route_adjustment as rule
import taltech as t

FREEZE = 'fb1bcd64339a479c6a5eedf8efa8751a61ce13f0'
HASHES = {
    'src/route_adjustment.py':'c6e522ed40d8bf7ab30e2391e5a9466207841d21d21bda12e5d28666ffe2f421',
    'validation/ROUTE_PLAN.md':'50dfde984968e2fd60bc8bdf501183c3d820969524ff2661bc292f1716c2c916',
    'src/compact_study.py':'db7a5fea1ed1621a4e56849b607408d477b3ed1a537ae8600d464a3acdc80d04',
    'src/compact_policy.py':'bf533bc46b04d2ad0f094e58d6f6170863c061e8533536da995a730b683246f9',
    'results/compact/conditions.csv':'49b4ced3646478a6b2e54fd708dc00ff3d53a7dd4aafa7b0820be8899c4fcd8e',
    'results/compact/splits.csv':'7ed07c674d9154c041a482ff2b6e30ed6ae273705ae2b43fc5b2fc42452327f4'
}
OUT = t.OUT/'route'
SEEDS = dict(main=20270131,stress=20270201,peaks=20270202,atan=20270203)
METHODS = ('transfer','full','compact','route','raw')
BLOCKS = policy.BLOCKS
TOL = policy.TOL


def verify():
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return old.verify()


def key(row):
    return row['panel'],row['reference'],row['scenario'],row['target_rmse_pp']


def baseline():
    rows = {(r['lane'],key(r)):r for r in compact.read('conditions')}
    focus = {k for (lane,k),r in rows.items() if lane=='fixed' and r['subset']=='changed'
             and r['seed']==20270128 and r['full_rmse_pp']-r['transfer_rmse_pp']<=TOL
             and r['rmse_pp']-r['transfer_rmse_pp']>TOL}
    if len(focus)!=8:
        raise ValueError('기존 열세 8개를 확인해 주세요.')
    return rows,focus


def atan_panel(panel):
    size = len(panel[0])
    flat = [v for row in panel for v in row]
    src = distributions.moments(flat)
    raw = [math.atan(3*(v-src.mean)/src.sd) for v in flat]
    shape = distributions.moments(raw)
    v = [src.mean+src.sd*(u-shape.mean)/shape.sd for u in raw]
    check = distributions.moments(v)
    if abs(check.mean-src.mean)>1e-11 or abs(check.sd-src.sd)>1e-11:
        raise ValueError('새 변환의 평균 또는 표준편차가 다릅니다.')
    if check.minimum<0 or check.maximum>200/3:
        return None
    return [v[i:i+size] for i in range(0,len(v),size)]


def jobs():
    verify()
    _,focus = baseline()
    original,main,previous = old.datasets()
    fits = {g:policy.fit(original,[h for h in policy.GROUPS if h!=g]) for g in policy.GROUPS}
    masks = {}
    for r in compact.read('splits'):
        fold = r['fold']
        masks[fold] = tuple(r['removed'].split('+'))
        if fold!='fixed' and fits[fold]!=policy.Source(*(r[k] for k in policy.Source._fields)):
            raise ValueError('훈련 집단 기준값이 이전 홀드아웃과 다릅니다.')

    def job(sample,lane,batch):
        m = batch[0][0]
        fold = policy.PANELS[m['panel']] if lane=='holdout' else 'fixed'
        return sample,lane,fits.get(fold),masks[fold],focus,batch

    for b in main:
        yield job('replay','fixed',b)
    for cases,panel,y in previous:
        m = cases[0]
        kind = m['sample']
        for lane in ('holdout','fixed'):
            if kind=='main' and m['family']!='original':
                yield job('prior',lane,(cases,panel,y))
            fresh = [dict(r,seed=SEEDS[kind],trials=policy.TRIALS) for r in cases]
            yield job('fresh',lane,(fresh,panel,y))
        if kind=='main' and m['family']=='original':
            other = atan_panel(panel)
            if other is not None:
                labels = [dict(r,seed=SEEDS['atan'],sample='atan',scenario='atan3',
                               family='atan',trials=policy.TRIALS) for r in cases]
                for lane in ('holdout','fixed'):
                    yield job('fresh',lane,(labels,other,correction.nine_mean(other)))


class Score:
    def __init__(self,sample,lane,mask,focus,m):
        self.mask = mask
        self.sample,self.lane = sample,lane
        self.k = key(m)
        self.panel,self.ref,self.scenario,self.target = self.k
        self.group = policy.PANELS[self.panel]
        self.focus = self.k in focus
        self.subset = m['sample'] if m['sample']!='main' else (
            'original' if m['family']=='original' else 'changed')
        self.n,self.seed = m['trials'],m['seed']
        if self.n%BLOCKS:
            raise ValueError('동일한 크기의 블록이 필요합니다.')
        self.size = self.n//BLOCKS
        self.blocks = [[[0.,0] for _ in METHODS] for _ in range(BLOCKS)]
        self.stops = dict.fromkeys(boot.CHECKS,0)
        self.actions = Counter()
        self.details = defaultdict(Counter)
        self.events = []
        self.changes = Counter()

    def add(self,j,pred,updated,y,stats,slot):
        x,_,c,_,sel,_,offer = pred
        t = self.target
        shift,k = rule.full.finish(x,sel,offer,t)
        new,reason = rule.full.finish(x,sel,updated,t)
        prior = sel.shift if k in self.mask else shift
        raw = x.mean-y
        full,comp,route = raw-shift,raw-prior,raw-new
        self.stops[x.boards] += 1
        for b,e in zip(self.blocks[j//self.size],(raw-c.shift,full,comp,route,raw)):
            b[0] += e*e
            b[1] += abs(e)>t
        if reason in rule.ACTIONS:
            self.actions[reason] += 1
        if new!=shift or shift!=prior:
            over = abs(route)>t
            for name,e in (('full',full),('compact',comp)):
                if over!=(abs(e)>t):
                    self.changes[name+('_created' if over else '_saved')] += 1
            if self.sample!='fresh' or reason in rule.ACTIONS:
                part = self.details[k,reason]
                part['hits'] += 1
                part['compact_sq'] += comp*comp-full*full
                part['route_sq'] += route*route-full*full
                for name,e in (('compact',comp),('route',route)):
                    if (abs(e)>t)!=(abs(full)>t):
                        part[name+('_created' if abs(e)>t else '_saved')] += 1
                if self.focus and self.sample=='prior' and self.lane=='fixed':
                    low,edges = stats
                    self.events.append(dict(draw=j,slot=slot,low=low,edge=edges,
                        se_pp=x.se,full_error_pp=full,compact_error_pp=comp,route_error_pp=route,
                        full_reason=k,route_reason=reason))

    def finish(self):
        self.total = {method:(math.fsum(b[i][0] for b in self.blocks),sum(b[i][1] for b in self.blocks))
                      for i,method in enumerate(METHODS)}
        self.scores = {method:self.score(method) for method in METHODS}
        for name in ('full','compact'):
            if (self.total['route'][1]-self.total[name][1] !=
                    self.changes[name+'_created']-self.changes[name+'_saved']):
                raise ValueError('초과 건수 검산 오류')
        return self

    def score(self,name,omit=None):
        sq,over = self.total[name]
        n = self.n
        if omit is not None:
            cell = self.blocks[omit][METHODS.index(name)]
            sq -= cell[0]
            over -= cell[1]
            n -= self.size
        return math.sqrt(sq/n),100*over/n


def evaluate(job):
    sample,lane,source,mask,focus,(cases,panel,y) = job
    scores = [Score(sample,lane,mask,focus,m) for m in cases]
    units = [relative.ticks(v) for row in panel for v in row]
    draws = paired.assignments(len(panel),scores[0].seed,max(r.n for r in scores))
    for j,(idx,slot) in enumerate(draws):
        path = [units[i] for i in idx]
        pred = None
        for r in scores:
            if j>=r.n:
                continue
            if pred is None or pred[0].se>r.target:
                pred = old.predict(path,r.ref,r.target,slot,source)
                x,_,_,_,sel,_,offer = pred
                prefix = path[:x.boards]
                updated = rule.choose(prefix,x,slot,sel,offer)
                stats = rule.counts(prefix) if r.focus and offer[1] in ('weak','tail','rounds') else None
            r.add(j,pred,updated,y,stats,slot)
    return [r.finish() for r in scores]


def run(workers):
    tasks = list(jobs())
    results = []
    print('batches',len(tasks),flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,part in enumerate(pool.map(evaluate,tasks),1):
            results.extend(part)
            if i%100==0:
                print(i,len(tasks),flush=True)
    return results


if __name__=='__main__':
    from route_report import write
    write(run(int(sys.argv[1]) if len(sys.argv)>1 else 4))
