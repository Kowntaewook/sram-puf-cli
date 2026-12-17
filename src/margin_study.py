"""Paired evaluation of the frozen post-stop checks, including unchanged controls."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
import sys

import boot
import compact_study
import margin_adjustment as rule
import relative
import shape_study as old
import taltech as t

OUT = t.OUT/'margin'
FREEZE = '79a1188a19cdfff90028d57358fe1f62c6664ca2'
HASHES = {
    'src/margin_adjustment.py':'85616f294bb8b7291b0ae4d2d219129adda783483146ad642158dededa898ea2',
    'validation/MARGIN_PLAN.md':'0eff8f1a23491124630c469ab2363339178e75dc24a86d4a7fcb8c6ee49d8b85',
    'src/shape_study.py':'0b7b5f03c738fac6844cb08e9e573cacef135c85d21a7373b07d4d8120bde524',
    'results/shape/conditions.csv':'3429283357f54470cf968956b3dd4e18fdf7860378acd7a204a4e8f458ae616c',
    'results/shape/repeat_conditions.csv':'abb596cd839c9c7024a331cbf8a19edd9fb78af08bf2c7677438c7b1e2c78006',
    'results/compact/splits.csv':'7ed07c674d9154c041a482ff2b6e30ed6ae273705ae2b43fc5b2fc42452327f4',
}
SEEDS = dict(main=20270212,confirm=20270213,stress=20270214,peaks=20270215,atan=20270216,power=20270217)
METHODS = (*old.METHODS,'no_restore','margin')
TOL,BLOCKS,GROUPS = old.TOL,old.BLOCKS,old.GROUPS


def verify():
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    old.verify()


def jobs():
    """Replay the original cases before comparing both unseen assignments."""
    verify()
    for stage,ctx,(cases,panel,y) in old.jobs():
        lane,_,_,focus,_ = ctx
        m = cases[0]
        kind = m['sample']
        main = kind=='main'
        changed = main and m['family']!='original'
        subset = 'changed' if changed else kind
        if stage=='replay' or (stage=='prior' and lane=='fixed'):
            yield stage,ctx,(cases,panel,y)
        if stage=='dev' and lane=='holdout':
            part = [case for case in cases if (subset,old.old.key(case)) in focus]
            if part:
                yield 'focus',ctx,(part,panel,y)
        if stage!='fresh' or (lane=='fixed' and not main):
            continue
        if main or (m['panel']=='XMC2016' and m['scenario']=='s1.75_tanh4'):
            yield 'dev',ctx,(cases,panel,y)

        def reassign(seed,n=20000):
            return [dict(case,seed=seed,trials=n) for case in cases],panel,y

        yield 'fresh',ctx,reassign(SEEDS[kind])
        if changed and lane=='holdout':
            yield 'confirm',ctx,reassign(SEEDS['confirm'])
            if m['panel']=='XMC2016' and m['scenario']=='two_modes':
                yield 'repeat',ctx,reassign(20270209,100000)


def candidates(prefix,ref,slot,width,pred,target):
    """Build proposals once. Only finish() can suppress them per target."""
    x,early,_,_,sel,_,offer = pred
    base = rule.previous
    routed = base.route.choose(prefix,x,slot,sel,offer)
    proposed = base.candidate(prefix,x,slot,sel,offer,routed)
    previous = base.finish(prefix,x,sel,routed,proposed,target)
    route = base.route.full.finish(x,sel,routed,target)
    margin = rule.propose(prefix,x,ref,slot,early,width,route,previous)
    return routed,proposed,margin


def decisions(prefix,pred,choices,target):
    x,_,_,_,sel,_,offer = pred
    routed,proposed,margin = choices
    base = rule.previous
    full = base.route.full.finish(x,sel,offer,target)
    route = base.route.full.finish(x,sel,routed,target)
    shape = base.finish(prefix,x,sel,routed,proposed,target)
    return full,route,shape,rule.finish(x,target,shape,margin)


class Row:
    def __init__(self,sample,ctx,m):
        self.lane,_,self.mask,focus,p6 = ctx
        self.sample = sample
        self.subset = m['sample'] if m['sample']!='main' else (
            'original' if m['family']=='original' else 'changed')
        self.key = old.old.key(m)
        self.panel,self.ref,self.scenario,self.target = self.key
        self.group = old.old.policy.PANELS[self.panel]
        self.flags = focus.get((self.subset,self.key),())
        self.p6 = self.key in p6
        self.n,self.seed = m['trials'],m['seed']
        if self.n%BLOCKS:
            raise ValueError('동일한 크기의 블록이 필요합니다.')
        self.size = self.n//BLOCKS
        self.blocks = [[[0.,0] for _ in METHODS] for _ in range(BLOCKS)]
        self.stops = Counter()
        self.counts = Counter()
        self.detail = defaultdict(Counter)

    def add(self,j,pred,dec,y):
        x,early,transfer,_,sel,_,_ = pred
        (full,kind),(route,branch),(shape,why),(margin,action) = dec
        comp = sel.shift if kind in self.mask else full
        skip = route if why=='upper_support' else shape
        raw = x.mean-y
        errors = (raw-transfer.shift,raw-full,raw-comp,raw-route,raw,raw-shape,raw-skip,raw-margin)
        self.stops[x.boards] += 1
        block = self.blocks[j//self.size]
        target = self.target
        for cell,e in zip(block,errors):
            cell[0] += e*e
            cell[1] += abs(e)>target
        # Count the previous opportunities even if all checks rejected a change.
        if branch in ('tail','rounds_keep','weak_center'):
            self.counts[branch] += 1
        if why in rule.previous.ACTIONS:
            self.counts[why] += 1
        if early.reason=='upper':
            self.counts['upper'] += 1
        elif early.reason in ('shape','weak') and why=='unchanged' and x.boards==24:
            self.counts['central'] += 1
        if action in rule.ACTIONS:
            self.counts[action] += 1
        if why!='upper_support' and action not in rule.ACTIONS:
            return
        name = action if action in rule.ACTIONS else 'restore_kept'
        d = self.detail[name,x.boards]
        d['n'] += 1
        before,after = errors[5],errors[-1]
        d['before'] += before
        d['after'] += after
        d['ss'] += after*after-before*before
        d['created'] += abs(before)<=target<abs(after)
        d['saved'] += abs(after)<=target<abs(before)
        if why=='upper_support':
            old_err = errors[3]
            d['restore_move'] += before-old_err
            d['restore_saved'] += abs(before)<=target<abs(old_err)
            d['restore_upper'] += abs(old_err)<=target<before
            d['restore_lower'] += abs(old_err)<=target and before < -target
            if abs(old_err)<=target<abs(before):
                d['cross_route'] += old_err
                d['cross_shape'] += before

    def finish(self):
        self.total = {k:(math.fsum(b[i][0] for b in self.blocks),sum(b[i][1] for b in self.blocks))
                      for i,k in enumerate(METHODS)}
        self.scores = {k:self.score(k) for k in METHODS}
        diff = self.total['margin'][0]-self.total['shape'][0]
        net = self.total['margin'][1]-self.total['shape'][1]
        if abs(diff-math.fsum(d['ss'] for d in self.detail.values()))/self.n>TOL or (
                net!=sum(d['created']-d['saved'] for d in self.detail.values())):
            raise ValueError('분기별 기여와 전체 변화가 다릅니다.')
        return self

    def score(self,method,omit=None):
        sq,events = self.total[method]
        n = self.n
        if omit is not None:
            a,b = self.blocks[omit][METHODS.index(method)]
            sq -= a
            events -= b
            n -= self.size
        return math.sqrt(sq/n),100*events/n


def evaluate(job):
    stage,ctx,(cases,panel,y) = job
    rows = [Row(stage,ctx,m) for m in cases]
    units = [relative.ticks(v) for row in panel for v in row]
    width = ctx[1].width if ctx[1] is not None else rule.full.tail.history().width
    if any(b.target>a.target or a.seed!=b.seed or a.ref!=b.ref for a,b in zip(rows,rows[1:])):
        raise ValueError('같은 배정을 사용하고 목표를 내림차순으로 정렬해 주세요.')
    draws = old.old.paired.assignments(len(panel),rows[0].seed,max(r.n for r in rows))
    for j,(indices,slot) in enumerate(draws):
        path = [units[i] for i in indices]
        pred = None
        for r in rows:
            if j>=r.n:
                continue
            if pred is None or pred[0].se>r.target:
                pred = compact_study.predict(path,r.ref,r.target,slot,ctx[1])
                prefix = path[:pred[0].boards]
                choices = candidates(prefix,r.ref,slot,width,pred,r.target)
            r.add(j,pred,decisions(prefix,pred,choices,r.target),y)
    return [r.finish() for r in rows]


def run(workers):
    tasks = list(jobs())
    rows = []
    print('batches',len(tasks),flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,group in enumerate(pool.map(evaluate,tasks),1):
            rows.extend(group)
            if i%100==0:
                print(i,len(tasks),flush=True)
    return rows


if __name__=='__main__':
    from margin_report import write
    write(run(int(sys.argv[1]) if len(sys.argv)>1 else 4))
