"""Reproduce the two prior assignments and evaluate fixed and held-out calibration."""
from concurrent.futures import ProcessPoolExecutor
import math
import sys

import boot
import compact_study
import margin_study as base
import relative
import residual_adjustment as rule
import taltech as t

OUT = t.OUT/'residual'
FREEZE = 'a3952184ecc2c7c6c9f134edafc5e4cec00d8e73'
CHECK = 'c2f70f81251f55c9a097c7893368747942275aee'
HASHES = {
    'validation/RESIDUAL_CHECK.md':'e75a9f828c2654c4b1e15f7470c6e8a8aa9e21bf8f35a90afee0d94d52cd4c2b',
    'src/residual_adjustment.py':'ea65a3b5848ed51c3723495d61ac5a7cc63025722512208253bc424f307978e0',
    'validation/RESIDUAL_PLAN.md':'75f6a2acc8efb714cb8c630219d2fc1ebce6eaaea007c6e366ac9b69009ce95f',
    'src/margin_study.py':'778d5bf6e579e5ffbef34d68aaac2c9900b2c1279deb2be5bc0269f9d1e4601b',
    'results/margin/conditions.csv':'9bfa30c3aef150fe15ac6476353b0773a6c85da089128aff7b8da2e01600bb76',
}
SEEDS = dict(main=20270218,confirm=20270219,stress=20270220,peaks=20270221,atan=20270222,power=20270223,check=20270224)
CONTROLS = ('transfer','compact','full','route','shape','margin')
REMOVALS = tuple('without_'+k for k in rule.ACTIONS)
METHODS = (*CONTROLS,'residual',*REMOVALS,'margin_no_trim')
TOL,BLOCKS,GROUPS = base.TOL,base.BLOCKS,base.GROUPS


def verify():
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    base.verify()


def jobs():
    verify()
    for stage,ctx,(cases,panel,y) in base.jobs():
        kind = cases[0]['sample']
        if stage in ('replay','prior','focus'):
            yield stage,ctx,(cases,panel,y)
        if stage in ('fresh','confirm') and kind=='main':
            name = 'dev1' if stage=='fresh' else 'dev2'
            yield name,ctx,(cases,panel,y)
        if stage!='fresh':
            continue
        def reassign(seed):
            return [dict(case,seed=seed,trials=20000) for case in cases],panel,y
        yield 'fresh',ctx,reassign(SEEDS[kind])
        if kind=='main' and cases[0]['family']!='original':
            for name in ('confirm','check'):
                yield name,ctx,reassign(SEEDS[name])


class Row(base.Row):
    def __init__(self,sample,ctx,m):
        super().__init__(sample,ctx,m)
        self.blocks = [[[0.,0] for _ in METHODS] for _ in range(BLOCKS)]

    def add(self,j,pred,dec,new,y):
        x,_,transfer,_,sel,_,_ = pred
        (full,kind),(route,_),(shape,_),(margin,why) = dec
        shift,action = new
        comp = sel.shift if kind in self.mask else full
        ablated = tuple(margin if k==action else shift for k in rule.ACTIONS)
        no_trim = shape if why=='trim_excess' else margin
        shifts = (transfer.shift,comp,full,route,shape,margin,shift,*ablated,no_trim)
        raw = x.mean-y
        self.stops[x.boards] += 1
        block = self.blocks[j//self.size]
        target = self.target
        for cell,d in zip(block,shifts):
            e = raw-d
            cell[0] += e*e
            cell[1] += abs(e)>target
        if action in rule.ACTIONS:
            self.counts[action] += 1
        elif why not in rule.previous.ACTIONS:
            return
        else:
            action = 'keep'
        d = self.detail[x.boards,why,action]
        d['n'] += 1
        a,b,c = raw-shape,raw-margin,raw-shift
        d['shape'] += a
        d['margin'] += b
        d['residual'] += c
        d['old_ss'] += b*b-a*a
        d['ss'] += c*c-b*b
        d['old_high'] += abs(a)<=target<b
        d['old_low'] += abs(a)<=target and b < -target
        d['old_saved'] += abs(b)<=target<abs(a)
        d['created'] += abs(b)<=target<abs(c)
        d['saved'] += abs(c)<=target<abs(b)
        d['vs_shape_created'] += abs(a)<=target<abs(c)
        d['vs_shape_saved'] += abs(c)<=target<abs(a)

    def finish(self):
        self.total = {k:(math.fsum(b[i][0] for b in self.blocks),sum(b[i][1] for b in self.blocks))
                      for i,k in enumerate(METHODS)}
        self.scores = {k:self.score(k) for k in METHODS}
        details = self.detail.values()
        for before,after,ss,net in (
                ('shape','margin','old_ss',sum(d['old_high']+d['old_low']-d['old_saved'] for d in details)),
                ('margin','residual','ss',sum(d['created']-d['saved'] for d in details))):
            diff = self.total[after][0]-self.total[before][0]
            if (abs(diff-math.fsum(d[ss] for d in details))/self.n>TOL
                    or self.total[after][1]-self.total[before][1]!=net):
                raise ValueError((self.key,after,'분기별 기여와 전체 변화가 다릅니다.'))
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
    width = ctx[1].width if ctx[1] is not None else rule.previous.full.tail.history().width
    if any(b.target>a.target or a.seed!=b.seed or a.ref!=b.ref for a,b in zip(rows,rows[1:])):
        raise ValueError('같은 배정을 사용하고 목표를 내림차순으로 정렬해 주세요.')
    draws = base.old.old.paired.assignments(len(panel),rows[0].seed,max(r.n for r in rows))
    for j,(indices,slot) in enumerate(draws):
        path = [units[i] for i in indices]
        pred = None
        for r in rows:
            if j>=r.n:
                continue
            if pred is None or pred[0].se>r.target:
                pred = compact_study.predict(path,r.ref,r.target,slot,ctx[1])
                prefix = path[:pred[0].boards]
                choices = base.candidates(prefix,r.ref,slot,width,pred,r.target)
            dec = base.decisions(prefix,pred,choices,r.target)
            new = rule.decide(prefix,pred[0],r.ref,slot,pred[1],width,dec[2],dec[3],r.target)
            r.add(j,pred,dec,new,y)
    return [r.finish() for r in rows]


def run(workers,only=None):
    tasks = [j for j in jobs() if only is None or j[0]==only]
    rows = []
    print('batches',len(tasks),flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,group in enumerate(pool.map(evaluate,tasks),1):
            rows.extend(group)
            if i%100==0:
                print(i,len(tasks),flush=True)
    return rows


if __name__=='__main__':
    from residual_report import write
    write(run(int(sys.argv[1]) if len(sys.argv)>1 else 4))
