"""Train on whole hardware families, then evaluate the frozen selections."""
from concurrent.futures import ProcessPoolExecutor
import math
import sys

import boot
import compact_policy as policy
import damping_adjustment as damping
import early_study
import evidence_adjustment as evidence
import refine
import refine_adjustment as rule
import refine_study as old
import relative
import selector_adjustment as selector
import taltech as t
import transfer_adjustment as transfer

OUT = t.OUT/'compact'
FREEZE = '34109630109f17474a83503287aa03336de7e32c'
HASHES = {
    'src/compact_policy.py':'bf533bc46b04d2ad0f094e58d6f6170863c061e8533536da995a730b683246f9',
    'validation/COMPACT_PLAN.md':'225fed22436b9e9f582509adbeb0d9258b1caf114fb7151789041ec278336355',
    'results/refine/main.csv':'6af8215d01b3010d5b0e295f883e5074fa91a763f0b94de8b639504e3a61cfbb',
    'src/refine_study.py':'fef60756e2d536f9fef8b1734a0a7e5e21e37d1712fa746fb3fdae904a92c0f8'
}
FIXED = 'fixed'
FOLDS = (*policy.GROUPS,FIXED)
CONTROLS = ('full','raw','median','trimmed','transfer','selector')


def verify():
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return old.verify()


def predict(path,ref,target,slot,source):
    if source is None:
        return old.predict(path,ref,target,slot)
    if ref!=9:
        raise ValueError('기종 홀드아웃은 9회 기준만 지원합니다.')
    x,_,a,_ = early_study.estimate(path,ref,target,source,source.excess,slot)
    prefix = path[:x.boards]
    w = source.width
    b,_ = evidence.revise(prefix,x,ref,slot,a,w)
    c = transfer.revise(prefix,x,ref,slot,a,b,w)
    d,_,_ = damping.revise(prefix,x,ref,slot,a,c,w)
    selected,why = selector.select(prefix,x,a,c,d,w)
    offer = rule.proposal(prefix,x,ref,slot,c,d,selected,w)
    return x,a,c,d,selected,why,offer


class Score:
    """One condition. Store paired changes only where final actions are disjoint."""
    def __init__(self,m):
        self.panel = m['panel']
        self.group = policy.PANELS[self.panel]
        self.ref = m['reference']
        self.target = m['target_rmse_pp']
        self.scenario = m['scenario']
        self.subset = m['sample'] if m['sample']!='main' else (
            'original' if m['family']=='original' else 'changed')
        self.n,self.seed = m['trials'],m['seed']
        if self.n%policy.BLOCKS:
            raise ValueError('동일한 크기의 블록이 필요합니다.')
        self.size = self.n//policy.BLOCKS
        self.stops = dict.fromkeys(boot.CHECKS,0)
        self.blocks = [{k:[0.,0] for k in (*CONTROLS,*policy.RULES)} for _ in range(policy.BLOCKS)]
        self.counts = {k:[0,0,0] for k in policy.RULES}

    def add(self,j,pred,truth,median,trimmed):
        x,_,c,_,chosen,_,offer = pred
        shift,action = rule.finish(x,chosen,offer,self.target)
        raw = x.mean-truth
        before,after = raw-chosen.shift,raw-shift
        self.stops[x.boards] += 1
        block = self.blocks[j//self.size]
        errors = after,raw,median-truth,trimmed-truth,raw-c.shift,before
        for name,err in zip(CONTROLS,errors):
            cell = block[name]
            cell[0] += err*err
            cell[1] += abs(err)>self.target
        if action in self.counts:
            event = (abs(before)>self.target)-(abs(after)>self.target)
            cell = block[action]
            cell[0] += before*before-after*after
            cell[1] += event
            count = self.counts[action]
            count[0] += 1
            count[1] += event>0
            count[2] += event<0

    def finish(self):
        self.total = {k:(math.fsum(b[k][0] for b in self.blocks),sum(b[k][1] for b in self.blocks))
                      for k in self.blocks[0]}
        self.full = self.score()
        if max(map(abs,self.delta(policy.RULES,base='selector')))>policy.TOL:
            raise ValueError('규칙을 모두 제거한 결과가 selector와 다릅니다.')
        return self

    def hits(self,rule):
        return self.counts[rule][0]

    def score(self,mask=(),omit=None):
        if isinstance(mask,str) and mask not in CONTROLS:
            raise ValueError('제거 규칙은 튜플로 지정해 주세요.')
        keys = (mask,) if isinstance(mask,str) else ('full',*mask)
        squares = sum(self.total[k][0] for k in keys)
        events = sum(self.total[k][1] for k in keys)
        n = self.n
        if omit is not None:
            block = self.blocks[omit]
            squares -= sum(block[k][0] for k in keys)
            events -= sum(block[k][1] for k in keys)
            n -= self.size
        return math.sqrt(squares/n),100*events/n

    def delta(self,mask,omit=None,base='full'):
        x,y = self.score(mask,omit)
        a,b = self.full if base=='full' and omit is None else self.score(base,omit)
        return x-a,y-b


def evaluate(job):
    source,(cases,panel,truth) = job
    scores = [Score(m) for m in cases]
    units = [relative.ticks(v) for row in panel for v in row]
    draws = old.paired.assignments(len(panel),scores[0].seed,max(s.n for s in scores))
    for j,(indices,slot) in enumerate(draws):
        path = [units[i] for i in indices]
        pred = None
        for r in scores:
            if j>=r.n:
                continue
            if pred is None or pred[0].se>r.target:
                pred = predict(path,r.ref,r.target,slot,source)
                n = pred[0].boards
                v = sorted(path[:n])
                median = (v[n//2-1]+v[n//2])/(2*relative.SCALE)
                k = n//6
                trimmed = sum(v[k:-k])/((n-2*k)*relative.SCALE)
            r.add(j,pred,truth,median,trimmed)
    return [r.finish() for r in scores]


def check_replay(rows):
    saved = {old.key(m):m for m in refine.read('main')}
    if len(rows)!=len(saved) or len(rows)!=372:
        raise ValueError('기존 main 조건 수를 확인해 주세요.')
    for r in rows:
        m = saved.pop((r.panel,r.ref,r.scenario,r.target))
        for name in ('refine','selector','transfer'):
            changes = r.delta('full' if name=='refine' else name)
            for d,base,k in zip(changes,r.full,('_rmse_pp','_exceed_pct')):
                if abs(d+base-m[name+k])>policy.TOL:
                    raise ValueError((name,k,r.panel,r.scenario))
        if (any(r.stops[k]!=m['n'+str(k)] for k in r.stops)
                or any(r.hits(k)!=m['n_'+k] or (r.ref==101 and r.hits(k)) for k in policy.RULES)):
            raise ValueError('종료 또는 분기 횟수가 기존 결과와 다릅니다.')


def datasets():
    jobs = [(m,p,y) for m,p,y in old.jobs(verify(),old.baseline()[1]) if m['sample'] in policy.SEEDS]
    originals = {m['panel']:p for m,p,_ in jobs
                 if m['sample']=='main' and m['family']=='original' and m['reference']==9}
    train = old.batches((m,p,y) for m,p,y in jobs if m['sample']=='main')
    test = old.batches((dict(m,seed=policy.SEEDS[m['sample']],trials=policy.TRIALS),p,y)
                       for m,p,y in jobs if m['reference']==9)
    return originals,train,test


def run(workers):
    originals,dev,test = datasets()
    fits,choices,grid,training = {},{},{},{}
    def collect(jobs):
        return [row for rows in pool.map(evaluate,jobs) for row in rows]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for fold in FOLDS:
            train = [g for g in policy.GROUPS if g!=fold]
            fits[fold] = None if fold==FIXED else policy.fit(originals,train)
            jobs = []
            for batch in dev:
                m = batch[0][0]
                if fold==FIXED or (m['reference']==9 and m['family']!='original'
                                   and policy.PANELS[m['panel']] in train):
                    jobs.append((fits[fold],batch))
            rows = training[fold] = collect(jobs)
            if fold==FIXED:
                check_replay(rows)
            groups = {g:[r for r in rows if r.group==g and r.ref==9 and r.subset=='changed'] for g in train}
            picked,naive,grid[fold] = policy.choose(train,groups)
            choices[fold] = picked,naive
            print('train',fold,len(rows),choices[fold],flush=True)
        # No held-out outcome has been scored for its fold's selection.
        held = {}
        for fold in FOLDS:
            held[fold] = collect((fits[fold],b) for b in test
                                 if fold==FIXED or policy.PANELS[b[0][0]['panel']]==fold)
            print('test',fold,len(held[fold]),flush=True)
    return fits,choices,grid,training,held


if __name__=='__main__':
    from compact_report import write
    write(*run(int(sys.argv[1]) if len(sys.argv)>1 else 4))
