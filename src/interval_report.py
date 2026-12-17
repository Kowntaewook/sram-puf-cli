"""Score locked 95% intervals after stopping, and fixed looks on the same assignments."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
import sys

import boot
import compact_policy as policy
import interval_method as ci
import interval_study as study
import taltech

LOCK = {
    'src/interval_study.py':'fbc8e08ab438f39cfbeae1980ec2832928e29dc470c119e9a359aaa133db2f5f',
    'validation/INTERVAL_PLAN.md':'7503abd0362dd272fb5a02e5a4bcd9c73fb4cf0910d6edbc5f287be7fbb8b208',
    'results/intervals/calibration.csv':'169999813b2ea9d4f908e281142d2497f034ede574a95abddc43b76689c64654',
    'results/intervals/sources.csv':'b5f458b7558a180e63c9590687feddafddb067ae6d20575eeed330657972d2a3',
    'results/intervals/replay.csv':'9993612560145a61c0b66900636518ff88fa823c5327a4752eaeee6913378f84',
}
COMPARATOR = {'raw_z':'raw_z','raw_t':'raw_z','residual_z':'raw_z','three_look':'residual_z',
              'pooled':'residual_z','by_stop':'residual_z','reduced_z':'raw_z',
              'reduced_stop':'reduced_z','holdout_z':'raw_z','transfer':'holdout_z',
              'plan_z':'plan_z','plan_cal':'plan_z'}


class Cell:
    def __init__(self):
        self.n = self.low = self.high = self.gain = self.loss = self.fallback = 0
        self.width = self.error = self.squares = self.delta_width = 0.

    def add(self,error,half,basis,base_hit,base_half):
        hit = abs(error)<=half
        self.n += 1
        self.low += error < -half
        self.high += error > half
        self.gain += hit and not base_hit
        self.loss += base_hit and not hit
        self.fallback += basis=='fallback'
        self.width += 2*half
        self.delta_width += 2*(half-base_half)
        self.error += error
        self.squares += error*error

    def merge(self,other):
        for name,x in vars(other).items():
            setattr(self,name,getattr(self,name)+x)
        return self

    def report(self):
        n = self.n
        hits = n-self.low-self.high
        d = (self.gain-self.loss)/n
        se = 100*math.sqrt(max(0.,(self.gain+self.loss)/n-d*d)/(n-1)) if n>1 else None
        return dict(trials=n,hits=hits,**ci.coverage(hits,n),width_pp=self.width/n,
                    estimate_low_pct=100*self.low/n,estimate_high_pct=100*self.high/n,
                    bias_pp=self.error/n,rmse_pp=math.sqrt(self.squares/n),gained=self.gain,
                    lost=self.loss,delta_pp=100*d,paired_mcse_pp=se,
                    width_delta_pp=self.delta_width/n,fallback=self.fallback,sparse=int(n<ci.MIN_CELL))


def mixture(events):
    """Compare against a stop time independent of the current draw with matched frequencies."""
    total = sum(events.values())
    weights = {n:sum(c for (k,bits),c in events.items() if k==n)/total for n in boot.CHECKS}
    marginal = {n:sum(c*bits[j] for (_,bits),c in events.items())/total
                for j,n in enumerate(boot.CHECKS)}
    mixed = math.fsum(weights[n]*marginal[n] for n in boot.CHECKS)
    selected = sum(c*bits[boot.CHECKS.index(n)] for (n,bits),c in events.items())/total
    # Influence function includes uncertainty in the empirical stop weights.
    ss = 0.
    for (n,bits),count in events.items():
        influence = (bits[boot.CHECKS.index(n)]-selected - (marginal[n]-mixed)
                     - sum(weights[k]*(v-marginal[k]) for k,v in zip(boot.CHECKS,bits)))
        ss += count*influence**2
    return dict(trials=total,**{'n'+str(n):sum(c for (k,_),c in events.items() if k==n)
                                for n in boot.CHECKS},adaptive_pct=100*selected,mix_pct=100*mixed,
                delta_pp=100*(selected-mixed),paired_mcse_pp=100*math.sqrt(ss/(total*(total-1))))


def record(cells,errors,intervals):
    for method,(half,basis) in intervals.items():
        ref = COMPARATOR[method]
        base_half = intervals[ref][0]
        cells[method].add(errors[method],half,basis,abs(errors[ref])<=base_half,base_half)


def evaluate(job):
    sample,panel,values,truth = job
    group = policy.PANELS[panel]
    table = study.table(panel)
    cells = defaultdict(lambda:defaultdict(Cell))
    controls = defaultdict(lambda:defaultdict(Cell))
    events = defaultdict(Counter)
    cost = defaultdict(lambda:defaultdict(Cell))
    seed,count = study.TESTS[sample]
    for point,held,fixed,extra in study.draws(panel,values,seed,count):
        bits = []
        for n,(mu,se) in fixed.items():
            e = mu-truth
            hit = abs(e)<=ci.Z*se
            bits.append(hit)
            for method in ('raw_z','raw_t'):
                half,_ = ci.radius(method,n,se,None,None)
                controls[n][method].add(e,half,'fixed',hit,ci.Z*se)
        bits = tuple(bits)
        for t,(n,mu,shift,reduced) in point.items():
            se = fixed[n][1]
            raw = mu-truth
            errors = dict(raw=raw,residual=raw-shift,reduced=raw-reduced,
                          holdout=raw-held[group][t][2])
            intervals = {m:ci.radius(m,n,se,t,table) for m in ci.CENTERS}
            record(cells[t,n],{m:errors[key] for m,key in ci.CENTERS.items()},intervals)
            events[t][n,bits] += 1
            if t in extra:
                k,v,s = extra[t]
                record(cost[t],dict.fromkeys(ci.PLAN_METHODS,v-truth),
                       {m:ci.radius(m,k,s,t,table) for m in ci.PLAN_METHODS})
    return sample,panel,dict_cells(cells),dict_cells(controls),dict(events),dict_cells(cost)


def dict_cells(cells):
    return {key:dict(v) for key,v in cells.items()}


def combine(parts):
    result = {}
    for cells in parts:
        for key,methods in cells.items():
            dest = result.setdefault(key,{})
            for method,cell in methods.items():
                dest.setdefault(method,Cell()).merge(cell)
    return result


def combine_samples(one,two):
    events = {t:one[2][t]+two[2][t] for t in study.TARGETS}
    return combine((one[0],two[0])),combine((one[1],two[1])),events,combine((one[3],two[3]))


def summarize(rows):
    tables = dict(coverage=[],stops=[],fixed=[],selection=[],cost=[])
    for (sample,panel),(cells,controls,events,cost) in rows.items():
        seed = study.TESTS[sample][0] if sample!='pooled' else ''
        meta = dict(sample=sample,seed=seed,panel=panel)
        for n,methods in controls.items():
            for method,cell in methods.items():
                tables['fixed'].append(dict(**meta,boards=n,method=method,**cell.report()))
        for t in study.TARGETS:
            mix = mixture(events[t])
            tables['selection'].append(dict(**meta,target=t,**mix))
            chosen = study.plans()[panel,t]
            all_cells = {}
            for n in ('all','early',*boot.CHECKS):
                ns = boot.CHECKS if n=='all' else boot.CHECKS[:2] if n=='early' else (n,)
                for method in ci.CENTERS:
                    cell = Cell()
                    for k in ns:
                        if (t,k) in cells:
                            cell.merge(cells[t,k][method])
                    if not cell.n:
                        continue
                    if n=='all':
                        all_cells[method] = cell
                        if cell.n!=mix['trials']:
                            raise ValueError('종료 표본 수가 다릅니다.')
                    dest = 'coverage' if n=='all' else 'stops'
                    tables[dest].append(dict(**meta,target=t,stop=n,method=method,
                                             against=COMPARATOR[method],**cell.report()))
            raw = all_cells['raw_z'].report()
            if abs(mix['adaptive_pct']-raw['coverage_pct'])>1e-10:
                raise ValueError('적응형 포함률이 대조군과 일치하지 않습니다.')
            variants = cost[t] if t in cost else {m:all_cells[m] for m in ('residual_z','by_stop')}
            for method,cell in variants.items():
                tables['cost'].append(dict(**meta,target=t,plan=chosen,method=method,
                                           against=COMPARATOR[method],**cell.report()))
    return tables


def validate(workers):
    jobs = study.panels()
    for name,sha in LOCK.items():
        taltech.check_hash(boot.ROOT/name,sha)
    rows = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tasks = [(sample,*job) for sample in study.TESTS for job in jobs]
        for sample,panel,*parts in pool.map(evaluate,tasks):
            rows[sample,panel] = parts
            print(sample,panel,flush=True)
    for panel,_,_ in jobs:
        rows['pooled',panel] = combine_samples(*(rows[s,panel] for s in study.TESTS))
    for name,data in summarize(rows).items():
        (study.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(data))


if __name__=='__main__':
    validate(int(sys.argv[1]) if len(sys.argv)>1 else 4)
