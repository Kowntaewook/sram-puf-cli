"""Replay the frozen paths and compare decisions pairwise under additive score shifts."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import math
import random
import sys

import boot
import correction as c
import guard
import guard_study as previous
import relative as rel
import taltech as t


def offsets(panel, seed):
    if seed != boot.SEED:
        return ()
    # Use the same grid at all four thresholds. Never clip a translation.
    lo, hi = min(map(min, panel)), max(map(max, panel))
    grid = (-3, -2, -1, -.25, .25, 1, 2, 3, 10)
    return tuple(d for d in grid if lo+d >= 0 and hi+d <= 100)


def replay(values, units, model, bounds, target):
    old_x = c.observe(values, target)
    _, base, mid, old_d = guard.decide(model, bounds, old_x)
    x = rel.observe_ticks(units, target)
    _, reason, d = rel.decide(model, x)
    return old_x, base, mid, old_d, x, reason, d


class ShiftAudit:
    def __init__(self, delta):
        self.delta = delta
        self.count = Counter()
        self.difference = boot.PairedLoss()
        self.max_error = 0.

    def add(self, original, moved, truth):
        old0, base0, mid0, _, x0, reason0, d0 = original
        old, base, mid, old_d, x, reason, d = moved
        cts = self.count
        cts['old_stop_changes'] += old.boards != old0.boards
        cts['auto_changes'] += (base == 'apply') != (base0 == 'apply')
        cts['midpoint_changes'] += (mid == 'apply') != (mid0 == 'apply')
        cts['stop_changes'] += x.boards != x0.boards
        cts['reason_changes'] += reason != reason0
        cts['decision_changes'] += (reason == 'apply') != (reason0 == 'apply')
        before = x0.mean - (d0 if reason0 == 'apply' else 0)
        after = x.mean - (d if reason == 'apply' else 0)
        self.max_error = max(self.max_error, abs((after-before)-self.delta))
        # Only scoring uses the shifted population reference.
        ref = truth + self.delta
        e = old.mean-ref
        a = e-old_d if base == 'apply' else e
        m = e-old_d if mid == 'apply' else e
        r = after-ref
        for key, value in (('raw',e),('auto',a),('midpoint',m),('relative',r)):
            cts[key] += value*value
        self.difference.add(m*m-r*r)

    def report(self, meta):
        n = meta['trials']
        gain, mcse = self.difference.stats(n)
        return dict(**meta, offset_pp=self.delta,
                    **{k:v for k,v in self.count.items() if k.endswith('_changes')},
                    max_translation_error_pp=self.max_error,
                    **{k+'_rmse_pp':math.sqrt(self.count[k]/n)
                       for k in ('raw','auto','midpoint','relative')},
                    midpoint_minus_relative_mse_pp2=gain, conditional_mcse_pp2=mcse)


def evaluate(name, panel, truth, ref, target, n, seed, shifts):
    model, bounds = guard.policy(ref, target)
    rng = random.Random(seed)
    meta = dict(panel=name, reference=ref, target_rmse_pp=target, trials=n, seed=seed)
    units = [[rel.ticks(v) for v in row] for row in panel]
    audits = [ShiftAudit(delta) for delta in shifts]
    for delta in shifts:
        if min(map(min,panel))+delta < 0 or max(map(max,panel))+delta > 100:
            raise ValueError('허용 범위를 벗어난 점수 이동입니다.')
    totals = Counter()
    gains = {k:boot.PairedLoss() for k in ('raw','auto','midpoint')}
    variants = {k:previous.Screening() for k in
                ('twice_se','median','range_gap','range_conflict','dominant_tail')}
    for _ in range(n):
        boards, slots = boot.draw(rng, len(panel))
        path = [panel[b][j] for b,j in zip(boards,slots)]
        ticks = [units[b][j] for b,j in zip(boards,slots)]
        original = replay(path, ticks, model, bounds, target)
        old, base, mid, old_d, x, reason, d = original
        if old.boards != x.boards or c.decide(model,x)[1] != base:
            raise ValueError(f'원본과 정수 계산의 종료 또는 기본 판정이 다릅니다. {name}')
        outside, large, conflict = rel.checks(x, d, model['by_stop'][str(x.boards)])
        auto, midpoint, new = base == 'apply', mid == 'apply', reason == 'apply'
        prefix = sorted(ticks[:x.boards])
        half = x.boards//2
        mean_minus_median = (2*sum(prefix)-x.boards*(prefix[half-1]+prefix[half]))/(2*x.boards*rel.SCALE)
        opposite = d*(x.upper_gap-x.lower_gap) < 0
        reject = dict(twice_se=abs(old_d)>2*old.se,
                      median=d*(mean_minus_median-d/2)<=0,
                      range_gap=outside or large or d==0,
                      range_conflict=outside or conflict or d==0,
                      dominant_tail=not new or (abs(d)>x.se and opposite))
        if new and not auto:
            raise ValueError('기존 보류를 해제할 수 없습니다.')
        totals[x.boards] += 1
        totals[reason] += 1
        totals['auto_count'] += auto
        totals['midpoint_count'] += midpoint
        totals['reenabled'] += new and not midpoint
        totals['extra_veto'] += midpoint and not new
        # Truth is not available to the decision functions.
        raw = old.mean-truth
        a = raw-old_d if auto else raw
        m = raw-old_d if midpoint else raw
        r = x.mean-truth - (d if new else 0)
        harm = abs(a)>abs(raw)
        benefit = abs(a)<abs(raw)
        totals['auto_harmed'] += harm
        totals['prevented'] += harm and not new
        totals['missed'] += benefit and not new
        totals['reactivated_harm'] += new and not midpoint and harm
        totals['lost_benefit'] += midpoint and not new and benefit
        totals['relative_harmed'] += new and harm
        for k, value in (('raw',raw),('auto',a),('midpoint',m),('relative',r)):
            totals[k+'_sse'] += value*value
            totals[k+'_exceed'] += abs(value)>target
            if k in gains:
                gains[k].add(value*value-r*r)
        for k,v in variants.items():
            v.add(auto and reject[k],raw*raw,a*a,target*target)
        for audit in audits:
            delta = audit.delta
            step = round(delta*rel.SCALE)
            moved = replay((v+delta for v in path), (v+step for v in ticks), model, bounds, target)
            audit.add(original, moved, truth)

    result = dict(**meta, n24=totals[24], n36=totals[36], n48=totals[48])
    for k in ('raw','auto','midpoint','relative'):
        result[k+'_rmse_pp'] = math.sqrt(totals[k+'_sse']/n)
        result[k+'_exceed_pct'] = 100*totals[k+'_exceed']/n
        if k in gains:
            diff, mcse = gains[k].stats(n)
            result[k+'_minus_relative_mse_pp2'] = diff
            result[k+'_mcse_pp2'] = mcse
    applied = totals['apply']
    result.update(relative_count=applied, harm_if_applied_pct=100*totals['relative_harmed']/applied if applied else None)
    for k in ('auto_count','midpoint_count','auto_harmed','relative_harmed','prevented','missed',
              'reenabled','reactivated_harm','extra_veto','lost_benefit','large_shift',
              'outside_scores','stop_conflict','zero_shift'):
        result[k] = totals[k]
    others = [dict(**meta,rule=k,**v.report(n,totals['auto_count'],totals['auto_harmed']))
              for k,v in variants.items()]
    return result, [a.report(meta) for a in audits], others


def work(args):
    name, panel, truth, ref, target, n, seed = args
    return evaluate(*args, offsets(panel,seed))


def check_prior(row, prior):
    for k,old in [('raw_rmse_pp','raw_rmse_pp'),('auto_rmse_pp','auto_rmse_pp'),
                  ('midpoint_rmse_pp','guard_rmse_pp'),('midpoint_count','guard_count'),
                  ('auto_count','auto_count'),('n24','n24'),('n36','n36'),('n48','n48')]:
        if not math.isclose(row[k],float(prior[old]),rel_tol=0,abs_tol=1e-12):
            raise ValueError(f"기존 비교 결과와 다릅니다. {row['panel']} {k}")


def peak_rows(main, shifted):
    """Compare finite-grid maxima. The original condition is always included."""
    keys = ('panel','reference','target_rmse_pp','seed','trials')
    buckets = {}
    for s in shifted:
        buckets.setdefault(tuple(s[k] for k in keys), []).append(s)
    for row in main:
        group = buckets[tuple(row[k] for k in keys)]
        meta = {k:row[k] for k in keys}
        old = max(float(r['midpoint_rmse_pp']) for r in [row,*group])
        new = max(float(r['relative_rmse_pp']) for r in [row,*group])
        yield dict(**meta, shifted_cases=len(group),
                   pairs=sum(int(s['trials']) for s in group),
                   midpoint_changes=sum(int(s['midpoint_changes']) for s in group),
                   decision_changes=sum(int(s['decision_changes']) for s in group),
                   midpoint_original_pp=row['midpoint_rmse_pp'],
                   relative_original_pp=row['relative_rmse_pp'],
                   midpoint_peak_pp=old, relative_peak_pp=new, peak_reduction_pp=old-new)


def export():
    lock = guard.verify()
    prior = {(r['panel'],int(r['reference']),float(r['target_rmse_pp']),int(r['seed'])):r
             for csv_name in ('guard.csv','guard_stress.csv') for r in t.read_csv(t.OUT/csv_name)
             if not float(r.get('offset_pp',0))}
    jobs = [(*case,target,lock['trials'],seed) for case in previous.panels(lock)
            for target,seed in [(.4,lock['seed']),(.2,lock['seed']),(.3,lock['seed']),(.5,lock['seed']),(.4,731939)]]
    main, shifted, alternatives, repeat = [], [], [], []
    with ProcessPoolExecutor(max_workers=5) as pool:
        for row, audit, variants in pool.map(work, jobs):
            key = tuple(row[k] for k in ('panel','reference','target_rmse_pp','seed'))
            check_prior(row,prior[key])
            if row['seed']==lock['seed']:
                main.append(row)
                shifted.extend(audit)
                alternatives.extend(variants)
            else:
                repeat.append(row)
                print(f"{row['panel']} 기준 {row['reference']}회 완료", file=sys.stderr, flush=True)
    guard.verify()
    for label, rows in [('relative',main),('relative_shifts',shifted),
                        ('relative_repeat',repeat),('relative_alternatives',alternatives),
                        ('relative_peaks',list(peak_rows(main,shifted)))]:
        (t.OUT/(label+'.csv')).write_bytes(t.csv_bytes(rows))


if __name__ == '__main__':
    export()
