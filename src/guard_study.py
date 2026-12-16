"""Paired post-hoc evaluation. The deployment decision lives in guard.py."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
import math
import random
import statistics as stats
import sys

import boot
import correction as c
import guard
import taltech as t


@dataclass
class Screening:
    error_sum: float = 0.
    exceed: int = 0
    blocked: int = 0
    prevented: int = 0
    missed: int = 0

    def add(self, veto, raw_loss, auto_loss, limit):
        loss = raw_loss if veto else auto_loss
        self.error_sum += loss
        self.exceed += loss > limit
        if veto:
            self.blocked += 1
            self.prevented += auto_loss > raw_loss
            self.missed += auto_loss < raw_loss

    def report(self, n, baseline_count, baseline_harm):
        applied = baseline_count-self.blocked
        harmed = baseline_harm-self.prevented
        return dict(guard_rmse_pp=math.sqrt(self.error_sum/n), guard_exceed_pct=100*self.exceed/n,
                    guard_count=applied, guard_harmed=harmed,
                    harm_if_applied_pct=100*harmed/applied if applied else None,
                    blocked=self.blocked, prevented=self.prevented, missed=self.missed,
                    tied=self.blocked-self.prevented-self.missed)


def diagnose(sample):
    """Describe realized errors after all decisions. Never fit the deployed policy here."""
    se, errors, applied = [], [], []
    for x, error, shift, old in sample:
        se.append(x.se)
        errors.append(error)
        if old:
            applied.append((error, shift))
    regression = stats.linear_regression(se, errors) if min(se) < max(se) else None
    bad = [(e, d) for e, d in applied if abs(e-d) > abs(e)]
    return dict(draws=len(se), mean_se_pp=stats.fmean(se), mean_error_pp=stats.fmean(errors),
                slope=regression.slope if regression else None,
                intercept_pp=regression.intercept if regression else None,
                auto_count=len(applied), auto_harmed=len(bad),
                mean_applied_error_pp=stats.fmean(e for e, _ in applied) if applied else None,
                mean_subtracted_pp=stats.fmean(d for _, d in applied) if applied else None,
                wrong_direction=sum(e*d < 0 for e, d in bad),
                overshoot=sum(e*d > 0 for e, d in bad),
                exact_before=sum(e == 0 for e, _ in bad))


def evaluate(name, panel, truth, reference, target, n, seed, details=False):
    model, ranges = guard.policy(reference, target)
    lower = min(a for a, _ in ranges)
    upper = max(b for _, b in ranges)
    count = Counter()
    paired = boot.PairedLoss()
    main = Screening()
    variants = defaultdict(Screening)
    diagnostic = defaultdict(list)
    for x in c.paths(panel, target, n, seed):
        group, old_reason, reason, d = guard.decide(model, ranges, x)
        old = old_reason == 'apply'
        veto = old and reason != 'apply'
        # Form all alternatives from observable quantities before scoring.
        if details:
            lo, hi = ranges[group]
            checks = {
                'twice_se': abs(d) > 2*x.se,
                'global_mean': not lower <= x.mean <= upper,
                'band_mean': not lo <= x.mean <= hi,
                'outward': (x.mean < lo and d > 0) or (x.mean > hi and d < 0),
            }

        e = x.mean-truth
        auto = e-d if old else e
        raw_loss, auto_loss = e*e, auto*auto
        main.add(veto, raw_loss, auto_loss, target*target)
        paired.add(auto_loss-raw_loss if veto else 0.)
        count['raw'] += raw_loss
        count['auto'] += auto_loss
        count['raw_exceed'] += abs(e) > target
        count['auto_exceed'] += abs(auto) > target
        count['applied'] += old
        count['harmed'] += auto_loss > raw_loss
        count[x.boards] += 1
        if details:
            for key, reject in checks.items():
                variants[key].add(old and reject, raw_loss, auto_loss, target*target)
            if target == .4:
                observation = (x, e, d, old)
                diagnostic['all'].append(observation)
                diagnostic[group+1].append(observation)

    meta = dict(panel=name, reference=reference, target_rmse_pp=target, trials=n, seed=seed)
    gain, mcse = paired.stats(n)
    report_args = n, count['applied'], count['harmed']
    result = dict(**meta, n24=count[24], n36=count[36], n48=count[48],
                  raw_rmse_pp=math.sqrt(count['raw']/n), auto_rmse_pp=math.sqrt(count['auto']/n),
                  raw_exceed_pct=100*count['raw_exceed']/n, auto_exceed_pct=100*count['auto_exceed']/n,
                  auto_count=count['applied'], auto_harmed=count['harmed'], **main.report(*report_args),
                  auto_minus_guard_mse_pp2=gain, conditional_mcse_pp2=mcse)
    comparisons = [dict(**meta, rule=k, **s.report(*report_args)) for k, s in variants.items()]
    diagnostics = [dict(**meta, se_group=k, **diagnose(v)) for k, v in diagnostic.items()]
    return result, comparisons, diagnostics


def panels(lock):
    xmc = boot.load_scores('XMC2016')['no_first']
    yield 'XMC2016', xmc, boot.metadata('XMC2016')['all101_pct'], 101
    yield 'XMC2016', xmc, c.nine_mean(xmc), 9
    stm = c.calendar_panel()
    yield 'STM32', stm, c.nine_mean(stm), 9
    for name, panel, truth in t.load_panels(lock):
        yield name, panel, truth, 9


def historical_bounds():
    for target in c.TARGETS:
        for ref in (9, 101):
            _, bounds = guard.policy(ref, target)
            for i, (lo, hi) in enumerate(bounds):
                yield dict(reference=ref, target_rmse_pp=target, se_group=i+1,
                           low_pct=lo, high_pct=hi, draws=guard.training_ranges(target)[i][2],
                           calibration_seed=guard.CALIBRATION_SEED)


def matched_cases(panel, truth, n, seed):
    """Use outcomes only to describe the old rule after the decisions."""
    model = c.model_for(9, .4)
    records = []
    for x in c.paths(panel, .4, n, seed):
        _, reason, d = c.decide(model, x)
        if x.boards == 24 and reason == 'apply':
            records.append((x.se, x.iqr, x.mean-truth, d))
    return records


def matched_errors(source, target, se_width, iqr_width):
    """Standardize both panels to P6's frequency in cells with common support."""
    def strata(records):
        cells = defaultdict(list)
        for se, iqr, e, d in records:
            cells[math.floor(se/se_width), math.floor(iqr/iqr_width)].append((e,d))
        return cells

    a, b = strata(source), strata(target)
    common = sorted(k for k in a.keys() & b.keys() if min(len(a[k]),len(b[k])) >= 20)
    total = sum(len(b[k]) for k in common)
    def average(cells, col):
        if not total:
            return None
        return math.fsum(len(b[k])*stats.fmean(r[col] for r in cells[k]) for k in common)/total

    return dict(se_width_pp=se_width, iqr_width_pp=iqr_width, cells=len(common),
                xmc_matched=sum(len(a[k]) for k in common), xmc_total=len(source),
                p6_matched=total, p6_total=len(target),
                xmc_error_pp=average(a,0), p6_error_pp=average(b,0),
                xmc_subtracted_pp=average(a,1), p6_subtracted_pp=average(b,1))


def check_baseline(row, prior):
    for field in ('raw_rmse_pp', 'auto_rmse_pp', 'raw_exceed_pct', 'auto_exceed_pct'):
        if not math.isclose(row[field], float(prior[field]), rel_tol=0, abs_tol=1e-12):
            raise ValueError(f"기존 비교 결과가 다릅니다. {row['panel']} {field}")
    if row['auto_count'] != int(prior['apply_count']):
        raise ValueError('기존 보정 적용 횟수가 다릅니다.')


def export():
    lock = guard.verify()
    bounds = list(historical_bounds())
    old = {(r.get('chip') or r.get('macro'), int(r['reference']), float(r['target_rmse_pp'])):r
           for path in ('correction.csv', 'taltech.csv') for r in t.read_csv(t.OUT/path)}
    n, seed = lock['trials'], lock['seed']
    train = boot.load_scores('XMC2015')['no_first']
    _, _, diag = evaluate('XMC2015', train, c.nine_mean(train), 9, .4, n, seed, True)
    main, alternatives, stress, overlap = [], [], [], []
    for name, panel, truth, ref in panels(lock):
        for target in c.TARGETS:
            row, other, extra = evaluate(name, panel, truth, ref, target, n, seed, True)
            check_baseline(row, old[name, ref, target])
            main.append(row)
            alternatives.extend(other)
            diag.extend(extra)
        rerun, _, _ = evaluate(name, panel, truth, ref, .4, n, 731939)
        stress.append(dict(offset_pp=0, **rerun))
        if ref == 9 and name in ('XMC2016', lock['primary_macro']):
            # Synthetic location change only. Recompute every gate on the shifted data.
            delta = 2 if name == 'XMC2016' else -2
            shifted = [[s+delta for s in board] for board in panel]
            moved, _, _ = evaluate(name, shifted, truth+delta, ref, .4, n, seed)
            stress.append(dict(offset_pp=delta, **moved))
        if name == lock['primary_macro']:
            historical = matched_cases(train, c.nine_mean(train), n, seed)
            primary = matched_cases(panel, truth, n, seed)
            overlap = [matched_errors(historical, primary, w, w*10) for w in (.005, .01, .02)]
            b, j = boot.draw(random.Random(seed), len(panel))
            scores = [panel[board][slot] for board, slot in zip(b, j)][:24]
            (boot.ROOT/'examples'/'taltech_p6_scores.json').write_text(json.dumps(scores)+'\n', encoding='utf8')
        print(f'{name} {ref}회 검산 완료', file=sys.stderr, flush=True)

    guard.verify()
    for label, rows in [('guard', main), ('guard_alternatives', alternatives),
                        ('guard_diagnostics', diag), ('guard_stress', stress), ('guard_bounds', bounds),
                        ('guard_overlap', overlap)]:
        (t.OUT/(label+'.csv')).write_bytes(t.csv_bytes(rows))


if __name__ == '__main__':
    export()
