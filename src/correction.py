"""Selective post-stop calibration. No third-party runtime dependencies."""
from bisect import bisect_right
from collections import Counter
import csv
from dataclasses import dataclass
import json
import math
import random

import boot

MODEL = boot.ROOT / 'data' / 'correction.json'
TARGETS = (0.2, 0.3, 0.4, 0.5)
LABELS = {
    'apply': '과거 범위와 검증 기준을 충족해 보정합니다.',
    'se_range': '표준오차가 학습 범위를 벗어나 보류합니다.',
    'iqr_range': '같은 표준오차 구간에서 점수의 사분위 범위가 달라 보류합니다.',
    'weak_gain': '보드 분할 검증에서 이 구간의 개선 근거가 부족해 보류합니다.',
    'invalid_estimate': '보정값이 0~100%를 벗어나 보류합니다.',
}


@dataclass(frozen=True)
class Observation:
    boards: int
    mean: float
    se: float
    iqr: float


def percentile(ordered, q):
    pos = q * (len(ordered) - 1)
    i = int(pos)
    return ordered[i] + (pos-i) * (ordered[min(i+1, len(ordered)-1)] - ordered[i])


def observe(values, target):
    """Read one score per board, never consume another block after stopping."""
    prefix = []

    def collect():
        for x in values:
            if type(x) not in (int, float) or not 0 <= x <= 100:
                raise ValueError('보드 점수는 0~100 사이의 유한한 숫자여야 합니다.')
            prefix.append(x)
            yield x

    for n, mean, se in boot.checkpoints(collect()):
        if se <= target or n == boot.CHECKS[-1]:
            ordered = sorted(prefix)
            return Observation(n, mean, se, percentile(ordered, .75)-percentile(ordered, .25))
    need = next(n for n in boot.CHECKS if n > len(prefix))
    raise ValueError(f'현재 조건에서는 최소 {need}대까지 점수가 필요합니다.')


def paths(panel, target, trials, seed):
    rng = random.Random(seed)
    for _ in range(trials):
        boards, slots = boot.draw(rng, len(panel))
        yield observe((panel[b][j] for b, j in zip(boards, slots)), target)


def model_for(reference, target):
    bundle = json.loads(MODEL.read_text(encoding='utf-8'))
    return bundle['models'][str(reference)][str(target)]


def support(model, x):
    group = bisect_right(model['edges'], x.se)
    band = model['bands'][group]
    if not model['min_se'] <= x.se <= model['max_se']:
        return group, 'se_range'
    if not band['min_iqr'] <= x.iqr <= band['max_iqr']:
        return group, 'iqr_range'
    return group, 'apply'


def decide(model, x):
    """Requires no chip name, target population mean or future observations."""
    group, reason = support(model, x)
    shift = model['intercept'] + model['slope'] * x.se
    if reason == 'apply' and not model['bands'][group]['enabled']:
        reason = 'weak_gain'
    if reason == 'apply' and not 0 <= x.mean - shift <= 100:
        reason = 'invalid_estimate'
    return group, reason, shift


def individual(values, reference, target):
    if not isinstance(values, list) or len(values) not in boot.CHECKS:
        raise ValueError('JSON 배열에 측정 순서대로 24, 36 또는 48대의 점수를 넣어 주세요.')
    model = model_for(reference, target)
    x = observe(values, target)
    group, reason, shift = decide(model, x)
    band = model['bands'][group]
    applied = reason == 'apply'
    return dict(reference=reference, target_rmse_pp=target, boards=x.boards,
                unused=len(values)-x.boards, threshold_met=x.se <= target,
                raw_pct=x.mean, se_pp=x.se, iqr_pp=x.iqr, se_group=group+1,
                min_se_pp=model['min_se'], max_se_pp=model['max_se'],
                min_iqr_pp=band['min_iqr'], max_iqr_pp=band['max_iqr'],
                wins=band['wins'], eligible_splits=band['eligible'],
                proposed_shift_pp=shift, applied=applied, reason=reason,
                estimate_pct=x.mean-shift if applied else x.mean)


def calendar_panel():
    """STM32 calendar scores in XMC's lexicographic triple order."""
    data = boot.ROOT / 'data'
    meta = json.loads((data/'audit.json').read_text(encoding='utf-8'))
    boards = {}
    with (data/'pair_counts.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            i, j = (meta['dates'].index(row[key]) for key in ('date_a', 'date_b'))
            scores = boards.setdefault(row['board'], {})
            bits, total = int(row['different_bits']), int(row['total_bits'])
            if (i, j) in scores or not 0 <= bits <= total or total != meta['bits_per_readout']:
                raise ValueError('STM32 날짜별 집계를 확인하세요.')
            scores[i, j] = 100 * bits / total
    if len(boards) != meta['boards'] or any(sorted(p) != boot.PAIRS for p in boards.values()):
        raise ValueError('STM32 회차 쌍이 누락되었습니다.')
    return [[(p[i, j]+p[i, k]+p[j, k])/3 for i, j, k in boot.TRIPLES]
            for _, p in sorted(boards.items())]


def nine_mean(panel):
    return math.fsum(map(math.fsum, panel)) / (len(panel) * len(boot.TRIPLES))


def evaluate(panel, truth, model, target, trials, seed):
    """Score matched estimates. Outcomes never participate in the decision."""
    if trials < 1:
        raise ValueError('반복 수는 양수로 지정하세요.')
    losses = Counter()
    count = Counter()
    groups = {}
    paired = boot.PairedLoss()
    for x in paths(panel, target, trials, seed):
        group, reason, shift = decide(model, x)
        apply = reason == 'apply'
        raw = x.mean - truth
        linear = raw - shift
        auto = linear if apply else raw
        # Ablation of the IQR check with all other conditions unchanged.
        skip_iqr = (reason == 'iqr_range' and model['bands'][group]['enabled']
                    and 0 <= x.mean-shift <= 100)
        no_iqr = linear if apply or skip_iqr else raw
        by_stop = raw - model['by_stop'][str(x.boards)]
        gain = raw**2 - linear**2
        paired.add(raw**2 - auto**2)
        count[reason] += 1
        count['boards'] += x.boards
        count['harm'] += apply and gain < 0
        count['missed'] += not apply and gain > 0
        for name, err in [('raw', raw), ('by_stop', by_stop), ('linear', linear),
                          ('no_iqr', no_iqr), ('auto', auto)]:
            losses[name] += err * err
            count[name] += abs(err) > target
        for kind, value in [('reason', reason), ('boards', x.boards), ('se_group', group+1)]:
            d = groups.setdefault((kind, value), Counter())
            d['n'] += 1
            d['applied'] += apply
            d['gain'] += gain
            d['auto_gain'] += gain if apply else 0
            d['harm'] += apply and gain < 0
    used = count['apply']
    gain, mcse = paired.stats(trials)
    out = dict(target_rmse_pp=target, trials=trials, seed=seed, mean_boards=count['boards']/trials,
               prior_abs_error_pp=abs(model['history_pct']-truth),
               **{name+'_rmse_pp': math.sqrt(losses[name]/trials) for name in losses},
               **{name+'_exceed_pct': 100*count[name]/trials for name in losses},
               applied_pct=100*used/trials, harm_if_applied_pct=100*count['harm']/used if used else None,
               missed_if_skipped_pct=100*count['missed']/(trials-used) if used<trials else None,
               gain_mse_pp2=gain, conditional_mcse_pp2=mcse,
               **{reason+'_count':count[reason] for reason in LABELS})
    detail = [dict(group=kind, value=value, trials=d['n'], applied=d['applied'],
                   harmed=d['harm'], linear_gain_pp2=d['gain']/d['n'],
                   auto_gain_pp2=d['auto_gain']/d['n']) for (kind, value), d in groups.items()]
    return out, detail


def benchmark(chip, reference, target, trials, seed):
    if chip == 'STM32':
        if reference != 9:
            raise ValueError('STM32는 9회 기준만 지원합니다.')
        panel = calendar_panel()
    elif chip == 'XMC2016':
        panel = boot.load_scores(chip)['no_first']
    else:
        raise ValueError('XMC2015는 학습 전용입니다.')
    truth = nine_mean(panel) if reference == 9 else boot.metadata(chip)['all101_pct']
    out, details = evaluate(panel, truth, model_for(reference, target), target, trials, seed)
    return dict(chip=chip, reference=reference, **out), details
