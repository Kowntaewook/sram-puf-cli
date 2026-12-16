"""Experimental tail adjustment after stopping. The CLI needs only the standard library."""
from dataclasses import dataclass
from functools import lru_cache
import math
import statistics

import boot
import correction
import relative

SCALE = relative.SCALE
BLOCK = len(boot.BLOCK)
LABELS = {
    'spread': '가운데 50%의 폭이 0이거나 학습 자료보다 너무 넓어 보류합니다.',
    'no_tail': '양쪽 끝의 편차가 과거 기준보다 작아 보류합니다.',
    'no_repeat': '같은 회차 조합끼리 점수가 유사하다는 근거가 부족해 보류합니다.',
    'outside': '추정값이 표본 범위를 벗어나 보류합니다.',
    'zero': '제안된 보정량이 0이므로 원래 값을 유지합니다.',
    'upper': '상단 편차 기준을 충족해 보정합니다.',
    'lower': '하단 편차와 회차 조합의 반복 일치도에 따라 보정합니다.',
}


@dataclass(frozen=True)
class History:
    width: float
    lower: float
    upper: float
    repeat: float
    winsor: float
    gap9: float
    gap101: float


@lru_cache(maxsize=1)
def history():
    """Fit all constants from the source panel alone, with equal board weights."""
    panel = boot.load_scores('XMC2015')['no_first']
    values = sorted(v for row in panel for v in row)
    p12, q1, med, q3, p87 = [correction.percentile(values,q) for q in (.125,.25,.5,.75,.875)]
    width = q3-q1
    lower = math.sqrt(statistics.fmean((v-med)**2 for v in values if v < p12))
    upper = math.sqrt(statistics.fmean((v-med)**2 for v in values if v > p87))
    winsor = statistics.fmean(min(q3+1.5*width, max(q1-1.5*width,v)) for v in values)
    slots = [[min(q3+width, max(q1-width,v)) for v in column] for column in zip(*panel)]
    repeat = statistics.pvariance(map(statistics.fmean,slots))/statistics.pvariance(
        v for slot in slots for v in slot)
    return History(width,lower,upper,repeat,winsor,statistics.fmean(values)-winsor,
                   boot.metadata('XMC2015')['all101_pct']-winsor)


def agreement(prefix, lo4, hi4):
    """Concordance across balanced 12-slot blocks, after clipping and centering."""
    n = len(prefix)
    clipped = [min(hi4,max(lo4,4*v)) for v in prefix]
    total = sum(clipped)
    variance = n*sum(v*v for v in clipped)-total*total
    if variance == 0:
        return 0.
    blocks = n//BLOCK
    slot_sq = sum(sum(clipped[j::BLOCK])**2 for j in range(BLOCK))
    return (n*slot_sq-blocks*total*total-variance)/((blocks-1)*variance)


@dataclass(frozen=True)
class Adjustment:
    reason: str
    shift: float = 0.
    weight: float = 0.
    full_shift: float = 0.
    repeat: float | None = None
    tail_scale: float = 0.


def decide(prefix, x, ref, source):
    """Use only n stopped scores in acquisition order. Positive shifts are subtracted."""
    n = x.boards
    if len(prefix) != n or ref not in (9,101):
        raise ValueError('종료한 시점의 점수와 9회 또는 101회 기준이 필요합니다.')
    q = x.iqr/source.width
    if q <= 0 or q > 1.5:
        return Adjustment('spread')
    v = sorted(prefix)
    med2 = v[n//2-1]+v[n//2]
    left = (med2-2*v[0])/(2*SCALE*source.lower)
    right = (2*v[-1]-med2)/(2*SCALE*source.upper)
    threshold = max(1.,q)
    if max(left,right) < threshold:
        return Adjustment('no_tail')
    k = n//4
    q1 = v[k-1]+3*v[k]
    q3 = 3*v[3*k-1]+v[3*k]
    width = q3-q1
    reason, rho, weight = 'upper', None, 1.
    if right < threshold:
        rho = agreement(prefix,q1-width,q3+width)
        weight = min(1.,max(0.,rho/source.repeat))
        if not weight:
            return Adjustment('no_repeat', repeat=rho)
        reason = 'lower'
    # Work in eighths of a tick, avoiding cancellation when the sample is translated.
    lo, hi = 2*q1-3*width, 2*q3+3*width
    removed = sum(8*z-min(hi,max(lo,8*z)) for z in v)/(8*n*SCALE)
    scale = max(q,(left+right)/2)
    gap = source.gap9 if ref == 9 else source.gap101
    full = removed-gap*scale
    shift = weight*full
    if shift > x.lower_gap or -shift > x.upper_gap:
        return Adjustment('outside', full_shift=full, repeat=rho, tail_scale=scale)
    if not shift:
        return Adjustment('zero', repeat=rho, tail_scale=scale)
    return Adjustment(reason,shift,weight,full,rho,scale)


def observe(values, target, ref):
    path = []
    def measured():
        for value in values:
            path.append(relative.ticks(value))
            yield path[-1]
    x = relative.observe_ticks(measured(),target)
    return x, decide(path,x,ref,history())


def individual(values, ref, target):
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('측정 순서대로 24개, 36개 또는 48개 점수를 JSON 배열로 넣어 주세요.')
    x, a = observe(values,target,ref)
    return dict(reference=ref,target_rmse_pp=target,boards=x.boards,unused=len(values)-x.boards,
                threshold_met=x.threshold_met,raw_pct=x.mean,se_pp=x.se,iqr_pp=x.iqr,
                applied=bool(a.weight),weight=a.weight,reason=a.reason,explanation=LABELS[a.reason],
                repeat=a.repeat,tail_scale=a.tail_scale,full_shift_pp=a.full_shift,
                shift_pp=a.shift,estimate_pct=x.mean-a.shift)
