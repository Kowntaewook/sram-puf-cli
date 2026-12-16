"""Experimental estimator on the stopped, balanced block of board scores."""
from dataclasses import dataclass
from functools import lru_cache
import math

import boot
import relative
import tail_adjustment as tail

SCALE = relative.SCALE
BLOCK = len(boot.BLOCK)
SLOTS = tuple(tuple(j for j,triple in enumerate(boot.BLOCK) if i in triple) for i in range(9))
MASKS = tuple(tuple(i in triple for triple in boot.BLOCK) for i in range(9))
LABELS = {
    'hold': '회차별 차이나 분포의 폭이 보정 기준에 미치지 않아 평균을 유지합니다.',
    'median': '중앙값 쪽으로 추정값을 조금 옮깁니다.',
    'range': '중앙부가 넓어 최솟값과 최댓값의 중간값을 일부 반영합니다.',
    'groups': '회차를 공유하는 두 집단의 중앙값을 대수에 따라 가중해 일부 반영합니다.',
    'upper': '상단 편차가 커서 절사평균에 과거 상단 초과분을 조정해 더합니다.',
    'round': '같은 회차를 포함한 점수가 높게 몰려 절사평균과 과거 상단 초과분을 반영합니다.',
    'outside': '후보가 관측 범위를 벗어나 평균을 유지합니다.',
    'legacy101': '101회 기준에서는 기존 꼬리 보정 규칙을 유지합니다.',
}


@lru_cache(maxsize=1)
def excess():
    values = sorted(v for row in boot.load_scores('XMC2015')['no_first'] for v in row)
    k = len(values)//6
    cut = values[-1-k]
    return math.fsum(v-cut for v in values[-k:])/len(values)


@dataclass(frozen=True)
class Decision:
    reason: str
    shift: float = 0.
    strength: float | None = None
    baseline: float = 0.  # shift without either tail proposal
    weight: float = 0.


def concentration(prefix):
    """Best of nine rank contrasts. Half credit for score ties, no pick for a tied winner."""
    n = len(prefix)
    order = sorted(range(n),key=prefix.__getitem__)
    ranks = [0]*BLOCK
    i = 0
    while i<n:
        j = i+1
        while j<n and prefix[order[j]]==prefix[order[i]]:
            j += 1
        # Twice the mean zero-based rank over [i,j).
        for pos in range(i,j):
            ranks[order[pos]%BLOCK] += i+j-1
        i = j
    scores = [ranks[a]+ranks[b]+ranks[c]+ranks[d] for a,b,c,d in SLOTS]
    best = max(scores)
    k = n//3
    strength = (best-k*(k-1))/(2*k*(n-k))
    return strength, scores.index(best) if scores.count(best)==1 else None


def split(prefix, winner):
    """Weighted group medians and mean of the smallest 2/3 of absolute residuals."""
    mask = MASKS[winner]
    high, other = [], []
    for j,v in enumerate(prefix):
        (high if mask[j%BLOCK] else other).append(v)
    high.sort()
    other.sort()
    k = len(high)
    high2 = high[k//2-1]+high[k//2]
    other2 = other[k-1]+other[k]
    residuals = [abs(2*v-high2) for v in high]+[abs(2*v-other2) for v in other]
    residuals.sort()
    return high2+2*other2, sum(residuals[:2*k])/(4*k*SCALE)


def decide(prefix, x, reference, source, prior, previous=None):
    """All distances use integer differences. Positive shifts are subtracted."""
    n = len(prefix)
    if n!=x.boards or n not in boot.CHECKS or reference not in (9,101):
        raise ValueError('종료 시점까지의 점수와 9회 또는 101회 기준이 필요합니다.')
    if reference==101:
        old = previous if previous is not None else tail.decide(prefix,x,reference,source)
        return Decision('legacy101',old.shift,None,old.shift,old.weight)

    values = sorted(prefix)
    w = x.iqr
    width = source.width
    span = (values[-1]-values[0])/SCALE
    if w<=0 or span<source.lower*2/3:
        return Decision('hold')
    med2 = values[n//2-1]+values[n//2]
    left = (med2-2*values[0])/(2*SCALE)
    right = (2*values[-1]-med2)/(2*SCALE)
    wide = w>=2.75*width and span>=7*width
    compact = w<=1.5*width
    strength, winner = None, None
    if wide or (compact and (left>=source.lower*2/3 or span>=3*width)):
        strength,winner = concentration(prefix)
    total = sum(prefix)
    base, reason = 0., 'hold'
    if wide and winner is not None and (strength>=.8 or span>=5*w):
        group6,_ = split(prefix,winner)
        base = (6*total-n*group6)/(6*n*SCALE)/4
        reason = 'groups'
    elif wide and span<5*w:
        base = (2*total-n*(values[0]+values[-1]))/(2*n*SCALE)/10
        reason = 'range'
    elif span>=3.5*width:
        base = (2*total-n*med2)/(2*n*SCALE)/8
        reason = 'median'
    upper = ((right>=1.25*source.upper and w<=2.5*width) or
             (right>=source.upper and compact and winner is not None and strength>=.75))
    weight = 0.
    if upper:
        weight = 1.
    elif compact and winner is not None and strength>=.8:
        if strength>=.95 and span>=3*width:
            weight = 1.
        elif left>=source.lower*2/3:
            supported = right>=source.lower*2/3 or left>=1.5*source.lower
            weight = 1. if supported else min(1.,max(0.,(strength-.85)*8))
        if weight:
            _,scatter = split(prefix,winner)
            weight *= min(1.,max(0.,4-16*scatter/width))
    if not weight:
        return Decision(reason if base else 'hold',base,strength,base)

    k = n//6
    trimmed = (2*total-3*sum(values[k:-k]))/(2*n*SCALE)
    scale = min(1.25,max(.6,(2+w/width+right/source.upper)/5)) if upper else 1.
    shift = base+weight*(trimmed-prior*scale-base)
    if shift>x.lower_gap or -shift>x.upper_gap:
        return Decision('outside',0.,strength,base)
    return Decision('upper' if upper else 'round',shift,strength,base,weight)


def observe(values,target,reference):
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield prefix[-1]
    x = relative.observe_ticks(measured(),target)
    return x,decide(prefix,x,reference,tail.history(),excess())


def individual(values,reference,target):
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference)
    return dict(reference=reference,target_rmse_pp=target,boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,
                raw_pct=x.mean,se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,
                explanation=LABELS[a.reason],rank_contrast=a.strength,tail_weight=a.weight,
                applied=bool(a.shift),shift_pp=a.shift,estimate_pct=x.mean-a.shift)
