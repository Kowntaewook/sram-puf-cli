"""Recheck the shift against the observed error scale and the assigned first round."""
from bisect import bisect_left, bisect_right
from math import sqrt

import relative
import shape_adjustment as previous

full = previous.route.full
ACTIONS = ('variance_hold','upper_limit','trim_excess')
LABELS = {
    'variance_hold':'첫 회차 포함 집단의 분산이 작아 순위 보정 복원을 보류합니다.',
    'upper_limit':'상단 절사로 추정값이 과하게 낮아질 수 있어 하향 보정량을 줄입니다.',
    'trim_excess':'종료 기준에 가까워 절사평균과의 차이 중 표준오차를 넘는 부분만 절반 반영합니다.',
}


def split(prefix,slot):
    """Same design slots in every 12-board block, including at 36/48 boards."""
    if len(prefix) not in (24,36,48) or slot not in range(9):
        raise ValueError('종료 점수와 첫 회차의 배정 위치를 확인해 주세요.')
    rank = full.rank
    mask = rank.MASKS[slot]
    first,rest = [],[]
    for i,v in enumerate(prefix):
        (first if mask[i%rank.BLOCK] else rest).append(v)
    return first,rest


def lower_variance(prefix,slot):
    """Compare unbiased sample variances by cross multiplication in ticks."""
    first,rest = split(prefix,slot)
    def terms(values):
        n = len(values)
        return n*sum(v*v for v in values)-sum(values)**2,n*(n-1)
    a,b = terms(first)
    c,d = terms(rest)
    return a*d < c*b


def strong_rank(prefix,slot):
    """At least 3/4 of pairwise comparisons, with half credit for a tie."""
    first,rest = split(prefix,slot)
    rest.sort()
    twice = sum(bisect_left(rest,v)+bisect_right(rest,v) for v in first)
    return 2*twice >= 3*len(first)*len(rest)


def trim_gap(prefix):
    n = len(prefix)
    k = n//6
    return (2*sum(prefix)-3*sum(sorted(prefix)[k:-k]))/(2*n*relative.SCALE)


def propose(prefix,x,ref,slot,early,width,routed,shape):
    """One calculation per distinct stopped prefix. No target-specific checks here."""
    shift,reason = shape
    if ref!=9 or slot is None or x.iqr<=0:
        return shape
    if len(prefix)!=x.boards or x.boards not in (24,36,48) or slot not in range(9):
        raise ValueError('종료 대수와 배정표를 확인해 주세요.')
    if reason=='upper_support' and lower_variance(prefix,slot):
        return routed[0],'variance_hold'
    if reason!='unchanged':
        return shape
    if early.reason=='upper' and shift>0:
        # The old estimate equals the trimmed mean plus this restoration.
        restored = trim_gap(prefix)-shift
        if restored < x.se/2 and strong_rank(prefix,slot):
            return max(0.,shift-(x.se/2-restored)),'upper_limit'
    elif x.boards==24 and early.reason in ('shape','weak') and x.se*sqrt(24)<width:
        extra = trim_gap(prefix)-x.se
        if extra>0 and not strong_rank(prefix,slot):
            return shift+extra/2,'trim_excess'
    return shape


def finish(x,target,shape,proposal):
    """A reused stop can be close to one target but far from another."""
    shift,reason = proposal
    if reason=='trim_excess' and x.se < .75*target:
        return shape
    if reason not in ACTIONS or not full.early.in_range(x,shift):
        return shape
    return proposal
