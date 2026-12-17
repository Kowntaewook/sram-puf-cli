"""Post-stop checks using the assigned rounds and the observed scores only."""
from math import fsum, sqrt

import margin_adjustment as previous
import relative

ACTIONS = ('peak_hold','first_gain','late_skew')
LABELS = {
    'peak_hold':'24대에서 상단 점수가 높고 회차 간 차이가 작아 추가 복원을 보류합니다.',
    'first_gain':'첫 회차 포함 집단의 점수가 높고 분산이 작아 상향 보정량을 25% 늘립니다.',
    'late_skew':'36·48대에서 오른쪽 꼬리의 비대칭에 따라 추정값을 소폭 조정합니다.',
}


def tight(first,rest):
    """Test s²(first) < s²(rest)/4 exactly in integer ticks."""
    def terms(values):
        n = len(values)
        return n*sum(v*v for v in values)-sum(values)**2,n*(n-1)
    a,b = terms(first)
    c,d = terms(rest)
    return 4*a*d < c*b


def separation(first,rest):
    """Median difference for a 24-board stop (8 and 16 observations)."""
    h,l = sorted(first),sorted(rest)
    return (h[3]+h[4]-l[7]-l[8])/(2*relative.SCALE)


def decide(prefix,x,ref,slot,early,width,shape,margin,target):
    """A positive shift lowers the estimate. Recheck proximity at each target."""
    if ref!=9 or slot is None or x.iqr<=0:
        return margin
    n = x.boards
    if len(prefix)!=n or n not in (24,36,48) or slot not in range(9):
        raise ValueError('종료 대수와 배정표를 확인해 주세요.')
    shift,why = margin
    action = None
    if n==24:
        if why=='upper_limit' and x.se>=.9*target:
            v = sorted(prefix)
            if (2*v[19]-v[11]-v[12]>12*x.se*relative.SCALE
                    and previous.full.contrast(prefix,slot)<=.85
                    and separation(*previous.split(prefix,slot))<4*x.se):
                shift,action = shape[0],'peak_hold'
        elif early.reason in ('bound','supported') and shift<0:
            first,rest = previous.split(prefix,slot)
            if (previous.full.contrast(prefix,slot)>=.9
                    and separation(first,rest)>width and tight(first,rest)):
                shift,action = 1.25*shift,'first_gain'
    elif early.reason=='late' and 0<x.se<=.2 and x.upper_gap>2*x.lower_gap:
        sd = x.se*sqrt(n)
        if x.iqr>=.5*sd and not previous.strong_rank(prefix,slot):
            total = sum(prefix)
            scale = n*relative.SCALE*sd
            skew = fsum(((n*v-total)/scale)**3 for v in prefix)/n
            step = max(-1.,min(1.,skew-1.75))*x.se/4
            if step:
                shift,action = shift-step,'late_skew'
    if action and previous.full.early.in_range(x,shift):
        return shift,action
    return margin
