"""48-board verification. Pure statistical rules without any panel-specific thresholds."""
from itertools import combinations
import math
from statistics import NormalDist, fmean

SIZES = (24,30,36,40,42,44,46,48)
K = (4,5,6,7,8,9)
SMALL = (4,6,8,10,12)
T = {4:3.182446305284263,6:2.570581835636314,8:2.3646242515927844,
     10:2.262157162854099,12:2.200985160082949,24:2.0686576104190406,
     26:2.059538552753294,30:2.0452296421327034,36:2.0301079282503425,
     40:2.0226909200367604,42:2.019540970441376,44:2.016692199227824,
     46:2.014103388880846,48:2.0117405137297655}
Z = NormalDist().inv_cdf(.975)


def coefficients(k):
    """Estimate the square of a board's nine-position average using a uniform k-subset."""
    if k not in K:
        raise ValueError('한 보드에서 4~9개 위치가 필요합니다.')
    sets = [set(p) for p in combinations(range(k),2)]
    freq = [math.comb(k-2,2),2*(k-2),1]
    weights = [count/(36*len(sets)*size) for count,size in zip((21,14,1),freq)]
    return [[weights[len(a&b)] for b in sets] for a in sets]


def board(scores,k):
    """Pair scores in lexicographic order on the selected k positions."""
    if k not in (*K,3) or len(scores)!=math.comb(k,2):
        raise ValueError('한 보드의 위치 쌍 개수를 확인해 주세요.')
    if any(type(v) not in (float,int) or not 0<=v<=100 for v in scores):
        raise ValueError('각 쌍의 불일치율은 0~100 사이여야 합니다.')
    mu = fmean(scores)
    if k==9:
        return mu,0.
    if k==3:
        # Additive position approximation for the no-extra-read control only.
        return mu,(4/9)*math.fsum((v-mu)**2 for v in scores)
    d = [v-mu for v in scores]
    w = -math.fsum(a*b*q for a,row in zip(d,coefficients(k)) for b,q in zip(d,row))
    return mu,w


def bounds(n,total,mean,var,within,skew,excess,rule):
    """var uses divisor n. Within-board uncertainty is not reduced by the board correction."""
    if not 48<=total or n not in T or rule not in ('t','cf'):
        raise ValueError('모집단 크기, 검증 보드 수 또는 구간 방식을 확인해 주세요.')
    v = (1-n/total)*var/(n-1)+within/total
    if isinstance(v,float) and v<=0 or hasattr(v,'any') and (v<=0).any():
        raise ValueError('합산 분산을 추정할 수 없습니다.')
    se = v**.5
    if rule=='t':
        return mean-T[n]*se,mean+T[n]*se
    scale = math.sqrt((n-1)/n)
    c = skew*(2*Z**2+1)/(6*math.sqrt(n))
    b = 5*skew**2*(4*Z**2-1)/72-excess*(Z**2-3)/12+(Z**2+3)/4
    center = mean+scale*c*se
    half = scale*Z*(1+b/n)*se
    return center-half,center+half


def estimate(rows,k,total,rule):
    if not isinstance(rows,list) or len(rows) not in (*SIZES,26) or any(not isinstance(r,list) for r in rows):
        raise ValueError('배정된 보드별 쌍 목록이 필요합니다.')
    y,w = zip(*(board(r,k) for r in rows))
    m = fmean(y)
    d = [v-m for v in y]
    var = fmean(a*a for a in d)
    if min(y)==max(y) or var<=0:
        raise ValueError('보드 평균의 변동이 없어 추정할 수 없습니다.')
    g = fmean(a**3 for a in d)/var**1.5
    e = fmean(a**4 for a in d)/var**2-3
    lo,hi = bounds(len(y),total,m,var,fmean(w),g,e,rule)
    return dict(boards=len(y),k=k,estimate_pct=m,lower_pct=lo,upper_pct=hi,width_pp=hi-lo)


def map_slots(labels,tail):
    """Map fresh population indices to the first 36 slots and a random subset of the last 12."""
    if sorted(tail)!=list(range(36,48)) or len(labels)>12:
        raise ValueError('독립 배정에는 마지막 12대의 순열과 최대 12개 요청이 필요합니다.')
    used = {}
    return [i if i<36 else used.setdefault(i,tail[len(used)]) for i in labels]
