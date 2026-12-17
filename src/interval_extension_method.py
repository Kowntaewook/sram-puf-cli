"""Frozen extension of the original coverage experiment. All distances in % points."""
from itertools import combinations
import math
import random
from statistics import NormalDist, median

import interval_method as ci
import interval_study as prior
import rare_study
import taltech

OUT = rare_study.OUT
SIZES = (72,144,288)
PRIMARY = SIZES[-1]
Z = NormalDist().inv_cdf(.975)
PAIRS = tuple(combinations(range(1,10),2))
T = {72:1.993943367845625,144:1.976692197917468,288:1.9682641128214307}


def pair_bounds(mean,sd,skew,excess,n,method):
    """SD with denominator n. Returns lower/upper endpoints, using only the extra sample."""
    if n not in SIZES:
        raise ValueError('검증용 쌍의 개수를 확인해 주세요.')
    if method=='t':
        radius = T[n]*sd/math.sqrt(n-1)
        return mean-radius,mean+radius
    if method not in ('cf','adjusted'):
        raise ValueError('검증용 구간 방식을 확인해 주세요.')
    # Cornish-Fisher 2nd order for the studentized mean, then a proposed plug-in adjustment.
    a = (2*Z*Z+1)/6
    b = 5*skew**2*(4*Z*Z-1)/72-excess*(Z*Z-3)/12+(Z*Z+3)/4
    if method=='adjusted':
        b = b+a*(excess-1.5*skew**2)
    center = mean+a*skew*sd/n
    radius = Z*(1+b/n)*sd/math.sqrt(n)
    return center-radius,center+radius


def independent(scores,method='adjusted'):
    if (not isinstance(scores,list) or len(scores) not in SIZES or
            any(type(x) not in (int,float) or not 0<=x<=100 for x in scores)):
        raise ValueError('독립 추출한 72·144·288개 쌍의 불일치율(0~100)이 필요합니다.')
    n = len(scores)
    mean = math.fsum(scores)/n
    dif = [x-mean for x in scores]
    sd = math.sqrt(math.fsum(x*x for x in dif)/n)
    if min(scores)==max(scores) or not sd:
        raise ValueError('표본의 변동이 없어 구간을 추정할 수 없습니다.')
    skew = math.fsum((x/sd)**3 for x in dif)/n
    excess = math.fsum((x/sd)**4 for x in dif)/n-3
    lo,hi = pair_bounds(mean,sd,skew,excess,n,method)
    return dict(method=method,pairs=n,estimate_pct=mean,lower_pct=lo,upper_pct=hi,width_pp=hi-lo,
                warning='종료와 별개로 전체 보드와 36개 회차 쌍을 복원 추출한 검증 평균의 근사 구간입니다.')


def schedule(boards,n,seed):
    if boards<1 or n not in SIZES:
        raise ValueError('전체 보드 수와 쌍 수를 확인해 주세요.')
    rng = random.Random(seed)
    for i in range(n):
        board = rng.randrange(boards)+1
        a,b = rng.choice(PAIRS)
        yield dict(draw=i+1,board=board,position_a=a,position_b=b)


def medians(panel):
    g = prior.policy.PANELS[panel]
    rows = taltech.read_csv(prior.OUT/'sources.csv')
    out = {}
    for t in prior.TARGETS:
        selected = [r for r in rows if r['point']==g and float(r['target'])==t]
        if {r['panel'] for r in selected}!={p for p,h in prior.policy.PANELS.items() if h!=g}:
            raise ValueError('훈련 집단이 올바르지 않습니다.')
        out[t] = median(float(r['q']) for r in selected)
    return out


def rare_table():
    return {(float(r['target']),int(r['stop'])):r for r in taltech.read_csv(OUT/'rare_fit.csv')}


def local_errors(panel,t,n,table,extra):
    """Quantiles of estimate minus truth, not interval endpoints. Use [point-hi, point-lo]."""
    half,_ = ci.local(table,'residual',t,n)
    out = dict(by_stop=(-half,half))
    r = extra.get((t,n)) if panel=='STM32' else None
    if r:
        if table['residual',t,n]['trials']>=ci.MIN_CELL or int(r['trials'])<ci.MIN_CELL:
            raise ValueError('희소 구간 대체 대상이 다릅니다.')
        q = float(r['q'])
        out.update(absolute=(-q,q),directional=(float(r['left_error']),float(r['right_error'])))
    else:
        out.update(absolute=(-half,half),directional=(-half,half))
    return out
