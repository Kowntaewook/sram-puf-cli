"""Intervals for an observed stopped sample and diagnostics for repeated assignments."""
import math
from statistics import NormalDist

import boot
import compact_policy

NOMINAL = .95
MIN_CELL = 1000
Z = 1.96
Z_3 = NormalDist().inv_cdf(1-.05/(2*len(boot.CHECKS)))
# Student critical values for df = boards - 1, rounded to 12 decimals.
T = {24:2.068657610419,36:2.030107928250,48:2.011740513730}
CENTERS = {'raw_z':'raw','raw_t':'raw','residual_z':'residual','three_look':'residual',
           'pooled':'residual','by_stop':'residual','reduced_z':'reduced',
           'reduced_stop':'reduced','holdout_z':'holdout','transfer':'holdout'}
PLAN_METHODS = ('plan_z','plan_cal')
TRAIN = {g: '+'.join(v for v in compact_policy.GROUPS if v!=g) for g in compact_policy.GROUPS}


def rank95(errors):
    """One-based order ceil(.95*(m+1)). No interpolation into unseen tails."""
    m = len(errors)
    k = (95*(m+1)+99)//100
    if k>m or m==0:
        raise ValueError('95% 순위에 필요한 보정 표본 수가 부족합니다.')
    return sorted(errors)[k-1]


def local(table,point,target,stop):
    """Return a half-width and the actual calibration stratum used."""
    if stop and table[point,target,stop]['trials']>=MIN_CELL:
        return table[point,target,stop]['q'],str(stop)
    return table[point,target,0]['q'],'fallback' if stop else 'pooled'


def radius(method,n,se,target,table):
    """Pure stopped-data rule. No population truth or future scores."""
    if method in ('raw_z','residual_z','holdout_z','reduced_z','plan_z'):
        return Z*se,'normal'
    if method=='raw_t':
        return T[n]*se,'student'
    if method=='three_look':
        return Z_3*se,'three_look'
    if method=='transfer':
        return table['transfer',target,0]['q']*max(se,1e-12),'other_families'
    if method=='plan_cal':
        return local(table,'plan',target,0)
    if method in ('pooled','by_stop','reduced_stop'):
        return local(table,CENTERS[method],target,0 if method=='pooled' else n)
    raise ValueError('구간 방식을 확인해 주세요.')


def wilson(hits,n,z=NormalDist().inv_cdf(.975)):
    if not 0<=hits<=n or not n:
        raise ValueError('포함 건수와 총 시행 수를 확인해 주세요.')
    p = hits/n
    denom = 1+z*z/n
    mid = (p+z*z/(2*n))/denom
    half = z*math.sqrt((p*(1-p)+z*z/(4*n))/n)/denom
    return (0. if not hits else 100*(mid-half),100. if hits==n else 100*(mid+half))


def coverage(hits,n):
    lo,hi = wilson(hits,n)
    pct = 100*hits/n
    return dict(coverage_pct=pct,gap_pp=pct-95,mcse_pp=math.sqrt(pct*(100-pct)/n),
                low_pct=lo,high_pct=hi,near=int(lo>=94.5 and hi<=95.5),
                status='below' if hi<95 else 'above' if lo>95 else 'compatible')
