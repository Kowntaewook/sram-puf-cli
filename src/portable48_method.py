"""Audit intervals with no target lookup. Rates and distances are in percentage points."""
from itertools import combinations
import math
import random
from statistics import fmean, NormalDist, variance

import budget48_method as cf
import taltech

OUT = taltech.OUT/'portable48'
Z = NormalDist().inv_cdf(.975)
SIZES = (24,36,40,46,48)
BITS = (32,40,48,56,64,96)
REPEATS = (2,3,4,6,8,12,24)
# Two-sided t critical values at df = number of within-board residuals.
T = {8:2.306004135204166,10:2.2281388519649385,16:2.1199052992210112,
     20:2.0859634472658364,24:2.0638985616280205,30:2.0422724563012373,
     40:2.0210753903062733,50:2.008559112100761,56:2.003240718847872,
     70:1.994437111771186,88:1.987289864831169,110:1.9817652820865108,
     184:1.9729405423858688,230:1.9703317732739332}


def critical(df):
    # For other panel sizes use the t quantile expansion (df >= 24).
    if df in T:
        return T[df]
    if df<24:
        raise ValueError('Increase the number of pairs per board for this frame.')
    z = Z
    return (z+(z**3+z)/(4*df)+(5*z**5+16*z**3+3*z)/(96*df**2)
            +(3*z**7+19*z**5+17*z**3-15*z)/(384*df**3))


def check_panel(total,repeats):
    if type(total)!=int or not 2<=total<=48 or type(repeats)!=int or repeats not in REPEATS:
        raise ValueError('Check the frame size (2 to 48) and pairs per board.')
    return critical(total*(repeats-1))


def schedule(total,repeats,seed):
    check_panel(total,repeats)
    rng = random.Random(seed)
    pairs = list(combinations(range(1,10),2))
    for i in range(1,total+1):
        for j in range(1,repeats+1):
            a,b = rng.choice(pairs)
            yield dict(board=i,request=j,position_a=a,position_b=b)


def summarize(center,lower,upper):
    return dict(verification_pct=center,lower_pct=lower,upper_pct=upper,width_pp=upper-lower)


def stratified(rows,total,repeats):
    q = check_panel(total,repeats)
    if not isinstance(rows,list) or len(rows)!=total:
        raise ValueError('Provide scores for the entire frame.')
    if any(not isinstance(r,list) or len(r)!=repeats or
           any(type(x) not in (int,float) or not 0<=x<=100 for x in r) for r in rows):
        raise ValueError('Supply the same number of pair scores (0 to 100) per board.')
    center = fmean(map(fmean,rows))
    half = q*math.sqrt(fmean(map(variance,rows))/(total*repeats))
    if half<=0:
        raise ValueError('Zero within-board variance. No interval.')
    return summarize(center,center-half,center+half)


def bit_plan(total,n,bits,addresses,seed,positions=9):
    if type(total)!=int or total<48 or n not in SIZES or bits not in BITS or addresses<1 or positions not in (3,9):
        raise ValueError('Check frame size, boards, bit comparisons and address count.')
    rng = random.Random(seed)
    pairs = list(combinations(range(1,positions+1),2))
    for slot in range(1,n+1):
        for request in range(1,bits+1):
            a,b = rng.choice(pairs)
            yield dict(board_slot=slot,request=request,position_a=a,position_b=b,address=rng.randrange(addresses))


def bit_interval(counts,total,n,bits):
    if (type(total)!=int or total<48 or n not in SIZES or bits not in BITS or not isinstance(counts,list)
            or len(counts)!=n or any(type(x)!=int or not 0<=x<=bits for x in counts)):
        raise ValueError('Check the per-board mismatch counts.')
    return count_interval(counts,total,n,bits)


def count_interval(counts,total,n,bits):
    """Shared moment calculation after the caller validates the sampling plan."""
    y = [100*x/bits for x in counts]
    center = fmean(y)
    d = [x-center for x in y]
    var = fmean(x*x for x in d)
    if min(counts)==max(counts) or not var:
        raise ValueError('Zero variance across boards. No interval.')
    within = fmean(x*(100-x)/(bits-1) for x in y)
    skew = fmean(x**3 for x in d)/var**1.5
    excess = fmean(x**4 for x in d)/var**2-3
    lo,hi = cf.bounds(n,total,center,var,within,skew,excess,'cf')
    return summarize(center,lo,hi)
