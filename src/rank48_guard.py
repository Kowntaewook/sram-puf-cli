"""Post-hoc fallback for an unusual distribution of within-board variation."""
from math import fsum
from statistics import pstdev

import boot
import rank48_method as rank
from rank48_method import guard


def moderate(sd):
    """Triple-score population standard deviation in percentage points."""
    return (sd>.05)&(sd<.20)


def count(rows):
    def sd(row):
        pairs = row['pairs_pct']
        return pstdev((pairs[a]+pairs[b]+pairs[c])/3 for a,b,c in boot.TRIPLE_PAIRS)
    return sum(moderate(sd(row)) for row in rows)


def abstain(hits,n):
    return 2*hits>=n


def calculate(data,total,target,stop,source,omit='none'):
    result = rank.calculate(data,total,target,stop,source,omit)
    rows = data['prefix']
    hits = count(rows)
    fallback = abstain(hits,len(rows))
    result.update(method='protected',rank_choice=result['chosen'],fallback=fallback,moderate_boards=hits,
                  rank_training=source,rank_omitted=omit)
    if fallback:
        med,x = guard.features(rows,stop,target)
        shift = fsum(v*w for v,w in zip(x,guard.fallback(),strict=True))
        center = med+shift
        half = rank.radius(x,len(rows))
        result.update(rank.previous.prior.prior.old.old.base.base.summarize(center,center-half,center+half),
                      chosen='guard_shared',training='both_panels',omitted='none')
    return result
