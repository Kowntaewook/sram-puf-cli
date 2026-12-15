"""Finite-panel, design-based estimation. Values are in percentage points."""
from itertools import combinations
from math import comb
import numpy as np

BUDGET = 144
REPEATS = (9,8,6,4,3,2)
PLANS = ('shared','independent','balanced')

def make_blocks(k):
    """One row = dates (0-8) allocated to one board. Each pair has equal weight."""
    days = range(9)
    if k == 2:
        blocks = list(combinations(days, 2))*2
    elif k in (3, 6):
        # 12 lines in the affine plane over F_3 and their complements.
        lines = [tuple(3*x+(m*x+b)%3 for x in range(3))
                 for m in range(3) for b in range(3)]
        lines += [tuple(3*x+y for y in range(3)) for x in range(3)]
        blocks = lines*4 if k == 3 else [tuple(sorted(set(days)-set(a))) for a in lines]*2
    elif k == 4:
        bases = [(0,1,2,3),(0,1,3,6),(0,1,4,5),(0,2,4,6)]
        blocks = [tuple(sorted((d+s)%9 for d in t)) for s in days for t in bases]
    elif k in (8,9):
        blocks = list(combinations(days,k)) * (2 if k == 8 else 16)
    else:
        raise ValueError('not a supported 144-read block size')
    counts = np.zeros((9,9),int)
    for a in blocks:
        for i,j in combinations(a,2):
            counts[i,j] += 1
    if not (len(blocks)*k == 144 and np.ptp(counts[np.triu_indices(9,1)]) == 0):
        raise ArithmeticError('incomplete pair coverage')
    return np.array(blocks)

def all_scores(panel, k):
    """panel[b,t,u] is the % of mismatches for readout pair t,u of board b."""
    if panel.ndim!=3 or panel.shape[1]!=panel.shape[2] or not 2<=k<=panel.shape[1]:
        raise ValueError('invalid panel or number of dates')
    t=panel.shape[1]
    groups=np.array(list(combinations(range(t),k)))
    a,b=np.triu_indices(k,1)
    scores=panel[:,groups[:,a],groups[:,b]].mean(axis=2)
    return groups,scores

def exact_variances(scores,n,replacement=False):
    """Unbiased mean under 3 designs. Balanced assumes pair balance + random date permutation.

    These are design variances for the observed finite panel. 'replacement'
    independently samples board profiles from the empirical distribution.
    """
    N=len(scores)
    if N<2 or not 1<=n<=N:
        raise ValueError('invalid number of boards')
    mean=scores.mean()
    board=scores.mean(axis=1,keepdims=True)-mean
    when=scores.mean(axis=0,keepdims=True)-mean
    resid=scores-mean-board-when
    vb,vt,vi=[float(np.mean(x*x)) for x in (board,when,resid)]
    f=1/n if replacement else (N-n)/(n*(N-1))
    g=1/n if replacement else N/(n*(N-1))
    return {'shared':(f*vb,vt,f*vi),
            'independent':(f*vb,vt/n,vi/n),
            'balanced':(f*vb,0.,g*vi)}

def simulate(scores, groups, n, design, reps, seed=20261216):
    """Draw uniform board permutations and date sets, in bounded-memory batches."""
    rng=np.random.default_rng(seed)
    N,J=scores.shape
    k=groups.shape[1]
    t=int(groups.max())+1
    if design=='balanced':
        blocks=make_blocks(k)
        if n!=len(blocks) or t!=9:
            raise ValueError('balanced schedules require 9 dates and 144 readings')
        mask_to_index = np.full(1<<t, -1, int)
        mask_to_index[(1<<groups).sum(axis=1)] = np.arange(J)
    seq=[]
    for start in range(0,reps,1024):
        b=min(reps-start,1024)
        boards=rng.random((b,N)).argsort(axis=1)[:,:n]
        if design=='shared':
            dates=rng.integers(J,size=(b,1))
        elif design=='independent':
            dates=rng.integers(J,size=(b,n))
        elif design=='balanced':
            perm=rng.random((b,t)).argsort(axis=1)
            dates=mask_to_index[(1<<perm[:,blocks]).sum(axis=2)]
        else:
            raise ValueError(design)
        seq.append(scores[boards,dates].mean(axis=1))
    return np.concatenate(seq)

def recommended(panel, repeats, budget=144, plans=PLANS, replacement=False):
    candidates={d:{} for d in plans}
    for k in repeats:
        if budget%k or budget//k>len(panel) or k>panel.shape[1]:
            continue
        n=budget//k
        _,scores=all_scores(panel,k)
        vs=exact_variances(scores,n,replacement)
        for d in plans:
            if d=='balanced' and (panel.shape[1]!=9 or budget!=144 or k not in REPEATS):
                raise ValueError('balanced design not constructed for this panel')
            candidates[d][n]=sum(vs[d])**0.5
    return {d:(min(row,key=row.get), min(row.values())) for d,row in candidates.items()}
