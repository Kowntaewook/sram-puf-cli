"""Independent hardware check. Retain only aggregate scores, never individual readouts."""
import argparse
from collections import defaultdict
import hashlib
from math import fsum, sqrt
from pathlib import Path

import numpy as np

import guard48_study as profiles
import residual48_method as rule
import relative
import taltech
from residual48_study import verify, write, lower, boot, budget, decisions, PREFIX, PANELS

AUTH_HASH = '6614454213231077b5e1a987b7510750b011c5867a5433e7500bce682024e47b'
SEEDS = dict(fresh=20300911,confirm=20300921)
SIZE = 100000


def differences(a):
    """Hamming distances of all 36 pairs, with a bit-frequency cross-check."""
    if a.shape!=(9,262144) or a.dtype.kind!='u' or a.dtype.itemsize!=2:
        raise ValueError('Expected nine 4 Mbit measurements.')
    raw = np.ascontiguousarray(a).view(np.uint8)
    packed = [int.from_bytes(row.tobytes(),'little') for row in raw]
    pairs = np.array([(packed[i]^packed[j]).bit_count() for i,j in boot.PAIRS])
    count = np.unpackbits(raw,axis=1).sum(0,dtype=np.uint8)
    if int((count*(9-count)).sum())!=pairs.sum():
        raise ValueError('Disagreement cross-check failed.')
    return 100.*pairs/(2**22)


def taltech_pairs():
    path = taltech.DATA/'pairs.csv'
    taltech.check_hash(path,'15d9d6e91de3a702f027e66506633c72478bd038ff7bcac4d448c63b9280255f')
    rows = [r for r in taltech.read_csv(path) if r['macro']=='SRAM_1024x32_m16']
    if sorted(int(r['chip']) for r in rows)!=list(range(1,51)):
        raise ValueError('Expected the 50 published P6 chips.')
    return np.array([[int(r[f'c{i+2}_{j+2}']) for i,j in boot.PAIRS] for r in rows])*100./32768


def prepare(pairs):
    if pairs.ndim!=2 or pairs.shape[1]!=36 or not np.isfinite(pairs).all():
        raise ValueError('Invalid pair table.')
    triples = pairs[:,boot.TRIPLE_PAIRS].mean(2)
    f,v = pairs.mean(1),triples.var(1)
    np.testing.assert_allclose(triples.mean(1),f,atol=1e-12,rtol=0.)
    def features(y,t,r):
        return (*profiles.moment.rule.profile(y,t),*profiles.stable.rule.profile(r,t),
                *profiles.narrow.rule.profile(r,t),*profiles.bridge.rule.profile(r),
                *profiles.scale.profile(r))
    per_board = np.asarray([features(*args) for args in zip(f,triples,pairs,strict=True)])
    return f,triples,v,per_board


def draw(total,seed,count):
    if total<48:
        raise ValueError('Need 48 distinct chips.')
    def perm(k,i):
        rng = np.random.default_rng([seed,i])
        return rng.permuted(np.broadcast_to(np.arange(k,dtype=np.int16),(count,k)),axis=1)
    ids = perm(total,0)[:,:48].copy()
    order = perm(9,1)
    lookup = np.full(512,-1,dtype=np.int16)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    cols = lookup[budget.BITS[order[:,np.asarray(boot.BLOCK)]].sum(2)]
    return ids,np.tile(cols,(1,4))


def stops(selected,t):
    ns = np.full(len(selected),48)
    for k in (36,24):
        se = selected[:,:k].std(1,ddof=1)/sqrt(k)
        ns[se<=t] = k
        for i in np.flatnonzero(abs(se-t)<1e-11):
            ns[i] = relative.observe(selected[i].tolist(),t).boards
    return ns


def design(f,v,per_board,ids,observed,t,ns):
    """Only gather observations from the reserved prefix, in the original feature order."""
    n = PREFIX[t]
    ids = ids[:,:n]
    y,var = f[ids],v[ids]
    med = np.median(y,axis=1)
    d = y-med[:,None]
    z = observed[:,:n]-y
    residual = (profiles.rule.prior.old.weight(y,med[:,None],var)*z).mean(1)
    start = profiles.fit.terms(ns,t,*profiles.moment.components(y,med,z,var,residual))
    x = np.empty((len(ns),96))
    x[:,:22] = np.stack(np.broadcast_arrays(*start),axis=1)
    # Per-board features comprise 10 moment, 19 stable and 23 distribution terms.
    q = per_board
    def average(columns,weight=None):
        vals = q[:,columns][ids]
        return vals.mean(1) if weight is None else (vals*weight[:,:,None]).mean(1)
    x[:,22:32] = average(slice(10))
    x[:,32:37] = average(slice(5),d)
    x[:,37:42] = average(slice(5),z)
    x[:,42:48] = average(slice(10,16))
    x[:,48:61] = average(slice(16,29),d)
    x[:,61:84] = average(slice(29,None))
    x[:,84:] = np.stack(list(profiles.fit.bounded(d)),axis=1)
    return med,x,y


def predict(panel,ids,cols,t):
    f,triples,v,per_board = panel
    observed = triples[ids,cols]
    ns = stops(observed,t)
    n = PREFIX[t]
    med,x,y = design(f,v,per_board,ids,observed,t,ns)
    enabled = rule.baseline.abstain(rule.baseline.moderate(np.sqrt(v[ids[:,:n]])).sum(1),n)
    shared = med+x@np.asarray(rule.guard.fallback())
    half = rule.baseline.rank.radius(x.T,n)
    delta = rule.correction(x.T,half)
    centers = {}
    for s in PANELS:
        _,l,r,picks,_ = next(decisions(x,t,s,['none'],False))
        rank = med+np.where(picks[1],l,r)
        centers[s,'rank'] = rank,half
        centers[s,'protected'] = np.where(enabled,shared,rank),half
        centers[s,'residual'] = np.where(enabled,shared,rank+delta),half
    centers['both','guard_shared'] = shared,half
    centers['none','mean_same_width'] = y.mean(1),half
    centers['none','external_mean'] = y.mean(1),rule.external_radius(y.std(1,ddof=1),n,len(f))
    return centers,enabled,ns


def replay(label,pairs,stop_rows=None):
    panel = prepare(pairs)
    blocks = defaultdict(list)
    strata = defaultdict(list)
    for stream,seed in SEEDS.items():
        for j in range(10):
            ids,cols = draw(len(pairs),seed*100+j,SIZE//10)
            for t,n in PREFIX.items():
                predictions,gate,ns = predict(panel,ids,cols,t)
                # The reference is used for scoring only.
                truth = panel[0].mean()
                used = np.maximum(ns,n)
                for (source,method),(center,h) in predictions.items():
                    e = center-truth
                    valid = (h>0)&np.isfinite(h)&np.isfinite(e)
                    hits = valid&(abs(e)<=h)
                    if stop_rows is not None and (source,method) in (
                            ('XMC2015','protected'),('none','external_mean')):
                        for k in (24,36,48):
                            mask = ns==k
                            strata[source,method,t,k].append((mask.sum(),hits[mask].sum(),
                                (~valid[mask]).sum(),e[mask].sum(),(e[mask]**2).sum(),2*h[mask].sum()))
                    values = (len(ns),used.sum(),(9*n+3*(used-n)).sum(),(ns==24).sum(),
                              (ns==36).sum(),(ns==48).sum(),gate.sum(),hits.sum(),
                              (~valid).sum(),e.sum(),(e*e).sum(),(2*h).sum(),
                              e[gate].sum(),(e[gate]**2).sum(),hits[gate].sum())
                    for s in (stream,'pooled'):
                        blocks[s,source,method,t].append((used.max(),*values))
    for (sample,source,method,t),parts in blocks.items():
        (n,boards,records,n24,n36,n48,gate,hits,invalid,bias,mse,width,ge,gm,gh) = [
            fsum(col) for col in zip(*(r[1:] for r in parts),strict=True)]
        if n!=SIZE*(2 if sample=='pooled' else 1) or n24+n36+n48!=n:
            raise ValueError('Incomplete stream.')
        yield dict(panel=label,sample=sample,training=source,method=method,target=t,stop='all',
                   total=len(pairs),trials=int(n),peak=int(max(r[0] for r in parts)),boards=boards/n,
                   records=records/n,stopped24=int(n24),stopped36=int(n36),stopped48=int(n48),
                   gate_count=int(gate),gate_pct=100*gate/n,reference_pct=float(truth),bias_pp=bias/n,
                   rmse_pp=sqrt(mse/n),width_pp=width/n,hits=int(hits),invalid=int(invalid),
                   coverage_pct=100*hits/n,simultaneous_low_pct=lower(hits,n,4),
                   gate_bias_pp=ge/gate if gate else 'NA',gate_rmse_pp=sqrt(gm/gate) if gate else 'NA',
                   gate_coverage_pct=100*gh/gate if gate else 'NA')

    # Descriptive follow-up only. Preserve empty and tiny strata, with no reweighting.
    for (source,method,t,k),parts in strata.items():
        n,hits,invalid,bias,mse,width = [fsum(col) for col in zip(*parts,strict=True)]
        stop_rows.append(dict(panel=label,sample='pooled',training=source,method=method,target=t,
                              stop=k,trials=int(n),hits=int(hits),invalid=int(invalid),
                              coverage_pct=100*hits/n if n else 'NA',bias_pp=bias/n if n else 'NA',
                              rmse_pp=sqrt(mse/n) if n else 'NA',width_pp=width/n if n else 'NA'))


def authentimem(path):
    """Read the common RTNV condition once per device. MATLAB axes are reversed in HDF5."""
    import h5py
    with path.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=AUTH_HASH:
            raise ValueError('SourceForge SHA-256 mismatch.')
    audit,first,later = [],[],[]
    with h5py.File(path,'r') as file:
        seen = set()
        for maker,parts in file['sram'].items():
            for part,chips in parts.items():
                count = 0
                for record in chips.values():
                    if 'RTNV' not in record:
                        continue
                    raw = record['RTNV']
                    if raw.shape!=(20,262144) or raw.id in seen:
                        raise ValueError('Duplicate device object or incomplete measurement matrix.')
                    seen.add(raw.id)
                    a = raw[1:19,:]
                    first.append(differences(a[:9]))
                    later.append(differences(a[9:]))
                    count += 1
                if count!=15:
                    raise ValueError('Incomplete nominal part group.')
                audit.append(dict(maker=maker,part=part,condition='RTNV',devices=count,
                                  columns=20,words=262144,bits=4194304,sha256=AUTH_HASH))
    if len(first)!=345 or len(audit)!=23:
        raise ValueError('Expected 23 parts and 345 nominal devices.')
    return audit,np.stack(first),np.stack(later)


def run(path):
    verify()
    audit,first,later = authentimem(path)
    write('audit',audit)
    by_stop = []
    rows = list(replay('AuthentiMem_02_10',first,by_stop))
    rows.extend(replay('AuthentiMem_11_19',later,by_stop))
    write('stops',by_stop)
    write('external',rows)
    write('stress',list(replay('TalTech_P6',taltech_pairs())))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,required=True,help='Local AuthentiMem data.mat file.')
    run(parser.parse_args().data)
