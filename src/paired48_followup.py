"""Separate transfer-only replay to check a partial return to the earlier center."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil, sqrt
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import paired48_method as rule
import paired48_blend as method
import paired48_study as study
from paired48_study import old, rare, budget, boot, assignments, radius, combine, write
from moment48_study import scores as paired_scores
from fold48_audit import fit, ORDINARY, RARE, rare_draws

SEEDS = dict(fresh=20300311, confirm=20300321)
TAIL = dict(fresh=20300331, confirm=20300341)
METHODS = ('fold_buffered','paired_transfer','blend_transfer')


def errors(panel,window,frame,boards,selected,variance,n,source):
    """Evaluate the nonzero terms of the two frozen source fits only."""
    base = rule.old.models()[source]['small']
    b = rule.models()[source]
    if ([i for i,w in enumerate(base) if w]!=[0,16,61,88,89]
            or [i for i,w in enumerate(b) if w]!=[0,61,67,79,86,87,91]):
        raise ValueError('Transfer basis changed.')
    ids = boards[:,:n]
    y = frame[ids]
    med = np.median(y,axis=1)
    d = y-med[:,None]
    weight = rule.prior.old.weight(y,med[:,None],variance[ids])
    residual = (weight*(selected[:,:n]-y)).mean(1)
    signal = (d.mean(1)-.09-.7*residual).clip(-.4,.4)
    features = study.prev.prev
    shapes = features.narrow.profile(panel,window)
    tails = features.scale_fit.profile(panel,window)
    third = shapes[0][ids].mean(1)
    freq = shapes[6][ids].mean(1)
    small = (tails[0]-tails[1])[ids].mean(1)
    remaining = tails[2][ids].mean(1)
    bound = d.clip(-.4,.4)
    shift0 = (base[0]+base[16]*signal+base[61]*third+base[88]*bound.mean(1)
              +base[89]*np.abs(bound).mean(1))
    short = d.clip(-.2,.2)
    shift1 = (b[0]+b[61]*third+b[67]*freq+b[79]*remaining+b[86]*short.mean(1)
              +b[87]*np.abs(short).mean(1)+b[91]*np.minimum(np.abs(d),.8).mean(1))
    e = med-frame.mean()
    return e+shift0,e+shift1,small,third


def tally(panel,window,sample,boards,cols,conditional=False,calibrate=False):
    source = panel if calibrate else next(p for p in rule.PANELS if p!=panel)
    f,x,v,stops = assignments(panel,window,boards,cols)
    if conditional and not calibrate:
        ids = np.flatnonzero(stops[.5]==48)[:rare.COUNT]
        if len(ids)!=rare.COUNT:
            raise ValueError('Insufficient conditional draws.')
        boards,x,stops = boards[ids],x[ids],{.5:stops[.5][ids]}
    cache = {}
    for t,ns in stops.items():
        if conditional and t!=.5:
            continue
        n = rule.PREFIX[t]
        if n not in cache:
            cache[n] = errors(panel,window,f,boards,x,v,n,source)
        a,b,mass,third = cache[n]
        blended = method.blend(a,b)
        add = method.allowance(mass,third)
        name = panel+'_'+window
        if not calibrate:
            bank = dict(adjusted=np.stack([a,np.full_like(a,radius(source,t))]),
                        paired_transfer=np.stack([b,rule.models()['radius'][source][str(t)]
                                                  +np.clip(mass-.21*third-.10,0,.05)]),
                        blend_transfer=np.stack([blended,method.BASE[source][t]+add]))
        groups = [(48,np.ones(len(a),bool))] if conditional else old.study.old.strata(ns)
        for k,mask in groups:
            if not conditional and k==48 and t==.5:
                continue
            if calibrate:
                value = np.quantile((np.abs(blended)-add)[mask],.96)*sqrt(n/24)
                yield dict(panel=name,target=t,stop=k,trials=int(mask.sum()),normalized96=value)
            else:
                for row in paired_scores(bank,name,sample,t,k,mask):
                    e,h = bank[row['method']][:,mask]
                    if row['method']=='adjusted':
                        row['method'] = 'fold_buffered'
                    other = bank['adjusted' if row['method']=='blend_transfer' else 'blend_transfer'][1,mask]
                    row.update(under=int((e < -h).sum()),over=int((e > h).sum()),
                               cross_hits=int((abs(e)<=other).sum()),
                               wider=int((h>bank['adjusted'][1,mask]).sum()))
                    yield row
            if window in study.EXTRA:
                break


def draw(panel,seed,size):
    if panel=='XMC2015':
        return old.study.fit.draw15(seed,size)[:2]
    return budget.draw(panel,seed,size)


def calibration():
    rows = []
    for panel in rule.PANELS:
        b,c = draw(panel,fit.prev.SEEDS['fresh']*100,ORDINARY)
        for w in fit.WINDOWS:
            rows.extend(tally(panel,w,'dev',b,c,calibrate=True))
    for panel,w,b,c in rare_draws(RARE):
        rows.extend(tally(panel,w,'dev',b,c,conditional=True,calibrate=True))
    for panel in rule.PANELS:
        q = max(r['normalized96'] for r in rows if r['panel'].startswith(panel+'_'))
        table = {t:ceil(200*q*sqrt(24/n))/200 for t,n in rule.PREFIX.items()}
        if table!=method.BASE[panel]:
            raise ValueError(f'Radius mismatch for {panel} {table}')
    write('blend_calibration',rows)


def batch(job):
    panel,sample,j = job
    boards,cols = draw(panel,SEEDS[sample]*100+j,100000)
    return [r for w in (old.WINDOWS if j<6 else study.EXTRA)
            for r in tally(panel,w,sample,boards,cols)]


def tail(exe,panel,sample):
    seed = TAIL[sample]*10+old.PANELS.index(panel)
    data = subprocess.run([exe,str(seed),str(rare.COUNT+32)],
                          input=rare.payload(panel),stdout=subprocess.PIPE,check=True)
    rows = np.frombuffer(data.stdout,dtype=rare.RECORD)
    lookup = np.full(512,-1,dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    output = []
    for j,w in enumerate(old.WINDOWS):
        part = rows[rows['window']==j]
        boards,perms = part['ids'],part['perm']
        if (len(part)!=rare.COUNT+32 or np.any(np.diff(np.sort(boards,axis=1),axis=1)==0)
                or np.any(np.sort(perms,axis=1)!=np.arange(9))):
            raise ValueError('Invalid conditional draw.')
        masks = budget.BITS[perms[:,boot.BLOCK]].sum(2)
        cols = np.tile(lookup[masks],(1,4))
        output.extend(tally(panel,w,sample,boards,cols,True))
    return output


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--calibrate',action='store_true')
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    study.verify()
    if args.calibrate:
        calibration()
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool, TemporaryDirectory() as tmp:
            exe = rare.build(tmp)
            tails = [pool.submit(tail,exe,p,s) for p in rule.PANELS for s in SEEDS]
            jobs = [(p,s,j) for p in rule.PANELS for s in SEEDS for j in range(12)]
            streams = {s:[] for s in SEEDS}
            for (_,s,j),part in zip(jobs,pool.map(batch,jobs),strict=True):
                streams[s].extend(dict(row,sample=j) for row in part)
            for job in tails:
                for row in job.result():
                    streams[row['sample']].append(row)
        data = [r for s in SEEDS for r in combine(streams[s],s)]
        write('blend',data+combine(data))
