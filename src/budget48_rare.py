"""Recover rare assignments including board IDs, without changing rejection-filter draws."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

import boot
import budget48_report as report
import budget48_study as b
import rare_study as rare
import taltech


def build(tmp,only48=False):
    src = (boot.ROOT/'src/rare_filter.cpp').read_text()
    # Replace only serialization of the accepted scores. Preserve the exact RNG stream.
    head = src.index('            cout << d')
    tail = src.index('        };',head)
    output = """
            cout << d << ' ' << n;
            for (int j=0;j<9;++j) cout << ' ' << p[j];
            for (int j=0;j<48;++j) cout << ' ' << (j<n?pool[j]:-1);
            cout << '\\n';
"""
    if only48:
        output = "            if (n!=48) return;\n"+output
    path = Path(tmp)/'paths.cpp'
    path.write_text(src[:head]+output+src[tail:])
    exe = str(Path(tmp)/'paths')
    subprocess.run(['c++','-std=c++17','-O3',str(path),'-o',exe],check=True)
    return exe


def paths(args):
    exe,seed,count = args
    data,_,_ = rare.grid()
    out = subprocess.run([exe,str(seed),str(count),str(count//4)],input=data,text=True,
                         stdout=subprocess.PIPE,check=True)
    return np.fromstring(out.stdout,dtype=np.int16,sep=' ').reshape(-1,59)


def complete(records,seed):
    """The rejection sampler never uses an unshuffled tail as a probability sample."""
    order = records[:,2:11]
    lookup = np.full(512,-1,dtype=np.int16)
    lookup[b.TRIPLE_MASK] = np.arange(84)
    cols = np.tile(lookup[b.BITS[order[:,np.array(boot.BLOCK)]].sum(axis=2)],(1,4))
    boards = records[:,11:].copy()
    rng = b.rng('STM32',seed,601)
    for n in (24,36):
        mask = records[:,1]==n
        prefix = boards[mask,:n]
        rest = np.ones((len(prefix),84),bool)
        rest[np.arange(len(prefix))[:,None],prefix] = False
        rest = np.nonzero(rest)[1].reshape(len(prefix),84-n)
        boards[mask,n:] = rng.permuted(rest,axis=1)[:,:48-n]
    if (np.any(boards<0) or np.any(boards>=84) or np.any(np.diff(np.sort(boards,axis=1),axis=1)==0)
            or np.any(cols<0)):
        raise ValueError('복원한 보드 또는 배정 순서가 올바르지 않습니다.')
    observed = b.stopping('STM32',boards,cols)
    for t,n in rare.STRATA:
        subset = (records[:,0]==round(10*t))&(records[:,1]==n)
        if not np.all(observed[t][subset]==n):
            raise ValueError('희소 경로의 종료 조건과 일치하지 않습니다.')
    return boards,cols


def process(records,seed):
    p = 'STM32'
    _,_,truth = rare.grid()
    boards,cols = complete(records,seed)
    bank,requests = report.common(p,boards,seed,truth)
    for size in (report.chosen(.2)[0],12):
        name = f'reserve_{size}'
        bank[name],requests[name] = b.reserve(p,boards,seed,size,truth)
    # Reconstruct the full verification masks for the cost subsamples of each rare stratum.
    n,k,_ = report.chosen('pooled')
    data = b.table(p,k)[2]
    ix = b.rng(p,seed,100+k).integers(len(data),size=boards.shape,dtype=np.int16)
    extra = np.zeros_like(boards)
    extra[:,:n] = data[ix[:,:n]]
    requests = {'shared':extra,**{k:v for k,v in requests.items() if k.startswith('reserve')}}
    return bank,requests,cols


def validate(workers):
    report.verify()
    old = taltech.read_csv(rare.OUT/'rare.csv')
    hist = {}
    with TemporaryDirectory() as tmp:
        exe = build(tmp)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for j,s in enumerate(b.TEST):
                seed,count = rare.RUNS[s]
                records = np.concatenate(list(pool.map(paths,[(exe,seed+i,count) for i in range(rare.STREAMS)])))
                hist[s] = records,*process(records,20270701+j)
                print(s,len(records),flush=True)
    rows,pricing = [],[]
    for s in (*b.TEST,'pooled'):
        for t,n in (*rare.STRATA,(.2,'early')):
            per = []
            for part in (b.TEST if s=='pooled' else [s]):
                records,bank,masks,cols = hist[part]
                selected = records[:,0]==round(t*10)
                selected &= records[:,1]<48 if n=='early' else records[:,1]==n
                ids = np.flatnonzero(selected)
                per.append({key:trip[:,ids] for key,trip in bank.items()})
                if s!='pooled':
                    ids = ids[:5000]
                    base = b.baseline('STM32',cols[ids],records[ids,1])
                    for name,extra in masks.items():
                        pricing.append(dict(sample=s,target=t,stop=n,method=name,
                                            **b.charge('STM32',base,extra[ids])))
            prior, = [r for r in old if r['sample']==s and r['method']=='directional'
                      and float(r['target'])==t and r['stop']==str(n)]
            for key in per[0]:
                if key=='holdout':
                    continue  # Same 40x8 design as shared when holding out STM32.
                trip = np.concatenate([part[key] for part in per],axis=1)
                if trip.shape[1]!=int(prior['trials']):
                    raise ValueError('이전 희소 표본 수와 다릅니다.')
                rows.append(dict(sample=s,panel='STM32',target=t,stop=n,method=key,
                                 **report.score(trip,slice(None)),local_pct=prior['coverage_pct'],
                                 local_width_pp=prior['width_pp']))
    b.write('rare',rows)
    b.write('rare_cost',pricing)


if __name__=='__main__':
    validate(int(sys.argv[1]) if len(sys.argv)>1 else 6)
