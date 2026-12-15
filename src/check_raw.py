"""Independent check via one-counts, without bitwise XOR or whole-board concatenation."""
from collections import defaultdict
import csv
from pathlib import Path
import argparse
import numpy as np

ROOT=Path(__file__).resolve().parents[1]

def check(raw=ROOT/'raw',data=ROOT/'data'):
    buckets=defaultdict(list)
    with (raw/'crps.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            b=np.fromstring(row['data'],dtype=np.uint8,sep=',')
            buckets[row['uid'],row['address']].append(b)
    totals=defaultdict(int)
    for (uid,_),group in buckets.items():
        if len(group)!=9:
            raise ValueError('Incomplete time series')
        m=np.unpackbits(np.stack(group),axis=1).sum(axis=0,dtype=np.int64)
        totals[uid]+=int((m*(9-m)).sum())
    direct=defaultdict(int)
    with (data/'pair_counts.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            direct[row['board']]+=int(row['different_bits'])
    expected=[totals[u] for u in sorted(totals)]
    if len(direct)!=84 or [direct[u] for u in sorted(direct)]!=expected:
        raise ArithmeticError('Per-board totals do not match')
    print('All 84 board totals match, aggregate mismatches =',sum(expected))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raw',type=Path,default=ROOT/'raw')
    p.add_argument('--data',type=Path,default=ROOT/'data')
    opt=p.parse_args()
    check(opt.raw,opt.data)
