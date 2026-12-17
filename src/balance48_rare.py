"""Rejection sample all six consecutive-window 0.5 pp / 48 stops."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import balance48_study as study

TAIL = dict(fresh=20281131, confirm=20281141)
COUNT = 90000
RECORD = np.dtype([('window', 'u1'), ('attempt', '<u4'), ('perm', 'u1', 9), ('ids', 'u1', 48)])


def build(tmp):
    exe = str(Path(tmp)/'filter')
    src = study.boot.ROOT/'src/balance48_filter.cpp'
    subprocess.run(['c++', '-std=c++17', '-O3', str(src), '-o', exe], check=True)
    return exe


def payload(p):
    meta = study.boot.metadata(p)
    with np.load(study.boot.DATA/(p.lower()+'.npz')) as data:
        names = data['windows'].tolist()
        counts = data['counts'][:, [names.index(w) for w in study.WINDOWS]]
    grid = counts[:, :, study.boot.TRIPLE_PAIRS].sum(3).transpose(0, 2, 1)
    values = [meta['boards'], meta['bits'], *np.ravel(study.boot.BLOCK), *grid.ravel()]
    return ' '.join(map(str, values)).encode()


def replay(exe, p, sample, count=COUNT):
    seed = TAIL[sample]*10+study.PANELS.index(p)
    # Guard-band candidates are rechecked by the same stopping code as ordinary draws.
    result = subprocess.run([exe, str(seed), str(count+32)], input=payload(p),
                            stdout=subprocess.PIPE, check=True)
    records = np.frombuffer(result.stdout, dtype=RECORD)
    rows, totals = [], []
    lookup = np.full(512, -1, dtype=int)
    lookup[study.budget.TRIPLE_MASK] = np.arange(84)
    for j, block in enumerate(study.WINDOWS):
        batch = records[records['window'] == j]
        boards, perms = batch['ids'], batch['perm']
        if (len(batch) != count+32 or np.any(np.diff(np.sort(boards, axis=1), axis=1) == 0)
                or np.any(np.sort(perms, axis=1) != np.arange(9))):
            raise ValueError('Invalid assignment from rejection sampler.')
        masks = study.budget.BITS[perms[:, study.boot.BLOCK]].sum(2)
        frame, stops = study.study.disjoint(p, block, boards, np.tile(lookup[masks], (1, 4)))
        selected = np.flatnonzero(stops[.5] == 48)[:count]
        if len(selected) != count:
            raise ValueError('Not enough conditional draws after resolving threshold ties.')
        bank = study.intervals(frame, boards[selected], seed, .5, stops[.5][selected])
        label = p+'_'+block
        rows.extend(study.scores(bank, label, sample, .5, 48, np.ones(count, bool)))
        totals.append(dict(panel=label, sample=sample, proposed=int(batch['attempt'][selected[-1]]),
                           rejected_in_guard=int(selected[-1]+1-count), retained=count))
    return rows, totals


def run(workers):
    study.verify()
    with TemporaryDirectory() as tmp:
        exe = build(tmp)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(replay, exe, p, s) for p in study.PANELS for s in TAIL]
            rows, proposals = [], []
            for job in jobs:
                group, totals = job.result()
                rows.extend(group)
                proposals.extend(totals)
    study.write('rare', rows+study.combine(rows))
    study.write('proposals', proposals)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    run(parser.parse_args().workers)
