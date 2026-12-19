"""Explain misses in the upper20 cell using the exact two saved follow-up streams."""

import argparse
from pathlib import Path

import numpy as np

from shift48_mixture import ablation, matched, write
from shift48_report import read
from strata48_replay import LABELS, conditional, prev


def audit(path):
    prev.verify()
    _, first, later = prev.authentimem(path)
    frames = [prev.prepare(y)[:2] for y in (first, later)]
    (f, x), _ = list(matched(frames, np.zeros(len(first), int), 'upper20'))[1]
    t, k = 0.2, 36

    def cell(r):
        return (r['panel'], r['change'], r['target'], r['stop']) == (LABELS[1], 'upper20', t, k)

    saved = {(r['method'], r['sample']): r for r in read('followup') if cell(r)}
    for row in filter(cell, read('followup_proposals')):
        b, c, proposed = conditional(x, t, k, row['seed'], row['accepted'])
        if proposed != row['proposals']:
            raise ValueError('Proposal stream changed.')
        y = f[b[:, :36]]
        pred = {m: (pt, h) for m, pt, _, h in ablation(y, x[b[:, :k], c[:, :k]], len(f), t, k)}
        for m in ('mix', 'tilt'):
            point, h = pred[m]
            raw, _ = pred[m + '_free']
            hit = abs(point - f.mean()) <= h
            raw_hit = abs(raw - f.mean()) <= h
            if hit.sum() != saved[m, row['sample']]['hits']:
                raise ValueError('Saved coverage changed.')
            yield {
                'sample': row['sample'],
                'method': m,
                'seed': row['seed'],
                'trials': len(hit),
                'hits': int(hit.sum()),
                'unrestricted_hits': int(raw_hit.sum()),
                'misses_due_to_max': int(((~hit) & raw_hit & (point < raw)).sum()),
                'lost_after_removal': int((hit & (~raw_hit)).sum()),
            }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    write('clipping', list(audit(parser.parse_args().data)))
