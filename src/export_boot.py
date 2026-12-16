"""Produce a small stdlib replay input from the two bundled NumPy archives."""
import csv
from math import comb

import numpy as np

from boot import CHIPS, COLUMNS, DATA, ROOT, SEED, WINDOWS, bias_rows, metadata, replay


def pairs(chip):
    meta = metadata(chip)
    first, second = (meta['windows'][w] for w in WINDOWS)
    if first[0] != 1 or second != [2, *first[1:]]:
        raise ValueError('Expected only the first position to change')
    with np.load(DATA / (chip.lower() + '.npz'), allow_pickle=False) as z:
        original, replaced = (list(z['windows']).index(w) for w in WINDOWS)
        counts = z['counts']
        a, b = counts[:, original], counts[:, replaced]
        np.testing.assert_array_equal(a[:, 8:], b[:, 8:])
        ref = 100 * z['all_count'].mean() / (comb(101, 2) * meta['bits'])
        np.testing.assert_allclose(ref, meta['all101_pct'], rtol=1e-12)
        for col in np.column_stack((a, b[:, :8])):
            yield [chip, *col]


def save(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    with (DATA / 'boot_pairs.csv').open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(COLUMNS)
        for chip in CHIPS:
            writer.writerows(pairs(chip))
    out = ROOT / 'results'
    save(out / 'boot_bias.csv', [r for c in CHIPS for r in bias_rows(c, True)])
    save(out / 'adaptive.csv', [r for c in CHIPS for r in
                                 replay(c, (0.2, 0.3, 0.4, 0.5), 50000, SEED)])
