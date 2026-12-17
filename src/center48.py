"""Inspect consecutive XMC audits or calculate the weighted interval from a fixed plan."""
import argparse
import json
from pathlib import Path
from random import Random
import sys

import center48_method as rule
from center48_report import display, read
import relative
import transfer48

VIEWS = ('summary', 'diagnosis', 'xmc', 'ordinary', 'rare', 'proposals', 'budget', 'extra')


def plan(total, target, seed):
    n = rule.old.base.prefix(total, target)
    ids, cols = rule.boot.draw(Random(f'triple-{seed}'), total)
    return [dict(slot=i+1, board=int(board)+1, triple=[j+1 for j in rule.boot.TRIPLES[col]],
                 reserved_records=9 if i < n else 0, records_if_reached=9 if i < n else 3,
                 draws=rule.BITS if i < n else 0)
            for i, (board, col) in enumerate(zip(ids, cols))]


def validate_design(rows):
    # The first three parallel lines intersect the last three in singleton positions.
    block = rule.boot.BLOCK
    actual = [set(row['triple']) for row in rows]
    mapping = {}
    for i in range(9):
        common = set.intersection(*(actual[j] for j, t in enumerate(block) if i in t))
        if len(common) != 1:
            raise ValueError('Supply the originally assigned balanced triples.')
        mapping[i] = common.pop()
    if len(set(mapping.values())) != 9 or any(
            a != {mapping[i] for i in block[j % 12]} for j, a in enumerate(actual)):
        raise ValueError('Use one common position permutation in all 12-board blocks.')


def calculate(data, total, target, stop):
    if not isinstance(data, dict) or set(data) != {'prefix', 'continuation_pct'}:
        raise ValueError('Supply prefix and continuation_pct in one JSON object.')
    rows, tail = data['prefix'], data['continuation_pct']
    out = rule.interval(rows, total, target, stop)
    validate_design(rows)
    n = len(rows)
    if (not isinstance(tail, list) or len(tail) != max(0, stop-n)
            or not all(rule.old.base.rate(x) and x <= 200/3+1e-12 for x in tail)):
        raise ValueError('Supply one observed triple score for each reached slot after the prefix.')
    scores = []
    for row in rows:
        col = rule.boot.INDEX[tuple(sorted(i-1 for i in row['triple']))]
        scores.append(sum(row['pairs_pct'][j] for j in rule.boot.TRIPLE_PAIRS[col])/3)
    try:
        actual = relative.observe(scores+tail, target).boards
    except ValueError as exc:
        raise ValueError('The observed prefix requires another stopping check.') from exc
    if actual != stop:
        raise ValueError('The recorded scores disagree with the reported stop.')
    return dict(method='weighted', stop=stop, audit_boards=n, union_boards=max(n, stop),
                records=9*n+3*len(tail), **out)


def report(a):
    view = a.view or 'summary'
    rows = read(view)
    where = dict(method=a.method, panel=a.chip, target=a.target_rmse, stop=a.stop,
                 sample=a.sample, focus=1 if a.focus else None, group=a.group)
    if 'sample' in rows[0] and not a.sample and view != 'proposals':
        where['sample'] = 'pooled'
    chosen = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in where.items()
                                     if v is not None)]
    if not chosen:
        raise ValueError('No matching rows.')
    if a.format == 'table' and view in ('xmc','ordinary','rare','extra','diagnosis'):
        fields = ('panel','target','focus','stop','source','method','trials','balanced_bias',
                  'weighted_bias','abs_gain_pp','gain_lower_pp','bias_pp','coverage_pct','low_pct',
                  'high_pct','near','width_pp','rmse_pp')
        return [{k: r[k] for k in fields if k in r} for r in chosen]
    return chosen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view', choices=VIEWS)
    mode.add_argument('--schedule', action='store_true', help='Generate the initial 48-slot plan.')
    mode.add_argument('--input', help='Read JSON from a file or - for stdin.')
    p.add_argument('--method')
    p.add_argument('--group', choices=('focus20','all','early','24','36','48','extra'))
    p.add_argument('--focus', action='store_true', help='Only the original 20 in diagnosis.')
    p.add_argument('--chip')
    p.add_argument('--sample', choices=('pooled','fresh','confirm'))
    p.add_argument('--target-rmse', type=float, choices=tuple(rule.old.base.PREFIX))
    p.add_argument('--stop', choices=('all','early','24','36','48'))
    p.add_argument('--total', type=int)
    p.add_argument('--seed', type=int)
    p.add_argument('--addresses', type=int, help='With --schedule, output the bit plan instead.')
    p.add_argument('--format', choices=('json','csv','table'), default='table')
    a = p.parse_args()
    try:
        if a.schedule or a.input is not None:
            if a.method or a.chip or a.sample or a.group or a.focus:
                raise ValueError('Only the weighted rule supports live calculation. Remove filters.')
            if a.schedule:
                if a.seed is None or a.stop is not None:
                    raise ValueError('Supply a seed before measurement and omit the stop.')
                if a.addresses is None:
                    rows = plan(a.total, a.target_rmse, a.seed)
                else:
                    rows = transfer48.prefix('nearby', a.total, a.target_rmse, 24,
                                             None, a.seed, a.addresses)
            else:
                if a.seed is not None or a.addresses is not None or a.stop not in ('24','36','48'):
                    raise ValueError('Supply the actual stop and recorded assignments, without a new seed.')
                data = json.load(sys.stdin) if a.input == '-' else json.loads(Path(a.input).read_text())
                rows = [calculate(data, a.total, a.target_rmse, int(a.stop))]
        else:
            if any(v is not None for v in (a.total, a.seed, a.addresses)):
                raise ValueError('Use --schedule or --input for live calculations.')
            rows = report(a)
        display.show(rows, a.format, None)
    except (OSError, ValueError, OverflowError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
