"""First-record sensitivity and paired board-level stopping replays (stdlib only)."""
import csv
import json
import math
import random
from collections import Counter
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path

import cost

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'xmc'
CHIPS = ('XMC2015', 'XMC2016')
WINDOWS = ('spread', 'no_first')
CHECKS = (24, 36, 48)
BLOCK = cost.basic(3)
SEED = 20261216
TRIPLES = list(combinations(range(9), 3))
INDEX = {t: i for i, t in enumerate(TRIPLES)}
PAIRS = list(combinations(range(9), 2))
COLUMNS = (['chip'] + [f'pos{i+1}_{j+1}' for i, j in PAIRS]
           + [f'repl1_{j+1}' for j in range(1, 9)])
TRIPLE_PAIRS = [tuple(PAIRS.index(p) for p in combinations(t, 2)) for t in TRIPLES]


def metadata(chip):
    return json.loads((DATA / (chip.lower() + '.json')).read_text(encoding='utf-8'))


def bias_rows(chip, all_designs=False):
    """Translate each unbiased nine-position risk to the same 101-cycle target."""
    reference = metadata(chip)['all101_pct']
    records = {}
    with (ROOT / 'results' / 'replication_details.csv').open(newline='') as f:
        for r in csv.DictReader(f):
            if r['cohort'] != chip or r['window'] not in WINDOWS:
                continue
            n, k, design = int(r['n']), int(r['k']), r['design']
            if not all_designs and (n, k, design) != (48, 3, 'balanced'):
                continue
            if k == 9 and design != 'shared':  # Identical census of all nine positions.
                continue
            records.setdefault((n, k, design), {})[r['window']] = r
    rows = []
    for (n, k, design), data in records.items():
        row = dict(chip=chip, boards=n, k=k, design=design, reference_pct=reference)
        for window in WINDOWS:
            r = data[window]
            bias = float(r['mean_disagreement_pct']) - reference
            row[window + '_bias_pp'] = bias
            row[window + '_rmse_pp'] = math.hypot(float(r['rmse_pp']), bias)
        row['reduction_pct'] = 100 * (1 - row['no_first_rmse_pp'] / row['spread_rmse_pp'])
        rows.append(row)
    if len(rows) != (16 if all_designs else 1):
        raise ValueError('회차별 배정 결과가 누락되었습니다. src/replicate.py를 다시 실행하세요.')
    return rows


def load_scores(chip):
    """One anonymous row per board. Only eight of 36 pair counts change."""
    meta = metadata(chip)
    scores = {w: [] for w in WINDOWS}
    factor = 100 / (3 * meta['bits'])
    with (DATA / 'boot_pairs.csv').open(newline='') as f:
        reader = csv.reader(f)
        if next(reader, None) != COLUMNS:
            raise ValueError('boot_pairs.csv의 열 구성이 다릅니다.')
        for name, *values in reader:
            if name != chip:
                continue
            counts = list(map(int, values))
            if len(counts) != 44 or min(counts) < 0 or max(counts) > meta['bits']:
                raise ValueError('부팅 회차별 불일치 수를 확인하세요.')
            for w, pairs in zip(WINDOWS, (counts[:36], counts[36:] + counts[8:36])):
                scores[w].append([(pairs[a] + pairs[b] + pairs[c]) * factor
                                  for a, b, c in TRIPLE_PAIRS])
    if len(scores['spread']) != meta['boards']:
        raise ValueError('boot_pairs.csv의 보드 수가 일치하지 않습니다.')
    return scores


def draw(rng, size):
    """A single permutation of positions, shared by all blocks and both windows."""
    boards = rng.sample(range(size), CHECKS[-1])
    perm = rng.sample(range(9), 9)
    block = [INDEX[tuple(sorted(perm[i] for i in t))] for t in BLOCK]
    return boards, block * (CHECKS[-1] // len(block))


def checkpoints(values):
    """Yield mean and a working standard error using only the observed prefix."""
    mean = m2 = 0.0
    for n, value in enumerate(values, 1):
        delta = value - mean
        mean += delta / n
        m2 += delta * (value - mean)
        if n in CHECKS:
            yield n, mean, math.sqrt(m2 / (n * (n - 1)))
        if n == CHECKS[-1]:
            return


def stop(points, target, prior):
    """No scoring reference is available to the rule. The last look may fail."""
    for n, mean, se in points:
        passed = math.hypot(se, prior) <= target
        if passed or n == CHECKS[-1]:
            return n, mean, passed
    raise ValueError('종료 판단에 필요한 보드가 부족합니다.')


@dataclass
class Summary:
    counts: Counter = field(default_factory=Counter)
    unmet: int = 0
    exceeded: int = 0
    error: float = 0.0
    squared: float = 0.0

    def add(self, n, estimate, passed, reference, target):
        e = estimate - reference
        self.counts[n] += 1
        self.unmet += passed is False
        self.exceeded += abs(e) > target
        self.error += e
        self.squared += e * e
        return e * e

    def report(self, prices, fixed):
        trials = self.counts.total()
        bias = self.error / trials
        mse = self.squared / trials
        boards = sum(n * count for n, count in self.counts.items()) / trials
        krw = sum(prices[n] * count for n, count in self.counts.items()) / trials
        return dict(mean_boards=boards, mean_reads=3 * boards,
                    mean_physical_cycles=101 * boards, mean_cost_krw=krw,
                    boards_saved_pct=100 * (1 - boards / CHECKS[-1]),
                    n24=self.counts[24], n36=self.counts[36], n48=self.counts[48],
                    early_stop_pct=None if fixed else 100 * (1 - self.counts[48] / trials),
                    cap_unmet_pct=None if fixed else 100 * self.unmet / trials,
                    bias_pp=bias, sd_pp=math.sqrt(max(0, mse - bias * bias)),
                    rmse_pp=math.sqrt(mse), abs_exceed_pct=100 * self.exceeded / trials)


@dataclass
class PairedLoss:
    """Monte Carlo uncertainty for a within-permutation difference of squared errors."""
    total: float = 0.0
    total_sq: float = 0.0

    def add(self, diff):
        self.total += diff
        self.total_sq += diff * diff

    def stats(self, trials):
        mean = self.total / trials
        if trials == 1:
            return mean, None
        return mean, math.sqrt(max(0, self.total_sq / trials - mean * mean) / (trials - 1))


def replay(chip, targets, trials, seed):
    """Pair fixed and adaptive policies on identical permutations across thresholds."""
    if trials <= 0 or any(not math.isfinite(t) or t <= 0 for t in targets):
        raise ValueError('반복 수와 목표 RMSE는 유한한 양수로 지정하세요.')
    other = CHIPS[1 - CHIPS.index(chip)]
    prior = bias_rows(other)[0]
    scores = load_scores(chip)
    reference = metadata(chip)['all101_pct']
    cfg = cost.assumptions()
    cost.validate(cfg)
    prices = {n: cost.price(dict(chip=chip, boards=n, reads=3*n, k=3, design='balanced'),
                            cfg)['cost_krw'] for n in CHECKS}
    totals = {(t, w, policy): Summary() for t in targets for w in WINDOWS
              for policy in ('fixed24', 'fixed36', 'fixed48', 'se_only', 'adaptive')}
    paired = {(t, w, baseline): PairedLoss() for t in targets for w in WINDOWS
              for baseline in ('fixed48', 'se_only')}
    rng = random.Random(seed)
    for _ in range(trials):
        boards, triples = draw(rng, len(scores['spread']))
        for w, panel in scores.items():
            # The fixed comparators require the full path. stop() only reads through its exit.
            points = list(checkpoints(panel[b][j] for b, j in zip(boards, triples)))
            for t in targets:
                losses = {}
                for n, mean, _se in points:
                    key = f'fixed{n}'
                    losses[key] = totals[t, w, key].add(n, mean, None, reference, t)
                for policy, offset in [('se_only', 0.0), ('adaptive', prior[w + '_bias_pp'])]:
                    decision = stop(points, t, offset)
                    losses[policy] = totals[t, w, policy].add(*decision, reference, t)
                for baseline in ('fixed48', 'se_only'):
                    paired[t, w, baseline].add(losses['adaptive'] - losses[baseline])
    rows = []
    for (target, window, policy), summary in totals.items():
        calibrated = policy == 'adaptive'
        out = summary.report(prices, policy.startswith('fixed'))
        for base in ('fixed48', 'se_only'):
            delta, mcse = paired[target, window, base].stats(trials) if calibrated else (None, None)
            out[f'delta_mse_vs_{base}_pp2'] = delta
            out[f'mcse_vs_{base}_pp2'] = mcse
        rows.append(dict(chip=chip, window=window, policy=policy, target_rmse_pp=target,
                         trials=trials, seed=seed, reference_pct=reference,
                         prior_chip=other if calibrated else None,
                         prior_bias_pp=prior[window + '_bias_pp'] if calibrated else None,
                         **out, rmse_within_target=out['rmse_pp'] <= target))
    return rows
