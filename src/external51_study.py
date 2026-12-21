"""Replay frozen sampling rules on finite frames. No estimation from future draws."""

from functools import lru_cache
from itertools import combinations

import numpy as np

import block48
import boot
import budget48_method as fixed
import budget48_study as budget
import external51_source as source
import lean48_design as des
import m3_48_study as m3
import portable48_method as small
import portable48_rules as rules
import quota48

ORDINARY = 20000
CONDITIONAL = 6000
MINIMUM = 3000
CEILING = 300000
SEEDS = (66007001, 67007001)
DECISIONS = (24, 36, 48)
TARGETS = tuple(quota48.PREFIX)
WINDOWS = (
    tuple(range(1, 10)),
    tuple(range(10, 19)),
    tuple(range(9)),
    tuple(range(11, 20)),
    *(tuple(a + k for k in range(10) if k != b) for a, b in des.windows.prior.EXTRA),
    *des.windows.EXTRA,
    *des.ADDED,
)
MASKS = np.array([(1 << a) | (1 << b) for a, b in boot.PAIRS], dtype=np.int16)
PILOTS = np.array(list(combinations(range(51), 3)), dtype=np.int16)
LABELS = np.repeat(np.arange(4), source.SIZES)
SUBSETS = {"five": (24, 5, "t"), "six": (24, 6, "t"), "fixed46": (46, 7, "cf")}


def matrix(data):
    """Cross-check the sum over pairs against per-bit ones times zeros."""
    words = [int.from_bytes(row, "little") for row in data]
    distances = np.zeros((20, 20), dtype=np.int64)
    for i, j in combinations(range(20), 2):
        distances[i, j] = (words[i] ^ words[j]).bit_count()
    pairs = np.array([[distances[w[i], w[j]] for i, j in boot.PAIRS] for w in WINDOWS])
    bits = np.unpackbits(np.frombuffer(b"".join(data), dtype=np.uint8).reshape(20, -1), axis=1)
    for w, tot in zip(WINDOWS, pairs.sum(1), strict=True):
        counts = bits[list(w)].sum(0, dtype=np.uint8)
        if int((counts * (9 - counts)).sum()) != tot:
            raise ValueError("Reference mismatch")
    return 100 * pairs / (8 * len(data[0]))


def build():
    audit, values = zip(*((r, matrix(data)) for r, data in source.records()))
    panel = np.stack(values, axis=1)
    if panel.shape != (24, 51, 36) or len(set(WINDOWS)) != 24:
        raise ValueError("Inconsistent frame")
    return audit, panel


def phase(i):
    return "raw" if i < 20 else ("held" if i < 22 else "extra")


def metrics(result, truth, family):
    center, lo, hi = result
    error = center - truth
    valid = (hi > lo) & np.isfinite(lo) & np.isfinite(hi)
    hits = int(np.sum(valid & (lo <= truth) & (truth <= hi)))
    trials = len(error)
    coverage = 100 * hits / trials
    return {
        "trials": trials,
        "hits": hits,
        "invalid": int((~valid).sum()),
        "coverage_pct": coverage,
        "low_pct": m3.lower(hits, trials, family),
        "bias_pp": error.mean(),
        "abs_bias_pp": abs(error.mean()),
        "rmse_pp": np.sqrt(np.mean(error**2)),
        "width_pp": (hi - lo)[valid].mean() if valid.any() else "",
        "excess_pp": max(0.0, coverage - 95),
        "deficit_pp": max(0.0, 95 - coverage),
    }


class Replay:
    def __init__(self, i, repeat):
        self.tag = {"phase": phase(i), "scenario": des.NAMES[i], "repeat": repeat}
        self.nwin = 20 if i < 20 else 2
        self.seed = SEEDS[repeat] + 10000 * i
        self.cells = []
        self.cost = []

    def rng(self, *suffix):
        return np.random.default_rng([self.seed, 51, *suffix])

    def score(
        self,
        source,
        method,
        truth,
        result,
        *,
        group="natural",
        target="",
        stop="",
        ordinary=ORDINARY,
        proposals=0,
        status="ordinary",
        eligible="",
        attempted=0,
    ):
        family = 1 if source != "mix" else 4 if group == "natural" else 12
        if group == "paid":
            family = 8 if method == "fixed46" else 12 if method in SUBSETS else 11
        row = dict(
            **self.tag,
            source=source,
            method=method,
            group=group,
            target=target,
            stop=stop,
            truth_pct=truth,
            ordinary=ordinary,
            proposals=proposals,
            accepted=attempted,
            pilot_triples=eligible,
            status=status,
            supported=int(result is not None),
            family=family * self.nwin,
        )
        if result is None:
            stats = dict.fromkeys(
                (
                    "trials",
                    "hits",
                    "invalid",
                    "coverage_pct",
                    "low_pct",
                    "bias_pp",
                    "abs_bias_pp",
                    "rmse_pp",
                    "width_pp",
                    "excess_pp",
                    "deficit_pp",
                ),
                "",
            )
        else:
            stats = metrics(result, truth, row["family"])
        self.cells.append(dict(**row, **stats))

    def bill(self, source, method, target, stops, paid, records):
        if paid.max() > 48 or len(paid) != ORDINARY or (paid < stops).any() or (records > paid * 9).any():
            raise ArithmeticError("Invalid union")
        self.cost.append(
            dict(
                **self.tag,
                source=source,
                method=method,
                target=target,
                trials=len(paid),
                peak=paid.max(),
                boards=paid.mean(),
                records=records.mean(),
                **{f"stop{k}": int((stops == k).sum()) for k in DECISIONS},
                **{f"paid{k}": int((paid == k).sum()) for k in (24, 30, 36, 46, 48)},
            )
        )


def check_scalar(row, result, key="verification_pct"):
    np.testing.assert_allclose(
        [row[key], row["lower_pct"], row["upper_pct"]], [r[0] for r in result], rtol=0, atol=1e-10
    )


def separate(run, p):
    for j, data in enumerate(np.split(p, np.cumsum(source.SIZES)[:-1])):
        name = source.SOURCES[j]
        n = len(data)
        ids = run.rng(1, j).integers(36, size=(ORDINARY, n, 6))
        full = data[np.arange(n)[:, None], ids]
        counts = run.rng(2, j).binomial(rules.PER_PAIR, full / 100)
        records = m3.COUNT[np.bitwise_or.reduce(MASKS[ids], axis=2)].sum(1)
        paid = np.full(len(records), n)
        for method, values in [("full6", full), ("sample6", 100 * counts / rules.PER_PAIR)]:
            point = values.mean((1, 2))
            half = small.check_panel(n, 6) * np.sqrt(values.var(2, ddof=1).mean(1) / (n * 6))
            result = (point, point - half, point + half)
            if half[0] > 0:
                scalar = (
                    small.stratified(full[0].tolist(), n, 6)
                    if method == "full6"
                    else rules.estimate(method, n, counts[0].tolist())
                )
                check_scalar(scalar, result)
            run.score(name, method, data.mean(), result)
            run.bill(name, method, "", paid, paid, records)


def triple_scores(p):
    return p[:, boot.TRIPLE_PAIRS].mean(2)


def decisions(y):
    """Enumerate all unordered pilot triples with the frozen tie rule."""
    scores = y[PILOTS]
    stdev = scores.std(1, ddof=1)
    results = {}
    for target in TARGETS:
        k = np.full(len(stdev), 48)
        for n in (36, 24):
            k[stdev <= target * np.sqrt(n)] = n
        for j in np.flatnonzero(np.min([abs(stdev - target * np.sqrt(n)) for n in (24, 36)], axis=0) < 1e-10):
            k[j] = quota48.decide(scores[j].tolist(), target)
        results[target] = k
    return results


@lru_cache(None)
def layout(b):
    # Possible residual sizes depend only on the groups of the pilots.
    left = np.array(source.SIZES) - np.stack([(LABELS[PILOTS] == g).sum(1) for g in range(4)], axis=1)
    sizes, index = np.unique(left, axis=0, return_inverse=True)
    q = np.ones_like(sizes)
    for _ in range(b - 3 - 4):
        deficit = (b - 3) * sizes - 48 * q
        next_group = np.where(q < sizes, deficit, -10000).argmax(1)
        q[np.arange(len(q)), next_group] += 1
    if (q > sizes).any() or (q.sum(1) != b - 3).any():
        raise ArithmeticError("Infeasible allocation")
    return left, q[index.ravel()]


def select(pilot_id, b, ranks, grouped):
    """Rank the 48 residual entries and sample without replacement."""
    n = len(pilot_id)
    if not grouped:
        return ranks.argsort(1)[:, : b - 3], np.full((n, b - 3), 48 / (b - 3))
    left, quota = layout(b)
    q = quota[pilot_id]
    rows = np.arange(n)
    start = np.zeros(n, dtype=int)
    picks = np.empty((n, b - 3), dtype=int)
    offset = 0
    for g, size in enumerate(source.SIZES):
        order = ranks[:, offset : offset + size].argsort(1)
        r, c = np.nonzero(np.arange(size) < q[:, g, None])
        picks[r, start[r] + c] = offset + order[r, c]
        start += q[:, g]
        offset += size
    weights = (left[pilot_id] / q)[rows[:, None], LABELS[picks]]
    return picks, weights


def transport(y, x, ids, n, b, rng):
    pilots = PILOTS[ids]
    ranks = rng.random((len(ids), 51))
    ranks[np.arange(len(ids))[:, None], pilots] = 2
    perm = rng.permuted(np.broadcast_to(np.arange(b - 3), (len(ids), b - 3)), axis=1)
    triples = rng.integers(84, size=(len(ids), b - n))
    scores = {}
    for grouped, method in enumerate(("pooled", "grouped")):
        picks, weights = select(ids, b, ranks, grouped)
        picks = np.take_along_axis(picks, perm, 1)
        weights = np.take_along_axis(weights, perm, 1)
        values = y[picks]
        values[:, n - 3 :] = x[picks[:, n - 3 :], triples]
        point = (y[pilots].sum(1) + (weights * values).sum(1)) / 51
        for label, rule in [(method, "quota48")] + ([("narrow", "block48")] if grouped else []):
            h = block48.allocation(rule, n, b)[1]
            scores[label] = (point, np.maximum(0.0, point - h), np.minimum(100.0, point + h))
    return scores


def sliced(result, idx):
    return tuple(v[idx] for v in result)


def pilots(run, p):
    y = p.mean(1)
    x = triple_scores(p)
    for j, (t, k) in enumerate(decisions(y).items()):
        n = quota48.PREFIX[t]
        ids = run.rng(3, j).integers(len(k), size=ORDINARY)
        stops = k[ids]
        paid = np.maximum(n, stops)
        all_scores = {label: np.empty((3, ORDINARY)) for label in ("pooled", "grouped", "narrow")}
        for b in np.unique(paid):
            idx = paid == b
            for label, result in transport(y, x, ids[idx], n, int(b), run.rng(4, j, int(b))).items():
                all_scores[label][:, idx] = result
        for method, result in all_scores.items():
            run.bill("mix", method, t, stops, paid, 9 * n + 3 * (paid - n))
            run.score("mix", method, y.mean(), result, target=t)
        cache = {}
        for group in ("stops", "paid"):
            events = k if group == "stops" else np.maximum(n, k)
            for stop in sorted({e if group == "stops" else max(n, e) for e in DECISIONS}):
                b = max(stop, n)
                eligible = np.flatnonzero(events == stop)
                idx = events[ids] == stop
                tag = {
                    "group": group,
                    "target": t,
                    "stop": stop,
                    "ordinary": int(idx.sum()),
                    "eligible": len(eligible),
                }
                if not len(eligible):
                    bank = dict.fromkeys(all_scores)
                    status = "unreachable"
                elif stop == 48 and idx.sum() >= MINIMUM:
                    bank = {a: sliced(r, idx) for a, r in all_scores.items()}
                    status = "ordinary"
                else:
                    key = tuple(np.unique(k[eligible]))
                    if key not in cache:
                        rng = run.rng(5, j, len(key), stop)
                        picks = rng.choice(eligible, CONDITIONAL)
                        cache[key] = transport(y, x, picks, n, b, rng)
                    bank = cache[key]
                    status = "conditional"
                for method, result in bank.items():
                    run.score("mix", method, y.mean(), result, **tag, status=status)


def legacy_tables(p):
    for method, (n, k, rule) in SUBSETS.items():
        subsets = list(combinations(range(9), k))
        idx = np.array([[boot.PAIRS.index(pair) for pair in combinations(group, 2)] for group in subsets])
        mask = np.array([sum(1 << j for j in group) for group in subsets], dtype=np.int16)
        data = p[:, idx]
        y = data.mean(2)
        d = data - y[:, :, None]
        w = -((d @ np.array(fixed.coefficients(k))) * d).sum(2)
        yield method, (data, y, w, mask)


def legacy_sample(method, table, a, rng, check=False):
    n, k, rule = SUBSETS[method]
    data, y, w, masks = table
    q = rng.integers(len(masks), size=(len(a), n))
    ix = (a[:, :n], q)
    moments = budget.moments(y[ix], w[ix])
    result = (moments[0], *fixed.bounds(n, 51, *moments, rule))
    if check:
        rows = data[a[0, :n], q[0]].tolist()
        if method == "fixed46":
            check_scalar(fixed.estimate(rows, k, 51, rule), result, "estimate_pct")
        else:
            check_scalar(rules.estimate(method, 51, rows), result)
    return result, masks[q]


def legacy(run, p):
    x = triple_scores(p)
    tables = dict(legacy_tables(p))
    a, c, z = m3.draw(x, run.seed, ORDINARY)
    stopping = {t: m3.prev.stops(z, t) for t in TARGETS}
    truth = p.mean()
    need = {}
    for method, (n, k, rule) in SUBSETS.items():
        result, masks = legacy_sample(method, tables[method], a, run.rng(6, k), True)
        for t, stops in stopping.items():
            request = np.where(np.arange(48) < stops[:, None], m3.TRIPLE_MASK[c], 0)
            request[:, :n] |= masks
            paid = np.maximum(n, stops)
            if not np.array_equal((request != 0).sum(1), paid):
                raise ArithmeticError("Incorrect billing")
            run.bill("mix", method, t, stops, paid, m3.COUNT[request].sum(1))
            run.score("mix", method, truth, result, target=t)
            for group in ("stops", "paid"):
                for count in sorted({e if group == "stops" else max(n, e) for e in DECISIONS}):
                    keep = tuple(e for e in DECISIONS if (e if group == "stops" else max(n, e)) == count)
                    idx = np.isin(stops, keep)
                    tag = {"group": group, "target": t, "stop": count, "ordinary": int(idx.sum())}
                    if idx.sum() >= MINIMUM:
                        run.score("mix", method, truth, sliced(result, idx), **tag)
                    else:
                        need.setdefault((t, keep), []).append((method, tag))
    # Fresh proposals, shared across targets and the matched methods. Never bill them.
    pending = {key: [] for key in need}
    found = dict.fromkeys(need, 0)
    attempts = dict.fromkeys(need, 0)
    for iteration in range(CEILING // 10000):
        if all(v >= CONDITIONAL for v in found.values()):
            break
        ids, _, values = m3.draw(x, run.seed + 1 + iteration, 10000)
        for t in TARGETS:
            keys = [key for key in need if key[0] == t and found[key] < CONDITIONAL]
            if not keys:
                continue
            stops = m3.prev.stops(values, t)
            for key in keys:
                accepted = ids[np.isin(stops, key[1])][: CONDITIONAL - found[key]]
                pending[key].append(accepted)
                found[key] += len(accepted)
                attempts[key] += len(ids)
    for j, (key, items) in enumerate(need.items()):
        selected = np.concatenate(pending[key])
        scores = {}
        for method, tag in items:
            if method not in scores:
                scores[method] = (
                    legacy_sample(method, tables[method], selected, run.rng(7, j, SUBSETS[method][1]))[0]
                    if len(selected) >= MINIMUM
                    else None
                )
            result = scores[method]
            run.score(
                "mix",
                method,
                truth,
                result,
                **tag,
                status="conditional" if result is not None else "unresolved",
                proposals=attempts[key],
                attempted=found[key],
            )


def process(job):
    i, r, p = job
    run = Replay(i, r)
    separate(run, p)
    legacy(run, p)
    pilots(run, p)
    return run.cells, run.cost
