"""Matched replay, additional randomizations and all further recoverable windows."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from statistics import fmean

import numpy as np

import external51_batch as summary
import external51_study as prev
import flex48 as rule
import flex48_batch as baseline
import flex48_design as design
import radius48 as method
import radius48_source as source

M = prev.ORDINARY
METHODS = ("flex48", "floor_only", "fraction_only", "radius48")
SCORES = ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct", "excess_pp", "deficit_pp")


def paired(f, ids, n, b, rng):
    stats, _ = f.draw(ids, n, b, rng, check=True)
    pt, between, within, pool = stats
    gap = np.clip(3 - 4 * np.divide(between, pool, out=np.zeros_like(between), where=pool > 0), 0, 1)
    se = np.sqrt(np.maximum(between, pool) + within)
    factors = {
        "flex48": rule.multiplier(n, b),
        "floor_only": method.multiplier(f.N, n, b, 0.0),
        "fraction_only": method.multiplier(f.N, n, b, 1.0),
        "radius48": method.multiplier(f.N, n, b, gap),
    }
    return {key: baseline.interval(pt, factor * se) for key, factor in factors.items()}


def small(run, s, p):
    N = len(p)
    ids = run.rng(1, 0).integers(36, size=(M, N, 6))
    data = p[np.arange(N)[:, None], ids]
    records = prev.m3.COUNT[np.bitwise_or.reduce(prev.MASKS[ids], axis=2)].sum(1)
    paid = np.full(M, N)
    point, h = design.small(data)
    for name, width in (("flex48", h), ("radius48", method.SMALL * (h / rule.SMALL))):
        run.score(s, name, p.mean(), baseline.interval(point, width))
        run.bill(s, name, "", paid, paid, records)


def large(run, s, f):
    for j, t in enumerate(rule.PREFIX):
        k = f.decisions(t)
        n = rule.PREFIX[t]
        ids = run.rng(3, j).integers(len(k), size=M)
        stops = k[ids]
        paid = np.maximum(n, stops)
        ordinary = {m: np.empty((3, M)) for m in METHODS}
        for b in np.unique(paid):
            idx = paid == b
            for m, result in paired(f, ids[idx], n, int(b), run.rng(4, j, int(b))).items():
                ordinary[m][:, idx] = result
        for m, result in ordinary.items():
            run.bill(s, m, t, stops, paid, 9 * n + 3 * (paid - n))
            run.score("mix", m, f.truth, result, target=t)
        cache = {}
        for group in ("stops", "paid"):
            events = k if group == "stops" else np.maximum(k, n)
            for stop in sorted({e if group == "stops" else max(e, n) for e in prev.DECISIONS}):
                b = max(stop, n)
                available = np.flatnonzero(events == stop)
                idx = events[ids] == stop
                if not len(available):
                    bank = dict.fromkeys(ordinary)
                    status = "unreachable"
                elif stop == 48 and idx.sum() >= prev.MINIMUM:
                    bank = {a: prev.sliced(v, idx) for a, v in ordinary.items()}
                    status = "ordinary"
                else:
                    key = tuple(np.unique(k[available]))
                    if key not in cache:
                        rng = run.rng(5, j, len(key), stop)
                        chosen = rng.choice(available, prev.CONDITIONAL)
                        cache[key] = paired(f, chosen, n, b, rng)
                    bank = cache[key]
                    status = "conditional"
                for m, result in bank.items():
                    run.score(
                        "mix",
                        m,
                        f.truth,
                        result,
                        group=group,
                        target=t,
                        stop=stop,
                        ordinary=int(idx.sum()),
                        status=status,
                        eligible=len(available),
                    )


def process(job):
    s, i, p, sizes, count, extra = job
    f = design.Survey(p, sizes) if len(p) >= 48 else None
    rows, costs = [], []
    for r in (2, 3) if extra else (0, 1, 2, 3):
        run = prev.Replay(i if not extra else 0, r % 2)
        run.seed += baseline.OFFSETS[s] * 1000000 + (20000000 if r >= 2 else 0)
        run.tag["repeat"] = r
        panel = "new_windows" if extra else ("replay" if r < 2 else "fresh")
        run.tag["panel"] = panel
        if extra:
            run.nwin = count
            run.tag.update(phase="additional", scenario=f"new_{i + 1:02}")
            run.seed += 20000000 + 10000 * i
        elif count < 20:
            run.nwin = count
        if f is not None:
            large(run, s, f)
        else:
            small(run, s, p)
        for row in run.cells:
            row["source"] = s
        rows.extend(run.cells)
        costs.extend(run.cost)
    return rows, costs


def match(rows, costs):
    for name, items, keys in [("cells", rows, ("group", "stop")), ("cost", costs, ())]:
        fields = ("source", "repeat", "target", "scenario", *keys)

        def key(row, fields=fields):
            return tuple(str(row[k]) for k in fields)

        frozen = {key(r): r for r in rule.read(name) if r["method"] == "flex48"}
        for row in items:
            if row["panel"] != "replay" or row["method"] != "flex48":
                continue
            previous = frozen.pop(key(row))
            for k, v in previous.items():
                if str(row[k]) != v and not abs(float(v) - float(row[k])) <= 1e-12:
                    raise ArithmeticError((k, v, row[k]))
        if frozen:
            raise ValueError("Missing comparisons")
        print(name, "all published flex48 rows verified", flush=True)


def compare(rows, costs):
    for _, group in summary.groupby(costs, ("panel", "source", "scenario", "target", "repeat")):
        bill = group[0]
        if any(any(v != r[k] for k, v in bill.items() if k != "method") for r in group):
            raise ArithmeticError("Cost changed")
    dims = ("panel", "source", "phase", "repeat", "group")
    for tag, data in summary.groupby(rows, dims):
        delta = []
        for _, group in summary.groupby(data, ("scenario", "target", "stop")):
            bank = {r["method"]: r for r in group}
            a, b = bank["radius48"], bank["flex48"]
            for row in group:
                for k in (
                    "trials",
                    "status",
                    "ordinary",
                    "pilot_triples",
                    "supported",
                    "bias_pp",
                    "abs_bias_pp",
                    "rmse_pp",
                ):
                    if a[k] != row[k]:
                        raise ArithmeticError("Unmatched " + k)
            if not a["supported"]:
                continue
            if a["hits"] > b["hits"] or (b["width_pp"] != "" and a["width_pp"] > b["width_pp"] + 1e-12):
                raise ArithmeticError("Not nested")
            delta.append((a, b))
        if not delta:
            continue
        yield dict(
            **tag,
            planned=len(data) // len(bank),
            supported=len(delta),
            narrower=sum(b["width_pp"] != "" and a["width_pp"] < b["width_pp"] - 1e-12 for a, b in delta),
            lost95=sum(a["coverage_pct"] < 95 <= b["coverage_pct"] for a, b in delta),
            lost_lower95=sum(a["low_pct"] < 95 <= b["low_pct"] for a, b in delta),
            **{k: average([a[k] - b[k] for a, b in delta if a[k] != "" and b[k] != ""]) for k in SCORES},
        )


def savings(rows):
    for tag, group in summary.groupby(rows, ("panel", "source", "repeat", "phase", "method")):
        n = fmean(x["boards"] for x in group)
        records = fmean(x["records"] for x in group)
        yield dict(
            **tag,
            peak=max(x["peak"] for x in group),
            boards=n,
            records=records,
            saved_records_pct=100 * (1 - records / 315) if group[0]["target"] != "" else "",
        )


def decompose():
    for tag, data in summary.groupby(rule.read("overall"), ("repeat", "source", "group", "stop")):
        bank = {row["method"]: row for row in data}
        if "narrow" not in bank or bank["flex48"]["supported"] == "0":
            continue
        path = ["narrow", "normal", "no_pool", "flex48"]
        widths = [float(bank[name]["width_pp"]) for name in path]
        yield dict(
            **tag,
            **dict(zip(path, widths, strict=True)),
            scale_pp=widths[1] - widths[0],
            multiplier_pp=widths[2] - widths[1],
            pool_pp=widths[3] - widths[2],
            total_pp=widths[3] - widths[0],
            coverage_pct=bank["flex48"]["coverage_pct"],
        )


def write(name, rows):
    it = iter(rows)
    first = next(it)
    with (method.OUT / (name + ".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(first), lineterminator="\n")
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(it)


def average(values):
    return fmean(values) if values else ""


def summaries(rows, dims):
    # Count invalid intervals as misses and omit their undefined widths.
    for tag, data in summary.groupby(rows, dims):
        ok = [r for r in data if r["supported"]]
        yield dict(
            **tag,
            cells=len(data),
            supported=len(ok),
            unresolved=sum(r["status"] == "unresolved" for r in data),
            unreachable=sum(r["status"] == "unreachable" for r in data),
            **{k: average([r[k] for r in ok if r[k] != ""]) for k in SCORES},
            minimum_pct=min((r["coverage_pct"] for r in ok), default=""),
            simultaneous_min_pct=min((r["low_pct"] for r in ok), default=""),
            pass95=sum(r["coverage_pct"] >= 95 for r in ok),
            lower95=sum(r["low_pct"] >= 95 for r in ok),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    jobs, extra = source.work(args.cache, args.workers)
    rows, costs = [], []
    with ProcessPoolExecutor(args.workers) as pool:
        for j, (a, b) in enumerate(pool.map(process, jobs), 1):
            rows.extend(a)
            costs.extend(b)
            if j % 30 == 0:
                print(j, "of", len(jobs), flush=True)
    match(rows, costs)
    changes = list(compare(rows, costs))
    method.OUT.mkdir(exist_ok=True)
    write(
        "windows",
        (
            {"scenario": f"new_{j + 1:02}", "ranks": " ".join(str(x + 1) for x in w)}
            for j, w in enumerate(extra)
        ),
    )
    write("cells", rows)
    write("cost", costs)
    write("savings", savings(costs))
    write("changes", changes)
    write("decomposition", decompose())
    write(
        "diagnosis",
        (
            r
            for r in rows
            if r["source"] == "legacy51"
            and r["group"] == "stops"
            and r["target"] == 0.3
            and r["stop"] == 36
            and r["scenario"] == "first_with_late"
        ),
    )
    write("summary", summaries(rows, ("panel", *summary.DIMS)))
    dims = ("panel", *summary.DIMS[1:], "stop")
    whole = summaries([dict(r, stop="all") for r in rows], dims)
    levels = summaries([r for r in rows if r["stop"] != ""], dims)
    write("overall", [*whole, *levels])
    print(len(rows), "cell rows", len(costs), "bills", flush=True)


if __name__ == "__main__":
    main()
