"""Build the preregistered replay tables. This script performs no fitting."""

import argparse
import csv
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from statistics import fmean

import external51_source as src
import external51_study as st
from external51_diagnostic import exact

OUT = src.ROOT / "results/external51"
DIMS = ("phase", "repeat", "source", "method", "group")
SCORES = ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct", "excess_pp", "deficit_pp")
CONTROLS = {"sample6": "full6", "five": "fixed46", "six": "fixed46", "grouped": "pooled", "narrow": "pooled"}


def write(name, rows):
    rows = list(rows)
    if not rows:
        raise ValueError("No data for " + name)
    with (OUT / (name + ".csv")).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def groupby(rows, dims):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in dims)].append(row)
    for key, items in sorted(groups.items()):
        yield dict(zip(dims, key, strict=True)), items


def summaries(rows, dimensions=DIMS):
    for dims, data in groupby(rows, dimensions):
        ok = [r for r in data if r["supported"]]
        yield dict(
            **dims,
            cells=len(data),
            supported=len(ok),
            unresolved=sum(r["status"] == "unresolved" for r in data),
            unreachable=sum(r["status"] == "unreachable" for r in data),
            **{k: fmean(r[k] for r in ok) if ok else "" for k in SCORES},
            minimum_pct=min((r["coverage_pct"] for r in ok), default=""),
            simultaneous_min_pct=min((r["low_pct"] for r in ok), default=""),
            pass95=sum(r["coverage_pct"] >= 95 for r in ok),
            lower95=sum(r["low_pct"] >= 95 for r in ok),
        )


def comparisons(rows):
    """Use identical scenario and count keys. fixed46 has different paid events."""
    dims = ("phase", "repeat", "source", "group", "scenario", "target", "stop")
    for keys, items in groupby(rows, dims):
        bank = {r["method"]: r for r in items if r["supported"]}
        for method, control in CONTROLS.items():
            if (
                method not in bank
                or control not in bank
                or (keys["group"] == "paid" and control == "fixed46")
            ):
                continue
            a, b = bank[method], bank[control]
            yield dict(
                **keys,
                method=method,
                control=control,
                **{k: a[k] - b[k] for k in SCORES},
                improved_both=int(a["abs_bias_pp"] < b["abs_bias_pp"] and a["rmse_pp"] < b["rmse_pp"]),
                improved_all=int(all(a[k] < b[k] for k in SCORES[:3]) and a["coverage_pct"] >= 95),
            )


def savings(costs):
    for dims, data in groupby(costs, DIMS[:-1]):
        devices = fmean(r["boards"] for r in data)
        reads = fmean(r["records"] for r in data)
        mixed = dims["source"] == "mix"
        ref = mixed and dims["phase"] == "raw"
        yield dict(
            **dims,
            boards=devices,
            records=reads,
            peak=max(r["peak"] for r in data),
            vs_original_boards_pct=100 * (devices / 41.24116875 - 1) if ref else "",
            vs_original_records_pct=100 * (reads / 294.72350625 - 1) if ref else "",
            vs_48_boards_pct=100 * (devices / 48 - 1) if mixed else "",
            vs_315_records_pct=100 * (reads / 315 - 1) if mixed else "",
        )


def eligibility():
    for name, n in [*zip(src.SOURCES, src.SIZES, strict=True), ("mix", 51)]:
        for method in (
            "block48",
            "quota48",
            "lean48",
            "precision48",
            "full6",
            "sample6",
            "five",
            "six",
            "fixed46",
            "pooled",
            "grouped",
            "narrow",
        ):
            if method in ("block48", "quota48", "lean48"):
                status, reason = (
                    "inapplicable",
                    "missing_345_inventory" if method != "lean48" else "missing_345_references",
                )
            elif method == "precision48":
                status, reason = "inapplicable", "requires_more_than_96"
            elif method in ("full6", "sample6"):
                status, reason = ("secondary", "small_frame") if n <= 48 else ("inapplicable", "over_48")
            elif n < 48:
                status, reason = "inapplicable", "under_48"
            elif method in st.SUBSETS:
                status, reason = "sensitivity", "mixed_frame"
            else:
                status, reason = "exploratory", "changed_allocation"
            yield {"source": name, "entries": n, "method": method, "status": status, "reason": reason}


def run(audit, panel, workers):
    rows, costs = [], []
    jobs = [(i, r, p) for i, p in enumerate(panel) for r in range(2)]
    with ProcessPoolExecutor(workers) as pool:
        for j, (a, b) in enumerate(pool.map(st.process, jobs), 1):
            rows.extend(a)
            costs.extend(b)
            if j % 8 == 0:
                print(j, "of", len(jobs), flush=True)
    if len(rows) != 169 * 48 or len(costs) != 32 * 48:
        raise ValueError("Incomplete replay")
    OUT.mkdir(exist_ok=True)
    write("audit", audit)
    write("eligibility", eligibility())
    write("cells", rows)
    write("cost", costs)
    write("savings", savings(costs))
    write("summary", summaries(rows))
    dimensions = (*DIMS[1:], "stop")
    all_counts = [dict(row, stop="all") for row in rows]
    by_count = [row for row in rows if row["stop"] != ""]
    write("overall", [*summaries(all_counts, dimensions), *summaries(by_count, dimensions)])
    write("changes", comparisons(rows))
    write("diagnostic", (row for i, p in enumerate(panel) for row in exact(i, p)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    run(*st.build(), args.workers)
