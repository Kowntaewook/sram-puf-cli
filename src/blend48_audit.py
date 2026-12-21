"""Audit matched outcomes and diagnose the six lower-limit misses in radius48."""

import argparse
import csv
from math import ceil, sqrt
from statistics import NormalDist, fmean

import numpy as np

import blend48 as rule
import blend48_batch as batch
import radius48 as prior
from external51_batch import groupby

KEY = ("panel", "source", "repeat", "scenario", "target")
EVENT = (*KEY, "group", "stop")


def key(row, fields=EVENT):
    return tuple(row[k] for k in fields)


def matched(name, fields):
    previous = {key(r, fields): r for r in prior.read(name) if r["method"] == "radius48"}
    rows = []
    with (rule.OUT / (name + ".csv")).open() as f:
        for r in csv.DictReader(f):
            if r["method"] not in batch.MAIN:
                continue
            if r["repeat"] != "4" and r["method"] == "radius48":
                ref = previous.pop(key(r, fields))
                if ref != r:
                    raise ArithmeticError((name, key(r, fields), [k for k in ref if r[k] != ref[k]]))
            rows.append(r)
    if previous:
        raise ArithmeticError("Incomplete replay")
    return rows


def changes(rows, costs):
    for _, bills in groupby(costs, KEY):
        a, b = bills
        if int(a["peak"]) > 48 or any(a[k] != b[k] for k in a if k != "method"):
            raise ArithmeticError("Billing changed")
    for tag, data in groupby(rows, ("panel", "source", "repeat", "group")):
        paired = []
        for _, cell in groupby(data, ("scenario", "target", "stop")):
            a, b = cell
            if (a["method"], b["method"]) != batch.MAIN:
                raise ArithmeticError("Missing pair")
            for k in (
                "ordinary",
                "pilot_triples",
                "status",
                "supported",
                "invalid",
                "family",
                "trials",
                "bias_pp",
                "abs_bias_pp",
                "rmse_pp",
            ):
                if a[k] != b[k]:
                    raise ArithmeticError((k, a, b))
            if a["supported"] == "1":
                paired.append((a, b))
        if not paired:
            continue

        def mean(i, k, pairs=paired):
            return fmean(float(pair[i][k]) for pair in pairs if pair[i][k] != "")

        widths = [
            (float(a["width_pp"]), float(b["width_pp"])) for a, b in paired if a["width_pp"] and b["width_pp"]
        ]
        w0, w1 = (mean(i, "width_pp") if widths else "" for i in (0, 1))
        yield dict(
            **tag,
            rows=len(paired),
            equal_error=len(paired),
            narrower=sum(a > b + 1e-12 for a, b in widths),
            wider=sum(a < b - 1e-12 for a, b in widths),
            old_width_pp=w0,
            width_pp=w1,
            reduction_pct=100 * (1 - w1 / w0) if w0 else "",
            old_coverage_pct=mean(0, "coverage_pct"),
            coverage_pct=mean(1, "coverage_pct"),
            old_excess_pp=mean(0, "excess_pp"),
            excess_pp=mean(1, "excess_pp"),
            missed=sum(float(b["coverage_pct"]) < 95 for _, b in paired),
            old_lower_missed=sum(float(a["low_pct"]) < 95 for a, _ in paired),
            lower_missed=sum(float(b["low_pct"]) < 95 for _, b in paired),
        )


def required(n, family):
    z = NormalDist().inv_cdf(1 - 0.05 / family)
    return ceil(0.95 * n + z * sqrt(0.95 * 0.05 * n))


def failures(rows, precision):
    index = {(r["scenario"], r["group"], r["stop"], r["target"]): r for r in precision}
    by_id = {(key(r), r["method"]): r for r in rows}
    for r in rows:
        if r["method"] != "radius48" or r["repeat"] == "4" or not r["low_pct"] or float(r["low_pct"]) >= 95:
            continue
        a = by_id[key(r), "blend48"]
        b = by_id[key(dict(r, panel="check_extra", repeat="4")), "blend48"]
        ref = index[r["scenario"], r["group"], r["stop"], r["target"]]
        target = required(int(r["trials"]), int(r["family"]))
        yield dict(
            **{k: r[k] for k in EVENT},
            family=r["family"],
            trials=r["trials"],
            hits=r["hits"],
            required=target,
            shortfall=target - int(r["hits"]),
            prior_pct=r["coverage_pct"],
            prior_low_pct=r["low_pct"],
            prior_precision_pct=ref["coverage_pct"],
            prior_precision_low_pct=ref["low_pct"],
            blend_hits=a["hits"],
            blend_pct=a["coverage_pct"],
            blend_low_pct=a["low_pct"],
            check_pct=b["coverage_pct"],
            check_low_pct=b["low_pct"],
        )


def neighbours(rows, precision):
    shared = set()
    for r in prior.read("windows"):
        ranks = set(map(int, r["ranks"].split()))
        if {1, 20} <= ranks and len(ranks & set(range(11, 19))) == 7:
            shared.add(r["scenario"])
    for label, source in (("prior_precision", precision), ("radius48", rows), ("blend48", rows)):
        for selected in (True, False):
            records = [
                r
                for r in source
                if (r["scenario"] in shared) == selected
                and r["target"] == "0.2"
                and r["group"] == "paid"
                and r["stop"] == "36"
                and r["source"] == "legacy51"
                and (label == "prior_precision" or (r["panel"] == "check_extra" and r["method"] == label))
            ]
            if len(records) != (8 if selected else 42):
                raise ArithmeticError("Missing window")
            yield dict(
                method=label,
                windows=len(records),
                shared_ranks=int(selected),
                **{
                    k: fmean(float(r[k]) for r in records)
                    for k in ("rmse_pp", "width_pp", "coverage_pct", "low_pct")
                },
            )


def diagnose(misses, jobs):
    # Top 5% of complete reference scores. This retrospective label never enters the rule.
    panels = {i: (p, sizes) for s, i, p, sizes, _, extra in jobs if s == "legacy51" and extra}
    for r in misses:
        i = int(r["scenario"].split("_")[1]) - 1
        data, sizes = panels[i]
        f = batch.design.Survey(data, sizes)
        run = batch.prev.Replay(0, int(r["repeat"]) % 2)
        run.seed += 40000000 + 10000 * i
        k = f.decisions(0.2)
        union = r["group"] == "paid"
        eligible = np.flatnonzero(k < 48 if union else k == 24)
        rng = run.rng(5, 0, 2 if union else 1, int(r["stop"]))
        ids = rng.choice(eligible, int(r["trials"]))
        (stats, features), (picks, _) = f.draw(ids, 36, 36, rng, check=True)
        point, B, W, P = stats
        error = point - f.truth
        widths = batch.design.radii(f, stats, features, 36, 36)
        old = abs(error) <= widths["radius48"]
        new = abs(error) <= widths["blend48"]
        if old.sum() != int(r["hits"]) or new.sum() != int(r["blend_hits"]) or W.any():
            raise ArithmeticError("Replay mismatch")
        top = np.argsort(f.y)[-ceil(0.05 * f.N) :]
        counts = np.isin(np.column_stack((f.pilots[ids], picks)), top).sum(1)
        for observed in range(len(top) + 1):
            use = counts == observed
            if use.any():
                yield dict(
                    **{k: r[k] for k in EVENT},
                    top_count=len(top),
                    observed=observed,
                    trials=use.sum(),
                    misses=(~old[use]).sum(),
                    blend_misses=(~new[use]).sum(),
                    bias_pp=error[use].mean(),
                    ratio=(B[use] / P[use]).mean(),
                    width_pp=2 * widths["radius48"][use].mean(),
                    blend_width_pp=2 * widths["blend48"][use].mean(),
                )


def spread(jobs):
    """Full-frame ANOVA for interpretation only, before any pilot is drawn."""
    for s, i, data, sizes, _, extra in jobs:
        y = data.mean(1)
        groups = np.split(y, np.cumsum(sizes)[:-1])
        total = float(np.sum((y - y.mean()) ** 2))
        within = sum(float(np.sum((part - part.mean()) ** 2)) for part in groups)
        across = sum(len(part) * (float(part.mean()) - float(y.mean())) ** 2 for part in groups)
        if not np.isclose(total, within + across, rtol=1e-12, atol=1e-15):
            raise ArithmeticError("Sum of squares mismatch")
        yield {
            "source": s,
            "panel": "check_extra" if extra else "check",
            "scenario": f"new_{i + 1:02}" if extra else batch.prev.Replay(i, 0).tag["scenario"],
            "entries": len(y),
            "groups": len(groups),
            "sd_pp": y.std(ddof=1),
            "total_ss": total,
            "within_ss": within,
            "between_ss": across,
            "between_share_pct": 100 * across / total if total else "",
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    batch.verify()
    jobs, _ = batch.source.work(args.cache, 1)
    rows = matched("cells", EVENT)
    costs = matched("cost", KEY)
    with (prior.OUT / "precision.csv").open() as f:
        precision = list(csv.DictReader(f))
    misses = list(failures(rows, precision))
    if len(misses) != 6:
        raise ArithmeticError("Expected all six published misses")
    batch.write("changes", changes(rows, costs))
    batch.write("misses", misses)
    batch.write("neighbours", neighbours(rows, precision))
    batch.write("diagnosis", diagnose(misses, jobs))
    batch.write("spread", spread(jobs))
    print(len(rows) // 2, "cell pairs and", len(costs) // 2, "bill pairs verified")


if __name__ == "__main__":
    main()
