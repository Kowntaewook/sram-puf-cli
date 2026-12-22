"""Audit paired estimates, billing, detector tradeoffs and prior cohorts without raw inputs."""

import csv
from collections import defaultdict

import duet48 as prior_rule
import recall48 as rule
import recall48_batch as batch
import recall48_tail as diagnostic
from external51_batch import groupby
from gate48_audit import paired_mcse
from upper48_audit import CELL, KEY, avg, key, percent, wider

MIXED = ("legacy51", "mix57", "mix66")
OLD, NEW = batch.MAIN


def paired(view, fields):
    banks = defaultdict(dict)
    for row in rule.read(view):
        bank = banks[key(row, fields)]
        m = row["method"]
        if m in bank:
            raise ArithmeticError(("duplicate", key(row, fields), m))
        bank[m] = row
    historical = set()
    for row in prior_rule.read("cells" if view == "guards" else view):
        if view == "guards":
            if not (
                row["group"] in ("stops", "paid")
                and row["stop"] == "48"
                and row["supported"] == "1"
                and row["repeat"] != "7"
                and row["source"] in MIXED
            ):
                continue
        elif row["repeat"] != "7":
            continue
        if row["method"] == OLD:
            k = key(row, fields)
            if banks[k][OLD] != row:
                raise ArithmeticError(("previous run", view, k))
            historical.add(k)
    if historical != {k for k, b in banks.items() if b[OLD]["repeat"] != "8"}:
        raise ArithmeticError("Incomplete replay")
    for k, bank in banks.items():
        ref = bank[OLD]
        expected = set(batch.MAIN)
        if view != "guards" and ref["source"] in MIXED:
            expected.update(batch.design.CONTROLS)
        if set(bank) != expected:
            raise ArithmeticError(("methods", k))
        if view == "cost":
            if int(ref["peak"]) > 48:
                raise ArithmeticError(("cost", k))
            check = set(ref) - {"method"}
        else:
            check = set(ref) - {
                "method",
                "hits",
                "coverage_pct",
                "low_pct",
                "width_pp",
                "excess_pp",
                "deficit_pp",
            }
        if view != "cost" and ref["group"] != "natural" and ref["stop"] != "48":
            check = set(ref) - {"method"}
        for m, r in bank.items():
            if any(ref[f] != r[f] for f in check):
                raise ArithmeticError(("pair", view, m, k))
    print(view, len(banks), "matched,", len(historical), "historical")
    return banks


def matched_signals(pairs):
    prior = {key(r): r for r in prior_rule.read("signals") if r["repeat"] == "7"}
    seen = set()
    for r in rule.read("signals"):
        k = key(r)
        if k in seen or r["group"] != "paid" or r["boards"] != r["stop"]:
            raise ArithmeticError(("invalid event", k))
        seen.add(k)
        if r["repeat"] == "7":
            old = prior.pop(k)
            aliases = {
                "before": "applied",
                "before_true": "applied_true",
                "old_upper": "new_high",
                "old_lower": "new_low",
            }
            if any(r[f] != old[aliases.get(f, f)] for f in ("trials", "eligible", "sparse", "raw", *aliases)):
                raise ArithmeticError(("historical count", k))
        hits = {m: int(row["hits"]) for m, row in pairs[k].items()}

        def v(name, r=r):
            return int(r[name])

        if (
            hits[NEW] - hits[OLD] != v("gained") - v("lost")
            or hits["alert_only"] - hits[OLD] != v("alert_gained") - v("alert_lost")
            or hits[NEW] - hits["trim_only"] != v("after_trim_gained") - v("after_trim_lost")
            or v("lost") != v("new_low") + v("new_high")
            or v("old_upper") != v("upper_plateau") + v("upper_ramp")
            or v("old_upper") + v("old_lower")
            != v("upper_restored") + v("lower_restored") + v("old_loss_still")
            or v("sparse") != v("applied_true") + v("still_sparse")
            or v("trials") != int(pairs[k][OLD]["trials"])
        ):
            raise ArithmeticError(("transition", k))
        if r["boards"] == "48":
            if (
                v("sparse") != v("before_true") + v("reject_raw") + v("reject_share") + v("reject_peak")
                or v("applied") != v("before") - v("dropped") + v("extra_second") + v("extra_center")
                or v("applied_true")
                != v("before_true") - v("dropped_true") + v("new_true_second") + v("new_true_center")
                or hits[OLD] + v("old_lower_miss") + v("old_upper_miss") != v("trials")
                or hits[NEW] + v("new_lower_miss") + v("new_upper_miss") != v("trials")
            ):
                raise ArithmeticError(("48 partition", k))
        elif v("before") != v("applied") or v("lost") or v("gained"):
            raise ArithmeticError(("changed earlier stop", k))
        yield r
    if prior or seen != {k for k, b in pairs.items() if "alert_only" in b and b[OLD]["group"] == "paid"}:
        raise ArithmeticError("Missing assignments")


def totals(rows):
    names = [k for k in rows[0] if k not in (*CELL, "phase", "boards", "cohort")]
    c = {k: sum(int(r[k]) for r in rows) for k in names}
    c.update(
        net=c["gained"] - c["lost"],
        delta_pp=percent(c["gained"] - c["lost"], c["trials"]),
        mcse_pp=paired_mcse(rows),
    )
    for f in ("before", "applied"):
        tp = c[f + "_true"]
        fp = c[f] - tp
        c.update(
            {
                f + "_fp": fp,
                f + "_fn": c["sparse"] - tp,
                f + "_precision_pct": percent(tp, c[f]),
                f + "_recall_pct": percent(tp, c["sparse"]),
                f + "_fpr_pct": percent(fp, c["eligible"] - c["sparse"]),
                f + "_f1_pct": percent(2 * tp, c[f] + c["sparse"]),
            }
        )
    return c


def detector(signals):
    for dims in ((), ("boards",), ("source",), ("source", "boards")):
        for tag, rows in groupby(signals, ("repeat", *dims)):
            yield {"source": "all", "boards": "all", "cells": len(rows), **tag, **totals(rows)}


def groups(pairs):
    rows = [bank[OLD] for bank in pairs.values()]
    for source, data in [("all", rows), ("mixed", [r for r in rows if r["source"] in MIXED])]:
        for dims in (("repeat", "group"), ("repeat", "group", "stop")):
            part = data if "stop" not in dims else [r for r in data if r["stop"]]
            for tag, items in groupby(part, dims):
                yield {"source": source, "stop": "all", **tag}, [pairs[key(r)] for r in items]
    for tag, items in groupby(rows, ("source", "repeat", "group")):
        yield {**tag, "stop": "all"}, [pairs[key(r)] for r in items]


def comparisons(pairs):
    for tag, banks in groups(pairs):
        w0, w1 = [avg(banks, m, "width_pp") for m in batch.MAIN]
        yield dict(
            **tag,
            cells=len(banks),
            narrower=sum(wider(b, OLD, NEW) for b in banks),
            wider=sum(wider(b, NEW, OLD) for b in banks),
            coverage_decreased=sum(int(b[NEW]["hits"]) < int(b[OLD]["hits"]) for b in banks),
            coverage_increased=sum(int(b[NEW]["hits"]) > int(b[OLD]["hits"]) for b in banks),
            old_width_pp=w0,
            width_pp=w1,
            reduction_pct=100 * (1 - w1 / w0) if w0 else "",
            old_excess_pp=avg(banks, OLD, "excess_pp"),
            excess_pp=avg(banks, NEW, "excess_pp"),
            missed=sum(float(b[NEW]["coverage_pct"]) < 95 for b in banks),
            lower_missed=sum(float(b[NEW]["low_pct"]) < 95 for b in banks),
        )


def summary(pairs):
    for tag, banks in groups(pairs):
        for m in sorted(set.intersection(*(set(b) for b in banks))):
            yield dict(
                **tag,
                method=m,
                cells=len(banks),
                **{
                    f: avg(banks, m, f)
                    for f in ("width_pp", "coverage_pct", "excess_pp", "abs_bias_pp", "rmse_pp")
                },
                at_least_99=sum(float(b[m]["coverage_pct"]) >= 99 for b in banks),
                minimum_pct=min(float(b[m]["coverage_pct"]) for b in banks),
                min_lower_pct=min(float(b[m]["low_pct"]) for b in banks),
                missed=sum(float(b[m]["coverage_pct"]) < 95 for b in banks),
                lower_missed=sum(float(b[m]["low_pct"]) < 95 for b in banks),
            )


def classified(guards, signals):
    def identity(r):
        return key(r, ("source", "scenario", "target"))

    # Select once from historical comparators, without the candidate.
    historical = defaultdict(dict)
    for r in prior_rule.read("cells"):
        if (
            r["repeat"] == "6"
            and r["group"] == "paid"
            and r["stop"] == "48"
            and r["supported"] == "1"
            and r["method"] in ("gate48", "upper48")
        ):
            historical[key(r)][r["method"]] = r
    if set(historical) != {
        k for k, b in guards.items() if b[OLD]["repeat"] == "6" and b[OLD]["group"] == "paid"
    }:
        raise ArithmeticError("Missing historical identities")
    wide = {identity(b["gate48"]) for b in historical.values() if wider(b, "gate48", "upper48")}
    if len(wide) != 160:
        raise ArithmeticError("Historical cohort changed")
    for r in signals:
        if r["boards"] == "48":
            yield dict(r, cohort="wider160" if identity(r) in wide else "other432")


def subsets(tagged):
    for dims in ((), ("source",), ("cohort",), ("source", "cohort"), ("target",), ("source", "target")):
        for tag, rows in groupby(tagged, ("repeat", *dims)):
            yield (
                {"source": "all", "cohort": "all", "target": "all", "boards": 48, **tag, "cells": len(rows)},
                rows,
            )


def cohorts(pairs, tagged):
    for tag, rows in subsets(tagged):
        banks = [pairs[key(r)] for r in rows]
        for m in (*batch.MAIN, *batch.design.CONTROLS):
            yield dict(
                **tag,
                method=m,
                **{f: avg(banks, m, f) for f in ("width_pp", "coverage_pct", "excess_pp", "rmse_pp")},
                min_pct=min(float(b[m]["coverage_pct"]) for b in banks),
                min_lower_pct=min(float(b[m]["low_pct"]) for b in banks),
                narrower=sum(wider(b, OLD, m) for b in banks),
                wider=sum(wider(b, m, OLD) for b in banks),
            )


def tail_check(tagged, pairs):
    """Match the supplementary replay of mix57 to all three archived hit counts."""
    with (rule.OUT / "tail.csv").open(newline="") as file:
        data = list(csv.DictReader(file))
    by_id = {key(r, diagnostic.IDENTITY): r for r in data}
    names = ("detected", "undetected", "false_alarm", "quiet")
    if len(by_id) != len(data):
        raise ArithmeticError("Duplicate sparse diagnostics")
    for r in tagged:
        if r["source"] != "mix57":
            if int(r["sparse"]) > 0:
                raise ArithmeticError("Unexpected sparse case outside mix57")
            continue
        k = key(r, diagnostic.IDENTITY)
        d = by_id.pop(k)
        if (
            int(d["detected"]) != int(r["applied_true"])
            or int(d["undetected"]) != int(r["still_sparse"])
            or int(d["false_alarm"]) + int(d["detected"]) != int(r["applied"])
            or sum(int(d[n]) for n in names) != int(r["trials"])
        ):
            raise ArithmeticError(("supplementary labels", k))
        for m in (*batch.MAIN, "trim_only"):
            if sum(int(d[n + "_" + m]) for n in names) != int(pairs[key(r)][m]["hits"]):
                raise ArithmeticError(("supplementary coverage", k, m))
        yield k, d
    if by_id:
        raise ArithmeticError("Extra sparse diagnostics")


def losses(tagged, pairs):
    table = dict(tail_check(tagged, pairs))
    for tag, rows in subsets(tagged):
        counts = totals(rows)
        details = [table[key(r, diagnostic.IDENTITY)] for r in rows if r["source"] == "mix57"]
        for method in (*batch.MAIN, "trim_only"):
            hits = sum(int(r[n + "_" + method]) for r in details for n in ("detected", "undetected"))
            counts[method + "_sparse_hits"] = hits
            counts[method + "_sparse_pct"] = percent(hits, counts["sparse"])
            counts[method + "_unflagged_sparse_pct"] = percent(
                sum(int(r["undetected_" + method]) for r in details), counts["still_sparse"]
            )
        counts["expected_sparse_pct"] = (
            sum(float(r["exact_sparse_pct"]) * int(r["trials"]) for r in details) / counts["trials"]
        )
        counts["observed_sparse_pct"] = percent(counts["sparse"], counts["trials"])
        yield dict(**tag, **counts)


def main():
    batch.verify()
    paired("cost", KEY)
    guards = paired("guards", CELL)
    cells = paired("cells", CELL)
    pairs = {k: b for k, b in cells.items() if b[OLD]["supported"] == "1"}
    signals = list(matched_signals(pairs))
    tagged = list(classified(guards, signals))
    batch.write("summary", summary(pairs))
    batch.write("changes", comparisons(pairs))
    batch.write("history", summary(guards))
    batch.write("detector", detector(signals))
    batch.write("cohorts", cohorts(pairs, tagged))
    batch.write("losses", losses(tagged, pairs))
    print(len(pairs), "supported pairs,", len(signals), "mixed paid cells")


if __name__ == "__main__":
    main()
