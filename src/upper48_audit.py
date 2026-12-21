"""Verify the paired replay, separate detector labels, and audit previous losses."""

from collections import defaultdict
from statistics import fmean

import blend48 as old
import upper48 as rule
import upper48_batch as batch
from blend48_audit import required
from external51_batch import groupby

KEY = ("panel", "source", "scenario", "repeat", "target")
CELL = (*KEY, "group", "stop")


def key(row, fields=CELL):
    return tuple(row[f] for f in fields)


def paired():
    prior = {key(r, KEY): r for r in old.read("cost") if r["method"] == "blend48"}
    bills = defaultdict(dict)
    for row in rule.read("cost"):
        bills[key(row, KEY)][row["method"]] = row
    for k, bank in bills.items():
        a, b = bank["blend48"], bank["upper48"]
        if int(b["peak"]) > 48 or any(a[x] != b[x] for x in a if x != "method"):
            raise ArithmeticError(("bill", k))
        if a["repeat"] != "5" and prior.pop(k) != a:
            raise ArithmeticError(("past cost", k))
    if prior:
        raise ArithmeticError("Missing historical bills")
    matched = defaultdict(dict)
    for r in rule.read("cells"):
        k = key(r)
        if r["method"] in matched[k]:
            raise ArithmeticError(("duplicate", k))
        matched[k][r["method"]] = r
    seen = set()
    for r in old.read("cells"):
        k = key(r)
        if r["method"] == "blend48":
            if matched[k]["blend48"] != r:
                raise ArithmeticError(("past outcomes", k))
            seen.add(k)
        elif r["method"] in ("pool_relief", "radius48"):
            matched[k][r["method"]] = r
    if seen != {k for k, bank in matched.items() if bank["blend48"]["repeat"] != "5"}:
        raise ArithmeticError("Unexpected replay cells")
    for k, bank in matched.items():
        a, b = bank["blend48"], bank["upper48"]
        if any(
            a[x] != b[x]
            for x in (
                "pilot_triples",
                "status",
                "supported",
                "trials",
                "invalid",
                "ordinary",
                "family",
                "truth_pct",
                "bias_pp",
                "abs_bias_pp",
                "rmse_pp",
            )
        ):
            raise ArithmeticError(("mismatch", k))
        if (
            "equal_width" in bank
            and b["width_pp"]
            and abs(float(b["width_pp"]) - float(bank["equal_width"]["width_pp"])) > 1e-12
        ):
            raise ArithmeticError(("equal width", k))
    print(len(matched), "cell pairs,", len(bills), "cost pairs verified")
    return {k: bank for k, bank in matched.items() if bank["blend48"]["supported"] == "1"}


def avg(rows, method, field):
    xs = [float(b[method][field]) for b in rows if method in b and b[method][field] != ""]
    return fmean(xs) if xs else ""


def wider(b, a, ref):
    return bool(
        b[a]["width_pp"]
        and b[ref]["width_pp"]
        and float(b[a]["width_pp"]) > float(b[ref]["width_pp"]) + 1e-12
    )


def changes(pairs):
    for tag, items in groupby([b["upper48"] for b in pairs.values()], ("panel", "source", "repeat", "group")):
        rows = [pairs[key(r)] for r in items]
        w0, w1 = (avg(rows, m, "width_pp") for m in batch.MAIN)
        yield dict(
            **tag,
            rows=len(rows),
            narrower=sum(wider(b, "blend48", "upper48") for b in rows),
            wider=sum(wider(b, "upper48", "blend48") for b in rows),
            old_width_pp=w0,
            width_pp=w1,
            reduction_pct=100 * (1 - w1 / w0) if w0 else "",
            old_coverage_pct=avg(rows, "blend48", "coverage_pct"),
            coverage_pct=avg(rows, "upper48", "coverage_pct"),
            old_excess_pp=avg(rows, "blend48", "excess_pp"),
            excess_pp=avg(rows, "upper48", "excess_pp"),
            missed=sum(float(b["upper48"]["coverage_pct"]) < 95 for b in rows),
            old_lower_missed=sum(float(b["blend48"]["low_pct"]) < 95 for b in rows),
            lower_missed=sum(float(b["upper48"]["low_pct"]) < 95 for b in rows),
        )


def widths(pairs):
    # The historical cohort is selected by outcomes. Fresh results are reported separately.
    previous = [b for b in pairs.values() if "radius48" in b]
    cohorts = defaultdict(list)
    for bank in previous:
        r = bank["blend48"]
        # Small censuses never add a guard. Keep their rows in both means.
        if "no_guard" not in bank:
            if r["target"]:
                raise ArithmeticError("Missing matched guard control")
            bank = dict(bank, no_guard=r)
        cat = "wider" if wider(bank, "blend48", "radius48") else "other"
        cohorts[(cat, "all", "all")].append(bank)
        cohorts[(cat, r["group"], r["stop"])].append(bank)
    if len(cohorts["wider", "all", "all"]) != 2240:
        raise ArithmeticError("Wrong reference group")
    for (cat, group, stop), rows in sorted(cohorts.items()):
        result = {
            "cohort": cat,
            "group": group,
            "stop": stop,
            "rows": len(rows),
            "legacy51": sum(b["blend48"]["source"] == "legacy51" for b in rows),
        }
        for m in ("radius48", "no_guard", "blend48", "upper48"):
            result[m + "_width_pp"] = avg(rows, m, "width_pp")
            result[m + "_coverage_pct"] = avg(rows, m, "coverage_pct")
            result[m + "_lower_misses"] = sum(float(b[m]["low_pct"]) < 95 for b in rows if m in b)
            result[m + "_above_radius"] = sum(wider(b, m, "radius48") for b in rows if m in b)
        yield result


def events(pairs):
    prior = {key(r) for r in old.read("misses")}
    for k, bank in pairs.items():
        r = bank["blend48"]
        if r["repeat"] == "5" or (
            k not in prior and not (r["group"] == "stops" and float(r["low_pct"]) < 95)
        ):
            continue
        fresh = pairs[key(dict(r, repeat="5", panel="validation_extra"))]
        target = required(int(r["trials"]), int(r["family"]))
        result = {f: r[f] for f in CELL}
        result.update(required=target, prior_six=int(k in prior))
        for method in ("radius48", "pool_relief", "blend48", "no_alert", "equal_width", "upper48"):
            result[method + "_hits"] = bank[method]["hits"]
        for which, records in (("past", bank), ("fresh", fresh)):
            for method in batch.MAIN:
                for field in ("coverage_pct", "low_pct", "width_pp"):
                    result[f"{which}_{method}_{field}"] = records[method][field]
        yield result


def percent(num, den):
    return 100 * num / den if den else ""


def detector(records):
    source = [r for r in records if r["repeat"] == "5" and r["group"] == "paid"]
    for dims in ((), ("source",), ("boards",), ("source", "boards"), ("panel", "source", "boards")):
        for tag, rows in groupby(source, dims):
            counts = {
                k: sum(int(r[k]) for r in rows)
                for k in rows[0]
                if k not in CELL and k not in ("phase", "boards")
            }
            out = {"panel": "all", "source": "all", "boards": "all", "cells": len(rows)}
            out.update(tag)
            yield dict(
                **out,
                **counts,
                alert_pct=percent(counts["alerts"], counts["eligible"]),
                prevalence_pct=percent(counts["sparse"], counts["eligible"]),
                precision_pct=percent(counts["true_alerts"], counts["alerts"]),
                recall_pct=percent(counts["true_alerts"], counts["sparse"]),
                none_recall_pct=percent(counts["none_alerts"], counts["none"]),
                upper_miss_recall_pct=percent(counts["upper_alerts"], counts["old_upper_misses"]),
            )


def main():
    batch.verify()
    pairs = paired()
    old_events = list(events(pairs))
    if len(old_events) != 8:
        raise ArithmeticError("Expected six prior rows and two distinct stop events")
    signals = rule.read("signals")
    lookup = {key(r): r for r in signals}
    for row in signals:
        bank = pairs[key(row)]
        for m, rescued, lost in (("blend48", "rescued", "lost"), ("no_alert", "alert_rescued", "alert_lost")):
            if int(bank["upper48"]["hits"]) - int(bank[m]["hits"]) != int(row[rescued]) - int(row[lost]):
                raise ArithmeticError("Incorrect directional counts")
    batch.write("changes", changes(pairs))
    batch.write("widths", widths(pairs))
    batch.write("events", old_events)
    batch.write("diagnosis", (lookup[key(r)] for r in old_events))
    batch.write("detector", detector(signals))


if __name__ == "__main__":
    main()
