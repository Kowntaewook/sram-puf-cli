"""Audit paired estimates, billing, detector tradeoffs and prior cohorts without raw inputs."""

from collections import defaultdict
from statistics import fmean

import blend48
import duet48 as rule
import duet48_batch as batch
import gate48 as prior_rule
import upper48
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
    for row in prior_rule.read(view):
        if row["method"] == OLD:
            k = key(row, fields)
            if banks[k][OLD] != row:
                raise ArithmeticError(("previous run", view, k))
            historical.add(k)
    if historical != {k for k, b in banks.items() if b[OLD]["repeat"] != "7"}:
        raise ArithmeticError("Incomplete replay")
    for k, bank in banks.items():
        ref = bank[OLD]
        expected = set(batch.MAIN)
        if ref["repeat"] in ("5", "6", "7") and ref["source"] in MIXED:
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
        for m, r in bank.items():
            if any(ref[f] != r[f] for f in check):
                raise ArithmeticError(("pair", view, m, k))
    print(view, len(banks), "matched,", len(historical), "historical")
    return banks


def matched_signals(pairs):
    prior = {key(r): r for r in prior_rule.read("signals")}
    seen = set()
    for r in rule.read("signals"):
        k = key(r)
        if k in seen or r["group"] != "paid" or r["stop"] != r["boards"]:
            raise ArithmeticError(("unexpected conditional row", k))
        seen.add(k)
        if r["repeat"] != "7":
            old = prior.pop(k)
            for name in (
                "trials",
                "eligible",
                "sparse",
                "raw",
                "before",
                "before_true",
                "cut_low",
                "cut_high",
            ):
                prev = {"before": "applied", "before_true": "applied_true"}.get(name, name)
                if old[prev] != r[name]:
                    raise ArithmeticError(("signal mismatch", k, name))
            if r["boards"] == "48" and old["restored"] != r["prior_loss"]:
                raise ArithmeticError(("old rescues", k))
        bank = pairs[k]
        hits = {m: int(v["hits"]) for m, v in bank.items()}
        if (
            hits[NEW] - hits[OLD] != int(r["gained"]) - int(r["lost"])
            or hits["alert_only"] - hits[OLD] != int(r["alert_help"])
            or hits[NEW] - hits["trim_only"] != int(r["alert_after_trim"])
            or int(r["new_low"]) + int(r["new_high"]) != int(r["lost"])
            or hits["gate_only"] - hits[OLD] != int(r["cut_low"]) + int(r["cut_high"])
        ):
            raise ArithmeticError(("transition counts", k))
        if r["boards"] != "48" and (hits[NEW] != hits[OLD] or r["before"] != r["applied"]):
            raise ArithmeticError(("changed earlier stop", k))
        yield r
    if prior or seen != {k for k, b in pairs.items() if "alert_only" in b and b[OLD]["group"] == "paid"}:
        raise ArithmeticError("Missing assignments")


def totals(rows):
    names = [k for k in rows[0] if k not in (*CELL, "phase", "boards") and not k.endswith("_mean")]
    counts = {k: sum(int(r[k]) for r in rows) for k in names}
    counts.update(
        restored=counts["low_restored"] + counts["high_restored"],
        not_restored=counts["cut_low"]
        + counts["cut_high"]
        - counts["low_restored"]
        - counts["high_restored"],
        net=counts["gained"] - counts["lost"],
        interaction=counts["alert_after_trim"] - counts["alert_help"],
        delta_pp=percent(counts["gained"] - counts["lost"], counts["trials"]),
        mcse_pp=paired_mcse(rows),
    )
    return counts


def detector(signals):
    for dims in ((), ("boards",), ("source",), ("source", "boards")):
        for tag, rows in groupby(signals, ("repeat", *dims)):
            counts = totals(rows)
            out = {"source": "all", "boards": "all", "cells": len(rows)}
            out.update(tag)
            out.update(counts)
            for f in ("before", "applied"):
                out[f + "_pct"] = percent(counts[f], counts["eligible"])
                out[f + "_precision_pct"] = percent(counts[f + "_true"], counts[f])
                out[f + "_recall_pct"] = percent(counts[f + "_true"], counts["sparse"])
                out[f + "_fpr_pct"] = percent(
                    counts[f] - counts[f + "_true"], counts["eligible"] - counts["sparse"]
                )
            yield out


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


def widths(pairs):
    prior = defaultdict(dict)
    for r in blend48.read("cells"):
        if r["supported"] == "1" and r["method"] in ("radius48", "blend48"):
            prior[key(r)][r["method"]] = r
    data = [dict(bank, **pairs[k]) for k, bank in prior.items() if wider(bank, "blend48", "radius48")]
    if len(data) != 2240:
        raise ArithmeticError("Wrong historical cohort")
    grouped = defaultdict(list)
    for bank in data:
        grouped[("all", "all")].append(bank)
        grouped[bank[OLD]["group"], bank[OLD]["stop"]].append(bank)
    for (group, stop), rows in sorted(grouped.items()):
        out = {
            "group": group,
            "stop": stop,
            "cells": len(rows),
            "wider_than_gate48": sum(wider(b, NEW, OLD) for b in rows),
        }
        for m in ("radius48", "blend48", OLD, NEW):
            out[m + "_width_pp"] = avg(rows, m, "width_pp")
            out[m + "_above_radius"] = sum(wider(b, m, "radius48") for b in rows)
            out[m + "_min_pct"] = min(float(b[m]["coverage_pct"]) for b in rows)
            out[m + "_lower_missed"] = sum(float(b[m]["low_pct"]) < 95 for b in rows)
        yield out


def events(pairs):
    rows = upper48.read("events")
    if len(rows) != 8:
        raise ArithmeticError("Missing historical events")
    for r in rows:
        prev = pairs[key(r)]
        fresh = pairs[key(dict(r, repeat="7", panel="independent_extra"))]
        out = {f: r[f] for f in (*CELL, "required", "prior_six")}
        for m in batch.MAIN:
            out[m + "_hits"] = prev[m]["hits"]
            for label, bank in (("past", prev), ("fresh", fresh)):
                for f in ("coverage_pct", "low_pct", "width_pp"):
                    out[f"{label}_{m}_{f}"] = bank[m][f]
        yield out


def window_map():
    windows = dict(zip(batch.base.prev.des.NAMES, batch.base.prev.WINDOWS, strict=True))
    windows.update({f"new_{i:02}": v for i, v in enumerate(batch.base.source.further(), 1)})
    return windows


def classified(pairs, signals):
    def identity(r):
        return key(r, ("source", "scenario", "target"))

    # Select the reported cohort from the earlier experiment, then carry identities forward.
    affected = {
        identity(r)
        for r in signals
        if r["repeat"] == "6" and r["boards"] == "48" and wider(pairs[key(r)], OLD, "upper48")
    }
    if len(affected) != 160:
        raise ArithmeticError("Expected the historical 160 wider cells")
    windows = window_map()
    for r in signals:
        if r["boards"] != "48":
            continue
        yield dict(
            r,
            cohort="wider160" if identity(r) in affected else "other432",
            first=int(0 in windows[r["scenario"]]),
        )


def neighbours(pairs, tagged):
    """Average all one-record swaps per index cell, before averaging over index cells."""
    windows = window_map()
    index = {(r["repeat"], r["source"], r["target"], r["scenario"]): r for r in tagged}

    def describe(r):
        bank = pairs[key(r)]
        return {
            "raw_pct": percent(int(r["raw"]), int(r["eligible"])),
            "share": float(r["share_mean"]),
            "peak": float(r["peak_mean"]),
            "lower_losses": int(r["cut_low"]),
            "upper_losses": int(r["cut_high"]),
            "gate_minus_upper_pp": float(bank[OLD]["width_pp"]) - float(bank["upper48"]["width_pp"]),
            "duet_minus_gate_pp": float(bank[NEW]["width_pp"]) - float(bank[OLD]["width_pp"]),
            "duet_coverage_pct": float(bank[NEW]["coverage_pct"]),
            "duet_low_pct": float(bank[NEW]["low_pct"]),
            "duet_width_pp": float(bank[NEW]["width_pp"]),
            "gate_width_pp": float(bank[OLD]["width_pp"]),
        }

    for (rep, s, t, name), r in index.items():
        if r["cohort"] != "wider160":
            continue
        near = [
            index[rep, s, t, alt]
            for alt, records in windows.items()
            if 0 in records and len(set(windows[name]) & set(records)) == 8
        ]
        if r["first"] or not near:
            raise ArithmeticError("Unexpected window composition")
        out = {
            "repeat": rep,
            "source": s,
            "target": t,
            "scenario": name,
            "boards": 48,
            "neighbours": len(near),
        }
        values = [describe(x) for x in near]
        for f, v in describe(r).items():
            out["index_" + f] = v
            out["matched_" + f] = fmean(a[f] for a in values)
        yield out


def aggregate(pairs, tagged):
    buckets = defaultdict(list)
    for r in tagged:
        for source in ("all", r["source"]):
            for cohort in ("all", r["cohort"]):
                buckets[r["repeat"], source, cohort].append(r)
    for (rep, source, cohort), rows in sorted(buckets.items()):
        banks = [pairs[key(r)] for r in rows]
        out = dict(
            repeat=rep,
            source=source,
            cohort=cohort,
            boards=48,
            cells=len(rows),
            first_present=sum(r["first"] for r in rows),
            raw_pct=percent(sum(int(r["raw"]) for r in rows), sum(int(r["eligible"]) for r in rows)),
            **{
                name: fmean(float(r[name]) for r in rows)
                for name in ("share_mean", "peak_mean", "agreement_mean")
            },
            wider_gate=sum(wider(b, NEW, OLD) for b in banks),
            wider_upper=sum(wider(b, NEW, "upper48") for b in banks),
            lower_fail=sum(float(b[NEW]["low_pct"]) < 95 for b in banks),
        )
        for method in ("upper48", "gate_only", OLD, "alert_only", "trim_only", NEW):
            for field in ("width_pp", "coverage_pct"):
                out[method + "_" + field] = avg(banks, method, field)
            out[method + "_min_pct"] = min(float(b[method]["coverage_pct"]) for b in banks)
            out[method + "_min_lower_pct"] = min(float(b[method]["low_pct"]) for b in banks)
        yield out


def losses(tagged):
    buckets = defaultdict(list)
    for r in tagged:
        base = {k: v for k, v in r.items() if k not in ("first", "cohort")}
        for source in ("all", r["source"]):
            for cohort in ("all", r["cohort"]):
                buckets[r["repeat"], source, cohort, "all"].append(base)
            buckets[r["repeat"], source, "all", r["target"]].append(base)
    for (rep, s, cohort, t), rows in sorted(buckets.items()):
        yield dict(repeat=rep, source=s, cohort=cohort, target=t, boards=48, cells=len(rows), **totals(rows))


def main():
    batch.verify()
    paired("cost", KEY)
    all_banks = paired("cells", CELL)
    pairs = {k: b for k, b in all_banks.items() if b[OLD]["supported"] == "1"}
    signals = list(matched_signals(pairs))
    tagged = list(classified(pairs, signals))
    batch.write("detector", detector(signals))
    batch.write("cohorts", aggregate(pairs, tagged))
    batch.write("losses", losses(tagged))
    batch.write("neighbours", neighbours(pairs, tagged))
    batch.write("changes", comparisons(pairs))
    batch.write("summary", summary(pairs))
    batch.write("events", events(pairs))
    batch.write("widths", widths(pairs))
    print(len(pairs), "supported pairs,", len(signals), "conditional paid signal rows")


if __name__ == "__main__":
    main()
