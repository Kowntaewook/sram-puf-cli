"""Audit paired estimates, billing, detector tradeoffs and prior cohorts without raw inputs."""

from collections import defaultdict
from math import sqrt

import blend48
import gate48 as rule
import gate48_batch as batch
import upper48
from external51_batch import groupby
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
    for row in upper48.read(view):
        if row["method"] == OLD:
            k = key(row, fields)
            if banks[k][OLD] != row:
                raise ArithmeticError(("previous run", view, k))
            historical.add(k)
    if historical != {k for k, b in banks.items() if b[OLD]["repeat"] != "6"}:
        raise ArithmeticError("Incomplete replay")
    for k, bank in banks.items():
        ref = bank[OLD]
        expected = set(batch.MAIN)
        if ref["repeat"] in ("5", "6") and ref["source"] in MIXED:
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
    prior = {key(r): r for r in upper48.read("signals") if r["repeat"] == "5" and r["group"] == "paid"}
    seen = set()
    for row in rule.read("signals"):
        k = key(row)
        if k in seen or row["group"] != "paid" or row["stop"] != row["boards"]:
            raise ArithmeticError(("duplicate or invalid paid event", k))
        seen.add(k)
        if row["repeat"] == "5":
            p = prior.pop(k)
            for f in ("trials", "eligible", "sparse", "raw", "raw_true", "alert_rescued", "alert_lost"):
                if row[f] != p[{"raw": "alerts", "raw_true": "true_alerts"}.get(f, f)]:
                    raise ArithmeticError(("detector replay", k, f))
        bank = pairs[k]
        hits = {m: int(r["hits"]) for m, r in bank.items()}
        x = {f: int(v) for f, v in row.items() if f not in (*CELL, "phase", "boards")}
        if (
            hits[OLD] - hits["no_alert"] != x["alert_rescued"] - x["alert_lost"]
            or hits[NEW] - hits[OLD] != x["gained"] - x["lost"]
            or hits["gate_only"] - hits[NEW] != x["cut_low"] + x["cut_high"]
            or hits[OLD] - hits["cuts_only"] != hits["gate_only"] - hits[NEW]
            or x["gained"] != x["restored"]
            or x["lost"] != x["forgone"] + x["cut_low"] + x["cut_high"]
        ):
            raise ArithmeticError(("transitions", k))
        if int(row["boards"]) in rule.ENABLED:
            if hits["gate_only"] != hits[OLD] or x["raw"] != x["applied"]:
                raise ArithmeticError(("enabled", k))
        elif (
            hits["gate_only"] != hits["no_alert"]
            or x["applied"]
            or x["restored"] != x["alert_lost"]
            or x["forgone"] != x["alert_rescued"]
        ):
            raise ArithmeticError(("disabled", k))
        yield row
    if prior or seen != {k for k, b in pairs.items() if "no_alert" in b and b[OLD]["group"] == "paid"}:
        raise ArithmeticError("Missing signals")


def paired_mcse(rows):
    """SE in pp of the equal-cell coverage change from paired random assignments alone."""
    var = 0.0
    for r in rows:
        n, gain, loss = (int(r[k]) for k in ("trials", "gained", "lost"))
        # D equals -1, 0 or +1 for each paired assignment. Sum D^2 = gain + loss.
        var += (gain + loss - (gain - loss) ** 2 / n) / (n * (n - 1))
    return 100 * sqrt(var) / len(rows)


def detector(signals):
    for dims in ((), ("boards",), ("source",), ("source", "boards")):
        for tag, rows in groupby(signals, ("repeat", *dims)):
            counts = {k: sum(int(r[k]) for r in rows) for k in rows[0] if k not in (*CELL, "phase", "boards")}
            out = {"source": "all", "boards": "all", "cells": len(rows)}
            out.update(tag)
            delta = [int(r["alert_rescued"]) - int(r["alert_lost"]) for r in rows]
            out.update(
                **counts,
                positive=sum(v > 0 for v in delta),
                negative=sum(v < 0 for v in delta),
                tied=delta.count(0),
                gate_only_net=counts["restored"] - counts["forgone"],
                final_net=counts["gained"] - counts["lost"],
                paired_delta_pp=percent(counts["gained"] - counts["lost"], counts["trials"]),
                paired_mcse_pp=paired_mcse(rows),
                prevalence_pct=percent(counts["sparse"], counts["eligible"]),
            )
            for f in ("raw", "applied"):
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
            "wider_than_upper48": sum(wider(b, NEW, OLD) for b in rows),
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
        fresh = pairs[key(dict(r, repeat="6", panel="confirm_extra"))]
        out = {f: r[f] for f in (*CELL, "required", "prior_six")}
        for m in batch.MAIN:
            out[m + "_hits"] = prev[m]["hits"]
            for label, bank in (("past", prev), ("fresh", fresh)):
                for f in ("coverage_pct", "low_pct", "width_pp"):
                    out[f"{label}_{m}_{f}"] = bank[m][f]
        yield out


def tradeoffs(pairs, signals):
    """Descriptive only. Select by realized change in mean width, never by prediction inputs."""
    groups = defaultdict(list)
    for row in signals:
        if row["boards"] != "48":
            continue
        bank = pairs[key(row)]
        label = "wider" if wider(bank, NEW, OLD) else ("narrower" if wider(bank, OLD, NEW) else "same")
        for source in (row["source"], "all"):
            groups[row["repeat"], source, label].append(row)
    for (rep, source, label), rows in sorted(groups.items()):
        banks = [pairs[key(r)] for r in rows]
        out = {
            "repeat": rep,
            "source": source,
            "boards": 48,
            "change": label,
            "cells": len(rows),
            "raw_pct": percent(sum(int(r["raw"]) for r in rows), sum(int(r["eligible"]) for r in rows)),
        }
        for m in (OLD, "gate_only", "cuts_only", NEW):
            for f in ("coverage_pct", "width_pp"):
                out[m + "_" + f] = avg(banks, m, f)
        yield out


def main():
    batch.verify()
    paired("cost", KEY)
    all_banks = paired("cells", CELL)
    pairs = {k: b for k, b in all_banks.items() if b[OLD]["supported"] == "1"}
    signals = list(matched_signals(pairs))
    batch.write("detector", detector(signals))
    batch.write("changes", comparisons(pairs))
    batch.write("summary", summary(pairs))
    batch.write("events", events(pairs))
    batch.write("widths", widths(pairs))
    batch.write("tradeoffs", tradeoffs(pairs, signals))
    print(len(pairs), "supported pairs,", len(signals), "conditional paid signal rows")


if __name__ == "__main__":
    main()
