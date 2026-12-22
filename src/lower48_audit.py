"""Reconcile paired schedules, estimate errors and lower losses using only published aggregates."""

from collections import defaultdict
from statistics import fmean

import lower48 as rule
import lower48_batch as batch
import risk48 as prior_rule
from external51_batch import groupby
from gate48_audit import paired_mcse
from upper48_audit import CELL, KEY, avg, key, percent, wider

MIXED = ("legacy51", "mix57", "mix66")
OLD, NEW = batch.MAIN
ALL = (*batch.MAIN, *batch.design.CONTROLS)
BANDS = batch.design.BANDS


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
        if row["repeat"] == "14" and row["method"] == OLD:
            k = key(row, fields)
            if banks[k][OLD] != row:
                raise ArithmeticError(("previous run", view, k))
            historical.add(k)
    if historical != {k for k, b in banks.items() if b[OLD]["repeat"] != "15"}:
        raise ArithmeticError("Incomplete replay")
    by_stream = {"14": {}, "15": {}}
    for bank in banks.values():
        row = bank[OLD]
        identity = key(row, [f for f in fields if f not in ("panel", "repeat")])
        table = by_stream[row["repeat"]]
        if identity in table:
            raise ArithmeticError(("duplicate design", view, identity))
        table[identity] = (
            row["phase"],
            row["trials"],
            row.get("supported"),
            row.get("family"),
            row.get("pilot_triples"),
        )
    if by_stream["14"] != by_stream["15"]:
        raise ArithmeticError(("different planned cells or support", view))
    for k, bank in banks.items():
        ref = bank[OLD]
        expected = set(batch.MAIN)
        if ref["source"] in MIXED:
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
        if ref["source"] not in MIXED:
            check = set(ref) - {"method"}
        for m, r in bank.items():
            if any(ref[f] != r[f] for f in check):
                raise ArithmeticError(("pair", view, m, k))
    print(view, len(banks), "matched,", len(historical), "historical")
    return banks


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


def matched_signals(pairs):
    replay = {key(r): r for r in prior_rule.read("signals") if r["repeat"] == "14"}
    seen = set()
    for raw in rule.read("signals"):
        k = key(raw)
        if (
            k in seen
            or raw["group"] not in ("stops", "paid")
            or (raw["group"] == "paid" and raw["boards"] != raw["stop"])
        ):
            raise ArithmeticError(("invalid event", k))
        seen.add(k)
        bank = pairs[k]
        row = {
            f: (v if f in (*CELL, "phase") else float(v) if f.endswith("_sum") else int(v))
            for f, v in raw.items()
        }
        n = row["trials"]
        if row["repeat"] == "14":
            previous = replay.pop(k)
            fields = (
                "boards",
                "trials",
                "sparse",
                "eligible",
                "model",
                "protected",
                "applied",
                "applied_true",
            )
            aliases = {
                "past": "new_low",
                "past_saved": "saved_low",
                "upper_gained": "saved_high",
                "upper_lost": "new_high",
            }
            for label, old, sparse in ((OLD, "total", "new"), ("limit48", "old", "old")):
                for side in ("low", "high"):
                    aliases[f"{label}_{side}"] = f"{old}_{side}"
                    aliases[f"{label}_sparse_{side}"] = f"sparse_{sparse}_{side}"
                    for b in BANDS:
                        aliases[f"{b}_{label}_sparse_{side}"] = f"{b}_{sparse}_{side}"
            for field in (*fields, *aliases):
                if row[field] != int(previous[aliases.get(field, field)]):
                    raise ArithmeticError(("historical mismatch", k, field))
        for m in ALL:
            if row[m + "_low"] + row[m + "_high"] + int(bank[m]["hits"]) != n or int(bank[m]["trials"]) != n:
                raise ArithmeticError(("coverage", k, m))
            if row[m + "_sparse_low"] + row[m + "_sparse_high"] > row["sparse"]:
                raise ArithmeticError(("sparse counts", k, m))
            if m != "limit48" and any(
                row[m + suffix] != row[OLD + suffix] for suffix in ("_high", "_sparse_high")
            ):
                raise ArithmeticError(("changed upper", k, m))
        for m in ("limit48", OLD, NEW):
            for side in ("low", "high"):
                for subset in ("all", "sparse"):
                    name = m + ("_" if subset == "all" else "_sparse_") + side
                    if sum(row[f"{b}_{m}_{subset}_{side}"] for b in BANDS) != row[name]:
                        raise ArithmeticError(("band count", k, name))
        for sub in ("", "sparse_"):

            def delta(m, side, sub=sub, row=row):
                return row[f"{m}_{sub}{side}"] - row[f"{OLD}_{sub}{side}"]

            if delta(NEW, "low") != row[sub + "lost"] - row[sub + "gained"] or delta(
                "restore", "low"
            ) != delta("limit48", "low"):
                raise ArithmeticError(("paired counts", k, sub))
            for m, b in (("quiet_restore", "quiet"), ("free_restore", "unprotected")):
                scope = "sparse" if sub else "all"
                if delta(m, "low") != row[f"{b}_limit48_{scope}_low"] - row[f"{b}_{OLD}_{scope}_low"]:
                    raise ArithmeticError(("restoration", k, sub, m))
        if (
            row[OLD + "_low"] - row["limit48_low"] != row["past"] - row["past_saved"]
            or row[OLD + "_high"] - row["limit48_high"] != row["upper_lost"] - row["upper_gained"]
            or sum(row[b + "_all"] for b in BANDS) != n
            or row["past_restored"] > min(row["past"], row["gained"])
            or row["eligible"] != n
            or (
                row["boards"] != 48
                and (row["lost"] or row["gained"] or bank[OLD]["width_pp"] != bank[NEW]["width_pp"])
            )
        ):
            raise ArithmeticError(("paired invariant", k))
        yield row
    if replay or seen != {k for k, b in pairs.items() if "limit48" in b and b[OLD]["group"] != "natural"}:
        raise ArithmeticError("Missing events")


def sparse_table(signals, pairs):
    for dims in ((), ("stop",), ("source",), ("source", "stop")):
        for tag, rows in groupby(signals, ("repeat", "group", *dims)):
            valid = [r for r in rows if r["sparse"]]
            trials = sum(r["sparse"] for r in valid)
            for m in ALL:
                counts = [r["sparse"] - r[m + "_sparse_low"] - r[m + "_sparse_high"] for r in valid]
                cover = [percent(c, r["sparse"]) for c, r in zip(counts, valid, strict=True)]
                bounds = [
                    batch.base.prev.m3.lower(c, r["sparse"], int(pairs[key(r)][OLD]["family"]))
                    for c, r in zip(counts, valid, strict=True)
                ]
                yield dict(
                    {"source": "all", "stop": "all", **tag},
                    method=m,
                    cells=len(rows),
                    nonempty=len(valid),
                    empty=len(rows) - len(valid),
                    trials=trials,
                    hits=sum(counts),
                    pooled_pct=percent(sum(counts), trials),
                    mean_pct=fmean(cover) if valid else "",
                    minimum_pct=min(cover, default=""),
                    min_lower_pct=min(bounds, default=""),
                    missed=sum(x < 95 for x in cover),
                    lower_missed=sum(x < 95 for x in bounds),
                    width_pp=sum(r[m + "_sparse_width_sum"] for r in valid) / trials if trials else "",
                )


def detector(paid):
    for dims in ((), ("boards",), ("source",), ("source", "boards")):
        for tag, rows in groupby(paid, ("repeat", *dims)):
            totals = {
                f: sum(r[f] for r in rows)
                for f in ("trials", "model", "protected", "applied", "applied_true", "sparse")
            }
            tp = totals["applied_true"]
            yield {
                "source": "all",
                "boards": "all",
                **tag,
                **totals,
                "fp": totals["applied"] - tp,
                "fn": totals["sparse"] - tp,
                "precision_pct": percent(tp, totals["applied"]),
                "recall_pct": percent(tp, totals["sparse"]),
            }


def uid(r):
    return r["source"], r["scenario"], r["target"]


def difference(r, m, rare=True):
    k = m + ("_sparse_" if rare else "_")
    return int(r[k + "low"]) - int(r[k + "high"])


def frozen_groups():
    groups = {}
    for r in prior_rule.read("conditions"):
        if r["repeat"] != "14" or not int(r["sparse"]):
            continue
        old = difference(r, "limit48")
        now = difference(r, OLD)
        inc = abs(now) - abs(old)
        label = ("lower61" if now > 0 else "upper36") if inc > 0 else "other199"
        if uid(r) in groups:
            raise ArithmeticError("Duplicate historical key")
        groups[uid(r)] = label, inc
    counts = [sum(v[0] == name for v in groups.values()) for name in ("lower61", "upper36", "other199")]
    if counts != [61, 36, 199]:
        raise ArithmeticError("Unexpected historical selection")
    return groups


def subsets(rows):
    for rep, part in groupby(rows, ("repeat",)):
        yield {**rep, "subset": "all"}, part
        for source in ("legacy51", "mix57"):
            yield {**rep, "subset": source}, [r for r in part if r["source"] == source]
        for tag in ("worse97", "lower61", "upper36", "other199"):
            keep = {"lower61", "upper36"} if tag == "worse97" else {tag}
            yield {**rep, "subset": tag}, [r for r in part if r["subset"] in keep]


def conditions(rows, pairs):
    for r in rows:
        n = r["sparse"]
        c = {
            k: r[k]
            for k in (
                "repeat",
                "source",
                "scenario",
                "target",
                "boards",
                "trials",
                "sparse",
                "subset",
                "historical_increase",
                "past",
                "past_saved",
                "past_restored",
                "gained",
                "lost",
                "sparse_gained",
                "sparse_lost",
            )
        }
        for m in ALL:
            for field in ("low", "high", "sparse_low", "sparse_high"):
                c[m + "_" + field] = r[m + "_" + field]
            c[m + "_width_pp"] = pairs[key(r)][m]["width_pp"]
            c[m + "_gap_pp"] = percent(abs(difference(r, m, False)), r["trials"])
            c[m + "_sparse_gap_pp"] = percent(abs(difference(r, m)), n)
            c[m + "_sparse_coverage_pct"] = percent(n - r[m + "_sparse_low"] - r[m + "_sparse_high"], n)
            c[m + "_sparse_width_pp"] = r[m + "_sparse_width_sum"] / n if n else ""
        for ref in (OLD, "limit48"):
            c["gap_change_vs_" + ref + "_pp"] = percent(abs(difference(r, NEW)) - abs(difference(r, ref)), n)
        yield c


def losses(rows):
    for tag, part in subsets(rows):
        fields = (
            "trials",
            "sparse",
            "past",
            "past_saved",
            "past_restored",
            "past_sparse",
            "past_both",
            "past_reading_alone",
            "past_positive_match",
            "past_floor",
            "gained",
            "lost",
            "sparse_gained",
            "sparse_lost",
            "upper_gained",
            "upper_lost",
        )
        c = {field: sum(r[field] for r in part) for field in fields}
        for term in ("sampling", "reading", "base_margin", "old_margin", "new_margin"):
            c["past_" + term + "_mean_pp"] = (
                sum(r["past_" + term + "_sum"] for r in part) / c["past"] if c["past"] else ""
            )
        yield dict(
            **tag,
            **c,
            historical_net=c["past"] - c["past_saved"],
            net=c["lost"] - c["gained"],
            upper_net_vs_limit=c["upper_lost"] - c["upper_gained"],
            lower_delta_pp=percent(c["lost"] - c["gained"], c["trials"]),
            mcse_pp=paired_mcse(part),
            sparse_net=c["sparse_lost"] - c["sparse_gained"],
        )


def protection(rows):
    for tag, part in subsets(rows):
        for b in BANDS:

            def total(field, part=part, b=b):
                return sum(r[b + "_" + field] for r in part)

            n = total("all")
            c = {
                k: total(k)
                for k in ("all", "sparse", "past", "past_saved", "past_restored", "lost", "gained")
            }
            for m in ("limit48", OLD, NEW):
                for sub in ("all", "sparse"):
                    for side in ("low", "high"):
                        f = f"{m}_{sub}_{side}"
                        c[f] = total(f)
            yield dict(
                **tag,
                band=b,
                **c,
                prior_change_pp=total("prior_change_sum") / n if n else "",
                change_pp=total("change_sum") / n if n else "",
            )


def mechanism(rows):
    """Endpoint substitutions and the sign of the sparse net gap, before taking absolute values."""
    for tag, part in subsets(rows):
        active = [r for r in part if r["sparse"]]
        before = [difference(r, "limit48") for r in active]
        after = [difference(r, OLD) for r in active]
        steps = [abs(y) - abs(x) for x, y in zip(before, after, strict=True)]
        low = [
            abs(r[OLD + "_sparse_low"] - r["limit48_sparse_high"]) > abs(x)
            for r, x in zip(active, before, strict=True)
        ]
        high = [abs(difference(r, "restore")) > abs(x) for r, x in zip(active, before, strict=True)]
        yield dict(
            **tag,
            nonempty=len(active),
            increases=sum(v > 0 for v in steps),
            one=sum(v == 1 for v in steps),
            two=sum(v == 2 for v in steps),
            same_direction=sum(x * y > 0 for x, y in zip(before, after, strict=True)),
            from_tie=sum(x == 0 and y != 0 for x, y in zip(before, after, strict=True)),
            flipped=sum(x * y < 0 for x, y in zip(before, after, strict=True)),
            lower_only_worse=sum(low),
            upper_only_worse=sum(high),
            both_worse=sum(l and h for l, h in zip(low, high, strict=True)),
            previous_low_net=sum(r[OLD + "_sparse_low"] - r["limit48_sparse_low"] for r in active),
            previous_high_net=sum(r[OLD + "_sparse_high"] - r["limit48_sparse_high"] for r in active),
        )


def metrics(part, m, pairs, rare):
    den = "sparse" if rare else "trials"
    suffix = "_sparse_" if rare else "_"
    valid = [r for r in part if r[den]]
    n = sum(r[den] for r in valid)
    l = sum(r[m + suffix + "low"] for r in valid)
    h = sum(r[m + suffix + "high"] for r in valid)
    gaps = [percent(abs(difference(r, m, rare)), r[den]) for r in valid]
    widths = [
        r[m + "_sparse_width_sum"] if rare else float(pairs[key(r)][m]["width_pp"]) * r[den] for r in valid
    ]
    c = {
        "cells": len(part),
        "nonempty": len(valid),
        "trials": n,
        "low": l,
        "high": h,
        "coverage_pct": percent(n - l - h, n),
        "width_pp": sum(widths) / n if n else "",
        "mean_gap_pp": fmean(gaps) if n else "",
        "max_gap_pp": max(gaps, default=""),
    }
    for ref in ("limit48", OLD):
        changes = [abs(difference(r, m, rare)) - abs(difference(r, ref, rare)) for r in valid]
        c["better_vs_" + ref] = sum(x < 0 for x in changes)
        c["worse_vs_" + ref] = sum(x > 0 for x in changes)
        c["equal_vs_" + ref] = sum(x == 0 for x in changes)
    return c


def balance(rows, pairs, history):
    for tag, part in subsets(rows):
        if history and tag["subset"] in ("legacy51", "mix57"):
            continue
        if not history and tag["subset"] not in ("all", "legacy51", "mix57"):
            continue
        for m in ALL:
            for rare in (True,) if history else (False, True):
                yield dict(
                    **tag, method=m, group="sparse" if rare else "all", **metrics(part, m, pairs, rare)
                )


def main():
    batch.verify()
    paired("cost", KEY)
    cells = paired("cells", CELL)
    pairs = {k: b for k, b in cells.items() if b[OLD]["supported"] == "1"}
    signals = list(matched_signals(pairs))
    paid = [r for r in signals if r["group"] == "paid"]
    rows = [r for r in paid if r["boards"] == 48]
    if (len(pairs), len(signals), len(rows)) != (8362, 6826, 1184):
        raise ArithmeticError("Unexpected event coverage")
    groups = frozen_groups()
    for r in rows:
        r["subset"], r["historical_increase"] = groups.get(uid(r), ("empty", ""))
    for _, part in groupby(rows, ("repeat",)):
        if {uid(r) for r in part if r["sparse"]} != set(groups):
            raise ArithmeticError("Sparse support changed. Inspect absent and newly nonempty cells.")
    for name, report in (
        ("conditions", conditions(rows, pairs)),
        ("summary", summary(pairs)),
        ("changes", comparisons(pairs)),
        ("sparse", sparse_table(signals, pairs)),
        ("detector", detector(paid)),
        ("history", balance(rows, pairs, True)),
        ("mechanism", mechanism(rows)),
        ("balance", balance(rows, pairs, False)),
        ("protection", protection(rows)),
        ("losses", losses(rows)),
    ):
        batch.write(name, report)
    print(len(pairs), "supported pairs,", len(rows), "paid 48-board cells across both streams")


if __name__ == "__main__":
    main()
