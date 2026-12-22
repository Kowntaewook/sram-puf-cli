"""Check paired endpoints and schedules and track the fixed stream 15 cohorts."""

from collections import defaultdict
from statistics import fmean

import equal48 as rule
import equal48_batch as batch
import lower48 as prior_rule
from external51_batch import groupby
from gate48_audit import paired_mcse
from lower48_audit import MIXED, detector, difference, uid
from upper48_audit import CELL, KEY, avg, key, percent, wider

OLD, *MODES = batch.MAIN
ALL = (*batch.MAIN, *batch.design.CONTROLS)
BANDS = batch.design.BANDS
REFS = batch.design.REFERENCE
SIDES = ("low", "high")
CONTROL = {"equal48": ("low_only", "high_only"), "compact": ("compact_low", "compact_high")}
WATCH = {"new_47": ("legacy51", "new_47", "0.2"), "new_50": ("legacy51", "new_50", "0.5")}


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
        if row["repeat"] == "15" and row["method"] in ("lower48", "risk48", "limit48"):
            k = key(row, fields)
            # Nonmixed runs store one historical path. Check its values against
            # every previous alias, including risk48, under the earlier label.
            historical_method = row["method"] if row["source"] in MIXED else OLD
            if dict(banks[k][historical_method], method=row["method"]) != row:
                raise ArithmeticError(("previous run", view, k))
            historical.add(k)
    if historical != {k for k, b in banks.items() if b[OLD]["repeat"] != "16"}:
        raise ArithmeticError("Incomplete replay")
    by_stream = {"15": {}, "16": {}}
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
    if by_stream["15"] != by_stream["16"]:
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
        for mode in MODES:
            w0, w1 = [avg(banks, m, "width_pp") for m in (OLD, mode)]
            yield dict(
                **tag,
                method=mode,
                cells=len(banks),
                narrower=sum(wider(b, OLD, mode) for b in banks),
                wider=sum(wider(b, mode, OLD) for b in banks),
                coverage_decreased=sum(int(b[mode]["hits"]) < int(b[OLD]["hits"]) for b in banks),
                coverage_increased=sum(int(b[mode]["hits"]) > int(b[OLD]["hits"]) for b in banks),
                old_width_pp=w0,
                width_pp=w1,
                reduction_pct=100 * (1 - w1 / w0) if w0 else "",
                old_excess_pp=avg(banks, OLD, "excess_pp"),
                excess_pp=avg(banks, mode, "excess_pp"),
                missed=sum(float(b[mode]["coverage_pct"]) < 95 for b in banks),
                lower_missed=sum(float(b[mode]["low_pct"]) < 95 for b in banks),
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


def matched_signals(pairs):
    replay = {key(r): r for r in prior_rule.read("signals") if r["repeat"] == "15"}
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
        if row["repeat"] == "15":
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
            for field in fields:
                if row[field] != int(previous[field]):
                    raise ArithmeticError(("replay", k, field))
            for m in ("limit48", "risk48", OLD):
                for side in SIDES:
                    for sub in ("", "sparse_"):
                        name = f"{m}_{sub}{side}"
                        if row[name] != int(previous[name]):
                            raise ArithmeticError(("replay miss", k, name))
                        for b in BANDS:
                            label = f"{b}_{m}_{sub or 'all_'}{side}"
                            if row[f"{b}_{name}"] != int(previous[label]):
                                raise ArithmeticError(("replay band", k, label))
        for m in ALL:
            if row[m + "_low"] + row[m + "_high"] + int(bank[m]["hits"]) != n or int(bank[m]["trials"]) != n:
                raise ArithmeticError(("coverage", k, m))
            if row[m + "_sparse_low"] + row[m + "_sparse_high"] > row["sparse"]:
                raise ArithmeticError(("sparse counts", k, m))
        if (
            row["eligible"] != n
            or sum(row[b + "_all"] for b in BANDS) != n
            or sum(row[b + "_sparse"] for b in BANDS) != row["sparse"]
        ):
            raise ArithmeticError(("incomplete split", k))
        for sub in ("", "sparse_"):
            for side in SIDES:
                suffix = "_" + sub + side
                for m in REFS:
                    if sum(row[b + "_" + m + suffix] for b in BANDS) != row[m + suffix]:
                        raise ArithmeticError(("band mismatch", k, m))
                for mode in MODES:
                    pre = mode + "_" + sub
                    lost = row[pre + "lost_" + side]
                    saved = row[pre + "saved_" + side]
                    if (
                        row[mode + suffix] - row[OLD + suffix] != lost - saved
                        or saved > row[OLD + suffix]
                        or lost > row[mode + suffix]
                    ):
                        raise ArithmeticError(("paired count", k, mode, suffix))
                    for ctrl, which in zip(CONTROL[mode], SIDES, strict=True):
                        if row[ctrl + suffix] != row[(mode if which == side else OLD) + suffix]:
                            raise ArithmeticError(("single endpoint", k, ctrl, suffix))
                    if row["boards"] != 48 and (
                        lost or saved or bank[OLD]["width_pp"] != bank[mode]["width_pp"]
                    ):
                        raise ArithmeticError(("other board count", k, mode))
        yield row
    if replay or seen != {k for k, b in pairs.items() if "limit48" in b and b[OLD]["group"] != "natural"}:
        raise ArithmeticError("Missing events")


def frozen_groups():
    labels = {}
    for r in prior_rule.read("conditions"):
        if r["repeat"] != "15" or not int(r["sparse"]):
            continue
        before = difference(r, "risk48")
        after = difference(r, OLD)
        inc = abs(after) - abs(before)
        if uid(r) in labels:
            raise ArithmeticError("Duplicate key")
        labels[uid(r)] = (("lower49" if after > 0 else "upper52") if inc > 0 else "other195", inc)
    if [sum(v[0] == g for v in labels.values()) for g in ("lower49", "upper52", "other195")] != [49, 52, 195]:
        raise ArithmeticError("Wrong cohort")
    return labels


def subsets(rows):
    for tag, part in groupby(rows, ("repeat",)):
        yield dict(**tag, subset="all"), part
        for source in ("legacy51", "mix57"):
            yield dict(**tag, subset=source), [r for r in part if r["source"] == source]
        for name in ("worse101", "lower49", "upper52", "other195"):
            keep = {"lower49", "upper52"} if name == "worse101" else {name}
            yield dict(**tag, subset=name), [r for r in part if r["subset"] in keep]
        for label, w in WATCH.items():
            yield dict(**tag, subset=label), [r for r in part if uid(r) == w]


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
        for m in MODES:
            c[m + "_gap_change_pp"] = percent(abs(difference(r, m)) - abs(difference(r, OLD)), n)
            for action in ("lost", "saved"):
                for side in SIDES:
                    k = f"{m}_{action}_{side}"
                    c[k] = r[k]
        yield c


def losses(rows):
    for tag, part in subsets(rows):
        for name in MODES:
            c = {}
            for sub in ("", "sparse_"):
                n = sum(r["sparse" if sub else "trials"] for r in part)
                c["sparse" if sub else "trials"] = n
                for side in SIDES:
                    for label in ("saved", "lost"):
                        field = sub + label + "_" + side
                        c[field] = sum(r[name + "_" + field] for r in part)
                    c[sub + "net_" + side] = c[sub + "lost_" + side] - c[sub + "saved_" + side]
                c[sub + "coverage_delta_pp"] = percent(-c[sub + "net_low"] - c[sub + "net_high"], n)
            for side in (*SIDES, "both"):
                values = [
                    dict(
                        trials=r["trials"],
                        **{
                            ("gained" if a == "saved" else "lost"): sum(
                                r[f"{name}_{a}_{s}"] for s in SIDES if side in (s, "both")
                            )
                            for a in ("saved", "lost")
                        },
                    )
                    for r in part
                ]
                c[side + "_mcse_pp"] = paired_mcse(values)
            yield dict(**tag, method=name, **c)


def mechanism(rows):
    """Attribute prior lower48 misses at fixed sampling weights, and audit the selected gap signs."""
    for tag, part in subsets(rows):
        before = [difference(r, "risk48") for r in part if r["sparse"]]
        after = [difference(r, OLD) for r in part if r["sparse"]]
        steps = [abs(y) - abs(x) for x, y in zip(before, after, strict=True)]
        c = {
            "nonempty": len(before),
            "increases": sum(v > 0 for v in steps),
            "one": sum(v == 1 for v in steps),
            "two": sum(v == 2 for v in steps),
            "same_direction": sum(x * y > 0 for x, y in zip(before, after, strict=True)),
            "from_tie": sum(x == 0 and y != 0 for x, y in zip(before, after, strict=True)),
            "flipped": sum(x * y < 0 for x, y in zip(before, after, strict=True)),
        }
        for side in SIDES:
            n = sum(r[OLD + "_" + side] for r in part)
            c[side + "_count"] = n
            for field in ("sampling", "reading", "margin", "equal48_margin", "compact_margin"):
                c[f"{side}_{field}_mean_pp"] = sum(r[f"{side}_{field}_sum"] for r in part) / n if n else ""
            for term in ("both", "sampling_alone", "reading_alone"):
                c[f"{side}_{term}"] = sum(r[f"{side}_{term}"] for r in part)
        yield dict(**tag, **c)


def protection(rows):
    for tag, part in subsets(rows):
        for b in BANDS:
            names = [k for k in part[0] if k.startswith(b + "_")]
            yield dict(**tag, band=b, **{k[len(b) + 1 :]: sum(r[k] for r in part) for k in names})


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
    for ref in ("limit48", "risk48", OLD):
        changes = [abs(difference(r, m, rare)) - abs(difference(r, ref, rare)) for r in valid]
        c["better_vs_" + ref] = sum(x < 0 for x in changes)
        c["worse_vs_" + ref] = sum(x > 0 for x in changes)
        c["equal_vs_" + ref] = sum(x == 0 for x in changes)
    return c


def balance(rows, pairs, history):
    for tag, part in subsets(rows):
        if history and tag["subset"] in ("legacy51", "mix57", *WATCH):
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
    labels = frozen_groups()
    for r in rows:
        r["subset"], r["historical_increase"] = labels.get(uid(r), ("empty", ""))
    for _, part in groupby(rows, ("repeat",)):
        if {uid(r) for r in part if r["sparse"]} != set(labels):
            raise ArithmeticError("Sparse support changed")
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
