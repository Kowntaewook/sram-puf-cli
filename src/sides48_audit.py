"""Audit paired estimates, billing, detector tradeoffs and prior cohorts without raw inputs."""

from collections import defaultdict
from statistics import fmean

import sides48 as rule
import sides48_batch as batch
import tailfit48 as prior_rule
from external51_batch import groupby
from gate48_audit import paired_mcse
from recover48_audit import classified, subsets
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
        if row["repeat"] == "10" and row["method"] == OLD:
            k = key(row, fields)
            if banks[k][OLD] != row:
                raise ArithmeticError(("previous run", view, k))
            historical.add(k)
    if historical != {k for k, b in banks.items() if b[OLD]["repeat"] != "11"}:
        raise ArithmeticError("Incomplete replay")
    by_stream = {"10": {}, "11": {}}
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
    if by_stream["10"] != by_stream["11"]:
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


BANDS = ("unprotected", "quiet", "alert")


def matched_signals(pairs):
    prior = {key(r): r for r in prior_rule.read("signals") if r["repeat"] == "10"}
    aliases = {
        "past": "new_low",
        "old_low": "total_low",
        "old_high": "total_high",
        "sparse_old": "sparse_new",
        "sparse_earlier": "sparse_old",
        "sparse_old_low": "sparse_new_low",
        "sparse_old_high": "sparse_new_high",
    }
    seen = set()
    for row in rule.read("signals"):
        k = key(row)
        if (
            k in seen
            or row["group"] not in ("stops", "paid")
            or (row["group"] == "paid" and row["boards"] != row["stop"])
        ):
            raise ArithmeticError(("duplicate or invalid signal", k))
        seen.add(k)
        bank = pairs[k]
        v = {f: int(x) for f, x in row.items() if f not in (*CELL, "phase") and not f.endswith("_sum")}
        if row["repeat"] == "10":
            orig = prior.pop(k)
            for field in (
                "trials",
                "eligible",
                "boards",
                "model",
                "protected",
                "applied",
                "applied_true",
                "sparse",
                *aliases,
            ):
                if v[field] != int(orig[aliases.get(field, field)]):
                    raise ArithmeticError(("historical event mismatch", k, field))
        hits = {m: int(b["hits"]) for m, b in bank.items()}
        for which, method in (("old", OLD), ("new", NEW)):
            for side in ("low", "high"):
                if sum(v[f"{band}_{which}_{side}"] for band in BANDS) != v[f"sparse_{which}_{side}"]:
                    raise ArithmeticError(("incomplete strata", k, which, side))
            if v[f"sparse_{which}"] + v[f"sparse_{which}_low"] + v[f"sparse_{which}_high"] != v["sparse"]:
                raise ArithmeticError(("sparse counts", k, method))
        if (
            v["eligible"] != v["trials"]
            or v["trials"] != int(bank[OLD]["trials"])
            or v["old_low"] + v["old_high"] + hits[OLD] != v["trials"]
            or v["total_low"] + v["total_high"] + hits[NEW] != v["trials"]
            or hits[NEW] - hits[OLD] != v["gained"] - v["lost"]
            or v["lost"] != v["new_low"] + v["new_high"]
            or v["gained"] != v["saved_low"] + v["saved_high"]
            or v["old_low"] - v["saved_low"] + v["new_low"] != v["total_low"]
            or v["old_high"] - v["saved_high"] + v["new_high"] != v["total_high"]
            or hits["lower_only"] != hits[OLD] - v["new_low"] + v["saved_low"]
            or hits["upper_only"] != hits[OLD] - v["new_high"] + v["saved_high"]
            or hits[OLD] - hits["no_buffer"] != v["old_buffer_hits"]
            or v["sparse_old"] - v["sparse_plain"] != v["sparse_buffer_hits"]
            or v["sparse_new"] - v["sparse_old"] != v["sparse_saved"] - v["sparse_lost"]
            or v["past_restored"] > v["past"]
            or v["past"] > v["old_low"]
            or sum(v[f"{band}_sparse"] for band in BANDS) != v["sparse"]
            or (v["boards"] == 48 and v["alert_sparse"] != v["applied_true"])
            or (
                v["boards"] != 48
                and (v["past"] or v["gained"] or v["lost"] or bank[OLD]["width_pp"] != bank[NEW]["width_pp"])
            )
        ):
            raise ArithmeticError(("inconsistent paired counts", k))
        yield row
    if prior or seen != {k for k, b in pairs.items() if "no_buffer" in b and b[OLD]["group"] != "natural"}:
        raise ArithmeticError("Incomplete paired event coverage")


def totals(rows):
    names = [k for k in rows[0] if k not in (*CELL, "phase", "boards", "cohort", "split")]
    c = {k: sum((float if k.endswith("_sum") else int)(r[k]) for r in rows) for k in names}
    for name in names:
        if name.startswith("past_") and name.endswith("_sum"):
            c[name[:-4] + "_mean_pp"] = c[name] / c["past"] if c["past"] else ""
    for field in SPARSE_METHODS.values():
        c[field + "_pct"] = percent(c[field], c["sparse"])
    c.update(
        model_pct=percent(c["model"], c["trials"]),
        net=c["gained"] - c["lost"],
        delta_pp=percent(c["gained"] - c["lost"], c["trials"]),
        mcse_pp=paired_mcse(rows),
    )
    tp = c["applied_true"]
    fp = c["applied"] - tp
    c.update(
        fp=fp,
        fn=c["sparse"] - tp,
        precision_pct=percent(tp, c["applied"]),
        recall_pct=percent(tp, c["sparse"]),
        fpr_pct=percent(fp, c["eligible"] - c["sparse"]),
    )
    return c


def balance(tagged):
    for tag, rows in subsets(tagged):
        for sparse in (False, True):
            den = "sparse" if sparse else "trials"
            valid = [r for r in rows if int(r[den])]
            n = sum(int(r[den]) for r in valid)
            baseline = "sparse_old" if sparse else "old"
            prior_gap = [abs(int(r[baseline + "_low"]) - int(r[baseline + "_high"])) for r in valid]
            for m, prefix in ((OLD, "old"), (NEW, "new")):
                side = "sparse_" + prefix if sparse else ("old" if m == OLD else "total")
                low = [int(r[side + "_low"]) for r in valid]
                high = [int(r[side + "_high"]) for r in valid]
                gaps = [abs(percent(l - h, int(r[den]))) for r, l, h in zip(valid, low, high, strict=True)]
                # Compare counts within each matched cell to avoid rounding rate ties.
                offsets = [l - h for l, h in zip(low, high, strict=True)]
                larger = [d for d, before in zip(offsets, prior_gap, strict=True) if abs(d) > before]
                yield dict(
                    **tag,
                    method=m,
                    group="sparse" if sparse else "all",
                    smaller_gap=sum(abs(d) < before for d, before in zip(offsets, prior_gap, strict=True)),
                    larger_gap=len(larger),
                    larger_lower=sum(d > 0 for d in larger),
                    larger_upper=sum(d < 0 for d in larger),
                    nonempty=len(valid),
                    trials=n,
                    low=sum(low),
                    high=sum(high),
                    low_pct=percent(sum(low), n),
                    high_pct=percent(sum(high), n),
                    pooled_gap_pp=percent(abs(sum(low) - sum(high)), n),
                    mean_gap_pp=fmean(gaps) if n else "",
                    max_gap_pp=max(gaps, default=""),
                    coverage_pct=percent(n - sum(low) - sum(high), n),
                    lower_dominant=sum(l > h for l, h in zip(low, high, strict=True)),
                    upper_dominant=sum(h > l for l, h in zip(low, high, strict=True)),
                )


def protection(tagged):
    for tag, rows in subsets(tagged):
        for band in (*BANDS, "all"):
            keys = BANDS if band == "all" else (band,)

            def total(field, bands=keys, rows=rows):
                return sum(int(r[k + "_" + field]) for r in rows for k in bands)

            n = total("sparse")
            for m, prefix in ((OLD, "old"), (NEW, "new")):
                lo = total(prefix + "_low")
                hi = total(prefix + "_high")
                width = sum(float(r[k + "_" + prefix + "_width_sum"]) for r in rows for k in keys)
                yield dict(
                    **tag,
                    method=m,
                    band=band,
                    trials=n,
                    low=lo,
                    high=hi,
                    coverage_pct=percent(n - lo - hi, n),
                    width_pp=width / n if n else "",
                )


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


SPARSE_METHODS = {
    OLD: "sparse_old",
    NEW: "sparse_new",
    "recover48": "sparse_earlier",
    "lower_only": "sparse_lower",
    "upper_only": "sparse_upper",
    "no_buffer": "sparse_plain",
    "keep_buffer": "sparse_keep",
}


def sparse_summary(rows, pairs, method):
    data = [r for r in rows if int(r["sparse"])]
    field = SPARSE_METHODS[method]
    coverage = [percent(int(r[field]), int(r["sparse"])) for r in data]
    bounds = [
        batch.base.prev.m3.lower(int(r[field]), int(r["sparse"]), int(pairs[key(r)][OLD]["family"]))
        for r in data
    ]
    hits = sum(int(r[field]) for r in data)
    n = sum(int(r["sparse"]) for r in data)
    return {
        "cells": len(rows),
        "nonempty": len(data),
        "empty": len(rows) - len(data),
        "trials": n,
        "hits": hits,
        "pooled_pct": percent(hits, n),
        "mean_pct": fmean(coverage) if n else "",
        "minimum_pct": min(coverage, default=""),
        "min_lower_pct": min(bounds, default=""),
        "missed": sum(x < 95 for x in coverage),
        "lower_missed": sum(x < 95 for x in bounds),
    }


def sparse_table(signals, pairs):
    for dims in ((), ("stop",), ("source",), ("source", "stop")):
        for tag, rows in groupby(signals, ("repeat", "group", *dims)):
            for method in SPARSE_METHODS:
                yield {
                    "source": "all",
                    "stop": "all",
                    **tag,
                    "method": method,
                    **sparse_summary(rows, pairs, method),
                }


def transfer(signals, pairs, detailed=False):
    def split(r):
        if r["phase"] != "additional":
            return "original"
        if not detailed:
            return "additional"
        # Scenario numbering starts at one. Fitting used zero-based even indices.
        return "extra_fit" if int(r["scenario"].split("_")[-1]) % 2 else "extra_outside"

    # Keep the original 24 windows separate from the additional 50.
    data = [
        dict(r, split=split(r))
        for r in signals
        if r["group"] == "paid" and r["source"] in ("legacy51", "mix57")
    ]
    for dims in ((), ("boards",), ("source", "boards")):
        for tag, rows in groupby(data, ("repeat", "split", *dims)):
            banks = [pairs[key(r)] for r in rows]
            c = totals(rows)
            for method in (OLD, NEW):
                yield {
                    "source": "all",
                    "boards": "all",
                    **tag,
                    "method": method,
                    "precision_pct": c["precision_pct"],
                    "recall_pct": c["recall_pct"],
                    "width_pp": avg(banks, method, "width_pp"),
                    "coverage_pct": avg(banks, method, "coverage_pct"),
                    "minimum_all_pct": min(float(b[method]["coverage_pct"]) for b in banks),
                    **sparse_summary(rows, pairs, method),
                }


def main():
    batch.verify()
    paired("cost", KEY)
    cells = paired("cells", CELL)
    pairs = {k: b for k, b in cells.items() if b[OLD]["supported"] == "1"}
    signals = list(matched_signals(pairs))
    if len(pairs) != 8362 or len(signals) != 6826:
        raise ArithmeticError("Unexpected number of supported pairs or mixed events")
    paid = [r for r in signals if r["group"] == "paid"]
    tagged = list(classified(paid))
    batch.write("balance", balance(tagged))
    batch.write("protection", protection(tagged))
    batch.write("summary", summary(pairs))
    batch.write("changes", comparisons(pairs))
    batch.write("detector", detector(paid))
    batch.write("sparse", sparse_table(signals, pairs))
    batch.write("transfer", transfer(paid, pairs))
    batch.write("splits", transfer(paid, pairs, True))
    batch.write("cohorts", cohorts(pairs, tagged))
    batch.write("losses", (dict(**tag, **totals(rows)) for tag, rows in subsets(tagged)))
    print(len(pairs), "supported pairs,", len(paid), "mixed paid events")


if __name__ == "__main__":
    main()
