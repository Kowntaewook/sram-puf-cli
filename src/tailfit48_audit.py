"""Audit paired estimates, billing, detector tradeoffs and prior cohorts without raw inputs."""

from collections import defaultdict
from statistics import fmean

import recover48 as prior_rule
import tailfit48 as rule
import tailfit48_batch as batch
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
        if row["repeat"] == "9" and row["method"] == OLD:
            k = key(row, fields)
            if banks[k][OLD] != row:
                raise ArithmeticError(("previous run", view, k))
            historical.add(k)
    if historical != {k for k, b in banks.items() if b[OLD]["repeat"] != "10"}:
        raise ArithmeticError("Incomplete replay")
    by_stream = {"9": {}, "10": {}}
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
    if by_stream["9"] != by_stream["10"]:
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


def matched_signals(pairs):
    prior = {key(r): r for r in prior_rule.read("signals") if r["repeat"] == "9"}
    seen = set()
    aliases = {
        "before": "applied",
        "before_true": "applied_true",
        "past": "new_high",
        "sparse_old": "sparse_new",
        "sparse_earlier": "sparse_old",
        "old_cut": "past",
        "cut_old_hit": "past_restored",
    }
    for row in rule.read("signals"):
        k = key(row)
        if (
            k in seen
            or row["group"] not in ("paid", "stops")
            or (row["group"] == "paid" and row["stop"] != row["boards"])
        ):
            raise ArithmeticError(("duplicate or invalid event", k))
        seen.add(k)
        # The frozen simulator uses zero-valued feature placeholders below 48.
        # Suppress both derived diagnostics for those paths in the released table.
        if row["boards"] != "48":
            if row["past_low_peak"] not in ("", row["past"]) or row["past_quantile_sum"] not in ("", "0.0"):
                raise ArithmeticError(("unexpected inactive diagnostic", k))
            row["past_low_peak"] = row["past_quantile_sum"] = ""
        bank = pairs[k]
        v = {
            f: int(x)
            for f, x in row.items()
            if f not in (*CELL, "phase", "past_low_peak") and not f.endswith("_sum")
        }
        if row["repeat"] == "9":
            orig = prior.pop(k)
            for f in ("boards", "trials", "eligible", "sparse", "model", "protected", *aliases):
                if v[f] != int(orig[aliases.get(f, f)]):
                    raise ArithmeticError(("prior signal mismatch", k, f))
        hits = {m: int(b["hits"]) for m, b in bank.items()}
        if (
            v["eligible"] != v["trials"]
            or v["trials"] != int(bank[OLD]["trials"])
            or v["alert_changes"]
            or v["before"] != v["applied"]
            or v["before_true"] != v["applied_true"]
            or v["protected_changed"]
            or v["lower_wider"]
            or v["old_low"] + v["old_high"] + hits[OLD] != v["trials"]
            or v["total_low"] + v["total_high"] + hits[NEW] != v["trials"]
            or hits[NEW] - hits[OLD] != v["gained"] - v["lost"]
            or v["lost"] != v["new_high"] + v["new_low"]
            or hits["lower_only"] != hits[OLD] - v["new_low"]
            or hits["upper_only"] != hits[NEW] + v["new_low"]
            or v["sparse_new"] - v["sparse_old"] != v["sparse_saved"] - v["sparse_lost"]
            or v["sparse_new"] + v["sparse_new_low"] + v["sparse_new_high"] != v["sparse"]
            or v["sparse_old"] + v["sparse_old_low"] + v["sparse_old_high"] != v["sparse"]
            or v["flag_hit"] + v["quiet_hit"] != v["sparse_new"]
            or v["past_restored"] > v["past"]
            or (
                v["boards"] < 48
                and (v["gained"] or v["lost"] or bank[OLD]["width_pp"] != bank[NEW]["width_pp"])
            )
        ):
            raise ArithmeticError(("paired counts", k))
        yield row
    if prior or seen != {k for k, b in pairs.items() if "flat_upper" in b and b[OLD]["group"] != "natural"}:
        raise ArithmeticError("Incomplete matched events")


def totals(rows):
    names = [k for k in rows[0] if k not in (*CELL, "phase", "boards", "cohort", "split")]
    c = {k: sum((float if k.endswith("_sum") else int)(r[k]) for r in rows if r[k] != "") for k in names}
    for name in names:
        if name.endswith("_sum"):
            c[name[:-4] + "_mean"] = c[name] / c["past"] if c["past"] else ""
    # The 48-board peak and quantile are not calculated on earlier paths.
    if any(r["boards"] != "48" for r in rows):
        for name in ("past_low_peak", "past_quantile_sum", "past_quantile_mean"):
            c[name] = ""
    c["model_pct"] = percent(c["model"], c["trials"])
    for field in SPARSE_METHODS.values():
        c[field + "_pct"] = percent(c[field], c["sparse"])
    c["quiet_coverage_pct"] = percent(c["quiet_hit"], c["sparse"] - c["applied_true"])
    c["flag_coverage_pct"] = percent(c["flag_hit"], c["applied_true"])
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
    "recall48": "sparse_earlier",
    OLD: "sparse_old",
    NEW: "sparse_new",
    "upper_only": "sparse_upper",
    "lower_only": "sparse_lower",
    "flat_upper": "sparse_flat",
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
            for method, flag in ((OLD, "before"), (NEW, "applied")):
                yield {
                    "source": "all",
                    "boards": "all",
                    **tag,
                    "method": method,
                    "precision_pct": c[flag + "_precision_pct"],
                    "recall_pct": c[flag + "_recall_pct"],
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
    # A separate replay check of absolute alert and hit counts in both views
    # is provided by matched_signals. The new interval uses the same decision.
    if len(pairs) != 8362 or len(signals) != 6826:
        raise ArithmeticError("Unexpected number of supported pairs or mixed events")
    paid = [r for r in signals if r["group"] == "paid"]
    tagged = list(classified(paid))
    if signals != rule.read("signals"):
        batch.write("signals", signals)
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
