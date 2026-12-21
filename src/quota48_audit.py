"""Diagnose earlier regressions without passing those outcomes to the estimator."""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "results" / "lean48"


def key(row):
    return (
        row["phase"],
        row["scenario"],
        float(row["target"]),
        int(row["stop"]) if row["stop"] != "all" else "all",
    )


def table(name):
    with (ROOT / f"{name}.csv").open(newline="") as f:
        yield from csv.DictReader(f)


def selected():
    raw, extra = set(), set()
    for r in table("changes"):
        if r["reference"] != "native48" or r["stop"] == "all":
            continue
        if r["phase"] == "raw" and float(r["abs_change_pp"]) > 0:
            raw.add(key(r))
        if r["phase"] == "extra" and int(r["both_higher"]):
            extra.add(key(r))
    if (len(raw), len(extra)) != (86, 9):
        raise ValueError("Unexpected earlier losses.")
    return raw | extra


def diagnosis():
    keys = selected()
    controls = {(key(r), r["method"]): float(r["bias_pp"]) for r in table("controls")}
    first = {"records_01_09", *(f"drop_{j:02d}" for j in range(2, 10)), "first_with_last"}
    for r in table("paired"):
        k = key(r)
        if r["reference"] != "native48" or k not in keys:
            continue
        gap = controls[k, "carry"]
        simple = controls[k, "no_update"]
        a, b, x, y = (float(r[q]) for q in ("previous_bias", "bias_pp", "previous_rmse", "rmse_pp"))
        b2 = b * b - a * a
        v = y * y - x * x - b2
        supported = (float(r["diff_lo"]) > 0 and float(r["sum_hi"]) < 0) or (
            float(r["diff_hi"]) < 0 and float(r["sum_lo"]) > 0
        )
        yield {
            "phase": k[0],
            "scenario": k[1],
            "target": k[2],
            "stop": k[3],
            "group": "nine" if k[0] == "extra" else ("with_01" if k[1] in first else "without_01"),
            "native_bias_pp": a,
            "gap_pp": gap,
            "restored_pp": simple - gap,
            "update_pp": b - simple,
            "lean_bias_pp": b,
            "full_bias_pp": controls[k, "full"],
            "native_rmse_pp": x,
            "lean_rmse_pp": y,
            "bias_square_change": b2,
            "variance_change": v,
            "mse_change": b2 + v,
            "bias_loss_supported": int(supported),
            "joint_loss_supported": int(r["supported_loss"]),
        }
        keys.remove(k)
    if keys:
        raise ValueError("Incomplete archived diagnosis.")
