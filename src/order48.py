"""Source-only rank correction for measurements at a new recording window."""

import argparse
import csv
import json
import sys
from functools import cache
from math import fsum, isfinite
from statistics import fmean

import align48 as prior

OUT = prior.OUT.parent / "order48"
SCHEMES = ("early", "late")
VIEWS = (
    "summary",
    "cells",
    "precision",
    "paired",
    "diagnosis",
    "ablation",
    "transfer",
    "cost",
    "history",
    "m3",
    "bills",
    "weights",
    "supplement",
)


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown report.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


@cache
def weights(scheme, n, variant="order48"):
    if scheme not in SCHEMES or n not in (34, 35, 36):
        raise ValueError("Choose the training window and a supported sample size.")
    rows = [
        r for r in read("weights") if r["scheme"] == scheme and int(r["size"]) == n and r["method"] == variant
    ]
    expected = n * (1 if variant == "means_only" else 3)
    if [int(r["index"]) for r in rows] != list(range(expected)):
        raise ValueError("Incomplete or misordered weights.")
    w = tuple(float(r["weight"]) for r in rows)
    if not all(map(isfinite, w)) or abs(fsum(w) - 1) > 1e-9:
        raise ValueError("Invalid rank weights.")
    return w


def ranks(rows, sign):
    # Orient both intra-board extrema consistently under reflection.
    series = [(fmean(p), min(p), max(p)) if sign > 0 else (fmean(p), max(p), min(p)) for p in rows]
    return [v for col in zip(*series, strict=True) for v in sorted(col, reverse=sign < 0)]


def calculate(data, total, target, stop, *, scheme):
    if scheme not in SCHEMES:
        raise ValueError("Supply --fit early or --fit late for external inputs.")
    # Never request joint-window coefficients, even if the rank rule abstains.
    out = prior.prior.calculate(data, total, target, stop)
    before = out["verification_pct"]
    out.update(method="order48", training=scheme, selective48_pct=before, adjusted=False, clipped=False)
    if target != 0.2 or stop not in (24, 36) or out["singleton_guard"] or out["choice"] == "balanced":
        return out
    raw = [r["pairs_pct"] for r in data["prefix"]]
    sign = prior.direction([fmean(p) for p in raw])
    if not sign:
        return out
    omitted = set(out["selected_slots"]) if stop == 36 else set()
    keep = [p for j, p in enumerate(raw, 1) if j not in omitted]
    x = ranks(keep, sign)
    w = weights(scheme, len(keep))
    candidate = fsum(a * b for a, b in zip(x, w, strict=True))
    point = min(out["upper_pct"], max(out["lower_pct"], candidate))
    out.update(
        adjusted=True,
        clipped=point != candidate,
        previous_choice=out["choice"],
        choice="ordered",
        previous_balanced_weight=out.pop("balanced_weight"),
        point_boards=len(keep),
        verification_pct=point,
        interval_shift_pp=out["conditional_center_pct"] - point,
        scope_note="Source-window fit for the point estimate. Interval and charges retain the full reservation.",
    )
    return out


def main(*, views=VIEWS, reader=read, calculator=calculate, description=__doc__, compressed=None):
    fit = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    fit.add_argument("--fit", choices=SCHEMES, help="Training records 02–10 (early) or 11–19 (late).")
    if any(v.split("=")[0] in ("--schedule", "--input") for v in sys.argv[1:]):
        from functools import partial

        import natural48

        live = natural48.parser(description, views=views)
        live.allow_abbrev = False
        live.add_argument(
            "--fit",
            choices=SCHEMES,
            help="Required only for external input. Choose the training window (early 02–10, late 11–19).",
        )
        if compressed is not None:
            live.add_argument(
                "--compressed", action="store_true", help="Use the separate SD 0.50 simulation rule."
            )
        opt = live.parse_args()
        if compressed is not None and opt.compressed:
            if opt.scope != "external" or opt.input is None:
                live.error("--compressed is for simulated external input only.")
            calculator = compressed
        if opt.scope == "external" and opt.input is not None:
            if opt.fit is None:
                live.error("External input requires --fit early or --fit late.")
        elif opt.fit is not None:
            live.error("--fit is for external input only.")
        try:
            result = natural48.run(opt, calculator=partial(calculator, scheme=opt.fit))
            natural48.display.show(result, opt.format, None)
        except (ValueError, OSError, OverflowError) as exc:
            live.error(str(exc))
        return
    import m3_48

    p = argparse.ArgumentParser(
        description=description,
        parents=[fit],
        allow_abbrev=False,
        epilog="Use --input PATH --scope external --fit early or --fit late with the recorded plan.",
    )
    p.add_argument("--view", choices=views, default="summary")
    p.add_argument("--format", choices=("json", "csv", "table"), default="table")
    p.add_argument("--target-rmse", dest="target", type=float)
    for name in ("phase", "scenario", "stop", "method", "kind", "group", "transform", "window"):
        p.add_argument("--" + name)
    a = p.parse_args()
    rows = reader(a.view)
    if a.view == "summary" and not a.group:
        a.group = "stops"
    for k, v in vars(a).items():
        if v is not None and k not in ("view", "format"):
            rows = [r for r in rows if r.get("scheme" if k == "fit" else k) == str(v)]
    if not rows:
        p.error("No matching rows.")
    if a.format == "csv":
        w = csv.DictWriter(sys.stdout, rows[0])
        w.writeheader()
        w.writerows(rows)
        return
    text = {
        "scheme",
        "scenario",
        "phase",
        "method",
        "kind",
        "group",
        "transform",
        "window",
        "evidence",
        "scope",
        "panel",
    }
    typed = [{k: v if k in text else m3_48.convert(k, v) for k, v in r.items()} for r in rows]
    print(
        json.dumps(typed, allow_nan=False, indent=2) if a.format == "json" else m3_48.render("order48", typed)
    )


if __name__ == "__main__":
    main()
