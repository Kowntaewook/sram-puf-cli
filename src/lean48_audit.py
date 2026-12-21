"""Accounting on the old assignments only. No evaluation mean enters the live rule."""

import native48


def key(r):
    return r["scenario"], float(r["target"]), str(r["stop"])


def losses():
    rows = native48.read("changes")
    selected = {
        key(r)
        for r in rows
        if r["phase"] == "raw" and r["stop"] != "all" and float(r["abs_bias_change_pp"]) > 0
    }
    if len(selected) != 46:
        raise ValueError("Original comparison changed.")
    return selected


def explain():
    selected = losses()
    sources = {r["scenario"]: r for r in native48.read("sensitivity") if r["phase"] == "raw"}
    unweighted = {
        key(r): r for r in native48.read("ablation") if r["phase"] == "raw" and r["method"] == "unweighted"
    }
    moved = {key(r): r for r in native48.read("width") if r["phase"] == "raw"}
    found = set()
    for r in native48.read("paired"):
        k = key(r)
        if r["phase"] != "raw" or k not in selected:
            continue
        src = sources[k[0]]
        gap = float(src["source_pct"]) - float(src["truth_pct"])
        orig, actual = float(r["previous_bias"]), float(r["bias_pp"])
        simple = float(unweighted[k]["bias_pp"])
        supported = (float(r["diff_lo"]) > 0 and float(r["sum_hi"]) < 0) or (
            float(r["diff_hi"]) < 0 and float(r["sum_lo"]) > 0
        )
        if k in found or abs(orig) >= abs(actual):
            raise ValueError("Invalid regression key.")
        found.add(k)
        yield {
            "scenario": k[0],
            "target": k[1],
            "stop": int(k[2]),
            "trials": int(r["trials"]),
            "source_gap_pp": gap,
            "update_pp": simple - gap,
            "weight_pp": actual - simple,
            "band_bias_pp": orig,
            "native_bias_pp": actual,
            "abs_increase_pp": abs(actual) - abs(orig),
            "moved": int(moved[k]["moved"]),
            "supported": int(supported),
        }
    if found != selected:
        raise ValueError("Missing archived comparison.")
