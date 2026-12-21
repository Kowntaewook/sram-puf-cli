"""Verify frozen dependencies and construct additional windows from known pairs."""

import hashlib
from itertools import combinations

import numpy as np

import external51_study as prev
import flex48 as flex
import flex48_batch as baseline
import flex48_source as source
import taltech

ROOT = source.ROOT
CACHE_SHA = "a66230a9447014e846184c45a350e2b4a2251d49b5d74ecd39487f0fc41c5bf1"


def verify():
    source.verify()
    for line in (ROOT / "validation/radius48.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Expected fixed file " + name)


def cached():
    with np.load(ROOT / "raw/flex48_local/replay.npz", allow_pickle=False) as z:
        new = z["pairs"]
    if hashlib.sha256(new.tobytes()).hexdigest() != CACHE_SHA:
        raise ValueError("Wrong 16-entry source matrix")
    with np.load(ROOT / "raw/external51_local/replay.npz", allow_pickle=False) as z:
        legacy = baseline.array(z["pairs"], "pairs")
    with np.load(ROOT / "raw/m3_154_local/pair_rates.npz", allow_pickle=False) as z:
        m3 = [baseline.array(z[k], k) for k in ("first", "second")]
    name, ref, _ = next(taltech.load_panels(taltech.verify()))
    p6 = (
        np.asarray(
            [
                [int(r[f"c{i + 2}_{j + 2}"]) for i, j in flex.PAIRS]
                for r in taltech.read_csv(taltech.DATA / "pairs.csv")
                if r["macro"] == name
            ]
        )
        * 100.0
        / 32768
    )
    np.testing.assert_allclose(prev.triple_scores(p6), ref, rtol=0, atol=1e-12)
    return [
        ("legacy51", legacy, (12, 7, 10, 22)),
        ("scum", new[:, :10], (10,)),
        ("lpopi", new[:, 10:], (6,)),
        (
            "mix57",
            np.concatenate([legacy[:, :19], new[:, :10], legacy[:, 29:], new[:, 10:]], axis=1),
            (12, 7, 10, 22, 6),
        ),
        ("mix66", [np.vstack([p6, new[0]])], (50, 10, 6)),
        ("m3", m3, (154,)),
    ]


def further():
    known = {pair for w in prev.WINDOWS for pair in combinations(w, 2)}
    extra = [
        w
        for w in combinations(range(20), 9)
        if w not in prev.WINDOWS and all(p in known for p in combinations(w, 2))
    ]
    if len(extra) != 50:
        raise ValueError("Unexpected window count")
    return extra


def combine(panel, extra):
    available = {}
    for w, p in zip(prev.WINDOWS, panel, strict=True):
        for j, key in enumerate(combinations(w, 2)):
            if key in available and not np.array_equal(available[key], p[:, j]):
                raise ValueError("Conflicting rates for a repeated pair")
            available[key] = p[:, j]
    return np.stack([np.stack([available[pair] for pair in combinations(w, 2)], axis=1) for w in extra])


def work(cache, workers):
    verify()
    if cache:
        frames = cached()
    else:
        _, original = baseline.jobs(False, workers)
        frames = []
        for s in baseline.OFFSETS:
            panel = [p for name, _, p, _, _ in original if s == name]
            sizes = next(sz for name, _, _, sz, _ in original if s == name)
            frames.append((s, panel, sizes))
    extra = further()
    jobs = []
    for name, panel, sizes in frames:
        for i, p in enumerate(panel):
            jobs.append((name, i, p, sizes, len(panel), False))
        if len(panel) == 24:
            for i, p in enumerate(combine(panel, extra)):
                jobs.append((name, i, p, sizes, len(extra), True))
    return jobs, extra
