"""Post hoc design identities for the mixed pilot sensitivity analysis only."""

import numpy as np

import external51_study as st


def residuals(y, noise, labels):
    # Center before subtracting pilot totals to avoid cancellation.
    columns = []
    for label in np.unique(labels):
        member = labels == label
        keep = member[st.PILOTS]
        size = member.sum() - keep.sum(1)

        def total(values, member=member, keep=keep):
            return values[member].sum() - (values[st.PILOTS] * keep).sum(1)

        centered = y - y[member].mean()
        var = (total(centered**2) - total(centered) ** 2 / size) / (size - 1)
        columns.append((size, var, total(noise) / size))
    return np.stack(columns, axis=2)


def components(left, quota, n, b):
    sizes, variance, noise = left
    scale = (sizes / 51) ** 2
    between = (scale * (1 / quota - 1 / sizes) * variance).sum(1)
    within = (scale * noise / quota).sum(1) * (b - n) / (b - 3)
    return between, within


def exact(i, p):
    y = p.mean(1)
    x = st.triple_scores(p)
    np.testing.assert_allclose(y, x.mean(1), rtol=0, atol=1e-12)
    noise = x.var(1)
    designs = {
        "pooled": residuals(y, noise, np.zeros(51, dtype=int)),
        "grouped": residuals(y, noise, st.LABELS),
    }
    for t, stop in st.decisions(y).items():
        n = st.quota48.PREFIX[t]
        paid = np.maximum(n, stop)
        for method, left in designs.items():
            variances = np.zeros((2, len(stop)))
            for b in np.unique(paid):
                q = b - 3 if method == "pooled" else st.layout(int(b))[1]
                idx = paid == b
                terms = np.array(components(left, q, n, b))
                variances[:, idx] = terms[:, idx]
            for group, events in [("natural", np.zeros_like(stop)), ("stops", stop), ("paid", paid)]:
                for k in np.unique(events):
                    idx = events == k
                    between, within = variances[:, idx].mean(1)
                    yield {
                        "phase": st.phase(i),
                        "scenario": st.des.NAMES[i],
                        "method": method,
                        "target": t,
                        "group": group,
                        "stop": int(k) or "",
                        "pilot_triples": int(idx.sum()),
                        "boards": paid[idx].mean(),
                        "records": 9 * n + 3 * (paid[idx].mean() - n),
                        "between_pp2": between,
                        "within_pp2": within,
                        "rmse_pp": np.sqrt(between + within),
                    }
