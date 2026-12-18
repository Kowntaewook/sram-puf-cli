"""One additional radius rounding step for the most precise transfer target."""
import fold48_method as original


def radius(source, target):
    base = original.RADII[source]['small'][target]
    return base + (.005 if target == .2 else 0.)


def calculate(data, total, target, stop, source=None):
    result = original.calculate(data, total, target, stop, source)
    if source is not None:
        center = result['verification_pct']
        half = radius(source, target)
        result.update(original.prior.old.old.base.base.summarize(center, center-half, center+half),
                      method='fold_buffered')
    return result
