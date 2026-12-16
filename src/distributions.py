"""Construct offline score panels. Never imported by the individual estimator."""
from dataclasses import dataclass
import math

import correction

SD_FACTORS = (.5, .75, 1.05, 1.5, 2.)
SHAPES = ('light','heavy','upper','lower','reverse','two_modes','chip_light','chip_upper')


@dataclass(frozen=True)
class Moments:
    mean: float
    sd: float
    skew: float
    kurtosis: float
    minimum: float
    maximum: float


def moments(values):
    v = list(values)
    avg = math.fsum(v)/len(v)
    sd = math.sqrt(math.fsum((z-avg)**2 for z in v)/len(v))
    if not sd:
        raise ValueError('점수에 변동이 없습니다.')
    def moment(k):
        return math.fsum(((z-avg)/sd)**k for z in v)/len(v)
    return Moments(avg,sd,moment(3),moment(4),min(v),max(v))


def reshape(values, kind):
    """Change one marginal, then restore its original first two moments."""
    m = moments(values)
    def change(z):
        if kind in ('heavy','light'):
            return math.copysign(abs(z)**(1.25 if kind == 'heavy' else .75),z)
        if kind in ('upper','lower'):
            return z + (.25 if kind == 'upper' else -.25)*abs(z)
        if kind == 'reverse':
            return -z
        if kind == 'two_modes':
            return math.tanh(3*z)
        raise ValueError(kind)
    transformed = [change((v-m.mean)/m.sd) for v in values]
    new = moments(transformed)
    return [m.mean + m.sd*(v-new.mean)/new.sd for v in transformed]


def cases(panel,truth,ref):
    """Yield the transformed panel, scoring reference and a record even for exclusions."""
    size = len(panel[0])
    values = [v for row in panel for v in row]
    origin = moments(values)
    if ref==9 and not math.isclose(origin.mean,truth,rel_tol=0,abs_tol=1e-12):
        raise ValueError('9회 기준값이 일치하지 않습니다.')
    options = [('original','original',1.)]
    options.extend(('variance',f'sd_{a:g}',a) for a in SD_FACTORS)
    options.extend(('shape',kind,1.) for kind in SHAPES)
    for family, kind, factor in options:
        if family=='shape' and ref!=9:
            yield None, None, dict(family=family,scenario=kind,sd_factor=factor,
                                   status='no_nonlinear_reference',mean_pct=None,sd_pp=None,
                                   skew=None,kurtosis=None,min_pct=None,max_pct=None,truth_pct=None)
            continue
        if family=='original':
            data = panel
        elif family=='variance':
            data = [[origin.mean+factor*(v-origin.mean) for v in row] for row in panel]
        elif kind.startswith('chip_'):
            means = [math.fsum(row)/size for row in panel]
            new = reshape(means,kind.removeprefix('chip_'))
            data = [[v+(b-a) for v in row] for row,a,b in zip(panel,means,new,strict=True)]
        else:
            flat = reshape(values,kind)
            data = [flat[i:i+size] for i in range(0,len(flat),size)]
        m = moments(v for row in data for v in row)
        if abs(m.mean-origin.mean)>1e-11 or abs(m.sd-origin.sd*factor)>1e-11:
            raise ValueError('변환의 평균 또는 표준편차가 설계와 일치하지 않습니다.')
        y = correction.nine_mean(data) if ref==9 else origin.mean + factor*(truth-origin.mean)
        if family == 'original':
            y = truth
        valid = m.minimum>=0 and m.maximum<=200/3 and 0<=y<=100
        record = dict(family=family,scenario=kind,sd_factor=factor,
                      status='included' if valid else 'outside_score_range',
                      mean_pct=m.mean,sd_pp=m.sd,skew=m.skew,kurtosis=m.kurtosis,
                      min_pct=m.minimum,max_pct=m.maximum,truth_pct=y)
        yield data if valid else None, y if valid else None, record
