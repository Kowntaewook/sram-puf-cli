"""Historical diagnostic only. Neither prospective estimator reads calibration tables."""
from itertools import product

import numpy as np

import budget48_report as report
import budget48_study as b
import conditional48_method as old
import conditional48_study as previous
import portable48_fit as fit


def diagnosis():
    panels = ('XMC2015','XMC2016')
    table = [old.calibration()[p,'pairs',8] for p in panels]
    if any(r['trim']!=3 for r in table):
        raise ValueError('Expected the two central order statistics.')
    p = panels[1]
    truth = previous.fit.pairs(p).mean()
    errors = []
    for seed in previous.TESTS.values():
        boards,_ = b.draw(p,seed,previous.REPEATS)
        errors.append(np.median(previous.paired_scores(p,seed,boards),axis=1)-truth)
    e = np.concatenate(errors)
    rows = []
    for i,j in product(range(2),repeat=2):
        c = -.5*(table[i]['left_error']+table[i]['right_error'])
        h = table[j]['cal_width_pp']/2
        center = e+c
        rows.append(dict(center_source=panels[i],width_source=panels[j],
                         offset_pp=c,half_pp=h,low_miss=int((center+h<0).sum()),
                         high_miss=int((center-h>0).sum()),
                         **report.score((center,center-h,center+h),slice(None))))
    return rows


def distributions():
    rows = []
    for p in ('XMC2015','XMC2016'):
        v = previous.fit.pairs(p)
        m = v.mean()
        rows.append(dict(panel=p,boards=len(v),pairs=v.size,mean_pct=m,median_pct=np.median(v),
                         gap_pp=m-np.median(v),q95_pct=np.quantile(v,.95),
                         q99_pct=np.quantile(v,.99),skew=(((v-m)/v.std())**3).mean()))
    return rows


if __name__=='__main__':
    fit.write('diagnosis',diagnosis())
    fit.write('distribution',distributions())
