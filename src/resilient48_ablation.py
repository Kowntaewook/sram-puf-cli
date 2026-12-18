"""Compare complete shared fits with and without constraints on aggregate stops."""
import argparse
import numpy as np

from resilient48_fit import shared
from resilient48_method import PANELS, PREFIX, PRODUCTS, models, previous
from resilient48_audit import write, collect
from resilient48_report import groups


def ablation(stats):
    names = groups()
    params = models()
    reduced = {t:shared(stats,t,include_aggregates=False) for t in PREFIX}
    for key in sorted(stats,key=str):
        name,t,k = key
        source, = [s for s in PANELS if not name.startswith(s)]
        v = stats[key]/stats[key][1,1]
        zero = np.zeros(len(PRODUCTS))
        old = np.r_[1.,previous.models()['shared'][str(t)],zero]
        beta = np.r_[1.,params['shared'][str(t)]]
        row = dict(panel=name,target=t,stop=k,transfer11=int(key in names['transfer11']),
                   shared7=int(key in names['shared7']),trials=int(stats[key][1,1]))
        for m,b in [('paired',old),('without_aggregates',reduced[t]),('joint',beta)]:
            row[m+'_bias'] = v[1]@b
            row[m+'_rmse'] = np.sqrt(b@v@b)
        original = np.array(previous.old.models()[source]['small'])
        blend = np.array(params[source]['none']['blend_transfer'])
        reg = np.array(params[source]['none']['regularized'])
        for label,b,a in [('historical',blend,original),('candidate',reg,blend)]:
            pieces = v[1,1:97]*(b-a)
            row[label+'_shift'] = pieces.sum()
            row[label+'_location'] = pieces[:61].sum()
            row[label+'_skew'] = pieces[61]
            row[label+'_tails'] = pieces[62:84].sum()
            row[label+'_bounded'] = pieces[84:].sum()
        yield row


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    write('ablation',list(ablation(collect(parser.parse_args().workers))))
