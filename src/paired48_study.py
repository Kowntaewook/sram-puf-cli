"""Replay paired transfer and shared XMC estimators against their frozen controls."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import paired48_method as rule
import fold48_study as prev
from fold48_buffer import radius
from fold48_study import assignments, boot, budget, EXTRA, old, rare, taltech, combine
from moment48_study import scores as paired_scores

SEEDS = dict(fresh=20300211, confirm=20300221)
TAIL = dict(fresh=20300231, confirm=20300241)
LOCK = {
    'validation/PAIRED48_PLAN.md': '51e45b40ca52fba18aaa14c808aaede8f438fef060098891f4d067e6ca5783b7',
    'src/paired48.json': '311619b3f2b8120deb2f97f1aa3ae43513228aec4b3eeb108e4dd6f51afad25f',
    'src/paired48_method.py': 'cfeca8775ee5edef646de78eb4c4f5cc958e3e2d0d5a2f5c150ccb6ba7649219',
    'src/paired48_fit.py': '35f39c302286f22638b4f94453c531dc9ed899fadc8027571cb963636a2edab9',
    'src/paired48_audit.py': 'e2de137261f9907f320e543a8e9101e133084744b82deba2f4cc61da8a4f5200',
    'src/fold48_buffer.py': '8424a71a29e20e8be4eae3c6c91a5d6169147518674a9757a7d07f0615c8a4da',
    'src/fold48_study.py': 'b809c7cacfaac37e9a3563b57f11754ccbd8d90e36b7f8c0c23000e28ac26d98',
    'src/fold48_report.py': '0b1cbf70635ea7230a234ade52f8599fc204ed8aa527de797b8e758a55b77d91',
    'results/paired48/calibration.csv': '766c38cd0b96cba29456b5b7d6a153f19ac1fc4281f291f5f4e64a27873e67ba',
    'results/fold48/diagnosis.csv': 'f8daf5341c37857d077e4757f83e09d1d3563a67c65b505fe2bd6db4ae5caf43',
    'results/fold48/historical.csv': '668498f63a252c40cc5521e78bd835b3d8c96363e65e430300d98e05bd254e8d',
    'results/fold48/summary.csv': 'd1db529d93241c489d319c9abdbb7da48c3ce6622e0c048212cad713a8d36762',
    'results/fold48/xmc.csv': 'c06042ea12b54cbdde58a315f9d498e28e26d7a7c28dffc2295b05588e98ff65',
    'results/fold48/extra.csv': 'b5b53e4414cfc4166a8eeacd235a2aceb0615533e2b3aa946e823ccdb3a5808c',
    'results/fold48/followup.csv': 'cbd8eb320e5c14825fc73093887d675d627453b7cd48cc5aad7a9690d5782edc',
}
GROUPS = (('fold_year','guard_year','paired_year'),
          ('fold_buffered','legacy_excluded','paired_transfer'))


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def intervals(panel,window,frame,boards,selected,variances,t,ns):
    params = rule.models()
    source, = [p for p in rule.PANELS if p!=panel]
    key = str(t)
    models = rule.old.models()
    bank = {m:np.empty((2,len(ns))) for group in GROUPS for m in group}
    for j in range(0,len(ns),12500):
        part = slice(j,j+12500)
        med,x,h,iqr = prev.prev.design(frame,boards[part],selected[part],variances,
                                       panel,window,t,ns[part])
        index = ns[part]//12-2
        for name,b,table in (('guard_year',rule.guard.fallback(),rule.guard.FACTORS['guard_year'][t]),
                             ('fold_year',models['shared'][key],rule.old.FACTORS[t]),
                             ('paired_year',params['shared'][key],params['factors'][key])):
            shift = x@b
            if name=='paired_year':
                factor = rule.multiplier(x.T,iqr,shift,params['width'])
            else:
                factor = rule.guard.multiplier('guard_year',x.T,iqr,shift)
            bank[name][0,part] = med+shift-frame.mean()
            bank[name][1,part] = h*factor*np.take(table,index)
        for name,b,half in (('legacy_excluded',models[source]['legacy'],rule.old.RADII[source]['legacy'][t]),
                            ('fold_buffered',models[source]['small'],radius(source,t)),
                            ('paired_transfer',params[source],params['radius'][source][key]+rule.allowance(x.T))):
            bank[name][0,part] = med+x@b-frame.mean()
            bank[name][1,part] = half
    return bank


def scores(bank,panel,sample,target,stop,mask):
    for names in GROUPS:
        reference,method = names[0],names[-1]
        group = {('adjusted' if k==reference else k):bank[k] for k in names}
        for r in paired_scores(group,panel,sample,target,stop,mask):
            if r['method']=='adjusted':
                r['method'] = reference
            name = r['method']
            e,h = bank[name][:,mask]
            other = bank[reference if name==method else method][1,mask]
            r.update(under=int((e < -h).sum()),over=int((e > h).sum()),
                     cross_hits=int(((abs(e)<=other)&(other>0)&np.isfinite(other)).sum()),
                     wider=int((h>bank[reference][1,mask]).sum()))
            yield r


def batch(job, size=100000):
    panel, sample, j, extra = job
    seed = SEEDS[sample]*100+j
    if panel == 'XMC2015':
        boards, cols, _ = old.study.fit.draw15(seed, size)
    else:
        boards, cols = budget.draw(panel, seed, size)
    rows, bills = [], []
    for block in EXTRA if extra else old.WINDOWS:
        frame, selected, variances, stops = assignments(panel, block, boards, cols)
        for t, ns in stops.items():
            bank = intervals(panel, block, frame, boards, selected, variances, t, ns)
            for stop, mask in old.study.old.strata(ns):
                rows.extend(scores(bank, panel+'_'+block, j, t, stop, mask))
                if extra:
                    break
            if not extra:
                # The control requires only the already reserved prefix and its triple labels.
                prices = old.costs(panel, block, seed, sample+'-'+str(j), t, ns, cols)
                bills.extend(r for r in prices if r['method'] in ('fixed46', 'balanced'))
                base = budget.baseline(panel, cols[:1250], ns[:1250])
                n = rule.prior.old.old.base.prefix(len(frame), t)
                union = base.copy()
                union[:, :n] |= np.bitwise_or.reduce(budget.TRIPLE_MASK)
                boards_used, cycles, bill = old.invoice(panel, block, union)
                ref = next(r for r in prices if r['method'] == 'balanced')
                if (int(boards_used.max()) != ref['peak'] or cycles.mean() != ref['cycles']
                        or bill.mean() != ref['cost'] or budget.COUNT[union].sum(1).mean() != ref['records']):
                    raise ValueError('Acquisition costs changed.')
                bills.extend(dict(ref, method=name) for name in ('fold_year','paired_year','fold_buffered','paired_transfer'))
    return sample, rows, bills


def conditional(exe, panel, sample, count=rare.COUNT):
    seed = TAIL[sample]*10+old.PANELS.index(panel)
    result = subprocess.run([exe, str(seed), str(count+32)], input=rare.payload(panel),
                            stdout=subprocess.PIPE, check=True)
    records = np.frombuffer(result.stdout, dtype=rare.RECORD)
    rows, totals = [], []
    lookup = np.full(512, -1, dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    for j, block in enumerate(old.WINDOWS):
        part = records[records['window'] == j]
        boards, perms = part['ids'], part['perm']
        if (len(part) != count+32 or np.any(np.diff(np.sort(boards, axis=1), axis=1) == 0)
                or np.any(np.sort(perms, axis=1) != np.arange(9))):
            raise ValueError('Invalid conditional allocation.')
        masks = budget.BITS[perms[:, boot.BLOCK]].sum(2)
        cols = np.tile(lookup[masks], (1, 4))
        frame, selected, variances, stops = assignments(panel, block, boards, cols)
        ids = np.flatnonzero(stops[.5] == 48)[:count]
        if len(ids) != count:
            raise ValueError('Not enough conditional draws.')
        bank = intervals(panel, block, frame, boards[ids], selected[ids], variances, .5, stops[.5][ids])
        name = panel+'_'+block
        rows.extend(scores(bank, name, sample, .5, 48, np.ones(count, bool)))
        totals.append(dict(panel=name, sample=sample, proposed=int(part['attempt'][ids[-1]]),
                           rejected_in_guard=int(ids[-1]+1-count), retained=count))
    return rows, totals


def run(mode, workers):
    verify()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        if mode == 'rare':
            with TemporaryDirectory() as tmp:
                exe = rare.build(tmp)
                jobs = [pool.submit(conditional, exe, p, s) for p in old.PANELS for s in TAIL]
                rows, proposals = [], []
                for job in jobs:
                    group, totals = job.result()
                    rows.extend(group)
                    proposals.extend(totals)
                individual = [r for s in TAIL for r in combine([r for r in rows if r['sample']==s], s)]
                write('rare', individual+combine(individual))
                write('proposals', proposals)
            return
        extra = mode == 'extra'
        batches = range(6, 12) if extra else range(6)
        jobs = [(p, s, j, extra) for p in old.PANELS for s in SEEDS for j in batches]
        groups = {s: [] for s in SEEDS}
        costs = []
        for sample, rows, prices in pool.map(batch, jobs):
            groups[sample].extend(rows)
            costs.extend(prices)
        result = [r for s, group in groups.items() for r in combine(group, s)]
        write(mode, result+combine(result))
        if costs:
            write('cost', costs)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('ordinary', 'rare', 'extra'))
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    run(args.mode, args.workers)
