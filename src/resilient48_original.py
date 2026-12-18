"""Secondary comparison with the two controls that originally defined the focus groups."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory

import paired48_study as study
from resilient48_audit import write
from resilient48_report import groups, read, by_cell
from resilient48_study import SEEDS, TAIL, PANELS


def batch(job):
    # Reuse the archived evaluator exactly on the current assignments.
    study.SEEDS = SEEDS
    return study.batch(job)[:2]


def conditional(exe,p,s):
    study.TAIL = TAIL
    return study.conditional(exe,p,s)[0]


def comparisons(rows):
    names = groups()
    current = by_cell(read('complete'),'pooled')
    for (omit,p,t,stop),bank in current.items():
        old = rows[p,t,stop]
        for m,parent,ref,check,focus,earlier in [
                ('regularized','blend_transfer','fold_buffered','paired_transfer','transfer11','transfer28'),
                ('joint_shared','paired_year','fold_year','paired_year','shared7','shared46')]:
            a,b,c = old[ref],bank[parent],bank[m]
            if b['trials']!=a['trials']:
                raise ValueError('Assignment count differs.')
            expected = old[check]['bias_pp']
            if m=='regularized':
                expected = .75*expected+.25*a['bias_pp']
            if abs(expected-b['bias_pp'])>1e-8:
                raise ValueError('Mismatch in replayed control.')
            yield dict(panel=p,target=t,stop=stop,method=m,reference=ref,focus=int((p,t,stop) in names[focus]),
                       earlier=int((p,t,stop) in names[earlier]),trials=a['trials'],
                       original_bias=a['bias_pp'],previous_bias=b['bias_pp'],bias_pp=c['bias_pp'],
                       original_rmse=a['rmse_pp'],previous_rmse=b['rmse_pp'],rmse_pp=c['rmse_pp'],
                       bias_better=int(abs(c['bias_pp'])<abs(a['bias_pp'])),
                       rmse_better=int(c['rmse_pp']<a['rmse_pp']))


def run(workers):
    study.verify()
    streams = {s:[] for s in SEEDS}
    with TemporaryDirectory() as tmp, ProcessPoolExecutor(max_workers=workers) as pool:
        exe = study.rare.build(tmp)
        tails = [(s,pool.submit(conditional,exe,p,s)) for p in PANELS for s in SEEDS]
        jobs = [(p,s,j,j>=6) for j in range(12) for p in PANELS for s in SEEDS]
        for s,rows in pool.map(batch,jobs):
            streams[s].extend(r for r in rows if r['target']!=.5 or r['stop']!=48)
        for s,job in tails:
            streams[s].extend(job.result())
    pooled = study.combine([r for s,block in streams.items() for r in study.combine(block,s)])
    rows = {}
    for r in pooled:
        rows.setdefault((r['panel'],r['target'],r['stop']),{})[r['method']] = r
    write('original',list(comparisons(rows)))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args().workers)
