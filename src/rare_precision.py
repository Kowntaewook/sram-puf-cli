"""One post-hoc precision check, independent of the two planned tests."""
from concurrent.futures import ProcessPoolExecutor
import sys
from tempfile import TemporaryDirectory

import numpy as np

import interval_extension_study as study
import rare_study as rare


def run_one(args):
    return rare.worker(args)[.4,48]


def check(workers):
    study.verify()
    jobs,count = 16,80000000
    with TemporaryDirectory() as tmp:
        exe = rare.compile_filter(tmp)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            errors = np.concatenate(list(pool.map(run_one,[(exe,2027050100+i,count) for i in range(jobs)])))
    variants = study.local('STM32',.4,np.full(len(errors),48),errors)
    study.write('precision',[dict(sample='additional',panel='STM32',target=.4,stop=48,
                                  method=name,against='by_stop',candidates=jobs*count,
                                  **study.stats(trip,variants['by_stop'],slice(None)))
                             for name,trip in variants.items()])


if __name__=='__main__':
    check(int(sys.argv[1]) if len(sys.argv)>1 else 8)
