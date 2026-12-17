"""Check revised small-frame rules at room conditions and across nine preset levels."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import numpy as np

import boot
import portable48_fit as fit
import portable48_followup as follow
import portable48_rules as rules
import portable48_uno as uno
import taltech


def sweeps(path):
    taltech.check_hash(path,uno.SHA256)
    with ZipFile(path) as z:
        for tag,n,k,pattern in (('Temperature',10,38,r'@(-?[0-9.]+)C'),
                                ('Voltage',8,25,r'inVoltage_([0-9.]+)\.csv')):
            group = defaultdict(dict)
            for name in z.namelist():
                if not name.startswith('Raw_data_UNO/CollectedDataAcross'+tag) or not name.endswith('.csv'):
                    continue
                board = int(re.search(r'BrId(\d+)',name).group(1))
                level = float(re.search(pattern,name).group(1))
                if level in group[board]:
                    raise ValueError('Duplicate environmental record.')
                group[board][level] = name
            levels = sorted({v for row in group.values() for v in row})
            if len(group)!=n or len(levels)!=k or any(sorted(g)!=levels for g in group.values()):
                raise ValueError('Incomplete sweep.')
            selected = [levels[(i*(k-1)+4)//8] for i in range(9)]
            matrix = []
            for _,row in sorted(group.items()):
                observations = [uno.record(z.read(row[v])) for v in selected]
                matrix.append([100*np.mean(observations[i]!=observations[j]) for i,j in boot.PAIRS])
            yield tag,np.array(matrix),selected


def run(path,workers):
    follow.verify()
    jobs,levels = [],[]
    for tag,v,selected in [*((f'UNO{len(v)}',v,[]) for v in uno.frames(path)),*sweeps(path)]:
        levels.extend(dict(panel=tag,position=i,level=x) for i,x in enumerate(selected,1))
        jobs.append((v,1,4,tag,None,follow.TESTS,bool(selected)))
        for r in rules.SMALL.values():
            jobs.append((v,1,r,tag,rules.PER_PAIR,follow.TESTS,bool(selected)))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fit.write('small',[row for group in pool.map(uno.compare,jobs) for row in group])
    fit.write('levels',levels)


if __name__=='__main__':
    run(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 3)
