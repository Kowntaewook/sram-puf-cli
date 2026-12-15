"""Validate Vinagrero et al. (2023) and reduce readouts to aggregate distances.
Only anonymous counts and date labels are retained in project data.
"""
import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime
import hashlib
from itertools import combinations
import json
from pathlib import Path
import subprocess
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FILES = {'crps.csv': 'a217de06d720fbd4f837384f27dd65cd',
         'sensors.csv': '33e1fbb8b60e69fe8e43fe055d4c251b'}
BASE = 'https://zenodo.org/records/7529513/files/'
BLOCKS, LENGTH = 160, 512
BITS = BLOCKS * LENGTH * 8

def checked(folder, name, fetch):
    path = folder / name
    if fetch and not path.exists():
        folder.mkdir(exist_ok=True, parents=True)
        tmp = path.with_suffix('.part')
        subprocess.run(['curl','-fLsS','--retry','3','--connect-timeout','30',
                        BASE + name + '?download=1','-o',str(tmp)], check=True)
        verify(tmp, name)
        tmp.replace(path)
    verify(path, name)
    return path

def verify(path, name):
    with path.open('rb') as f:
        checksum = hashlib.file_digest(f, 'md5').hexdigest()
    if checksum != FILES[name]:
        raise ValueError(f'{path} does not match the Zenodo v1.0.0 checksum')

def reduce_data(folder, output, fetch=False):
    paths = {k: checked(folder, k, fetch) for k in FILES}
    sensors = set()
    with paths['sensors.csv'].open(newline='') as f:
        for row in csv.DictReader(f):
            key = row['uid'], row['created_at']
            if key in sensors:
                raise ValueError('duplicate sensor record')
            sensors.add(key)
    reads = defaultdict(dict)
    count = 0
    with paths['crps.csv'].open(newline='') as f:
        for row in csv.DictReader(f):
            count += 1
            key = row['uid'], row['created_at']
            off, rem = divmod(int(row['address'],16) - 0x20000000, LENGTH)
            if rem or off < 0 or off >= BLOCKS or off in reads[key]:
                raise ValueError(f'bad or duplicate region on line {count+1}')
            vals = np.fromstring(row['data'], dtype=np.int32, sep=',')
            if vals.size != LENGTH or vals.min() < 0 or vals.max() > 255:
                raise ValueError(f'bad row {count+1}')
            reads[key][off] = vals.astype(np.uint8).tobytes()
    stamps = sorted({s for u,s in reads})
    ids = sorted({u for u,s in reads})
    if len(ids) != 84 or len(stamps) != 9 or len(reads) != 84*9:
        raise ValueError('Unexpected board/date panel')
    if any(len(g) != BLOCKS for g in reads.values()):
        raise ValueError('missing memory region')
    days = [datetime.fromisoformat(s).date() for s in stamps]
    if len(set(days)) != len(days):
        raise ValueError('multiple reads on one date')
    pairs = list(combinations(range(len(days)),2))
    output.mkdir(exist_ok=True, parents=True)
    seen = Counter()
    with (output/'pair_counts.csv').open('w',newline='') as f:
        wr = csv.writer(f)
        wr.writerow(['board','date_a','date_b','different_bits','total_bits'])
        for idx,u in enumerate(ids):
            seq = [int.from_bytes(b''.join(reads[u,s][a] for a in range(BLOCKS)), 'little')
                   for s in stamps]
            for a,b in pairs:
                diff = (seq[a] ^ seq[b]).bit_count()
                seen[diff] += 1
                wr.writerow([f'B{idx+1:03}',days[a],days[b],diff,BITS])
    audit = dict(doi='10.5281/zenodo.7529513',md5=FILES,boards=len(ids),dates=list(map(str,days)),
                 gaps_days=[(b-a).days for a,b in zip(days,days[1:])],
                 readouts=len(reads),regions=count,bits_per_readout=BITS,
                 pair_count=sum(seen.values()),identical_pairs=seen[0],
                 sensor_records=len(sensors),matched=len(sensors.intersection(reads)),
                 sensor_only=sorted({s[:10] for u,s in sensors.difference(reads)}))
    (output/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))

if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raw',type=Path,default=ROOT/'raw')
    p.add_argument('--output',type=Path,default=ROOT/'data')
    p.add_argument('--download',action='store_true', help='fetch missing raw CSVs from Zenodo with curl')
    opt=p.parse_args()
    reduce_data(opt.raw,opt.output,opt.download)
