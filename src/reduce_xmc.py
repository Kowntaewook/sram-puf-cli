"""Stream the two public TUM XMC4500 archives. Only aggregate Hamming counts are retained."""
import argparse, json, hashlib, re, subprocess, tarfile, itertools
from pathlib import Path
import numpy as np
from math import comb
from collections import Counter

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'data'/'xmc'
REF='2bb90406080c97cfa46eca5e6ae8e8377f7ba25a'
MAIN=(1,14,26,39,51,64,76,89,101)
WINDOWS={'spread':MAIN,'no_first':(2,)+MAIN[1:],
         **{f'block_{i+1:02d}':tuple(range(2+9*i,11+9*i)) for i in range(11)}}
BITLEN=(160*1024-340)*8
PAIR=list(itertools.combinations(range(9),2))

def sources(year,folder,download):
    manifest=json.loads((OUT/'manifest.json').read_text())
    sub='SRAMxmc' if year==2015 else 'SRAMxmc16'
    base=f'https://gitlab.lrz.de/tueisec/PQAS/-/raw/{REF}/matlab/datasets/{sub}/data/'
    base+='43f781c9642c49e9d6c92dc724d3313261b7cff4%25'
    files=[]
    for name,m in manifest.items():
        if str(year) not in name:continue
        path=folder/(name+'.bin')
        if download and not path.exists():
            folder.mkdir(exist_ok=True,parents=True)
            subprocess.run(['curl','-fLsS','--retry','3','-C','-','-o',str(path),base+name],check=True)
        if path.stat().st_size!=m['bytes']: raise ValueError('size mismatch '+name)
        with path.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=m['sha256']:
                raise ValueError('hash mismatch '+name)
        files.append(path)
    if len(files)!=3:raise ValueError('three parts required')
    return sorted(files)

def trimmed(buf):
    # Same byte ranges as PQAS readXMCdata.m with excludeClobbered enabled.
    return buf[:65536]+buf[65536+212:131072-128]+buf[131072:]

def one_board(samples):
    if sorted(samples)!=list(range(1,102)):raise ValueError('incomplete cycle set')
    raws=[samples[j][0] for j in range(1,102)]
    tm=np.array([samples[j][1] for j in range(1,102)])
    values=[int.from_bytes(trimmed(a),'little') for a in raws]
    counts=np.array([[(values[w[a]-1]^values[w[b]-1]).bit_count() for a,b in PAIR]
                     for w in WINDOWS.values()],dtype=np.int32)
    # Check the primary window independently with bit-position frequencies.
    y=np.vstack([np.frombuffer(trimmed(raws[j-1]),np.uint8) for j in MAIN])
    cnt=np.unpackbits(y,axis=1).sum(axis=0,dtype=np.int32)
    if (cnt*(9-cnt)).sum()!=counts[0].sum():raise ArithmeticError('crosscheck')
    # For the 101-cycle reference sum m(101-m) rather than treating pairs as independent.
    bits=np.zeros(BITLEN,dtype=np.int16)
    for raw in raws:
        bits+=np.unpackbits(np.frombuffer(trimmed(raw),np.uint8))
    all_count=int((bits*(101-bits)).sum(dtype=np.int64))
    full=[int.from_bytes(raws[i-1],'little') for i in MAIN]
    untrimmed=[(full[a]^full[b]).bit_count() for a,b in PAIR]
    return counts,np.diff(tm),all_count,untrimmed

def reduce(year,folder,download=False,output=OUT):
    files=sources(year,folder,download)
    data,seen,buf=[],set(),{}
    prev=None
    # Consume regular files directly from a pipe. No archive paths are extracted.
    reader=subprocess.Popen(['cat',*map(str,files)],stdout=subprocess.PIPE)
    try:
        with tarfile.open(fileobj=reader.stdout,mode='r|gz',bufsize=1<<20) as ar:
            for item in ar:
                m=re.fullmatch(r'board([0-9a-fA-F]{4})cycle(\d+)',Path(item.name).name)
                if not m or not item.isfile():continue
                board,cycle=int(m[1],16),int(m[2])
                if prev!=board:
                    if prev is not None:
                        data.append(one_board(buf))
                        if len(data)%30==0:print(year,len(data),'boards',flush=True)
                    if board in seen:raise ValueError('noncontiguous board')
                    seen.add(board);prev=board;buf={}
                if item.size!=163840 or cycle in buf:raise ValueError('malformed readout')
                buf[cycle]=ar.extractfile(item).read(),int(item.mtime)
            if buf:data.append(one_board(buf))
    finally:
        reader.stdout.close()
        reader.wait()
    counts,diffs,totals,full=map(np.array,zip(*data))
    if counts.shape!=({2015:144,2016:143}[year],len(WINDOWS),36):raise ValueError(counts.shape)
    # Rows are permuted independently by year. No raw SRAM or board ID exported.
    ix=np.random.default_rng(20261216+year).permutation(len(data))
    output.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(output/f'xmc{year}.npz',counts=counts[ix],all_count=totals[ix],
                        full=full[ix].astype(np.int32),windows=np.array(list(WINDOWS)))
    meta=dict(year=year,boards=len(data),cycles_per_board=101,readouts=len(data)*101,
        windows=WINDOWS,bits=BITLEN,archive_sha256_verified=True,
        all101_pct=float(totals.mean()*100/(comb(101,2)*BITLEN)),
        cycle_gap_sec_p05_p50_p95=np.quantile(diffs,[.05,.5,.95]).tolist(),
        median_board_span_sec=float(np.median(diffs.sum(axis=1))),
        nonpositive_gaps=int((diffs<=0).sum()),long_gaps_gt60=int((diffs>60).sum()),
        zero_pair_count=int((counts==0).sum()))
    (output/f'xmc{year}.json').write_text(json.dumps(meta,indent=2)+'\n')
    print({k:v for k,v in meta.items() if k!='windows'})

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raw',type=Path,default=ROOT/'raw'/'xmc')
    p.add_argument('--year',type=int,choices=(2015,2016),required=True)
    p.add_argument('--output',type=Path,default=OUT)
    p.add_argument('--download',action='store_true')
    a=p.parse_args();reduce(a.year,a.raw,a.download,a.output)
