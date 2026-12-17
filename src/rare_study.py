"""Generate conditional STM32 assignments via independent rejection streams."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import fmean
from tempfile import TemporaryDirectory
import subprocess
import sys

import boot
import correction
import interval_method as ci
import interval_report
import interval_study as prior
import relative
import taltech

OUT = taltech.OUT/'interval_extension'
STRATA = ((.2,24),(.2,36),(.4,48),(.5,36))
STREAMS = 8
RUNS = {'fit':(2027040100,40000000),'fresh':(2027041100,20000000),'confirm':(2027042100,20000000)}


def check():
    prior.verify()
    for path,sha in interval_report.LOCK.items():
        taltech.check_hash(boot.ROOT/path,sha)


def grid():
    v = correction.calendar_panel()
    if len(v)!=84 or len(boot.BLOCK)!=12 or len(v[0])!=84:
        raise ValueError('STM32 표의 크기를 확인해 주세요.')
    # Each count has an exact original score on the frozen decimal grid.
    ticks = {}
    rows = []
    for row in v:
        counts = []
        for score in row:
            count = round(score*98304/5)
            if abs(score-count*5/98304)>1e-12 or not 0<=count<=1966080:
                raise ValueError('삼중항 점수 단위가 다릅니다.')
            value = relative.ticks(score)
            if ticks.setdefault(count,value)!=value:
                raise ValueError('같은 정수에서 서로 다른 점수가 나왔습니다.')
            counts.append(count)
        rows.append(counts)
    data = ''.join(' '.join(map(str,row))+'\n' for row in [*boot.BLOCK,*rows])
    return data,ticks,correction.nine_mean(v)


def compile_filter(tmp):
    exe = str(Path(tmp)/'filter')
    src = str(boot.ROOT/'src/rare_filter.cpp')
    subprocess.run(['c++','-std=c++17','-O3',src,'-o',exe],check=True)
    return exe


def worker(args):
    exe,seed,count = args
    text,ticks,truth = grid()
    result = subprocess.run([exe,str(seed),str(count),str(count//4)],input=text,
                            check=True,text=True,stdout=subprocess.PIPE)
    groups = defaultdict(list)
    old = prior.old
    width = old.residual_adjustment.previous.full.tail.history().width
    for line in result.stdout.splitlines():
        d,n,slot,*values = map(int,line.split())
        t = d/10
        if (t,n) not in STRATA or len(values)!=n:
            raise ValueError('희소 종료 표본의 형식이 다릅니다.')
        path = [ticks[u] for u in values]
        # Padding permits old.estimates to evaluate the other targets. It must stop on the prefix.
        if relative.observe_ticks(path,t).boards!=n:
            raise ValueError('정수 필터와 기존 종료 결정이 다릅니다.')
        used,mu,shift,_ = old.estimates(path+[0]*(48-n),slot,None,width)[t]
        if used!=n:
            raise ValueError('기존 추정의 종료 대수가 다릅니다.')
        groups[t,n].append((mu-truth)-shift)
    print(seed,{k:len(v) for k,v in groups.items()},flush=True)
    return dict(groups)


def collect(sample,workers):
    seed,count = RUNS[sample]
    joined = {k:[] for k in STRATA}
    with TemporaryDirectory() as tmp:
        exe = compile_filter(tmp)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for part in pool.map(worker,[(exe,seed+i,count) for i in range(STREAMS)]):
                for key,values in part.items():
                    joined[key].extend(values)
    return joined


def limits(errors):
    values = sorted(errors)
    k = (len(values)+1)//40
    if k<1:
        raise ValueError('양쪽 꼬리 표본이 부족합니다.')
    return dict(left_error=values[k-1],right_error=values[-k])


def fit(workers):
    check()
    groups = collect('fit',workers)
    rows = []
    base = prior.table('STM32')
    for (t,n),errors in groups.items():
        if len(errors)<ci.MIN_CELL or base['residual',t,n]['trials']>=ci.MIN_CELL:
            raise ValueError('대체 대상 또는 보정 표본 수를 확인해 주세요.')
        rows.append(dict(target=t,stop=n,candidates=STREAMS*RUNS['fit'][1]//(4 if t==.5 else 1),
                         trials=len(errors),bias_pp=fmean(errors),old=base['residual',t,0]['q'],
                         q=ci.rank95([abs(e) for e in errors]),**limits(errors)))
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/'rare_fit.csv').write_bytes(taltech.csv_bytes(rows))


if __name__=='__main__':
    fit(int(sys.argv[1]) if len(sys.argv)>1 else STREAMS)
