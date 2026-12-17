"""Intervals for a stopped, balanced nine-position sample. Runtime uses only stdlib."""
import json
from functools import lru_cache
import math
from statistics import fmean, stdev

import boot
import budget48_method as model
import taltech

OUT = taltech.OUT/'conditional48'
FOCUS = (('XMC2016',.4),('XMC2016',.3),('XMC2016',.2),('STM32',.3),('STM32',.2))
TRIMS = (0,1,2,3,4)  # number removed from each side per block of 12 boards


def read(name):
    def parse(x):
        try:
            return json.loads(x) if x else None
        except ValueError:
            return x
    return [{k:parse(x) for k,x in r.items()} for r in taltech.read_csv(OUT/(name+'.csv'))]


@lru_cache(None)
def calibration():
    return {(r['panel'],r['target'],r['stop']):r for r in read('calibration')}


def anchor(scores,trim):
    n = len(scores)
    if n not in (8,24,36) or trim not in TRIMS or n==8 and trim>3:
        raise ValueError('8쌍 또는 24·36대 조기 종료의 절사 설정을 확인해 주세요.')
    cut = trim if n==8 else n//12*trim
    return fmean(sorted(scores)[cut:n-cut])


def limits(scores,row):
    if len(scores)!=row['stop']:
        raise ValueError('보정표와 종료 대수가 다릅니다.')
    a = anchor(scores,row['trim'])
    return a-row['right_error'],a-row['left_error']


def split_interval(n,front,tail,sd,total=84):
    """Balance the stopped prefix against the remaining frame using a tail t approximation."""
    f = min(n,36)
    h = 48-f
    w = f/total
    center = w*front+(1-w)*tail
    half = model.T[h]*(1-w)*sd*math.sqrt((total-48)/((total-f)*h))
    return center,center-half,center+half


def calendar(prefix,order,remaining,early_pairs):
    """For the 84-board adaptive STM32 experiment, use only records available at stop."""
    n = len(prefix)
    if n not in (24,36,48) or len(remaining)!=48-n:
        raise ValueError('종료 대수에 맞춰 전체 48대의 기록을 전달해 주세요.')
    if len(order)!=9 or any(type(i)!=int for i in order) or sorted(order)!=list(range(1,10)):
        raise ValueError('날짜 순열을 확인해 주세요.')
    if n==48:
        if early_pairs:
            raise ValueError('48대 종료 시 추가 쌍은 필요하지 않습니다.')
        front,tail = prefix[:36],prefix[36:]
    else:
        last = [order.index(9) in t for t in boot.BLOCK]*4
        used = [v for v,flag in zip(prefix,last) if flag]
        if len(used)!=len(early_pairs):
            raise ValueError('9일차 배정 보드의 앞 두 날짜 사이 점수를 확인해 주세요.')
        delta = fmean(a-b for a,b in zip(used,early_pairs))
        front = prefix
        tail = [x+delta if flag else x for flag,x in zip(last[n:],remaining)]
    sd = stdev(tail)
    if not sd:
        raise ValueError('검증 보드의 점수 변동이 없습니다.')
    return split_interval(n,fmean(front),fmean(tail),sd)
