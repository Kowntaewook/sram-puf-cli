"""Cost and design primitives for the nine-position measurement study."""
from functools import lru_cache
from itertools import combinations
import json
import math
from statistics import fmean
from typing import NamedTuple

import boot
import cost
import taltech

CHIPS = ('STM32','XMC2016')
SCENARIOS = ('base','owned','prepaid48','rig10000','archive')
OUT = taltech.OUT/'efficiency'
XMC = tuple(boot.metadata('XMC2016')['windows']['no_first'])
TAL = tuple(range(2,11))
LIMIT = 144


class Plan(NamedTuple):
    n: int
    k: int
    design: str

    @property
    def name(self):
        return f'{self.design}_{self.n}x{self.k}'


def grid():
    """Same fixed designs as the original cost library."""
    for k in range(2,10):
        for n in range(1,LIMIT//k+1):
            yield Plan(n,k,'shared')
            if k!=9:
                yield Plan(n,k,'independent')
                if n%cost.MIN_B[k]==0:
                    yield Plan(n,k,'balanced')


PLANS = {p.name:p for p in grid()}


def pair_panel(chip):
    """Board rows in the exact same order as correction.calendar_panel and boot.load_scores."""
    data = boot.ROOT/'data'
    if chip=='XMC2016':
        bits = boot.metadata(chip)['bits']
        keys = [f'repl1_{j+1}' if i==0 else f'pos{i+1}_{j+1}' for i,j in boot.PAIRS]
        return [[100*int(row[key])/bits for key in keys]
                for row in taltech.read_csv(data/'xmc/boot_pairs.csv') if row['chip']==chip]
    if chip!='STM32':
        raise ValueError('이 기종의 원화 가격 자료가 없습니다.')
    dates = json.loads((data/'audit.json').read_text())['dates']
    rows = {}
    for r in taltech.read_csv(data/'pair_counts.csv'):
        pair = (dates.index(r['date_a']),dates.index(r['date_b']))
        rows.setdefault(r['board'],{})[pair] = 100*int(r['different_bits'])/int(r['total_bits'])
    return [[row[p] for p in boot.PAIRS] for _,row in sorted(rows.items())]


def score_table(pairs,k):
    groups = list(combinations(range(9),k))
    cols = [[boot.PAIRS.index(p) for p in combinations(g,2)] for g in groups]
    return [[fmean(row[j] for j in col) for col in cols] for row in pairs]


def variances(table):
    """Finite population components of the uncorrected fixed sample mean."""
    mu = fmean(map(fmean,table))
    row = [fmean(v)-mu for v in table]
    col = [fmean(v)-mu for v in zip(*table)]
    return (fmean(v*v for v in row),fmean(v*v for v in col),
            fmean((v-mu-a-b)**2 for a,values in zip(row,table) for b,v in zip(col,values)))


def theoretical(plan,total,parts):
    vb,vt,vi = parts
    n = plan.n
    f = (total-n)/(n*(total-1))
    if plan.design=='shared':
        return math.sqrt(f*(vb+vi)+vt)
    if plan.design=='independent':
        return math.sqrt(f*vb+(vt+vi)/n)
    return math.sqrt(f*vb+total*vi/(n*(total-1)))


def draw(rng,total):
    """Preserve boot.draw's RNG stream even when a fixed arm needs more than 48 boards."""
    boards = rng.sample(range(total),48)
    perm = rng.sample(range(9),9)
    cols = [boot.INDEX[tuple(sorted(perm[i] for i in t))] for t in boot.BLOCK]
    return boards,perm,cols


def columns(plan,perm,rng):
    """Zero-based combinations for an uncorrected fixed design."""
    if plan.design=='independent':
        return [rng.randrange(math.comb(9,plan.k)) for _ in range(plan.n)]
    groups = indices(plan.k)
    if plan.design=='shared':
        return [groups[tuple(sorted(perm[:plan.k]))]]*plan.n
    block = [groups[tuple(sorted(perm[j] for j in t))] for t in cost.basic(plan.k)]
    return block*(plan.n//len(block))


@lru_cache(None)
def indices(k):
    return {g:i for i,g in enumerate(combinations(range(9),k))}


def session_days(lengths,seconds,hours):
    """Keep board order. No single series is split across operating days."""
    cap = math.floor(hours*3600/seconds)
    days = used = 0
    for duration in lengths:
        if not 0<duration<=cap:
            raise ValueError('한 보드의 판독이 하루 가동 시간을 넘습니다.')
        if not used or used+duration>cap:
            days += 1
            used = 0
        used += duration
    return days


def usage(panel,cols,n,settings):
    """(boards paid for, physical reads, sessions) for full, gated and ideal acquisition."""
    if len(cols)!=12 or n not in boot.CHECKS:
        raise ValueError('12대 균형 배정과 종료 대수를 확인해 주세요.')
    if panel=='STM32':
        # All future blocks already needed days 1..8, only day 9 can be gated.
        last = sum(8 in boot.TRIPLES[c] for c in cols)
        if last!=4:
            raise ValueError('마지막 날짜 배정 수가 다릅니다.')
        return (48,144,9),(48,144-last*((48-n)//12),9),(n,3*n,9)
    xmc = panel=='XMC2016'
    rounds = XMC if xmc else TAL
    lengths = [rounds[boot.TRIPLES[c][-1]] for c in cols]*(n//12)
    def days(items):
        return session_days(items,settings['xmc_seconds'],settings['xmc_hours_per_day']) if xmc else 0
    full = (n,rounds[-1]*n,days([rounds[-1]]*n))
    return full,(n,sum(lengths),days(lengths)),full


def inputs(scenario):
    if scenario not in SCENARIOS:
        raise ValueError('비용 시나리오를 확인해 주세요.')
    cfg = cost.assumptions()
    if scenario=='owned':
        cfg['owned_boards'] = 84
    if scenario=='rig10000':
        cfg['equipment_per_hour'] = 10000
    cost.validate(cfg)
    return cfg


@lru_cache(None)
def bill(chip,scenario,n,cycles,days):
    """Round once per realized acquisition, before averaging the invoices."""
    if chip not in CHIPS:
        raise ValueError('이 기종의 원화 가격 자료가 없습니다.')
    cfg = inputs(scenario)
    qty = max(48,n) if scenario=='prepaid48' else n
    orig = cost.price(dict(chip=chip,boards=qty,design='balanced',k=3,reads=cycles),cfg)
    labor = cfg['monthly_reference']/(cfg['days_per_month']*cfg['participation']*cfg['hours_per_day'])
    seconds = cfg['stm_seconds'] if chip=='STM32' else cfg['xmc_seconds']
    hours = cycles*seconds/3600
    setup = days*cfg['setup_min']/60*labor
    total = (orig['hardware_krw']+setup+hours*(cfg['staff_fraction']*labor+cfg['equipment_per_hour'])
             +cfg['fixed_overhead'])
    return math.ceil(total-1e-8),orig['hardware_krw'],hours


def fixed_use(chip,plan):
    if chip not in CHIPS:
        raise ValueError('이 기종의 원화 가격 자료가 없습니다.')
    p = cost.price(dict(chip=chip,boards=plan.n,k=plan.k,reads=plan.n*plan.k,
                        design=plan.design),inputs('base'))
    return (plan.n,p['physical_cycles'],p['reserved_days'])


def resource(panel,hist,scenario):
    size = sum(hist.values())
    def avg(fn):
        return math.fsum(fn(k)*n for k,n in hist.items())/size
    out = dict(boards=avg(lambda k:k[0]),cycles=avg(lambda k:k[1]),
               days='',hours='',hardware_krw='',cost_krw='')
    if panel in CHIPS:
        out['days'] = avg(lambda k:k[2])
        for i,name in enumerate(('cost_krw','hardware_krw','hours')):
            out[name] = avg(lambda k:bill(panel,scenario,*k)[i])
    return out
