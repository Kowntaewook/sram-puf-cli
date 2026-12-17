"""Paired refinement study. The scoring reference never enters a decision."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys

import boot
import correction
from damping_study import P6
from evidence_study import batches
import guard
import joint_study as paired
import refine_adjustment as rule
import relative
import selector
import selector_study as old
import taltech as t
from transfer_study import by_panel

FREEZE = '1edc2226c61f145cdbe76ef159b78ed8c92d91ca'
HASHES = {
    'src/refine_adjustment.py': '63e12d82c070384a68ca3bf94f73e321d1c2ccceecf09b42d3b33d411836fd91',
    'validation/REFINE_PLAN.md': '27f8b23e1d3a7bcbc6bb0854fc5429f411af86816197eb9dd98b1977c0797726',
    'src/selector_study.py': '5610cbdedf33e373345ec831e156d735a7ddecd46117de63192bbd327b5c6227',
    'results/selector/main.csv': '210ee9af9cfb19b8f348884fdec830bf3653ff807061a22145a5785123b449d8',
    'results/selector/stress.csv': 'a50d9c0da95a324584eadb19bcd3e209db5bf8390a809fee53a006d4db840d1c',
    'results/selector/rfaudit.csv': '11e14cd444e149292e590a6f435d718a037432cb21111235b59e25b3cd95f80a',
    'results/selector/p6.csv': 'bf25eb9a2c1817a4bc0cb6b6e6a465a2ab24e2ab6a27c93b57d4cd75cc144824',
    'results/selector/validation.csv': '5049dce64c5931b2cbe79cd2a9c46322f4df01cb24ebfd4552d746f60b5dc915',
    'results/selector/skewcheck.csv': 'fca4ec39f1e803ee9e9fe729c0c631c1367c06395b8e8573fbe9423fbd37d181',
    'results/selector/p6audit.csv': '0d3303782afac8bdd2f9ba0aa0cd53801667461a1eb389b1d32e54326eb8dee7',
    'results/selector/peaks.csv': '72859b5b17a2335c395342f246153084dd2e5236cd35243279ecde888612f540'
}
OUT = t.OUT/'refine'
REPLAY = ('main','stress','rfaudit','p6','validation','skewcheck','p6audit','peaks')
SAMPLES = REPLAY+('fresh','skew','rfcheck','p6check')
MAIN = ('main','validation','fresh')
STRESS = ('stress','skewcheck','skew')
P6_SAMPLES = ('p6','p6audit','p6check')
RF_SAMPLES = ('rfaudit','rfcheck')
BLOCKED = ('validation','stress','peaks','skewcheck','rfaudit','fresh','skew','rfcheck')
BLOCKS = 20
METHODS = ('midpoint','early','transfer','damping','selector','refine')
TRACKED = METHODS[2:]
M2 = 'RF_128x64_m2_a'
key = old.key


def verify():
    lock = old.verify()
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return lock


def baseline():
    records = {(s,key(r)):r for s in REPLAY for r in selector.read(s)}
    flags = {}
    m2 = []
    for (s,k),r in records.items():
        if s=='main' and r['family']!='original':
            rmse,rate,_ = paired.outcomes(r,'selector','transfer')
            flags[k] = dict(rmse18=int(rmse=='loss'),rate5=int(rate=='loss'))
        if s=='rfaudit' and r['panel']==M2:
            m2.append(r)
    if (len(flags)!=340 or sum(f['rmse18'] for f in flags.values())!=18
            or sum(f['rate5'] for f in flags.values())!=5 or sum(any(f.values()) for f in flags.values())!=21
            or len(m2)!=52 or sum(r['damping_created']-r['damping_saved'] for r in m2)!=10):
        raise ValueError('고정 목록 또는 RF 초과 건수를 확인해 주세요.')
    return records,flags


def jobs(lock,flags):
    follow = {'main':('fresh',20270113),'stress':('skew',20270114),
              'rfaudit':('rfcheck',20270115),'p6':('p6check',20270116)}
    for m,p,y in old.jobs(lock,old.baseline()[1]):
        s = m['sample']
        if s not in REPLAY:
            continue
        ids = flags.get(key(m)) if s in (*MAIN,*RF_SAMPLES,*P6_SAMPLES) else None
        meta = dict(m,**(ids or dict(rmse18=0,rate5=0)))
        yield meta,p,y
        if s in follow:
            name,seed = follow[s]
            n = 20000 if s in ('main','stress') else m['trials']
            yield dict(meta,sample=name,seed=seed,trials=n),p,y


def predict(path,ref,target,slot):
    x,a,c,d,selected,why,_,_ = old.predict(path,ref,target,slot)
    offer = rule.proposal(path[:x.boards],x,ref,slot,c,d,selected,rule.tail.history().width)
    return x,a,c,d,selected,why,offer


class Score:
    def __init__(self,meta):
        self.meta = meta
        self.target = meta['target_rmse_pp']
        self.n = meta['trials']
        self.policy = guard.policy(meta['reference'],self.target)
        s = meta['sample']
        self.against = None
        if s=='main' and (meta['rmse18'] or meta['rate5']):
            self.against = 'transfer'
        if s in RF_SAMPLES and meta['panel']==M2:
            self.against = 'damping'
        self.parts = defaultdict(Counter)
        self.counts = Counter()
        self.sums = [0.]*len(METHODS)
        self.over = [0]*len(METHODS)
        self.losses = [boot.PairedLoss() for _ in TRACKED[:-1]]
        self.saved,self.created = [0]*3,[0]*3
        self.blocks = []
        if s in BLOCKED:
            if self.n%BLOCKS:
                raise ValueError('동일한 크기의 블록이 필요합니다.')
            self.blocks = [[0.,0,0.,0,0.,0,0.,0] for _ in range(BLOCKS)]

    def add(self,j,obs,pred,truth):
        x,a,c,d,selected,why,offer = pred
        target = self.target
        shift,reason = rule.finish(x,selected,offer,target)
        _,_,action,h = guard.decide(*self.policy,obs)
        mid = obs.mean-truth
        if action=='apply':
            mid -= h
        raw = x.mean-truth
        prior,damped,before,after = raw-c.shift,raw-d.shift,raw-selected.shift,raw-shift
        errors = mid,raw-a.shift,prior,damped,before,after
        self.counts[x.boards] += 1
        self.counts[reason] += 1
        for i,err in enumerate(errors):
            self.sums[i] += err*err
            self.over[i] += abs(err)>target
        final_sq = after*after
        final_over = abs(after)>target
        for i,loss in enumerate(self.losses):
            prev = errors[i+2]
            loss.add(prev*prev-final_sq)
            if abs(prev)>target:
                if not final_over:
                    self.saved[i] += 1
            elif final_over:
                self.created[i] += 1
        if self.blocks:
            block = self.blocks[j*BLOCKS//self.n]
            for i,err in enumerate(errors[2:]):
                block[2*i] += err*err
                block[2*i+1] += abs(err)>target
        if self.against:
            base = prior if self.against=='transfer' else damped
            motion = ('equal' if before==base else 'down' if before<base else 'up')
            final = d.reason if why!='same' else 'same'
            g = self.parts[x.boards,final,why,motion,reason]
            g['n'] += 1
            g['loss'] += before*before-base*base
            g['gain'] += before*before-final_sq
            if abs(base)<=target<abs(before):
                g['low' if before<0 else 'high'] += 1
            if abs(before)<=target<abs(base):
                g['saved'] += 1
            g['new'] += abs(before)<=target<abs(after)
            g['removed'] += abs(after)<=target<abs(before)

    def finish(self):
        n,c,m = self.n,self.counts,self.meta
        row = dict(m,n24=c[24],n36=c[36],n48=c[48])
        for i,name in enumerate(METHODS):
            row[name+'_rmse_pp'] = math.sqrt(self.sums[i]/n)
            row[name+'_exceed_pct'] = 100*self.over[i]/n
        for i,loss in enumerate(self.losses):
            for label,value in paired.paired(loss,self.saved[i],self.created[i],n).items():
                row[TRACKED[i]+'_'+label] = value
        for name in rule.LABELS:
            row['n_'+name] = c[name]
        parts = []
        for (boards,branch,why,motion,reason),g in sorted(self.parts.items()):
            case = {k:m[k] for k in ('sample','panel','reference','scenario','target_rmse_pp')}
            case.update(against=self.against,boards=boards,branch=branch,selection=why,motion=motion,
                        reason=reason,count=g['n'],trials=n,loss_pp2=g['loss']/n,
                        created_low=g['low'],created_high=g['high'],saved=g['saved'],
                        gain_pp2=g['gain']/n,new=g['new'],removed=g['removed'])
            parts.append(case)
        if self.against:
            check_parts(row,parts)
        return row,parts,self.blocks


def check_parts(row,parts):
    against = 'transfer' if row['sample']=='main' else 'damping'
    loss = math.fsum(p['loss_pp2'] for p in parts)
    gain = math.fsum(p['gain_pp2'] for p in parts)
    delta = row['selector_rmse_pp']**2-row[against+'_rmse_pp']**2
    net = sum(p['created_low']+p['created_high']-p['saved'] for p in parts)
    if (sum(p['count'] for p in parts)!=row['trials'] or abs(loss-delta)>1e-12
            or abs(gain-row['selector_gain_pp2'])>1e-12
            or sum(p['new'] for p in parts)!=row['selector_created']
            or sum(p['removed'] for p in parts)!=row['selector_saved']
            or abs(100*net/row['trials']-(row['selector_exceed_pct']-row[against+'_exceed_pct']))>1e-12):
        raise ValueError('분기별 기여도와 전체 차이가 일치하지 않습니다.')


def evaluate(batch):
    cases,panel,truth = batch
    scores = [Score(m) for m in cases]
    flat = [v for row in panel for v in row]
    units = list(map(relative.ticks,flat))
    ref = cases[0]['reference']
    seed = cases[0]['seed']
    for j,(indices,slot) in enumerate(paired.assignments(len(panel),seed,max(s.n for s in scores))):
        path = [units[i] for i in indices]
        pred = None
        for score in scores:
            if j>=score.n:
                continue
            # Sorted from most permissive to strictest. Reuse a stop only when
            # the stricter test passes there too. The midpoint model is target-specific.
            if pred is None or pred[0].se>score.target or obs.se>score.target:
                pred = predict(path,ref,score.target,slot)
                obs = correction.observe((flat[i] for i in indices),score.target)
                x,_,_,_,d,_,_ = pred
                if obs.boards!=x.boards or not rule.early.in_range(x,d.shift):
                    raise ValueError('종료 또는 관측 범위 검산 오류')
            score.add(j,obs,pred,truth)
    return [s.finish() for s in scores]


def validate(r,records):
    if r['n24']+r['n36']+r['n48']!=r['trials'] or sum(r['n_'+k] for k in rule.LABELS)!=r['trials']:
        raise ValueError('전체 시행 횟수와 종료 및 보정 횟수가 다릅니다.')
    if r['trials']-r['n_unchanged']>r['n24']:
        raise ValueError('첫 종료 범위를 벗어났습니다.')
    if r['sample'] in REPLAY:
        prior = records[r['sample'],key(r)]
        fields = [m+suffix for m in METHODS[:-1] for suffix in ('_rmse_pp','_exceed_pct')]
        for k in ('seed','trials','n24','n36','n48',*fields):
            if abs(r[k]-prior[k])>1e-12:
                raise ValueError(f'기존 결과 불일치 {key(r)} {k}')
    for m in TRACKED[:-1]:
        delta = r[m+'_rmse_pp']**2-r['refine_rmse_pp']**2
        rate = r[m+'_exceed_pct']-r['refine_exceed_pct']
        if abs(delta-r[m+'_gain_pp2'])>1e-12 or abs(rate-r[m+'_gain_pp'])>1e-12:
            raise ValueError('짝지은 차이의 합계 오류')


def block_rows(blocks):
    out = []
    for (s,k),data in sorted(blocks.items()):
        for j,values in enumerate(data):
            row = dict(sample=s,panel=k[0],reference=k[1],scenario=k[2],target_rmse_pp=k[3],block=j)
            for i,name in enumerate(TRACKED):
                row[name+'_sse'] = values[2*i]
                row[name+'_count'] = values[2*i+1]
            out.append(row)
    return out


def subsets(sample,rows):
    if sample in MAIN:
        yield 'original',[r for r in rows if r['family']=='original']
        pool = [r for r in rows if r['family']!='original']
        yield 'changed',pool
        for name in ('rmse18','rate5','focus29','loss110','rf97'):
            yield name,[r for r in pool if r[name]]
        yield 'union21',[r for r in pool if r['rmse18'] or r['rate5']]
        yield 'union29',[r for r in pool if r['rmse21'] or r['rate15']]
    else:
        pool = rows
        yield 'all',pool
    if sample in RF_SAMPLES:
        yield 'rf97',[r for r in pool if r['rf97']]
        yield 'rf-rest',[r for r in pool if not r['rf97']]
    if sample in MAIN or sample in RF_SAMPLES:
        m2 = [r for r in pool if r['panel']==M2]
        yield 'm2_a',m2
        for name,group in (('m2-high',('sd_1.5','sd_2')),('m2-1.5',('sd_1.5',)),('m2-2',('sd_2',))):
            yield name,[r for r in m2 if r['scenario'] in group]
        yield 'm2-rest',[r for r in m2 if r['scenario'] not in ('sd_1.5','sd_2')]
    if sample in MAIN or sample in P6_SAMPLES or sample in RF_SAMPLES:
        yield 'sd2',[r for r in pool if r['scenario']=='sd_2']
        yield 'modes',[r for r in pool if r['scenario']=='two_modes']
    if sample not in (*P6_SAMPLES,*RF_SAMPLES):
        yield 'rf',[r for r in pool if old.rf(r)]
        yield 'without-xmc',[r for r in pool if r['panel']!='XMC2016']
        yield 'p6',[r for r in pool if r['panel']==P6]


def transition(row,against='transfer'):
    before = paired.outcomes(row,'selector',against)
    after = paired.outcomes(row,'refine',against)
    def change(a,b):
        if a=='loss':
            return 'retained' if b=='loss' else 'resolved'
        return 'new' if b=='loss' else 'clear'
    return dict(rmse_change=change(before[0],after[0]),exceed_change=change(before[1],after[1]))


def focus_table(tables):
    groups = defaultdict(list)
    for case in tables['causes']:
        groups[case['sample'],key(case)].append(case)
    fresh = {key(r):r for r in tables['fresh']}
    for sample in ('main',*RF_SAMPLES):
        for r in tables[sample]:
            if sample=='main' and not (r['rmse18'] or r['rate5']):
                continue
            if sample in RF_SAMPLES and r['panel']!=M2:
                continue
            cases = groups[sample,key(r)]
            check_parts(r,cases)
            against = cases[0]['against']
            row = {k:r[k] for k in ('sample','panel','reference','scenario','target_rmse_pp',
                                    'trials','rmse18','rate5')}
            row['against'] = against
            loss,rate = Counter(),Counter()
            for p in cases:
                k = p['branch'] if sample=='main' else p['selection']
                loss[k] += p['loss_pp2']
                rate[k] += p['created_low']+p['created_high']-p['saved']
            row['mse_driver'] = max(loss,key=loss.get) if sum(loss.values())>0 else 'none'
            row['rate_driver'] = max(rate,key=rate.get) if sum(rate.values())>0 else 'none'
            for name in ('created_low','created_high','saved','new','removed'):
                row[name] = sum(p[name] for p in cases)
            row['before_net'] = row['created_low']+row['created_high']-row['saved']
            row['after_net'] = r[against+'_created']-r[against+'_saved']
            if row['after_net']!=row['before_net']+row['new']-row['removed']:
                raise ValueError('초과 건수 합산 오류')
            row['before_mse_pp2'] = math.fsum(loss.values())
            row['after_mse_pp2'] = -r[against+'_gain_pp2']
            row.update(transition(r,against))
            for label,case in (('',r),('fresh_',fresh.get(key(r)) if sample=='main' else None)):
                for method in TRACKED:
                    for metric in ('_rmse_pp','_exceed_pct'):
                        row[label+method+metric] = case[method+metric] if case else None
            yield row


def block_index(tables):
    index = defaultdict(dict)
    for b in tables['blocks']:
        group = index[b['sample'],key(b)]
        if b['block'] in group:
            raise ValueError('중복된 블록입니다.')
        group[b['block']] = b
    for s in BLOCKED:
        for r in tables[s]:
            data = index[s,key(r)]
            if set(data)!=set(range(BLOCKS)):
                raise ValueError('검증 블록이 누락되었습니다.')
            for method in TRACKED:
                rmse = math.sqrt(math.fsum(b[method+'_sse'] for b in data.values())/r['trials'])
                rate = 100*sum(b[method+'_count'] for b in data.values())/r['trials']
                if abs(rmse-r[method+'_rmse_pp'])>1e-12 or abs(rate-r[method+'_exceed_pct'])>1e-12:
                    raise ValueError('블록과 전체 점수가 일치하지 않습니다.')
    if len(index)!=sum(len(tables[s]) for s in BLOCKED):
        raise ValueError('예상하지 않은 검증 블록입니다.')
    return index


def jackknife(sample,group,rows,method,against,index):
    """Delete the same block in each condition. Positive deltas are losses."""
    n = len(rows)
    def estimate(r,m,b):
        total = r['trials']
        left = total-total//BLOCKS
        sse = total*r[m+'_rmse_pp']**2-b[m+'_sse']
        count = round(total*r[m+'_exceed_pct']/100)-b[m+'_count']
        return math.sqrt(max(0.,sse)/left),100*count/left
    values = []
    for j in range(BLOCKS):
        sums = [0.,0.]
        for r in rows:
            b = index[sample,key(r)][j]
            new = estimate(r,method,b)
            base = estimate(r,against,b)
            for i in range(2):
                sums[i] += new[i]-base[i]
        values.append([v/n for v in sums])
    result = dict(sample=sample,subset=group,method=method,against=against,conditions=n,blocks=BLOCKS)
    for i,(metric,name) in enumerate((('rmse_pp','rmse'),('exceed_pct','exceed'))):
        delta = math.fsum(r[method+'_'+metric]-r[against+'_'+metric] for r in rows)/n
        mean = math.fsum(v[i] for v in values)/BLOCKS
        se = math.sqrt((BLOCKS-1)/BLOCKS*math.fsum((v[i]-mean)**2 for v in values))
        result[name+'_delta_pp'] = delta
        result[name+'_mcse_pp'] = se
    if len({r['trials'] for r in rows})!=1:
        raise ValueError('블록 비교는 조건별 시행 수가 같아야 합니다.')
    total = sum(r['trials'] for r in rows)
    result['net_events'] = round(result['exceed_delta_pp']*total/100)
    result['mcse_events'] = result['exceed_mcse_pp']*total/100
    return result


def reports(tables):
    summaries,changes,panels,uncertainty = [],[],[],[]
    index = block_index(tables)
    for sample in SAMPLES:
        for group,rows in subsets(sample,tables[sample]):
            if not rows:
                raise ValueError(f'빈 비교 집합 {sample} {group}')
            for against in METHODS[:-1]:
                summaries.append(paired.summary(sample,group,rows,'refine',against))
                if sample in BLOCKED and against in TRACKED[:-1]:
                    uncertainty.append(jackknife(sample,group,rows,'refine',against,index))
                    if against=='damping' and sample in RF_SAMPLES:
                        uncertainty.append(jackknife(sample,group,rows,'selector',against,index))
                if against=='selector':
                    continue
                out = dict(sample=sample,subset=group,against=against,conditions=len(rows))
                data = [transition(r,against) for r in rows]
                for metric in ('rmse','exceed'):
                    freq = Counter(r[metric+'_change'] for r in data)
                    for name in ('resolved','retained','new','clear'):
                        out[metric+'_'+name] = freq[name]
                changes.append(out)
            if group in ('changed','original','all'):
                for panel,block in sorted(by_panel(rows).items()):
                    for against in TRACKED[:-1]:
                        row = paired.summary(sample,group,block,'refine',against)
                        panels.append(dict(panel=panel,**row))
    return dict(summary=summaries,changes=changes,panels=panels,
                uncertainty=uncertainty,focus=list(focus_table(tables)))


def run():
    records,flags = baseline()
    blocks,parts = {},[]
    tasks = list(jobs(verify(),flags))
    work = batches(tasks)
    # Start long P6 jobs early, so the last worker does not run alone.
    work.sort(key=lambda b:-max(m['trials'] for m in b[0]) if b[0][0]['sample'] in P6_SAMPLES else 0)
    print(len(work),len(tasks),sum(m['trials'] for m,_,_ in tasks),file=sys.stderr,flush=True)
    tables = {s:[] for s in SAMPLES}
    with ProcessPoolExecutor(max_workers=7) as pool:
        for i,group in enumerate(pool.map(evaluate,work),1):
            for row,detail,block in group:
                if block:
                    blocks[row['sample'],key(row)] = block
                validate(row,records)
                tables[row['sample']].append(row)
                parts.extend(detail)
            if i%25==0 or i==len(work):
                print(f'{i}/{len(work)}',file=sys.stderr,flush=True)
    verify()
    for rows in tables.values():
        rows.sort(key=key)
    parts.sort(key=lambda r:(r['sample'],key(r),r['boards'],r['reason']))
    tables.update(causes=parts)
    tables['blocks'] = block_rows(blocks)
    tables.update(reports(tables))
    OUT.mkdir(exist_ok=True)
    for name,rows in tables.items():
        (OUT/(name+'.csv')).write_bytes(t.csv_bytes(rows))
    spec = dict(freeze=FREEZE,hashes=HASHES)
    (OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run()
