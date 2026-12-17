"""Paired evaluation of the frozen post-stop selector on SRAM reliability scores."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys

import boot
import correction
import damping
import damping_study as old
import guard
import joint_study as paired
import relative
import selector_adjustment as rule
import taltech as t
from transfer_study import by_panel

FREEZE = '61903c5a3ae538c6d32a65294afd1b95d82f933c'
HASHES = {
    'src/selector_adjustment.py': '55506f1b30f9dab4e25df22cdab525f67d2eeaf0372e3423ec62d82779943dbc',
    'validation/SELECTOR_PLAN.md': '8bacb8f305dd7e6e340510f4609da8ff8e8b7b39295939d8902ac5cbe5f5bbab',
    'src/damping_study.py': '05f39b24366ee9947506887eddc16387e2058c129ae8a8595a139605d0d9297c',
    'results/damping/main.csv': '46759f6edd64d4b6fd203db818218d1b87868f81110f83eabc32a86b2c8d4537',
    'results/damping/repeat.csv': '78b04988cf9f90ad367895254b906ed0d6e861130b30e77e9c4b6ea5f85d89cd',
    'results/damping/extra.csv': '93aebac713cda873f1a59c897cb74a857819a2ecd2a4bc1c44831e3a7b91efbe',
    'results/damping/fresh.csv': 'c53318c0be85e3882cd1955896154675807d1a1956c8ab3c8156291f98d560da',
    'results/damping/new.csv': '2e1b59080e816b6cf116d9b94401ad92ae92e3a4e20381e73ca28ff84827daf9',
    'results/damping/confirm.csv': '149e9d792ab852e8a336e11911436fde0b97b8c0729b438bd3a605ebc993d435',
    'results/damping/holdout.csv': '569c325213ea6739a46681c8df62631786762495c0d4a54b3953026a406ae211',
    'results/damping/check.csv': '2be180791cc73c61b074e6778e00772639c6577e5850fe7b38604f756a9b2bd7',
    'results/damping/stress.csv': '97730a250e296a93db5ca44cacb7394e8549caa8e6829ae13cf9df1975b24f18',
    'results/damping/precision.csv': '969fcf3bb5ac0059ee66e2ce41912f1523b893745103d60c5bbe51a2804a6d01',
    'results/damping/replica.csv': '20306261ec7e3d718fd1ca152d9fa89d371244a3bb11fbdd3568746773e42fdb',
    'results/damping/recheck.csv': '817e94c1911bb0620d63c76992c4d12d2b5801fc7f0cd6e72ba24960d215440b',
    'results/damping/curve.csv': '875425d182536e9fb4e7756cd82f4c61b62089ff33ca58429d6ff7b2106a527a',
    'results/damping/replay.csv': '8aa53b87d06d54426581494cd00f959f0a725e99eaaca0b9cb738ad1a53c1a87',
    'results/damping/asymmetry.csv': 'be4674ceee7781822b21a67dc7a7b79714116780ad69cf5aadd46a53588523eb',
    'results/damping/radial.csv': 'd90a59a71e4cae9aab7656d21eea0208d4075c40cd8322d2a4fd8bb99c245a79',
    'results/damping/p6.csv': '521e071bbebd515450e70aa467e4b9d6bf0812dce93658dd2bf53c7cd58098cc',
    'results/damping/trial.csv': '9acd3bed7e0fbc7a16de8d028d2ba352958def5c6973f068969f7c2d5f460bed',
    'results/damping/skew.csv': 'f1f4d8c30448591b60d03a220f5d0d66a9555f5166089d68c78d765ec40d1b56',
    'results/damping/p6check.csv': 'b10b5169e47b7cdadf16d0be01e05400ac0473a03813e62165bed7e4c50fd997',
    'results/damping/peaks.csv': 'ddb7408a2c7091bc48c261a2445226104c8b292bec720d5cbf9df8865e01bcf0'
}
OUT = t.OUT/'selector'
SAMPLES = old.SAMPLES+('validation','skewcheck','p6audit','rfaudit')
MAIN = old.MAIN+('validation',)
STRESS = old.STRESS+('skewcheck',)
P6_SAMPLES = ('p6','p6check','p6audit')
BLOCKED = ('validation','skewcheck','rfaudit')
BLOCKS = 20
METHODS = ('midpoint','early','transfer','damping','revert','direction','selector')
key = old.key


def verify():
    lock = old.verify()
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return lock


def rf(r):
    return r['panel'].startswith('RF_')


def baseline():
    records = {(s,key(r)):r for s in old.SAMPLES for r in damping.read(s)}
    flags = {}
    for (s,k),r in records.items():
        if s=='main' and r['family']!='original':
            rmse,rate,_ = paired.outcomes(r,'damping','transfer')
            flags[k] = dict(loss110=int(rmse=='loss'),rf97=int(rf(r) and rmse=='loss'),
                            rate14=int(rate=='loss'))
    counts = [sum(f[k] for f in flags.values()) for k in ('loss110','rf97','rate14')]
    if (len(records)!=4708 or len(flags)!=340 or counts!=[110,97,14]
            or sum(any(f.values()) for f in flags.values())!=116):
        raise ValueError('기준 실행의 조건 목록을 확인해 주세요.')
    return records,flags


def jobs(lock,flags):
    empty = dict(loss110=0,rf97=0,rate14=0)
    for m,p,y in old.jobs(lock,old.baseline()[1],[]):
        s = m['sample']
        active = s in old.MAIN or s in P6_SAMPLES
        meta = dict(m,**(flags.get(key(m),empty) if active else empty))
        yield meta,p,y
        if s=='main':
            yield dict(meta,sample='validation',seed=20270109,trials=20000),p,y
            if rf(m) and m['family']!='original':
                yield dict(meta,sample='rfaudit',seed=20270112,trials=100000),p,y
        if s=='stress':
            yield dict(meta,sample='skewcheck',seed=20270110,trials=20000),p,y
        if s=='p6':
            n = 500000 if m['scenario']=='sd_2' else 100000
            yield dict(meta,sample='p6audit',seed=20270111,trials=n),p,y


def predict(path,ref,target,slot):
    x,a,_,c,d,center,scale = old.predict(path,ref,target,slot)
    chosen,why = rule.select(path[:x.boards],x,a,c,d,rule.tail.history().width)
    return x,a,c,d,chosen,why,center,scale


class Score:
    def __init__(self,meta):
        self.meta = meta
        self.target = meta['target_rmse_pp']
        self.n = meta['trials']
        self.policy = guard.policy(meta['reference'],self.target)
        self.explain = meta['sample']=='main' and (meta['loss110'] or meta['rate14'])
        self.parts = defaultdict(Counter)
        self.counts = Counter()
        self.sums = [0.]*len(METHODS)
        self.over = [0]*len(METHODS)
        self.losses = [boot.PairedLoss() for _ in METHODS[:4]]
        self.saved,self.created = [0]*4,[0]*4
        self.blocks = []
        if meta['sample'] in BLOCKED:
            if self.n%BLOCKS:
                raise ValueError('동일한 크기의 블록이 필요합니다.')
            self.blocks = [[0.,0,0.,0,0.,0] for _ in range(BLOCKS)]

    def add(self,j,obs,pred,truth):
        x,a,c,d,chosen,why,center,scale = pred
        target = self.target
        _,_,action,shift = guard.decide(*self.policy,obs)
        mid = obs.mean-truth
        if action=='apply':
            mid -= shift
        raw = x.mean-truth
        prior,after = raw-c.shift,raw-d.shift
        revert = prior if d.reason=='recenter' else after
        direction = prior if why=='outward' else after
        final = raw-chosen.shift
        errors = mid,raw-a.shift,prior,after,revert,direction,final
        self.counts[x.boards] += 1
        self.counts[why] += 1
        for i,err in enumerate(errors):
            self.sums[i] += err*err
            self.over[i] += abs(err)>target
        final_sq = final*final
        final_over = abs(final)>target
        for i,loss in enumerate(self.losses):
            prev = errors[i]
            loss.add(prev*prev-final_sq)
            if abs(prev)>target:
                if not final_over:
                    self.saved[i] += 1
            elif final_over:
                self.created[i] += 1
        if self.blocks:
            block = self.blocks[j*BLOCKS//self.n]
            for i,err in enumerate((prior,after,final)):
                block[2*i] += err*err
                block[2*i+1] += abs(err)>target
        if self.explain:
            motion = ('same' if c.shift==d.shift else 'reverse' if c.shift*d.shift<0 else
                      'smaller' if abs(d.shift)<abs(c.shift) else 'larger')
            reason = d.reason if c.shift!=d.shift else 'same'
            g = self.parts[x.boards,reason,motion,why]
            g['n'] += 1
            prev = prior
            for label,err in (('center',raw-center),('scale',raw-scale),('peaks',after)):
                g[label] += err*err-prev*prev
                g[label+'_net'] += (abs(err)>target)-(abs(prev)>target)
                prev = err
            g['loss'] += after*after-prior*prior
            g['recovered'] += after*after-final_sq
            if abs(prior)<=target<abs(after):
                g['low' if after<0 else 'high'] += 1
            elif abs(after)<=target<abs(prior):
                g['rescued'] += 1
            g['saved'] += (abs(after)>target)-final_over

    def finish(self):
        n,c,m = self.n,self.counts,self.meta
        row = dict(m,n24=c[24],n36=c[36],n48=c[48])
        for i,name in enumerate(METHODS):
            row[name+'_rmse_pp'] = math.sqrt(self.sums[i]/n)
            row[name+'_exceed_pct'] = 100*self.over[i]/n
        for i,loss in enumerate(self.losses):
            for label,value in paired.paired(loss,self.saved[i],self.created[i],n).items():
                row[METHODS[i]+'_'+label] = value
        for name in rule.LABELS:
            row['n_'+name] = c[name]
        parts = []
        for (boards,reason,motion,why),g in sorted(self.parts.items()):
            case = {k:m[k] for k in ('sample','panel','reference','scenario','target_rmse_pp')}
            case.update(boards=boards,reason=reason,motion=motion,selection=why,count=g['n'],trials=n,
                        loss_pp2=g['loss']/n,created_low=g['low'],created_high=g['high'],
                        rescued=g['rescued'],recovered_pp2=g['recovered']/n,net_saved=g['saved'])
            for label in ('center','scale','peaks'):
                case[label+'_pp2'] = g[label]/n
                case[label+'_net'] = g[label+'_net']
            parts.append(case)
        if self.explain:
            check_parts(row,parts)
        return row,parts,self.blocks


def check_parts(row,parts):
    loss = math.fsum(p['loss_pp2'] for p in parts)
    gain = math.fsum(p['recovered_pp2'] for p in parts)
    delta = row['damping_rmse_pp']**2-row['transfer_rmse_pp']**2
    extra = sum(p['created_low']+p['created_high']-p['rescued'] for p in parts)
    stages = ('center','scale','peaks')
    if (sum(p['count'] for p in parts)!=row['trials'] or abs(loss-delta)>1e-12
            or abs(gain-row['damping_gain_pp2'])>1e-12
            or sum(p['net_saved'] for p in parts)!=row['damping_saved']-row['damping_created']
            or abs(100*extra/row['trials']-(row['damping_exceed_pct']-row['transfer_exceed_pct']))>1e-12
            or abs(math.fsum(p[k+'_pp2'] for p in parts for k in stages)-loss)>1e-12
            or sum(p[k+'_net'] for p in parts for k in stages)!=extra):
        raise ValueError('단계별 기여도와 전체 차이가 일치하지 않습니다.')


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
                x,_,_,_,d,_,_,_ = pred
                if obs.boards!=x.boards or not rule.early.in_range(x,d.shift):
                    raise ValueError('종료 또는 관측 범위 검산 오류')
            score.add(j,obs,pred,truth)
    return [s.finish() for s in scores]


def validate(r,records):
    if r['n24']+r['n36']+r['n48']!=r['trials']:
        raise ValueError('시행 수가 맞지 않습니다.')
    if sum(r['n_'+name] for name in rule.LABELS)!=r['trials'] or r['n_keep']+r['n_same']<r['n36']+r['n48']:
        raise ValueError('선택 횟수가 맞지 않습니다.')
    if r['sample'] in old.SAMPLES:
        prior = records[r['sample'],key(r)]
        for k in ('seed','trials','n24','n36','n48','midpoint_rmse_pp','midpoint_exceed_pct',
                  'early_rmse_pp','early_exceed_pct','damping_rmse_pp','damping_exceed_pct',
                  'transfer_rmse_pp','transfer_exceed_pct'):
            if abs(r[k]-prior[k])>1e-12:
                raise ValueError(f'기존 결과 불일치 {key(r)} {k}')
    for m in METHODS[:4]:
        delta = r[m+'_rmse_pp']**2-r['selector_rmse_pp']**2
        rate = r[m+'_exceed_pct']-r['selector_exceed_pct']
        if abs(delta-r[m+'_gain_pp2'])>1e-12 or abs(rate-r[m+'_gain_pp'])>1e-12:
            raise ValueError('짝지은 차이의 합계 오류')


def block_rows(blocks):
    out = []
    for (s,k),data in sorted(blocks.items()):
        for j,values in enumerate(data):
            row = dict(sample=s,panel=k[0],reference=k[1],scenario=k[2],target_rmse_pp=k[3],block=j)
            for i,name in enumerate(('transfer','damping','selector')):
                row[name+'_sse'] = values[2*i]
                row[name+'_count'] = values[2*i+1]
            out.append(row)
    return out


def subsets(sample,rows):
    if sample in MAIN:
        yield 'original',[r for r in rows if r['family']=='original']
        pool = [r for r in rows if r['family']!='original']
        yield 'changed',pool
        for name in ('rmse21','rate15','focus29','regressed194','rate34','main7'):
            yield name,[r for r in pool if r[name]]
        yield 'union29',[r for r in pool if r['rmse21'] or r['rate15']]
    else:
        pool = rows
        yield 'all',pool
        if sample in STRESS:
            for name in ('stress8','stress10'):
                yield name,[r for r in rows if r[name]]
    if sample in MAIN or sample=='rfaudit':
        for name in ('loss110','rf97','rate14'):
            yield name,[r for r in pool if r[name]]
        yield 'rf-rest',[r for r in pool if rf(r) and not r['rf97']]
    if sample in MAIN or sample in P6_SAMPLES or sample=='rfaudit':
        yield 'sd2',[r for r in pool if r['scenario']=='sd_2']
        yield 'modes',[r for r in pool if r['scenario']=='two_modes']
    if sample=='peaks':
        for family in ('variance','peaks'):
            yield family,[r for r in pool if r['family']==family]
    if sample not in P6_SAMPLES:
        yield 'rf',[r for r in pool if rf(r)]
    if sample not in (*P6_SAMPLES,'rfaudit'):
        yield 'without-xmc',[r for r in pool if r['panel']!='XMC2016']
        yield 'p6',[r for r in pool if r['panel']==old.P6]


def transition(row,against='transfer'):
    before = paired.outcomes(row,'damping',against)
    after = paired.outcomes(row,'selector',against)
    def change(a,b):
        if a=='loss':
            return 'retained' if b=='loss' else 'resolved'
        return 'new' if b=='loss' else 'clear'
    return dict(rmse_change=change(before[0],after[0]),exceed_change=change(before[1],after[1]))


def focus_table(tables):
    parts = defaultdict(list)
    for p in tables['causes']:
        parts[key(p)].append(p)
    validation = {key(r):r for r in tables['validation']}
    audit = {key(r):r for r in tables['rfaudit']}
    for r in tables['main']:
        if not (r['loss110'] or r['rate14']):
            continue
        row = {k:r[k] for k in ('panel','reference','scenario','target_rmse_pp',
                                'loss110','rf97','rate14','trials')}
        details = parts[key(r)]
        check_parts(r,details)
        stages = ('center','scale','peaks')
        for k in stages:
            row[k+'_pp2'] = math.fsum(p[k+'_pp2'] for p in details)
            row[k+'_net'] = sum(p[k+'_net'] for p in details)
        row['rmse_driver'] = max(stages,key=lambda k:row[k+'_pp2']) if r['loss110'] else 'none'
        row['rate_driver'] = max(stages,key=lambda k:row[k+'_net']) if r['rate14'] else 'none'
        for k in ('created_low','created_high','rescued','net_saved'):
            row[k] = sum(p[k] for p in details)
        for prefix,case in (('main_',r),('validation_',validation[key(r)]),('audit_',audit.get(key(r)))):
            for method in ('transfer','damping','selector'):
                for metric in ('_rmse_pp','_exceed_pct'):
                    row[prefix+method+metric] = case[method+metric] if case else None
            for metric in ('rmse_change','exceed_change'):
                row[prefix+metric] = transition(case)[metric] if case else None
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
            for method in ('transfer','damping','selector'):
                rmse = math.sqrt(math.fsum(b[method+'_sse'] for b in data.values())/r['trials'])
                rate = 100*sum(b[method+'_count'] for b in data.values())/r['trials']
                if abs(rmse-r[method+'_rmse_pp'])>1e-12 or abs(rate-r[method+'_exceed_pct'])>1e-12:
                    raise ValueError('블록과 전체 점수가 일치하지 않습니다.')
    if len(index)!=sum(len(tables[s]) for s in BLOCKED):
        raise ValueError('예상하지 않은 검증 블록입니다.')
    return index


def jackknife(sample,group,rows,against,index):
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
            new = estimate(r,'selector',b)
            base = estimate(r,against,b)
            for i in range(2):
                sums[i] += new[i]-base[i]
        values.append([v/n for v in sums])
    result = dict(sample=sample,subset=group,against=against,conditions=n,blocks=BLOCKS)
    for i,(metric,name) in enumerate((('rmse_pp','rmse'),('exceed_pct','exceed'))):
        delta = math.fsum(r['selector_'+metric]-r[against+'_'+metric] for r in rows)/n
        mean = math.fsum(v[i] for v in values)/BLOCKS
        se = math.sqrt((BLOCKS-1)/BLOCKS*math.fsum((v[i]-mean)**2 for v in values))
        result[name+'_delta_pp'] = delta
        result[name+'_mcse_pp'] = se
    return result


def reports(tables):
    summaries,changes,panels,controls,uncertainty = [],[],[],[],[]
    index = block_index(tables)
    for sample in SAMPLES:
        for group,rows in subsets(sample,tables[sample]):
            if not rows:
                raise ValueError(f'빈 비교 집합 {sample} {group}')
            for against in METHODS[:4]:
                summaries.append(paired.summary(sample,group,rows,'selector',against))
                if sample in BLOCKED and against in ('transfer','damping'):
                    uncertainty.append(jackknife(sample,group,rows,against,index))
                if against=='damping':
                    continue
                out = dict(sample=sample,subset=group,against=against,conditions=len(rows))
                data = [transition(r,against) for r in rows]
                for metric in ('rmse','exceed'):
                    freq = Counter(r[metric+'_change'] for r in data)
                    for name in ('resolved','retained','new','clear'):
                        out[metric+'_'+name] = freq[name]
                changes.append(out)
            control = dict(sample=sample,subset=group,conditions=len(rows))
            for method in METHODS[2:]:
                for suffix in ('_rmse_pp','_exceed_pct'):
                    control[method+suffix] = math.fsum(r[method+suffix] for r in rows)/len(rows)
            for name in ('trials','n_same','n_outward','n_narrow','n_outer','n_keep'):
                control[name] = sum(r[name] for r in rows)
            controls.append(control)
            if group in ('changed','original','all','rf97'):
                for panel,block in sorted(by_panel(rows).items()):
                    for against in ('transfer','damping'):
                        row = paired.summary(sample,group,block,'selector',against)
                        panels.append(dict(panel=panel,**row))
    return dict(summary=summaries,changes=changes,panels=panels,controls=controls,
                uncertainty=uncertainty,focus=list(focus_table(tables)))


def run():
    records,flags = baseline()
    blocks,parts = {},[]
    tasks = list(jobs(verify(),flags))
    work = old.batches(tasks)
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
