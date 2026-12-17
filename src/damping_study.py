"""Evaluate the frozen damping rule on paired stopped samples."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys

import boot
import correction
import damping_adjustment as rule
import distributions
from evidence_study import batches
import guard
import guard_study
import joint_study as paired
import relative
import taltech as t
import transfer
import transfer_study as old

FREEZE = 'bdec22ab67c8a21df8d4481ef32ce2e7449231cf'
HASHES = {
    'src/damping_adjustment.py': 'b6a022591fe1b09ac9ced5b4e5b784b01f7cf7360e10d5aa3f15f4320b10f586',
    'validation/DAMPING_PLAN.md': 'ec2c8471e1ec2d1d0e227094b1b68b1095bc7f406b29b808bdd8afe6aba3d4ee',
    'src/transfer_study.py': '2e1724c384e4fbe5c769c5ce22423219dfd715c0862751a48fb123a5d4eb7ed2',
    'results/transfer/main.csv': '34194cd7afa7f911f50c52f32df905f040835457ea662334984f7c394b0ad5a7',
    'results/transfer/repeat.csv': '4f896707d172011c33fcedf251441870c9b9d13c477dafaaccf7d287e6afa059',
    'results/transfer/extra.csv': '7bde882dfe7084693cfff0112d29d1904bcf471927da677867dc9c83a4fd1ee3',
    'results/transfer/fresh.csv': '4d7cf00838e27a6e0378b6570bac3abbdc51c17b0efedcd525b8e5ba98a6bdee',
    'results/transfer/new.csv': 'cb7ce143745df2eb349bc33cdea0b2a3e484ec9ff62c37ede013b40e0c110f40',
    'results/transfer/confirm.csv': '0351b0c24534d4371ec4633e7aef80b1a774a567bdb9c6b89c4f0fe7fbf938b8',
    'results/transfer/holdout.csv': '0a5bb39d37f28474f73482dc8d240434fe2e04b36cb2d089c84d1650f06b3402',
    'results/transfer/check.csv': 'ffec1d4664f97a32980b9ada34d0b61e73e937fd45bb6fe08f51e56b795bb195',
    'results/transfer/stress.csv': 'd1a74b22a3683a624f9149e28c42438fe1ad46bdd8bd25befbb0d081fe62781c',
    'results/transfer/precision.csv': '4176ffa6de24fc153a3e79f57345bbc09685462acd7ae3cc1d3b3905e136afbc',
    'results/transfer/replica.csv': '8cb90666659e284d919d9fb3ff8d0ec547eeebaa1db27167aad42ea69f658185',
    'results/transfer/recheck.csv': '2030cbde3eff9687ce4bbb08e752c2b0c3ae742f141ac7d8d0c7e7852788053a',
    'results/transfer/curve.csv': '9dff3fe7e58aeb76ba13c9b49e565059a72583628107de0fdac23df4db60d24b',
    'results/transfer/replay.csv': '21a13992c245b59ef00dae2cd0f9478555768db5736634600498cdb6155890e7',
    'results/transfer/asymmetry.csv': '01a77fbc872e330eea7f810545dc25ea48823867756c7141bb3f5d7a8e4a0911',
    'results/transfer/radial.csv': '9443adbcb14589e8642e42cc2a812a16b42dfff77ccbe648f21fde3ca78aa6b2',
    'results/transfer/p6.csv': '4f7a2e4cd26deecb6336b470c3792116e1316782dc9c11fc8ace6fdc4c90d84a'
}
OUT = t.OUT/'damping'
SAMPLES = old.SAMPLES+('trial','skew','p6check','peaks')
MAIN = old.MAIN+('trial',)
STRESS = old.STRESS+('skew',)
P6 = 'SRAM_1024x32_m16'
METHODS = ('midpoint','early','evidence','transfer','center','scale','damping')
ACTIONS = ('recenter','damp','wide','peaks')
key = old.key


def verify():
    lock = old.verify()
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return lock


def baseline():
    records = {(s,key(r)):r for s in old.SAMPLES for r in transfer.read(s)}
    flags = {}
    for (s,k),r in records.items():
        if s=='main' and r['family']!='original':
            rmse,exceed,_ = paired.outcomes(r,'transfer','early')
            flags[k] = dict(rmse21=int(rmse=='loss'),rate15=int(exceed=='loss'))
    if (len(flags)!=340 or sum(f['rmse21'] for f in flags.values())!=21
            or sum(f['rate15'] for f in flags.values())!=15
            or sum(any(f.values()) for f in flags.values())!=29):
        raise ValueError('고정 목록이 다릅니다.')
    return records,flags


def curves(panel):
    values = [v for row in panel for v in row]
    p = distributions.moments(values)
    size = len(panel[0])
    for a in (0,2,4):
        z = [(x-p.mean)/p.sd for x in values]
        raw = [math.tanh(a*u) for u in z] if a else z
        q = distributions.moments(raw)
        for b in (1.25,1.75):
            flat = [p.mean+b*p.sd*(u-q.mean)/q.sd for u in raw]
            chk = distributions.moments(flat)
            if abs(chk.mean-p.mean)>1e-11 or abs(chk.sd-b*p.sd)>1e-11:
                raise ValueError('평균 또는 표준편차 오류')
            include = chk.minimum>=0 and chk.maximum<=200/3
            data = [flat[i:i+size] for i in range(0,len(flat),size)] if include else None
            yield data,dict(scenario=f's{b:g}_tanh{a:g}',a=a,b=b,mean_pct=chk.mean,sd_pp=chk.sd,
                            min_pct=chk.minimum,max_pct=chk.maximum,
                            status='included' if include else 'outside_score_range')


def jobs(lock,flags,audit):
    empty = dict(rmse21=0,rate15=0)
    for m,p,y in old.jobs(lock,old.baseline()[1],[]):
        s = m['sample']
        in_main = s in MAIN or s=='p6'
        meta = dict(m,**(flags.get(key(m),empty) if in_main else empty))
        yield meta,p,y
        if s in ('main','stress'):
            name,seed = ('trial',20270105) if s=='main' else ('skew',20270106)
            yield dict(meta,sample=name,seed=seed,trials=20000),p,y
        if s=='p6':
            n = 1000000 if m['scenario']=='sd_2' else 100000
            yield dict(meta,sample='p6check',seed=20270107,trials=n),p,y
    for name,p,_,ref in guard_study.panels(lock):
        if ref!=9:
            continue
        for data,info in curves(p):
            audit.append(dict(panel=name,**info))
            if data is None:
                continue
            truth = correction.nine_mean(data)
            for target in lock['targets']:
                yield dict(panel=name,reference=9,scenario=info['scenario'],
                           family='peaks' if info['a'] else 'variance',
                           target_rmse_pp=target,sample='peaks',seed=20270108,trials=10000,
                           rmse17=0,exceed23=0,focus29=0,main7=0,stress8=0,stress10=0,
                           regressed194=0,rate34=0,**empty),data,truth


def predict(path,reference,target,slot):
    x,a,b,c = old.predict(path,reference,target,slot)
    d,center,scale = rule.revise(path[:x.boards],x,reference,slot,a,c,rule.tail.history().width)
    return x,a,b,c,d,center,scale


class Score:
    def __init__(self,meta):
        self.meta = meta
        self.target = meta['target_rmse_pp']
        self.n = meta['trials']
        self.policy = guard.policy(meta['reference'],self.target)
        self.explain = meta['sample']=='main' and (meta['rmse21'] or meta['rate15'])
        self.parts = defaultdict(Counter)
        self.counts = Counter()
        self.sums = [0.]*len(METHODS)
        self.over = [0]*len(METHODS)
        self.losses = [boot.PairedLoss() for _ in METHODS[:4]]
        self.saved,self.created = [0]*4,[0]*4

    def add(self,obs,pred,truth):
        x,a,b,c,decision,center,scale = pred
        target = self.target
        _,_,action,d = guard.decide(*self.policy,obs)
        raw = x.mean-truth
        mid = obs.mean-truth
        if action=='apply':
            mid -= d
        before,prior,after = raw-a.shift,raw-c.shift,raw-decision.shift
        errors = mid,before,raw-b.shift,prior,raw-center,raw-scale,after
        self.counts[x.boards] += 1
        self.counts[c.reason] += 1
        if decision.reason in ACTIONS:
            self.counts[decision.reason] += 1
        self.counts['smaller'] += abs(decision.shift)<abs(c.shift)
        self.counts['larger'] += abs(decision.shift)>abs(c.shift)
        for i,err in enumerate(errors):
            self.sums[i] += err*err
            self.over[i] += abs(err)>target
        for i,loss in enumerate(self.losses):
            prev = errors[i]
            loss.add(prev*prev-after*after)
            if abs(prev)<=target<abs(after):
                self.created[i] += 1
            elif abs(after)<=target<abs(prev):
                self.saved[i] += 1
        if self.explain:
            g = self.parts[x.boards,c.reason]
            g['n'] += 1
            g['loss'] += prior*prior-before*before
            g['gain'] += prior*prior-after*after
            if abs(before)<=target<abs(prior):
                g['low' if prior<0 else 'high'] += 1
            if abs(prior)<=target<abs(before):
                g['rescued'] += 1
            g['saved'] += (abs(prior)>target)-(abs(after)>target)

    def finish(self):
        n,c,m = self.n,self.counts,self.meta
        row = dict(m,n24=c[24],n36=c[36],n48=c[48])
        for i,name in enumerate(METHODS):
            row[name+'_rmse_pp'] = math.sqrt(self.sums[i]/n)
            row[name+'_exceed_pct'] = 100*self.over[i]/n
        for i,loss in enumerate(self.losses):
            for label,v in paired.paired(loss,self.saved[i],self.created[i],n).items():
                row[METHODS[i]+'_'+label] = v
        for reason in ('spread','release','taper','smaller','larger',*ACTIONS):
            row['n_'+reason] = c[reason]
        parts = []
        for (nboards,reason),g in sorted(self.parts.items()):
            case = {k:m[k] for k in ('sample','panel','reference','scenario','target_rmse_pp')}
            case.update(boards=nboards,reason=reason,count=g['n'],trials=n,
                        loss_vs_early_pp2=g['loss']/n,created_low=g['low'],created_high=g['high'],
                        rescued=g['rescued'],recovered_pp2=g['gain']/n,net_saved=g['saved'])
            parts.append(case)
        if self.explain:
            check_parts(row,parts)
        return row,parts


def check_parts(row,parts):
    loss = math.fsum(p['loss_vs_early_pp2'] for p in parts)
    gain = math.fsum(p['recovered_pp2'] for p in parts)
    delta = row['transfer_rmse_pp']**2-row['early_rmse_pp']**2
    extra = sum(p['created_low']+p['created_high']-p['rescued'] for p in parts)
    if (sum(p['count'] for p in parts)!=row['trials'] or abs(loss-delta)>1e-12
            or abs(gain-row['transfer_gain_pp2'])>1e-12
            or sum(p['net_saved'] for p in parts)!=row['transfer_saved']-row['transfer_created']
            or abs(100*extra/row['trials']-(row['transfer_exceed_pct']-row['early_exceed_pct']))>1e-12):
        raise ValueError('분기 기여도와 전체 차이가 일치하지 않습니다.')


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
            score.add(obs,pred,truth)
    return [s.finish() for s in scores]


def validate(r,records):
    if r['n24']+r['n36']+r['n48']!=r['trials']:
        raise ValueError('시행 수가 맞지 않습니다.')
    if r['sample'] in old.SAMPLES:
        prior = records[r['sample'],key(r)]
        for k in ('seed','trials','n24','n36','n48','midpoint_rmse_pp','midpoint_exceed_pct',
                  'early_rmse_pp','early_exceed_pct','evidence_rmse_pp','evidence_exceed_pct',
                  'transfer_rmse_pp','transfer_exceed_pct','n_spread','n_release','n_taper'):
            if abs(r[k]-prior[k])>1e-12:
                raise ValueError(f'기존 결과 불일치 {key(r)} {k}')
    for m in METHODS[:4]:
        delta = r[m+'_rmse_pp']**2-r['damping_rmse_pp']**2
        rate = r[m+'_exceed_pct']-r['damping_exceed_pct']
        if abs(delta-r[m+'_gain_pp2'])>1e-12 or abs(rate-r[m+'_gain_pp'])>1e-12:
            raise ValueError('짝지은 차이의 합계 오류')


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
    if sample in MAIN or sample in ('p6','p6check'):
        yield 'sd2',[r for r in pool if r['scenario']=='sd_2']
        yield 'modes',[r for r in pool if r['scenario']=='two_modes']
    if sample=='peaks':
        for family in ('variance','peaks'):
            yield family,[r for r in pool if r['family']==family]
    if sample not in ('p6','p6check'):
        yield 'without-xmc',[r for r in pool if r['panel']!='XMC2016']
        yield 'p6',[r for r in pool if r['panel']==P6]


def transition(row,against='early'):
    before = paired.outcomes(row,'transfer',against)
    after = paired.outcomes(row,'damping',against)
    def change(a,b):
        if a=='loss':
            return 'retained' if b=='loss' else 'resolved'
        return 'new' if b=='loss' else 'clear'
    return dict(rmse_change=change(before[0],after[0]),exceed_change=change(before[1],after[1]))


def focus_table(tables):
    parts = defaultdict(list)
    for p in tables['causes']:
        parts[key(p)].append(p)
    trial = {key(r):r for r in tables['trial']}
    for r in tables['main']:
        if not (r['rmse21'] or r['rate15']):
            continue
        row = {k:r[k] for k in ('panel','reference','scenario','target_rmse_pp',
                                'rmse21','rate15','focus29','regressed194','trials')}
        details = parts[key(r)]
        check_parts(r,details)
        if r['rmse21']:
            row['rmse_driver'] = max(details,key=lambda p:p['loss_vs_early_pp2'])['reason']
        else:
            row['rmse_driver'] = 'none'
        def net(p):
            return p['created_low']+p['created_high']-p['rescued']
        row['rate_driver'] = max(details,key=net)['reason'] if r['rate15'] else 'none'
        for name in ('created_low','created_high','rescued','net_saved'):
            row[name] = sum(p[name] for p in details)
        for prefix,case in (('main_',r),('trial_',trial[key(r)])):
            for method in ('early','transfer','damping'):
                for metric in ('_rmse_pp','_exceed_pct'):
                    row[prefix+method+metric] = case[method+metric]
            for label,value in transition(case).items():
                row[prefix+label] = value
        yield row


def stages(sample,group,rows):
    """Means use equal condition weights. Counts include shared paths across targets."""
    data = dict(sample=sample,subset=group,conditions=len(rows),trials=sum(r['trials'] for r in rows))
    for name in ('smaller','larger',*ACTIONS):
        data['n_'+name] = sum(r['n_'+name] for r in rows)
    for method in METHODS[3:]:
        for metric in ('_rmse_pp','_exceed_pct'):
            k = method+metric
            data[k] = math.fsum(r[k] for r in rows)/len(rows)
    return data


def reports(tables):
    summaries,changes,panels,steps = [],[],[],[]
    for sample in SAMPLES:
        for group,rows in subsets(sample,tables[sample]):
            if not rows:
                raise ValueError(f'빈 비교 집합 {sample} {group}')
            for against in METHODS[:4]:
                summaries.append(paired.summary(sample,group,rows,'damping',against))
            for against in ('early','midpoint'):
                out = dict(sample=sample,subset=group,against=against,conditions=len(rows))
                data = [transition(r,against) for r in rows]
                for metric in ('rmse','exceed'):
                    freq = Counter(r[metric+'_change'] for r in data)
                    for name in ('resolved','retained','new','clear'):
                        out[metric+'_'+name] = freq[name]
                changes.append(out)
            steps.append(stages(sample,group,rows))
            if group in ('changed','original','all'):
                for panel,block in sorted(old.by_panel(rows).items()):
                    for against in ('transfer','early'):
                        result = paired.summary(sample,group,block,'damping',against)
                        panels.append(dict(panel=panel,**result))
    return dict(summary=summaries,transitions=changes,focus=list(focus_table(tables)),
                panels=panels,stages=steps)


def control_rows(tasks,records):
    """Two fixed alternatives on the development failures and P6 double SD."""
    selected = [j for j in tasks if
                (j[0]['sample']=='main' and (j[0]['rmse21'] or j[0]['rate15'])) or
                (j[0]['sample']=='p6' and j[0]['scenario']=='sd_2')]
    for cases,panel,truth in batches(selected):
        flat = [relative.ticks(v) for row in panel for v in row]
        sums = [[0.,0.,0.] for _ in cases]
        over = [[0,0,0] for _ in cases]
        n = max(m['trials'] for m in cases)
        for j,(indices,slot) in enumerate(paired.assignments(len(panel),cases[0]['seed'],n)):
            path = [flat[i] for i in indices]
            x = None
            for i,m in enumerate(cases):
                if j>=m['trials']:
                    continue
                t0 = m['target_rmse_pp']
                if x is None or x.se>t0:
                    x,a,_,c = old.predict(path,9,t0,slot)
                    d = c.shift
                    shifts = (d,d/2,a.shift) if c.reason=='spread' else (d,d,d)
                for k,shift in enumerate(shifts):
                    error = x.mean-truth-shift
                    sums[i][k] += error*error
                    over[i][k] += abs(error)>t0
        for i,m in enumerate(cases):
            result = dict(m)
            for k,method in enumerate(('transfer','half','restore')):
                result[method+'_rmse_pp'] = math.sqrt(sums[i][k]/m['trials'])
                result[method+'_exceed_pct'] = 100*over[i][k]/m['trials']
            prior = records[m['sample'],key(m)]
            for col in ('transfer_rmse_pp','transfer_exceed_pct'):
                if abs(result[col]-prior[col])>1e-12:
                    raise ValueError('단순 감쇠 대조군의 기준 결과가 다릅니다.')
            yield result


def control_table(tasks,records):
    return sorted(control_rows(tasks,records),key=lambda r:(r['sample'],key(r)))


def run():
    records,flags = baseline()
    audit,parts = [],[]
    tasks = list(jobs(verify(),flags,audit))
    work = batches(tasks)
    # Start long P6 jobs early, so the last worker does not run alone.
    work.sort(key=lambda b:-max(m['trials'] for m in b[0]) if b[0][0]['sample'] in ('p6','p6check') else 0)
    print(len(work),len(tasks),sum(m['trials'] for m,_,_ in tasks),file=sys.stderr,flush=True)
    tables = {s:[] for s in SAMPLES}
    with ProcessPoolExecutor(max_workers=7) as pool:
        for i,group in enumerate(pool.map(evaluate,work),1):
            for row,detail in group:
                validate(row,records)
                tables[row['sample']].append(row)
                parts.extend(detail)
            if i%25==0 or i==len(work):
                print(f'{i}/{len(work)}',file=sys.stderr,flush=True)
    verify()
    for rows in tables.values():
        rows.sort(key=key)
    parts.sort(key=lambda r:(r['sample'],key(r),r['boards'],r['reason']))
    tables.update(audit=audit,causes=parts)
    tables.update(reports(tables))
    tables['controls'] = control_table(tasks,records)
    OUT.mkdir(exist_ok=True)
    for name,rows in tables.items():
        (OUT/(name+'.csv')).write_bytes(t.csv_bytes(rows))
    spec = dict(freeze=FREEZE,hashes=HASHES)
    (OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run()
