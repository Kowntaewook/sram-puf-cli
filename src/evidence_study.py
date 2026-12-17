"""Paired evaluation of evidence_adjustment. Only the scorer has access to truth."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys

import boot
import correction
import distributions
import early
import early_study as old
import evidence_adjustment as rule
import guard
import guard_study
import joint_study as paired
import relative
import taltech as t

FREEZE = '3b966bcc31c4200f6d7139b7082d13f94daf9696'
HASHES = {
    'src/evidence_adjustment.py': 'e8379d405209ef35c100c6062f1df6f5cbe548bbf48bbfc49c1d0827fbb1e9e8',
    'validation/EVIDENCE_PLAN.md': '93e19d5d321a2e634cef2f14bccf315780c00b164558b8177ca42b598e78c64a',
    'src/early_study.py': 'e46fe1cdf3f529abcc929ecc1e0b49c6a49a6f54650de30c590186655247762a',
    'results/early/main.csv': '9da964ecf18c8cd0e7702669cd2d293737b6a41f3590503cf83dfd702b1d9b7d',
    'results/early/repeat.csv': '302fb68844eef1f48d0652769e6d3df541fff8410eb9ca256e45e5ec8f9255be',
    'results/early/extra.csv': 'efb82f0c02689ca25242623c6baf2e035d757f4ce531e71ae414c147b2801841',
    'results/early/fresh.csv': '8a1b1ad869245e6ab8dfa08aae56e45f4cf53f6a53283e2c9c6945f2230853fa',
    'results/early/new.csv': '52117bdc0123733ec0d69b9793f801944b6230b5d26985891a44c014bfd16bd5',
    'results/early/confirm.csv': '25959e652368cb1bb6365bb7d63f6beb5e51ce21786e706250454892c55d2748',
    'results/early/holdout.csv': '9ce42a287f5b5d47768287c6864b38447ca29a717a09528ea8916a9431000562',
    'results/early/check.csv': '674740f5628ca488fe86726134acf9d332d328e3a629632e8f14dd55f0fa3b76',
    'results/early/stress.csv': 'bf3a3d94017d58b168c142894f3ad63e31e2bec277e32887b65f370b5883ce15',
    'results/early/precision.csv': '0ba2f36e8089eb9b7b65a39137548bae1e5b05a1199302f60e220961fbc87c69'
}
OUT = t.OUT/'evidence'
SAMPLES = old.SAMPLES+('replica','recheck','curve')
MAIN = old.REPLAYS+('replica',)
STRESS = ('stress','recheck')
METHODS = ('midpoint','early','base','cap','evidence')
key = old.key


def verify():
    lock = old.verify()
    for path,digest in HASHES.items():
        t.check_hash(boot.ROOT/path,digest)
    return lock


def baseline():
    records = {(s,key(r)):r for s in old.SAMPLES for r in early.read(s)}
    flags = {}
    for (s,k),r in records.items():
        if s not in ('main','stress'):
            continue
        rmse,exceed,_ = paired.outcomes(r,'early')
        flags[s,k] = dict(main7=int(s=='main' and r['family']!='original' and exceed=='loss'),
                          stress8=int(s=='stress' and rmse=='loss'),
                          stress10=int(s=='stress' and exceed=='loss'))
    sizes = [sum(r[tag] for r in flags.values()) for tag in ('main7','stress8','stress10')]
    if sizes!=[7,8,10] or sum(any(r.values()) for r in flags.values())!=22:
        raise ValueError('기준표의 열세 목록이 다릅니다.')
    return records,flags


def curves(panel):
    values = [v for row in panel for v in row]
    p = distributions.moments(values)
    size = len(panel[0])
    for a in (-.45,.45):
        z = [(x-p.mean)/p.sd for x in values]
        raw = [u+a*u*u/(1+u*u) for u in z]
        q = distributions.moments(raw)
        for b in (.85,1.15):
            flat = [p.mean+b*p.sd*(u-q.mean)/q.sd for u in raw]
            chk = distributions.moments(flat)
            if abs(chk.mean-p.mean)>1e-11 or abs(chk.sd-b*p.sd)>1e-11:
                raise ValueError('평균 또는 표준편차 오류')
            include = chk.minimum>=0 and chk.maximum<=200/3
            data = [flat[i:i+size] for i in range(0,len(flat),size)] if include else None
            yield data,dict(scenario=f's{b:g}_c{a:g}',a=a,b=b,mean_pct=chk.mean,sd_pp=chk.sd,
                            min_pct=chk.minimum,max_pct=chk.maximum,
                            status='included' if include else 'outside_score_range')


def jobs(lock,flags,audit):
    empty = dict(main7=0,stress8=0,stress10=0)
    for m,p,y in old.jobs(lock,old.baseline()[1],[]):
        s = m['sample']
        kind = 'main' if s in MAIN else s
        meta = dict(m,**flags.get((kind,key(m)),empty))
        yield meta,p,y
        if s in ('main','stress'):
            name,seed = ('replica',20261229) if s=='main' else ('recheck',20261230)
            yield dict(meta,sample=name,seed=seed,trials=20000),p,y
    for name,p,_,ref in guard_study.panels(lock):
        if ref!=9:
            continue
        for data,info in curves(p):
            audit.append(dict(panel=name,**info))
            if data is None:
                continue
            truth = correction.nine_mean(data)
            for target in lock['targets']:
                yield dict(panel=name,reference=9,scenario=info['scenario'],family='curve',
                           target_rmse_pp=target,sample='curve',seed=20261231,trials=10000,
                           rmse17=0,exceed23=0,focus29=0,**empty),data,truth


def batches(tasks):
    # Targets share a prefix of the same deterministic sequence of permutations.
    groups = defaultdict(list)
    for m,p,y in tasks:
        groups[m['sample'],key(m)[:3]].append((m,p,y))
    work = []
    for group in groups.values():
        first,p,y = group[0]
        if any(other!=p or truth!=y or meta['seed']!=first['seed'] for meta,other,truth in group):
            raise ValueError('배정과 채점 기준을 공유할 수 없습니다.')
        cases = sorted((m for m,_,_ in group),key=lambda m:-m['target_rmse_pp'])
        work.append((cases,p,y))
    return sorted(work,key=lambda j:(len(j[1]),j[0][0]['seed'],max(m['trials'] for m in j[0])))


def predict(path,reference,target,slot):
    x,_,a,_ = old.estimate(path,reference,target,old.tail.history(),old.rank.excess(),slot)
    b,cap = rule.revise(path[:x.boards],x,reference,slot,a,old.tail.history().width)
    base = a.baseline if x.boards==24 and reference==9 and a.reason in rule.ACTIVE else a.shift
    return x,a,b,base,cap


class Score:
    def __init__(self,meta):
        self.meta = meta
        self.target = meta['target_rmse_pp']
        self.n = meta['trials']
        self.policy = guard.policy(meta['reference'],self.target)
        self.explain = meta['sample'] in ('main','stress') and any(
            meta[tag] for tag in ('main7','stress8','stress10'))
        self.parts = defaultdict(Counter)
        self.counts = Counter()
        self.sums = [0.]*len(METHODS)
        self.over = [0]*len(METHODS)
        self.losses = [boot.PairedLoss(),boot.PairedLoss()]
        self.saved,self.created = [0,0],[0,0]

    def add(self,j,obs,pred,truth):
        x,a,b,base,cap = pred
        target = self.target
        _,_,action,d = guard.decide(*self.policy,obs)
        raw = x.mean-truth
        mid = obs.mean-truth
        if action=='apply':
            mid -= d
        before,after = raw-a.shift,raw-b.shift
        errors = mid,before,raw-base,raw-cap,after
        self.counts[x.boards] += 1
        self.counts[b.reason] += 1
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
            g = self.parts[x.boards,a.reason]
            old.attribute(g,mid,before,after,target)
            g['base_loss'] += (raw-base)**2-mid**2
            g['base_error'] += raw-base
            g['increment'] += base-a.shift
            if abs(mid)<=target<abs(before):
                g['ids'] = g.get('ids',[])+[j+1]

    def finish(self):
        n,c,m = self.n,self.counts,self.meta
        row = dict(m,n24=c[24],n36=c[36],n48=c[48])
        for i,name in enumerate(METHODS):
            row[name+'_rmse_pp'] = math.sqrt(self.sums[i]/n)
            row[name+'_exceed_pct'] = 100*self.over[i]/n
        for i,loss in enumerate(self.losses):
            for label,v in paired.paired(loss,self.saved[i],self.created[i],n).items():
                row[METHODS[i]+'_'+label] = v
        for reason in ('discordant','constrained','separated'):
            row['n_'+reason] = c[reason]
        parts = []
        for (boards,reason),g in sorted(self.parts.items()):
            case = {k:m[k] for k in ('sample','panel','reference','scenario','target_rmse_pp')}
            case.update(boards=boards,reason=reason,count=g['n'],trials=n,
                        base_loss_pp2=g['base_loss']/n,round_loss_pp2=(g['loss']-g['base_loss'])/n,
                        loss_vs_midpoint_pp2=g['loss']/n,gain_vs_early_pp2=g['gain']/n,
                        base_bias_pp=g['base_error']/g['n'],increment_pp=g['increment']/g['n'],
                        early_bias_pp=g['old_error']/g['n'],evidence_bias_pp=g['new_error']/g['n'],
                        early_low=g['under'],early_high=g['over'],early_saved=g['saved'],
                        evidence_saved=g['fixed'],evidence_created=g['created'],
                        early_created_trials='|'.join(map(str,g.get('ids',[]))))
            parts.append(case)
        return row,parts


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
                x,a,b,base,cap = pred
                if obs.boards!=x.boards or not rule.early.in_range(x,b.shift):
                    raise ValueError('종료 또는 관측 범위 검산 오류')
            score.add(j,obs,pred,truth)
    return [s.finish() for s in scores]


def validate(r,records):
    if r['n24']+r['n36']+r['n48']!=r['trials']:
        raise ValueError('시행 수가 맞지 않습니다.')
    if r['sample'] in old.SAMPLES:
        prior = records[r['sample'],key(r)]
        for k in ('seed','trials','n24','n36','n48','midpoint_rmse_pp','midpoint_exceed_pct',
                  'early_rmse_pp','early_exceed_pct'):
            if abs(r[k]-prior[k])>1e-12:
                raise ValueError(f'기존 결과 불일치 {key(r)} {k}')
    for m in METHODS[:2]:
        delta = r[m+'_rmse_pp']**2-r['evidence_rmse_pp']**2
        rate = r[m+'_exceed_pct']-r['evidence_exceed_pct']
        if abs(delta-r[m+'_gain_pp2'])>1e-12 or abs(rate-r[m+'_gain_pp'])>1e-12:
            raise ValueError('짝지은 차이의 합계 오류')


def subsets(sample,rows):
    if sample in MAIN:
        yield 'original',[r for r in rows if r['family']=='original']
        yield 'changed',[r for r in rows if r['family']!='original']
        for name in ('main7','focus29','rmse17','exceed23'):
            yield name,[r for r in rows if r[name]]
    else:
        yield 'all',rows
        if sample in STRESS:
            for name in ('stress8','stress10'):
                yield name,[r for r in rows if r[name]]
            yield 'union15',[r for r in rows if r['stress8'] or r['stress10']]


def transition(row):
    before = paired.outcomes(row,'early')
    after = paired.outcomes(row,'evidence')
    def change(a,b):
        if a=='loss':
            return 'retained' if b=='loss' else 'resolved'
        return 'new' if b=='loss' else 'clear'
    return dict(rmse_change=change(before[0],after[0]),exceed_change=change(before[1],after[1]))


def focus_table(tables):
    parts = defaultdict(list)
    for p in tables['causes']:
        parts[p['sample'],key(p)].append(p)
    for sample,rep in (('main','replica'),('stress','recheck')):
        other = {key(r):r for r in tables[rep]}
        for r in tables[sample]:
            if not (r['main7'] or r['stress8'] or r['stress10']):
                continue
            row = {k:r[k] for k in ('sample','panel','reference','scenario','target_rmse_pp',
                                    'main7','stress8','stress10','focus29','trials')}
            details = parts[sample,key(r)]
            for metric in ('base_loss_pp2','round_loss_pp2','early_low','early_high','early_saved',
                           'evidence_saved','evidence_created'):
                row[metric] = sum(p[metric] for p in details)
            for prefix,case in (('before_freeze',r),('after_freeze',other[key(r)])):
                for m in METHODS:
                    for metric in ('_rmse_pp','_exceed_pct'):
                        row[prefix+'_'+m+metric] = case[m+metric]
                for label,value in transition(case).items():
                    row[prefix+'_'+label] = value
            yield row


def panels(tables):
    """Keep original inputs separate and expose the influence of each panel."""
    for sample in SAMPLES:
        for subset,rows in subsets(sample,tables[sample]):
            if subset not in ('original','changed','all'):
                continue
            groups = defaultdict(list)
            for r in rows:
                groups[r['panel']].append(r)
                if r['panel']!='XMC2016':
                    groups['without_XMC2016'].append(r)
            for panel,cases in sorted(groups.items()):
                result = paired.summary(sample,subset,cases,'evidence','early')
                result.update(panel=panel,rmse_delta_pp=result['rmse_pp']-result['reference_rmse_pp'],
                              exceed_delta_pp=result['exceed_pct']-result['reference_exceed_pct'])
                yield result


def reports(tables):
    summaries,changes = [],[]
    for sample in SAMPLES:
        for group,rows in subsets(sample,tables[sample]):
            for method in METHODS[1:]:
                summaries.append(paired.summary(sample,group,rows,method,'midpoint'))
            summaries.append(paired.summary(sample,group,rows,'evidence','early'))
            out = dict(sample=sample,subset=group,conditions=len(rows))
            data = [transition(r) for r in rows]
            for metric in ('rmse','exceed'):
                freq = Counter(r[metric+'_change'] for r in data)
                for name in ('resolved','retained','new','clear'):
                    out[metric+'_'+name] = freq[name]
            changes.append(out)
    return dict(summary=summaries,transitions=changes,focus=list(focus_table(tables)),
                panels=list(panels(tables)))


def run():
    records,flags = baseline()
    audit,parts = [],[]
    tasks = list(jobs(verify(),flags,audit))
    work = batches(tasks)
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
    OUT.mkdir(exist_ok=True)
    for name,rows in tables.items():
        (OUT/(name+'.csv')).write_bytes(t.csv_bytes(rows))
    spec = dict(freeze=FREEZE,hashes=HASHES)
    (OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run()
