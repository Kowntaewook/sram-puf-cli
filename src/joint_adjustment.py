"""Stopped-score estimate, optionally using the recorded permutation of nine positions."""
import balanced_adjustment as previous
import boot
import relative
import round_adjustment as rank
import tail_adjustment as tail

SCALE = relative.SCALE
LABELS = {**previous.LABELS,
          'central': '양쪽 사분위수 부근의 점수를 반영해 평균을 조정합니다.',
          'scheduled': '미리 지정된 회차와 순위가 일치해 산포와 표본 범위에 따라 보정합니다.',
          'limited': '배정표가 없어 회차별 산포 기준과 보정 한도를 더 엄격하게 적용합니다.'}


def anchor(order):
    """One-based physical labels, listed in the order of the nine design labels."""
    if order is None:
        return None
    if (len(order)!=9 or any(type(i) is not int for i in order)
            or sorted(order)!=list(range(1,10))):
        raise ValueError('배정표에는 1부터 9까지의 회차 번호를 한 번씩 넣어 주세요.')
    return order.index(1)


def ramp(x):
    return min(1.,max(0.,x))


def central(v,total,w,span):
    """Shift from the mean towards symmetric order statistics around Q1 and Q3."""
    n = len(v)
    k = n//6
    band = sum(v[k:2*k])+sum(v[-2*k:-k])
    # band contains n/3 observations. All location differences are integers first.
    med2 = v[n//2-1]+v[n//2]
    delta = (total-3*band)/8 - (2*total-n*(v[0]+v[-1]))/160
    delta += ramp(8*w/span-4)*(n*med2-6*band)/16
    return delta/(n*SCALE)


def candidates(prefix,x,reference,history,excess,old,slot):
    """Return the scheduled and score-only rules for one shared stopped prefix.

    With no recorded order both outputs use the score-only rule. slot is the
    zero-based design label assigned physical position 1 before sampling.
    """
    if (reference==101 or x.iqr<=0 or old.reason in ('upper','outside')):
        return old,old
    n = len(prefix)
    v = sorted(prefix)
    span = (v[-1]-v[0])/SCALE
    width = history.width
    total = sum(v)
    if span>=6*width or x.iqr>=2.5*width:
        if old.reason!='round':
            return old,old
        base = old.baseline
    else:
        base = central(v,total,x.iqr,span)
    if base>x.lower_gap or -base>x.upper_gap:
        base = 0.
    fallback = rank.Decision('central' if base else 'hold',base,baseline=base)
    if span<=1.5*width or x.iqr>1.5*width:
        return fallback,fallback
    r,winner = rank.concentration(prefix)
    if winner is None or r<.8:
        return fallback,fallback
    _,scatter = rank.split(prefix,winner)
    left = (v[n//2-1]+v[n//2]-2*v[0])/(2*SCALE)
    support = max(ramp((r-.85)/.075),ramp(2*(left/width-1)))
    weight = ramp((r-.775)/.1)*support*ramp(2*span/width-3)
    retained = old.weight if span>=5*width else 0.
    k = n//6
    proposal = (2*total-3*sum(v[k:-k]))/(2*n*SCALE)-excess

    def apply(evidence,limit,reason):
        if retained>=evidence and retained:
            reason = 'round'
        share = max(retained,evidence)
        if not share:
            return fallback
        step = proposal-base
        if span<5*width:
            cap = limit*max(width,span/3)
            step = min(cap,max(-cap,step))
        shift = base+share*step
        if shift>x.lower_gap or -shift>x.upper_gap:
            return rank.Decision('outside',0.,r,base)
        return rank.Decision(reason,shift,r,base,share)

    ratio = scatter/width
    blind = apply(weight*ramp(16*(.1875-ratio)),.25,'limited')
    if slot is None:
        return blind,blind
    evidence = weight*ramp(16*(.225-ratio)) if slot==winner else 0.
    return apply(evidence,.375,'scheduled'),blind


def observe(values,target,reference,order=None):
    slot = anchor(order)
    if reference==101 and slot is not None:
        raise ValueError('배정표는 9회 기준에서만 사용합니다.')
    prefix = []
    def measured():
        for value in values:
            prefix.append(relative.ticks(value))
            yield prefix[-1]
    x = relative.observe_ticks(measured(),target)
    source = tail.history()
    excess = rank.excess()
    initial = rank.decide(prefix,x,reference,source,excess)
    old = previous.refine(prefix,x,reference,source,initial)
    return x,candidates(prefix,x,reference,source,excess,old,slot)[0]


def individual(values,reference,target,order=None):
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference,order)
    mode = 'legacy101' if reference==101 else 'joint' if order is not None else 'scores'
    return dict(reference=reference,target_rmse_pp=target,mode=mode,boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,
                raw_pct=x.mean,se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,
                explanation=LABELS[a.reason],rank_contrast=a.strength,tail_weight=a.weight,
                applied=bool(a.shift),shift_pp=a.shift,estimate_pct=x.mean-a.shift)
