"""Second candidate. Rebalance the endpoints only in the broad-range fallback."""
import boot
import round_adjustment as first
import relative
import tail_adjustment as tail

LABELS = {**first.LABELS,
          'range':'표본의 가운데 절반이 전체 범위의 절반 이상을 차지해 양끝의 중간값을 일부 반영합니다.',
          'blend':'중앙값과 양끝의 중간값을 함께 사용하고 상단 쏠림에 따라 양끝의 영향을 줄입니다.'}


def refine(prefix,x,reference,source,initial):
    if reference==101 or initial.weight or initial.reason=='outside' or x.iqr<=0:
        return initial
    v = sorted(prefix)
    span = v[-1]-v[0]
    if span/relative.SCALE<6*source.width:
        return initial
    n = len(v)
    total = sum(prefix)
    med2 = v[n//2-1]+v[n//2]
    center2 = v[0]+v[-1]
    strength = None
    if x.iqr>=2.75*source.width:
        strength,winner = first.concentration(prefix)
        if winner is not None and strength>=.8:
            groups6,_ = first.split(prefix,winner)
            shift = (6*total-n*groups6)/(24*n*relative.SCALE)
            return first.Decision('groups',shift,strength,shift)
    if x.iqr>=span/(2*relative.SCALE):
        beta = 1.
        reason = 'range'
    else:
        left2,right2 = med2-2*v[0],2*v[-1]-med2
        beta = .5*min(1.,max(0.,3*left2/right2-1)) if right2 else .5
        reason = 'blend' if beta else 'median'
    shift = ((2*total-n*med2)+beta*n*(med2-center2))/(20*n*relative.SCALE)
    return first.Decision(reason if shift else 'hold',shift,strength,shift)


def observe(values,target,reference):
    prefix = []
    def measured():
        for value in values:
            prefix.append(relative.ticks(value))
            yield prefix[-1]
    x = relative.observe_ticks(measured(),target)
    source = tail.history()
    initial = first.decide(prefix,x,reference,source,first.excess())
    return x,refine(prefix,x,reference,source,initial)


def individual(values,reference,target):
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference)
    return dict(reference=reference,target_rmse_pp=target,boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,
                raw_pct=x.mean,se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,
                explanation=LABELS[a.reason],rank_contrast=a.strength,tail_weight=a.weight,
                applied=bool(a.shift),shift_pp=a.shift,estimate_pct=x.mean-a.shift)
