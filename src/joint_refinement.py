"""Follow-up after inspecting the first joint replay. No new measurements."""
import boot
import joint_adjustment as first
import relative
import round_adjustment as rank
import tail_adjustment as tail

LABELS = {**first.LABELS,
          'capped': '표본 범위가 좁아 회차별 추가 이동량을 표준오차에 맞춰 제한합니다.',
          'late': '추가 측정 후 한쪽 끝이 멀어 절사평균을 일부 반영합니다.'}


def refine(prefix,x,reference,source,a):
    if reference==101 or x.iqr<=0 or a.reason in ('upper','outside'):
        return a
    if a.reason in ('scheduled','limited'):
        if (max(prefix)-min(prefix))/relative.SCALE>=5*source.width:
            return a
        cap = x.se*(2+2*first.ramp((a.strength-.90)/.05))
        delta = a.shift-a.baseline
        if abs(delta)<=cap:
            return a
        share = cap/abs(delta)
        return rank.Decision('capped',a.baseline+delta*share,a.strength,a.baseline,a.weight*share)
    if (a.weight or x.boards<=boot.CHECKS[0] or not x.threshold_met
            or x.iqr>=2.5*source.width):
        return a

    v = sorted(prefix)
    n = len(v)
    med2 = v[n//2-1]+v[n//2]
    left = (med2-2*v[0])/(2*relative.SCALE)
    right = (2*v[-1]-med2)/(2*relative.SCALE)
    distance = first.ramp(2*(max(left,right)/x.iqr-2.5))
    asymmetry = first.ramp(2*abs(right-left)/x.iqr-1)
    weight = distance*asymmetry
    if not weight:
        return a
    k = n//6
    trim = (2*sum(v)-3*sum(v[k:-k]))/(2*n*relative.SCALE)
    shift = a.shift+weight*(.375*trim-a.shift)
    return rank.Decision('late',shift,a.strength,a.shift,weight)


def observe(values,target,reference,order=None):
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,a = first.observe(measured(),target,reference,order)
    return x,refine(prefix,x,reference,tail.history(),a)


def individual(values,reference,target,order=None):
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference,order)
    mode = 'legacy101' if reference==101 else 'joint' if order is not None else 'scores'
    return dict(reference=reference,target_rmse_pp=target,mode=mode,boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,
                raw_pct=x.mean,se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,
                explanation=LABELS[a.reason],rank_contrast=a.strength,weight=a.weight,
                applied=bool(a.shift),shift_pp=a.shift,estimate_pct=x.mean-a.shift)
