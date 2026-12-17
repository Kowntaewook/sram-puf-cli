"""Choose exactly one of two frozen estimates after the measurement stop."""
import boot
import damping_adjustment as damping
import early_adjustment as early
import relative
import tail_adjustment as tail

LABELS = {
    'same':'두 보정량이 같습니다.',
    'outward':'중앙부 재계산이 추정값을 양 끝의 중점 쪽으로 이동시켜 기존 보정을 유지합니다.',
    'narrow':'전체 산포에 비해 중앙부가 좁아 기존 보정을 유지합니다.',
    'outer':'순위 대비값이 없고 양 끝 네 점이 전체 폭의 절반 넘게 차지해 기존 보정을 유지합니다.',
    'keep':'분산과 양끝 집중을 반영하는 보정을 사용합니다.',
}


def select(prefix,x,a,c,d,width):
    """c = transfer, d = damping. The two already share the same stop."""
    if c.shift==d.shift:
        return d,'same'
    if x.boards!=24 or len(prefix)!=24 or x.iqr<=0:
        raise ValueError('두 보정이 달라지는 24대 종료 조건을 확인해 주세요.')
    if d.reason=='recenter':
        # New estimate minus old estimate. Work in ticks for the sign test.
        mid = 12*(min(prefix)+max(prefix))-sum(prefix)
        if (c.shift-d.shift)*mid>0:
            return c,'outward'
    if d.reason=='wide':
        if x.iqr<1.5*width:
            return c,'narrow'
        if a.strength is None:
            v = sorted(prefix)
            if 2*(v[21]-v[2])<v[-1]-v[0]:
                return c,'outer'
    return d,'keep'


def observe(values,target,reference,order=None):
    slot = early.first.anchor(order)
    if slot is None:
        x,a = early.observe(values,target,reference)
        return x,a,a,a,'same'
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,a = early.observe(measured(),target,reference,order)
    width = tail.history().width
    b,_ = damping.evidence.revise(prefix,x,reference,slot,a,width)
    c = damping.previous.revise(prefix,x,reference,slot,a,b,width)
    d,_,_ = damping.revise(prefix,x,reference,slot,a,c,width)
    chosen,why = select(prefix,x,a,c,d,width)
    return x,c,d,chosen,why


def individual(values,reference,target,order=None):
    if order is None:
        return early.individual(values,reference,target)
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,c,d,result,why = observe(values,target,reference,order)
    name = 'same' if why=='same' else 'transfer' if result is c else 'damping'
    return dict(reference=reference,target_rmse_pp=target,mode='selector',boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,selected=name,selection=why,
                transfer_shift_pp=c.shift,damping_shift_pp=d.shift,
                reason=result.reason,explanation=LABELS[why]+' '+damping.LABELS[result.reason],
                rank_contrast=result.strength,applied=bool(result.shift),shift_pp=result.shift,
                estimate_pct=x.mean-result.shift)
