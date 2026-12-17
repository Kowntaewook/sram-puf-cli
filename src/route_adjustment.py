"""Select a final action using only the stopped scores and recorded assignment."""
import boot
import refine_adjustment as full
import relative

LABELS = {**full.LABELS,
          'weak_center':'양끝에 실제로 점수가 몰려 양끝 중점 보정을 선택했습니다.',
          'tail_center':'중앙부가 넓고 양끝에 점수가 몰려 양끝 중점 보정을 선택했습니다.',
          'rounds_center':'표준오차가 크고 낮은 쪽에 점수가 집중돼 양끝 중점 보정을 선택했습니다.',
          'rounds_keep':'순위 차이가 제한적이고 하단 집중이 약해 직전 선택을 유지했습니다.'}
ACTIONS = ('rounds_keep','rounds_center','weak_center','tail_center')


def counts(prefix):
    """Counts in the bottom quarter and the two outer tenths of the observed range."""
    lo,hi = min(prefix),max(prefix)
    span = hi-lo
    low = sum(4*(v-lo)<=span for v in prefix)
    edges = sum(10*min(v-lo,hi-v)<=span for v in prefix)
    return low,edges


def choose(prefix,x,slot,selected,offer):
    """An offer has already passed the 9-position/24-board eligibility checks."""
    reason = offer[1]
    if reason not in ('weak','tail','rounds') or (reason=='rounds' and x.se<.4):
        return offer
    if len(prefix)!=24 or x.boards!=24 or slot not in range(9) or x.iqr<=0:
        raise ValueError('24대 종료 점수와 9회 배정표를 확인해 주세요.')
    low,edges = counts(prefix)
    lo,hi = min(prefix),max(prefix)
    if reason=='rounds':
        if low<=12 and full.contrast(prefix,slot)<.9:
            return selected.shift,'rounds_keep'
        if low<16:
            return offer
    elif edges<15 or (reason=='tail' and x.iqr<(hi-lo)/(2*relative.SCALE)):
        return offer
    # Same 20% pull toward the midrange used by the frozen dense action.
    mid = (12*(lo+hi)-sum(prefix))/(24*relative.SCALE)
    return .8*selected.shift-.2*mid,reason+'_center'


def individual(values,target,order):
    slot = full.early.first.anchor(order)
    if slot is None or not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('9회 배정표와 균형 배정 순서의 24개, 36개 또는 48개 점수가 필요합니다.')
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,c,d,selected,why = full.prior.observe(measured(),target,9,order)
    offer = full.proposal(prefix,x,9,slot,c,d,selected,full.tail.history().width)
    before,reason = full.finish(x,selected,offer,target)
    updated = choose(prefix,x,slot,selected,offer)
    shift,action = full.finish(x,selected,updated,target)
    return dict(mode='route',reference=9,target_rmse_pp=target,boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,selection=why,refine_reason=reason,refine_shift_pp=before,
                reason=action,explanation=LABELS[action],applied=bool(shift),shift_pp=shift,
                estimate_pct=x.mean-shift)
