"""Use the support for each tail of the stopped sample to check a proposed shift."""
import boot
import relative
import route_adjustment as route

LABELS = {**route.LABELS,
          'upper_support':'상단에 점수가 세 개 이상 있어 첫 회차 순위 보정을 유지합니다.',
          'small_pull':'중점이 평균보다 약간 높아 양끝 중점으로의 이동을 보류합니다.',
          'wide_core':'양끝에 점수가 모이고 중앙부 폭이 충분해 중점 쪽으로 이동합니다.',
          'few_low':'하단 관측이 적어 추정값을 표준오차의 1/8만큼 낮춥니다.',
          'many_low':'하단 관측이 반복돼 추정값을 표준오차의 1/4만큼 높입니다.'}
ACTIONS = ('upper_support','small_pull','wide_core','few_low','many_low')
SCALE = relative.SCALE


def candidate(prefix,x,slot,selected,offer,routed):
    """Prepare a candidate without using the scoring mean or the next block."""
    kind = routed[1]
    if kind not in ('rounds_keep','weak_center','tail'):
        return routed
    if len(prefix)!=24 or x.boards!=24 or slot not in range(9) or x.iqr<=0:
        raise ValueError('24대 종료 점수와 9회 배정표를 확인해 주세요.')
    lo,hi = min(prefix),max(prefix)
    span = hi-lo
    high = sum(4*(hi-v)<=span for v in prefix)
    if kind=='rounds_keep':
        return (offer[0],'upper_support') if high>=3 else routed
    total = sum(prefix)
    mid = (12*(lo+hi)-total)/(24*SCALE)
    if kind=='weak_center':
        return (offer[0],'small_pull') if 0<mid<1.25*x.se else routed
    if route.full.contrast(prefix,slot)>=.7:
        return routed
    low,edges = route.counts(prefix)
    if edges>=15 and x.iqr>=span/(3*SCALE):
        return .8*selected.shift-.2*mid,'wide_core'
    if x.iqr>=span/(5*SCALE) or x.se<.25 or high<3 or low>6:
        return routed
    v = sorted(prefix)
    gap = (2*total-3*sum(v[4:-4]))/(48*SCALE)
    if gap>x.se/4:
        return routed
    median_above = 12*(v[11]+v[12])>total
    if low==1 or (low==2 and median_above):
        return routed[0]+x.se/8,'few_low'
    if low>=4 or (low==3 and not median_above):
        return routed[0]-x.se/4,'many_low'
    return routed


def finish(prefix,x,selected,routed,proposed,target):
    """The margin for two low values, like the old near check, is target-specific."""
    if proposed[1]=='few_low' and x.se>=.875*target and route.counts(prefix)[0]==2:
        proposed = routed
    return route.full.finish(x,selected,proposed,target)


def individual(values,target,order):
    slot = route.full.early.first.anchor(order)
    if slot is None or not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('9회 배정표와 균형 배정 순서의 24개, 36개 또는 48개 점수가 필요합니다.')
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,c,d,selected,why = route.full.prior.observe(measured(),target,9,order)
    offer = route.full.proposal(prefix,x,9,slot,c,d,selected,route.full.tail.history().width)
    routed = route.choose(prefix,x,slot,selected,offer)
    proposed = candidate(prefix,x,slot,selected,offer,routed)
    before,old = route.full.finish(x,selected,routed,target)
    shift,reason = finish(prefix,x,selected,routed,proposed,target)
    return dict(mode='shape',reference=9,target_rmse_pp=target,boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,selection=why,route_reason=old,route_shift_pp=before,
                reason=reason,explanation=LABELS[reason],applied=bool(shift),shift_pp=shift,
                estimate_pct=x.mean-shift)
