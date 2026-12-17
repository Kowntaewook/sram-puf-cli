"""Refine the selected shift using only a recorded, stopped 24-board block."""
import boot
import early_adjustment as early
import relative
import round_adjustment as rank
import selector_adjustment as prior
import tail_adjustment as tail

LABELS = {
    'unchanged':'직전 선택을 유지합니다.',
    'near':'표준오차가 목표에 가까워 절사평균 조정을 적용하지 않습니다.',
    'rounds':'첫 회차 포함 집단의 순위가 높아 추정값을 표준오차의 1/4만큼 높입니다.',
    'trim':'중앙부 재계산 뒤 절사평균 차이와 표준오차를 반영합니다.',
    'spread':'분산 조절 뒤 절사평균 차이와 표준오차를 반영합니다.',
    'tail':'첫 회차의 순위 근거가 약하고 꼬리 영향이 커서 기존 보정을 사용합니다.',
    'weak':'양끝 집중 근거가 약하고 중앙부가 좁아 기존 보정을 사용합니다.',
    'dense':'양끝 집중이 뚜렷해 추정값을 양끝 중점 쪽으로 20% 이동합니다.',
    'range':'추정값이 관측 범위를 벗어나 직전 선택을 유지합니다.',
}


def contrast(prefix,slot):
    """Rank probability of the preassigned first round, with half credit for ties."""
    mask = rank.MASKS[slot]
    high,low = [],[]
    for i,v in enumerate(prefix):
        (high if mask[i%rank.BLOCK] else low).append(v)
    return sum((h>l)+(h==l)*.5 for h in high for l in low)/128


def proposal(prefix,x,ref,slot,c,d,selected,width):
    """Prepare a shift once per observed stop. The margin check is target-specific."""
    base = selected.shift
    if ref!=9 or slot is None or x.boards!=24 or x.iqr<=0 or c.shift==d.shift:
        return base,'unchanged'
    if len(prefix)!=24 or slot not in range(9):
        raise ValueError('종료 시점의 24대 점수와 배정표를 확인해 주세요.')
    v = sorted(prefix)
    span = v[-1]-v[0]
    core = (v[21]-v[2])/span
    total = sum(v)
    gap = (2*total-3*sum(v[4:-4]))/(48*relative.SCALE)
    if d.reason=='peaks':
        if core>=.985:
            mid = (12*(v[0]+v[-1])-total)/(24*relative.SCALE)
            return .8*base-.2*mid,'dense'
        if x.iqr<width:
            return c.shift,'weak'
    if d.reason=='wide' and base==d.shift:
        extreme = gap>x.se or (x.iqr<.2*(span/relative.SCALE) and c.shift<d.shift)
        if extreme and contrast(prefix,slot)<.85:
            return c.shift,'tail'
    if d.reason=='damp':
        if contrast(prefix,slot)>=.85:
            return base-.25*x.se,'rounds'
        return base+.08*(gap-x.se/8),'spread'
    if d.reason=='recenter' and core>.6:
        return base+.1*(gap-x.se/4),'trim'
    return base,'unchanged'


def finish(x,selected,proposal,target):
    shift,reason = proposal
    if reason in ('trim','spread') and x.se>=.7*target:
        return selected.shift,'near'
    if not early.in_range(x,shift):
        return selected.shift,'range'
    return shift,reason


def observe(values,target,reference,order=None):
    slot = early.first.anchor(order)
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,c,d,selected,why = prior.observe(measured(),target,reference,order)
    candidate = proposal(prefix,x,reference,slot,c,d,selected,tail.history().width)
    shift,reason = finish(x,selected,candidate,target)
    return x,c,d,selected,why,shift,reason


def individual(values,reference,target,order=None):
    if order is None:
        return prior.individual(values,reference,target)
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,c,d,selected,why,shift,reason = observe(values,target,reference,order)
    return dict(reference=reference,target_rmse_pp=target,mode='refine',boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,selection=why,selector_reason=selected.reason,
                transfer_shift_pp=c.shift,damping_shift_pp=d.shift,selector_shift_pp=selected.shift,
                reason=reason,explanation=LABELS[reason],applied=bool(shift),shift_pp=shift,
                estimate_pct=x.mean-shift)
