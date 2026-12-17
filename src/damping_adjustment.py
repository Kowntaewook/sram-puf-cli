"""Attenuate the baseline at a 24-board stop. No population or scoring inputs."""
import math

import boot
import early_adjustment as early
import evidence_adjustment as evidence
import relative
import round_adjustment as rank
import tail_adjustment as tail
import transfer_adjustment as previous

SCALE = relative.SCALE
ramp = early.ramp
LABELS = {**previous.LABELS,
          'recenter':'중앙부 폭이 충분해 기본 보정량을 중앙부 점수로 다시 계산합니다.',
          'damp':'사분위 범위가 넓어 기본값의 비중을 낮추고 내부 순위의 비대칭을 반영합니다.',
          'wide':'표준편차가 커서 양 끝의 중간값과 회차별 순위 차이를 반영합니다.',
          'peaks':'양쪽 끝에 점수가 모여 기존 보정의 비중을 줄이고 양 끝의 중간값을 반영합니다.'}


def revise(prefix,x,reference,slot,a,c,width):
    """Return the final decision and two partial shifts for paired ablations."""
    if (reference!=9 or slot is None or x.boards!=24 or x.iqr<=0
            or a.reason in (*evidence.ACTIVE,'upper','outside')):
        return c,c.shift,c.shift
    if len(prefix)!=24 or slot not in range(9):
        raise ValueError('24대 종료 점수와 배정표를 확인해 주세요.')
    v = sorted(prefix)
    span = (v[-1]-v[0])/SCALE
    total = sum(v)
    ratio = x.iqr/span
    sd = x.se*math.sqrt(24)
    # Form all location contrasts in ticks before conversion to percentage points.
    mid = (12*(v[0]+v[-1])-total)/(24*SCALE)
    contrast = (v[2]+v[21]-v[11]-v[12])/(2*SCALE)
    core = (v[21]-v[2])/(v[-1]-v[0])
    d = c.shift
    reason = c.reason
    if c.reason=='spread' and 3.5*width<=span<6*width and .3<ratio<.5:
        gap = (2*total-3*sum(v[4:-4]))/(48*SCALE)
        d = 1.5*early.body(v,total,gap,x.iqr,span)
        reason = 'recenter'
    if not early.in_range(x,d):
        return c,c.shift,c.shift
    center = d
    wide = ramp(2*(sd/width-2))
    w = ramp(5*(x.iqr/width-1.5))*(1-wide)*ramp(8*(.55-ratio))
    if w:
        d += w*(.05*contrast-.5*d)
        reason = 'damp'
    if wide:
        d -= .01*mid*wide
        confidence = wide*ramp(10*(.6-ratio))*ramp(10*((a.strength or 0.)-.85))
        d += confidence*(-x.se/8-d)
        reason = 'wide'
    if not early.in_range(x,d):
        return c,center,c.shift
    scale = d
    # Small outer spacings on both sides plus a wide central half.
    peaks = ramp(80*(core-.975))*ramp(5*(ratio-.4))
    if peaks:
        d += peaks*(-.55*mid-d)
        reason = 'peaks'
    if d==c.shift or not early.in_range(x,d):
        return c,center,scale
    return rank.Decision(reason,d,a.strength,d),center,scale


def observe(values,target,reference,order=None):
    slot = early.first.anchor(order)
    if slot is None:
        return early.observe(values,target,reference)
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,a = early.observe(measured(),target,reference,order)
    width = tail.history().width
    b,_ = evidence.revise(prefix,x,reference,slot,a,width)
    c = previous.revise(prefix,x,reference,slot,a,b,width)
    return x,revise(prefix,x,reference,slot,a,c,width)[0]


def individual(values,reference,target,order=None):
    if order is None:
        return early.individual(values,reference,target)
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference,order)
    return dict(reference=reference,target_rmse_pp=target,mode='damping',boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,explanation=LABELS[a.reason],
                rank_contrast=a.strength,applied=bool(a.shift),shift_pp=a.shift,
                estimate_pct=x.mean-a.shift)
