"""A post-stop estimator for the first 24 boards with a recorded nine-position design."""
import boot
import joint_adjustment as first
import joint_refinement as joint
import relative
import round_adjustment as rank
import tail_adjustment as tail

SCALE = relative.SCALE
ramp = first.ramp
LABELS = {**joint.LABELS,
          'shape': '가운데 절반의 폭과 전체 범위를 비교해 중앙부 점수의 비중을 조절합니다.',
          'unconfirmed': '배정표와 순위가 일치하지 않아 회차별 추가 이동을 보류합니다.',
          'weak': '회차별 차이 또는 꼬리의 근거가 약해 기본 추정값을 사용합니다.',
          'supported': '배정표와 순위가 일치해 집단 간 차이와 하단 편차를 반영합니다.',
          'bound': '회차별 추가 이동량을 표준오차와 양끝의 비대칭에 따라 제한합니다.'}


def body(v,total,trim,iqr,span):
    """Shift (raw minus estimate) for a sorted block of exactly 24 scores."""
    ratio = iqr/span
    simple = first.central(v,total,iqr,span)*ramp(10*ratio-2.25)
    band = sum(v[4:8])+sum(v[-8:-4])
    ends = v[0]+v[1]+v[-2]+v[-1]
    inner = v[8]+v[9]+v[-10]+v[-9]
    smooth = ((total-3*band)/(24*8*SCALE) + trim/32
              + (ratio-1/3)*((ends-inner)/(32*SCALE)))
    center = (simple+smooth)/2
    endpoints = (2*total-24*(v[0]+v[-1]))/(96*SCALE)
    return center+ramp(8*(ratio-.625))*(endpoints-center)


def separation(prefix,slot):
    """Distance of the two group medians, and within-group trimmed residual."""
    mask = rank.MASKS[slot]
    high,low = [],[]
    for i,v in enumerate(prefix):
        (high if mask[i%rank.BLOCK] else low).append(v)
    high.sort()
    low.sort()
    hi2,lo2 = high[3]+high[4],low[7]+low[8]
    dev = [abs(2*v-hi2) for v in high]+[abs(2*v-lo2) for v in low]
    return (hi2-lo2)/(2*SCALE),sum(sorted(dev)[:16])/(32*SCALE)


def in_range(x,d):
    return -x.upper_gap<=d<=x.lower_gap


def revise(prefix,x,reference,source,prior,slot,a):
    """Return the new decision and an ablation changing the body alone."""
    if (reference!=9 or slot is None or x.boards!=24 or x.iqr<=0
            or a.reason in ('upper','outside')):
        return a,a.shift
    if len(prefix)!=x.boards or slot not in range(9):
        raise ValueError('종료 시점의 점수와 배정표를 확인해 주세요.')
    v = sorted(prefix)
    span = (v[-1]-v[0])/SCALE
    width = source.width
    total = sum(v)
    trim = (2*total-3*sum(v[4:-4]))/(48*SCALE)
    old_base = a.baseline if a.weight else a.shift
    base = body(v,total,trim,x.iqr,span) if span<3.5*width else old_base
    if not in_range(x,base):
        base = old_base
    # Carry through the exact signed increment for the body-only control.
    control = base+(a.shift-old_base)
    if not in_range(x,control):
        control = base

    def fallback(reason,r=None):
        return rank.Decision(reason,base,r,base),control

    if x.iqr>span/2 or x.iqr>=1.75*width:
        if base==a.shift:
            return a,control
        return fallback('shape')
    r,winner = rank.concentration(prefix)
    if winner!=slot:
        return fallback('unconfirmed' if a.weight else 'shape',r)
    if r<=.75:
        return fallback('weak',r)

    gap,scatter = separation(prefix,slot)
    med2 = v[11]+v[12]
    left = (med2-2*v[0])/(2*SCALE)
    right = (2*v[-1]-med2)/(2*SCALE)
    compact = ramp((gap/scatter-3)/2) if scatter else float(gap>0)
    balance = ramp(2*(right-left)/width)
    cluster = ((1-balance)*ramp((r-.8)/.1)+balance*ramp((r-.85)/.05))*compact
    lower = ramp((r-.75)/.125)*ramp(left/width-1.5)*ramp(3*(gap/width-.5))
    strength = max(cluster,lower)
    support = ramp(10*(.35-scatter/width))*ramp(4*(1.75-x.iqr/width))
    step = min(prior,max(0.,base-trim+prior))
    extra = max(strength*support*step,(old_base-a.shift)*ramp(10*(r-.8)))
    if not extra:
        return fallback('weak',r)
    asymmetry = max(ramp(2*(left-right)/width),ramp(right/width-2.5))
    evidence = max(asymmetry*strength,cluster*ramp(10*(r-.9)))
    cap = .75*x.se+.25*ramp(2*span/width-3)*evidence
    shift = base-min(extra,cap)
    if not in_range(x,shift):
        return fallback('weak',r)
    reason = 'bound' if extra>cap else 'supported'
    return rank.Decision(reason,shift,r,base,min(extra,cap)/prior),control


def observe(values,target,reference,order=None):
    slot = first.anchor(order)
    if reference==101 and slot is not None:
        raise ValueError('배정표는 9회 기준에서만 사용합니다.')
    if slot is None:
        return joint.observe(values,target,reference)
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,a = joint.observe(measured(),target,reference,order)
    return x,revise(prefix,x,reference,tail.history(),rank.excess(),slot,a)[0]


def individual(values,reference,target,order=None):
    if order is None:
        return joint.individual(values,reference,target)
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference,order)
    return dict(reference=reference,target_rmse_pp=target,mode='early',boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,explanation=LABELS[a.reason],
                rank_contrast=a.strength,applied=bool(a.shift),shift_pp=a.shift,
                estimate_pct=x.mean-a.shift)
