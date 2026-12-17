"""Post-stop check of repeat discrepancies and robust separation. No scoring reference."""
import boot
import early_adjustment as early
import relative
import round_adjustment as rank
import tail_adjustment as tail

SCALE = relative.SCALE
ramp = early.ramp
ACTIVE = ('bound','supported')
LABELS = {**early.LABELS,
          'discordant':'반복한 점수의 차이가 커서 양 끝의 중간값에서 멀어지는 기본 보정을 줄입니다.',
          'constrained':'두 집단이 겹치거나 중앙부 폭이 커서 회차 보정량을 제한합니다.',
          'separated':'두 집단이 분리되고 분포의 꼬리가 길어 작은 회차 보정량을 늘립니다.'}


def dispersion(values):
    n = len(values)//2
    center2 = values[n-1]+values[n]
    residual = sorted(abs(2*v-center2) for v in values)
    return (residual[n-1]+residual[n])/4


def separation(prefix,slot):
    """Compare inner quartiles and median absolute deviations in tick units."""
    mask = rank.MASKS[slot]
    hi,lo = [],[]
    for i,v in enumerate(prefix):
        (hi if mask[i%12] else lo).append(v)
    hi.sort()
    lo.sort()
    gap = hi[2]-lo[11]
    high,low = dispersion(hi),dispersion(lo)
    width = lo[13]-lo[2]
    margin = ramp(gap/high) if high else float(gap>0)
    # No reinforcement if the comparison group has zero dispersion.
    support = ramp(4*(gap/width-.2))*ramp(2-high/low) if width and low else 0.
    return margin,support


def revise(prefix,x,reference,slot,previous,width):
    """Return the proposed decision and the shift with only the extra-step cap."""
    d = previous.shift
    if (reference!=9 or slot is None or x.boards!=24 or x.iqr<=0
            or previous.reason in ('upper','outside')):
        return previous,d
    if len(prefix)!=24 or slot not in range(9):
        raise ValueError('24대 종료 점수와 배정표를 확인해 주세요.')
    v = sorted(prefix)
    span = (v[-1]-v[0])/SCALE
    if previous.reason not in ACTIVE:
        # Only damp movements that pull away from the midrange.
        if span<5*width and d*(x.upper_gap-x.lower_gap)>0:
            diffs = sorted(abs(a-b) for a,b in zip(prefix[:12],prefix[12:]))
            if (diffs[5]+diffs[6])/(2*SCALE)>x.iqr:
                shift = d*2/3
                return rank.Decision('discordant',shift,previous.strength,shift),d
        return previous,d

    margin,support = separation(prefix,slot)
    cap = x.se+.25*ramp(20*(.375-x.iqr/span))*margin
    core = (v[21]-v[2])/SCALE
    support *= ramp(4*(.7-core/span))*ramp(2*(span/width-2.5))
    level = .125+.075*ramp(span/width-3)
    base = previous.baseline
    step = base-d
    if step<=0:
        return previous,d
    control = d if step<=cap else base-cap
    proposed = min(step+support*max(0.,level-step),cap)
    shift = base-proposed
    if not early.in_range(x,shift) or proposed==step:
        return previous,control
    reason = 'constrained' if proposed<step else 'separated'
    return rank.Decision(reason,shift,previous.strength,base,previous.weight*proposed/step),control


def observe(values,target,reference,order=None):
    slot = early.first.anchor(order)
    if slot is None:
        return early.observe(values,target,reference)
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield v
    x,previous = early.observe(measured(),target,reference,order)
    return x,revise(prefix,x,reference,slot,previous,tail.history().width)[0]


def individual(values,reference,target,order=None):
    if order is None:
        return early.individual(values,reference,target)
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference,order)
    return dict(reference=reference,target_rmse_pp=target,mode='evidence',boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,explanation=LABELS[a.reason],
                rank_contrast=a.strength,applied=bool(a.shift),shift_pp=a.shift,
                estimate_pct=x.mean-a.shift)
