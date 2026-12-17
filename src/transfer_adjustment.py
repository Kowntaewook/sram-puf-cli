"""Adjust the stopped block using only its spread, ranks and recorded assignment."""
import boot
import early_adjustment as early
import evidence_adjustment as previous
import relative
import round_adjustment as rank
import tail_adjustment as tail

SCALE = relative.SCALE
ramp = early.ramp
LABELS = {**previous.LABELS,
          'spread':'중앙부가 전체 범위에서 차지하는 비율에 따라 기본 보정량을 조절합니다.',
          'release':'두 집단의 순위가 거의 완전히 분리돼 이전의 추가 상한을 해제합니다.',
          'taper':'절사평균과 집단 차이를 고려해 회차 보강분을 줄입니다.'}


def revise(prefix,x,reference,slot,a,b,width):
    """a is the early decision, b the subsequent evidence decision."""
    if (reference!=9 or slot is None or x.boards!=24 or x.iqr<=0
            or a.reason in ('upper','outside')):
        return b
    if len(prefix)!=24 or slot not in range(9):
        raise ValueError('24대 종료 점수와 배정표를 확인해 주세요.')
    if a.reason not in previous.ACTIVE:
        if b.reason=='discordant' and abs(a.shift)<x.se/8:
            return b
        v = sorted(prefix)
        # Ratio of the central 20-score range to the full range.
        core = (v[21]-v[2])/(v[-1]-v[0])
        d = a.shift*(1+.5*ramp(5*(.95-core)))
        if d!=b.shift and early.in_range(x,d):
            return rank.Decision('spread',d,a.strength,d)
        return b

    # Of the 8 x 16 comparisons, tolerate up to two reversed pairs.
    if b.reason=='constrained' and a.strength>=126/128:
        return rank.Decision('release',a.shift,a.strength,a.baseline,a.weight)
    if b.reason!='separated' or x.se<=0:
        return b
    v = sorted(prefix)
    trim_gap = (2*sum(v)-3*sum(v[4:-4]))/(48*SCALE)
    gap,_ = early.separation(prefix,slot)
    fraction = ramp(4*(trim_gap/x.se-.5))*ramp(3-4*gap/width)
    d = b.shift+fraction*(a.shift-b.shift)
    if d==b.shift or not early.in_range(x,d):
        return b
    weight = b.weight+fraction*(a.weight-b.weight)
    return rank.Decision('taper',d,a.strength,a.baseline,weight)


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
    b,_ = previous.revise(prefix,x,reference,slot,a,width)
    return x,revise(prefix,x,reference,slot,a,b,width)


def individual(values,reference,target,order=None):
    if order is None:
        return early.individual(values,reference,target)
    if not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('균형 배정 순서의 점수 24개, 36개 또는 48개를 넣어 주세요.')
    x,a = observe(values,target,reference,order)
    return dict(reference=reference,target_rmse_pp=target,mode='transfer',boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,reason=a.reason,explanation=LABELS[a.reason],
                rank_contrast=a.strength,applied=bool(a.shift),shift_pp=a.shift,
                estimate_pct=x.mean-a.shift)
