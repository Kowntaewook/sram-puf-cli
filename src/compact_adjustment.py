"""Five-action candidate for the existing XMC2015 calibration and nine-position order."""
import boot
import refine_adjustment as full
import relative

REMOVED = ('weak',)


def proposal(prefix,x,slot,c,d,selected):
    """Keep the original action boundaries. A non-dense peak keeps the selector."""
    base = selected.shift
    keep = base,'unchanged'
    if x.boards!=24 or x.iqr<=0 or c.shift==d.shift:
        return keep
    if d.reason=='damp' and full.contrast(prefix,slot)>=.85:
        return base-.25*x.se,'rounds'
    v = sorted(prefix)
    span = v[-1]-v[0]
    total = sum(v)
    if d.reason=='peaks':
        if (v[21]-v[2])/span<.985:
            return keep
        mid = (12*(v[0]+v[-1])-total)/(24*relative.SCALE)
        return .8*base-.2*mid,'dense'
    gap = (2*total-3*sum(v[4:-4]))/(48*relative.SCALE)
    if d.reason=='damp':
        return base+.08*(gap-x.se/8),'spread'
    if d.reason=='recenter' and (v[21]-v[2])/span>.6:
        return base+.1*(gap-x.se/4),'trim'
    if d.reason=='wide' and base==d.shift:
        extreme = gap>x.se or (x.iqr<.2*(span/relative.SCALE) and c.shift<d.shift)
        if extreme and full.contrast(prefix,slot)<.85:
            return c.shift,'tail'
    return keep


def individual(values,target,order):
    slot = full.early.first.anchor(order)
    if slot is None or not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('9회 배정표와 균형 배정 순서의 점수 24개, 36개 또는 48개가 필요합니다.')
    prefix = []
    def measured():
        for value in values:
            prefix.append(relative.ticks(value))
            yield value
    x,c,d,chosen,why = full.prior.observe(measured(),target,9,order)
    offer = proposal(prefix,x,slot,c,d,chosen)
    shift,reason = full.finish(x,chosen,offer,target)
    return dict(reference=9,target_rmse_pp=target,mode='compact',boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,selection=why,selector_shift_pp=chosen.shift,
                reason=reason,explanation=full.LABELS[reason],applied=bool(shift),
                shift_pp=shift,estimate_pct=x.mean-shift)
