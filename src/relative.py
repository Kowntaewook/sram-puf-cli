"""Translation-invariant screening for the frozen XMC correction."""
import argparse
from dataclasses import dataclass
from decimal import Decimal
import json
import math
from pathlib import Path
import sys

import boot
import correction as c
import guard
import taltech as t

SCALE = 10**18
REASONS = {
    **c.LABELS,
    'zero_shift': '보정량이 0이므로 원래 평균을 유지합니다.',
    'outside_scores': '보정값이 관측한 최솟값과 최댓값 사이를 벗어나 보류합니다.',
    'large_shift': '관측한 점수 편차에 비해 보정량이 커서 보류합니다.',
    'stop_conflict': '같은 대수에서 관측한 과거 오차와 보정 방향이 충돌해 보류합니다.',
}
REASONS['apply'] = '점수 편차와 종료 대수 검사를 통과해 보정합니다.'


@dataclass(frozen=True)
class Sample(c.Observation):
    lower_gap: float
    upper_gap: float
    threshold_met: bool


def ticks(value):
    if type(value) not in (int, float, Decimal) or not 0 <= value <= 100:
        raise ValueError('각 점수는 0~100 범위의 유한한 숫자여야 합니다.')
    return round(Decimal(str(value))*SCALE)


def observe_ticks(values, target):
    """Consume only the stopped prefix. Integer differences resolve exact SE ties."""
    prefix = []
    total = squares = 0
    threshold = round(target*SCALE)
    for v in values:
        total += v
        squares += v*v
        prefix.append(v)
        n = len(prefix)
        if n not in boot.CHECKS:
            continue
        numerator = n*squares - total*total
        denominator = n*n*(n-1)
        met = numerator <= denominator*threshold**2
        if n < boot.CHECKS[-1] and not met:
            continue
        prefix.sort()
        # All checkpoints are multiples of four. Interpolate at (n-1)*q.
        k = n//4
        q1x4 = prefix[k-1] + 3*prefix[k]
        q3x4 = 3*prefix[3*k-1] + prefix[3*k]
        return Sample(n, total/(n*SCALE), math.sqrt(numerator/(denominator*SCALE**2)),
                      (q3x4-q1x4)/(4*SCALE), (total-n*prefix[0])/(n*SCALE),
                      (n*prefix[-1]-total)/(n*SCALE), met)
    need = next(n for n in boot.CHECKS if n > len(prefix))
    raise ValueError(f'현재 조건에서는 최소 {need}개 점수가 필요합니다.')


def observe(values, target):
    return observe_ticks((ticks(v) for v in values), target)


def checks(x, d, prior):
    """d is subtracted from the mean. An upward correction needs a low-side deviation."""
    gap = x.upper_gap if d > 0 else x.lower_gap
    outside = d > x.lower_gap or -d > x.upper_gap
    large = abs(d)*math.sqrt(x.boards) > gap
    conflict = prior*d < 0 and 2*abs(prior) >= abs(d)
    return outside, large, conflict


def decide(model, x):
    group, base, d = c.decide(model, x)
    prior = model['by_stop'][str(x.boards)]
    outside, large, conflict = checks(x, d, prior)
    reason = base
    if base in ('apply', 'invalid_estimate'):
        if d == 0:
            reason = 'zero_shift'
        elif outside:
            reason = 'outside_scores'
        elif large:
            reason = 'large_shift'
        elif conflict:
            reason = 'stop_conflict'
    return group, reason, d


def individual(values, reference, target):
    if not isinstance(values, list) or len(values) not in boot.CHECKS:
        raise ValueError('측정 순서대로 24개, 36개 또는 48개 점수를 JSON 배열로 넣어 주세요.')
    x = observe(values, target)
    model = c.model_for(reference, target)
    group, reason, d = decide(model, x)
    prior = model['by_stop'][str(x.boards)]
    return dict(reference=reference, target_rmse_pp=target, boards=x.boards,
                unused=len(values)-x.boards, threshold_met=x.threshold_met,
                raw_pct=x.mean, se_pp=x.se, iqr_pp=x.iqr, se_group=group+1,
                lower_gap_pp=x.lower_gap, upper_gap_pp=x.upper_gap,
                proposed_shift_pp=d, stop_bias_pp=prior,
                gap_limit_pp=(x.upper_gap if d > 0 else x.lower_gap)/math.sqrt(x.boards),
                applied=reason == 'apply', reason=reason, explanation=REASONS[reason],
                estimate_pct=x.mean-d if reason == 'apply' else x.mean)


def main():
    p = argparse.ArgumentParser(description='평균 수준에 의존하지 않는 자동 보류를 실행하거나 저장된 비교표를 표시합니다.')
    p.add_argument('--scores', help='점수 JSON 배열 파일 또는 표준 입력 -')
    p.add_argument('--reference', type=int, choices=(9,101), help='점수 입력 시 추정할 회차 기준')
    p.add_argument('--target-rmse', type=float, choices=c.TARGETS, help='기본 0.4%%p')
    p.add_argument('--all', action='store_true', help='저장된 모든 목표를 표시합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--shifts', action='store_true', help='같은 점수에 상수를 더한 비교 실험을 표시합니다.')
    mode.add_argument('--peaks', action='store_true', help='이동 전후 조건별 최대 RMSE를 표시합니다.')
    p.add_argument('--format', choices=('table','json','csv'), default='table')
    args = p.parse_args()
    single = args.scores is not None
    if single != (args.reference is not None):
        p.error('--scores와 --reference를 함께 지정하세요.')
    if (args.all and (single or args.target_rmse is not None)) or (single and (args.shifts or args.peaks)):
        p.error('점수 입력, 전체 조회 및 목표 옵션의 조합을 확인하세요.')
    target = args.target_rmse or .4
    try:
        guard.verify()
        if single:
            data = sys.stdin.read() if args.scores == '-' else Path(args.scores).read_text(encoding='utf8')
            rows = [individual(json.loads(data, parse_float=Decimal), args.reference, target)]
        else:
            table = 'relative_peaks.csv' if args.peaks else 'relative_shifts.csv' if args.shifts else 'relative.csv'
            rows = [{k:(v if k=='panel' else json.loads(v) if v else None) for k,v in r.items()}
                    for r in t.read_csv(t.OUT/table) if args.all or float(r['target_rmse_pp'])==target]
    except (ValueError, OSError, ArithmeticError) as exc:
        p.error(str(exc))
    if args.format == 'csv':
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
    elif args.format == 'json':
        print(json.dumps(rows, indent=2, ensure_ascii=False, allow_nan=False))
    elif single:
        r = rows[0]
        print(f"기준 {r['reference']}회 · 종료 {r['boards']}개 · 원래 평균 {r['raw_pct']:.5f}%")
        print(f"평균에서 뺄 값 {r['proposed_shift_pp']:+.5f}%p · 편차 기준 {r['gap_limit_pp']:.5f}%p"
              f" · 과거 종료 오차 {r['stop_bias_pp']:+.5f}%p")
        print(f"최종 추정 {r['estimate_pct']:.5f}% · {r['explanation']}")
    elif args.peaks:
        print('시험한 이동량과 원래 자료 중 가장 큰 RMSE · 단위 %p')
        print('자료                   기준   목표   중점 최대   새 최대   중점 변경   새 변경')
        for r in rows:
            print(f"{r['panel']:22} {r['reference']:3}    {r['target_rmse_pp']:.1f}"
                  f"    {r['midpoint_peak_pp']:.5f}    {r['relative_peak_pp']:.5f}"
                  f"   {r['midpoint_changes']:7}    {r['decision_changes']:6}")
    elif args.shifts:
        print('가상 이동 · 이동량 및 RMSE 단위 %p · 변경 수는 이동 전과 판단이 달라진 횟수입니다.')
        print('자료                   기준   목표  이동량    중점 RMSE  새 RMSE    중점 변경   새 변경')
        for r in rows:
            print(f"{r['panel']:22} {r['reference']:3}    {r['target_rmse_pp']:.1f}  {r['offset_pp']:+6.2f}"
                  f"    {r['midpoint_rmse_pp']:.5f}   {r['relative_rmse_pp']:.5f}"
                  f"    {r['midpoint_changes']:6}    {r['decision_changes']:6}")
    else:
        print('사후 비교 · RMSE 단위 %p · 악화 방지와 개선 포기는 초기 자동 보정 기준입니다.')
        print('자료                   기준  목표   무보정    초기 자동  기존 중점  새 규칙    악화 방지  개선 포기')
        for r in rows:
            vals = '   '.join(f"{r[k+'_rmse_pp']:.5f}" for k in ('raw','auto','midpoint','relative'))
            print(f"{r['panel']:22} {r['reference']:3}   {r['target_rmse_pp']:.1f}   {vals}"
                  f"   {r['prevented']:6}    {r['missed']:6}")


if __name__ == '__main__':
    main()
