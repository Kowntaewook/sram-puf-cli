"""Screen a frozen correction using only the stopped scores and XMC2015."""
import argparse
from bisect import bisect_right
from functools import lru_cache
import json
from pathlib import Path
import sys

import boot
import correction as c
import taltech as t

REASONS = {
    **c.LABELS,
    'no_gain_in_range': '과거 평균 범위 안에서 보정으로 오차가 줄어드는 값이 없어 보류합니다.',
    'zero_shift': '보정량이 0이므로 원래 평균을 유지합니다.',
}
REASONS['apply'] = '기존 기준을 통과했고 과거 평균 범위에 개선 가능한 값이 있어 보정합니다.'
CALIBRATION_SEED = boot.SEED + 101
CALIBRATION_N = 10000


def verify():
    lock = t.verify()
    t.check_hash(boot.DATA/'boot_pairs.csv', '1c118082a9d0859bbf93e0df75ba6ab17c9fc6b259cd2f424aa969820a30d50e')
    t.check_hash(boot.DATA/'xmc2015.json', '74899b6439eda3b73e3bdda586918508f698fe9f31195a7173319a52e75a4002')
    return lock


@lru_cache(maxsize=4)
def training_ranges(target):
    """Replay the original XMC2015 envelope draws. No evaluation path is used."""
    model = c.model_for(9, target)
    panel = boot.load_scores('XMC2015')['no_first']
    bins = [[] for _ in model['bands']]
    for x in c.paths(panel, target, CALIBRATION_N, CALIBRATION_SEED):
        bins[bisect_right(model['edges'], x.se)].append(x.mean)
    return tuple((min(v), max(v), len(v)) for v in bins)


def policy(reference, target):
    model = c.model_for(reference, target)
    nine = c.model_for(9, target)
    if model['edges'] != nine['edges']:
        raise ValueError('9회와 101회 모델의 구간 경계가 다릅니다.')
    delta = model['history_pct'] - nine['history_pct']
    ranges = [(lo + delta, hi + delta) for lo, hi, _ in training_ranges(target)]
    return model, ranges


def screen(mean, shift, lo, hi):
    """For any improvement, 2 * shift * (mean - shift/2 - truth) must be positive."""
    if shift == 0:
        return 'zero_shift'
    midpoint = mean - shift/2
    if (shift > 0 and midpoint <= lo) or (shift < 0 and midpoint >= hi):
        return 'no_gain_in_range'
    return 'apply'


def decide(model, ranges, x):
    group, old_reason, shift = c.decide(model, x)
    reason = old_reason
    if old_reason == 'apply':
        reason = screen(x.mean, shift, *ranges[group])
    return group, old_reason, reason, shift


def individual(values, reference, target):
    if not isinstance(values, list) or len(values) not in boot.CHECKS:
        raise ValueError('JSON 배열에 24개, 36개 또는 48개 점수를 넣어 주세요.')
    x = c.observe(values, target)
    model, ranges = policy(reference, target)
    group, old, reason, shift = decide(model, ranges, x)
    lo, hi = ranges[group]
    return dict(reference=reference, target_rmse_pp=target, boards=x.boards,
                unused=len(values)-x.boards, threshold_met=x.se <= target,
                raw_pct=x.mean, se_pp=x.se, iqr_pp=x.iqr, se_group=group+1,
                proposed_shift_pp=shift, midpoint_pct=x.mean-shift/2,
                range_low_pct=lo, range_high_pct=hi, old_reason=old,
                old_estimate_pct=x.mean-shift if old == 'apply' else x.mean,
                applied=reason == 'apply', reason=reason, explanation=REASONS[reason],
                estimate_pct=x.mean-shift if reason == 'apply' else x.mean)


def display(row):
    print(f"기준 {row['reference']}회 · 종료 {row['boards']}개 · 표준오차 {row['se_pp']:.4f}%p")
    print(f"원래 평균 {row['raw_pct']:.4f}% · 기존 자동 선택 {row['old_estimate_pct']:.4f}%")
    if row['old_reason'] == 'apply':
        print(f"과거 평균 범위 {row['range_low_pct']:.4f}~{row['range_high_pct']:.4f}%"
              f" · 보정 전후의 중점 {row['midpoint_pct']:.4f}%")
    print(f"최종 추정 {row['estimate_pct']:.4f}% · {row['explanation']}")


def main():
    p = argparse.ArgumentParser(description='측정 종료 후 보정 위험을 검사합니다. 입력이 없으면 저장된 비교표를 표시합니다.')
    p.add_argument('--scores', help='측정 순서대로 나열한 JSON 배열 파일 또는 표준 입력 -')
    p.add_argument('--reference', type=int, choices=(9, 101), help='점수 입력 시 추정할 기준 회차 수')
    p.add_argument('--target-rmse', type=float, choices=c.TARGETS, help='기본 0.4%%p')
    p.add_argument('--all', action='store_true', help='저장된 모든 목표를 표시합니다.')
    p.add_argument('--format', choices=('table', 'json', 'csv'), default='table')
    args = p.parse_args()
    single = args.scores is not None
    if single != (args.reference is not None):
        p.error('--scores와 --reference를 함께 지정하세요.')
    if args.all and (single or args.target_rmse is not None):
        p.error('--all은 점수 파일과 별도 목표가 없을 때만 사용하세요.')
    target = args.target_rmse or .4
    try:
        verify()
        if single:
            data = sys.stdin.read() if args.scores == '-' else Path(args.scores).read_text(encoding='utf8')
            rows = [individual(json.loads(data), args.reference, target)]
        else:
            rows = [r for r in t.read_csv(t.OUT/'guard.csv')
                    if args.all or float(r['target_rmse_pp']) == target]
            rows = [{k: v if k == 'panel' else json.loads(v) if v else None
                     for k, v in r.items()} for r in rows]
    except (ValueError, OSError, OverflowError) as exc:
        p.error(str(exc))
    if args.format == 'csv':
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
    elif args.format == 'json':
        print(json.dumps(rows, indent=2, ensure_ascii=False, allow_nan=False))
    elif single:
        display(rows[0])
    else:
        print('사후 비교 · RMSE 단위 %p · 추가 보류 중 악화 방지와 개선 포기 건수')
        print('자료                   기준  목표    무보정  기존자동  개선안   추가보류  악화방지  개선포기')
        for r in rows:
            print(f"{r['panel']:22} {r['reference']:3}  {r['target_rmse_pp']:.1f}"
                  f"   {r['raw_rmse_pp']:.4f}   {r['auto_rmse_pp']:.4f}   {r['guard_rmse_pp']:.4f}"
                  f"   {r['blocked']:6}    {r['prevented']:6}    {r['missed']:6}")


if __name__ == '__main__':
    main()
