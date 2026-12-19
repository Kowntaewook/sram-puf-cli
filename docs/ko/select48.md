# 조기 종료 후 마지막 보정의 자동 선택

[실험 보고서](README.md) · [English](../en/select48.md) · [설계](validation/SELECT48_PLAN.md) · [선택 규칙 고정](validation/SELECT48_POLICY.md) · [수식](../../METHODS.ko.md) · [결과표](../../results/select48/)

**관측값으로 보정 여부를 선택해 기존 외부 408개 조건의 두 평균 오차를 줄였습니다.** 항상 보정할 때보다 평균 절대 편향은 0.26%, RMSE는 0.45% 줄었습니다. 문제가 된 36대 종료 두 조합에서 일괄 보류할 때보다 각각 0.87%, 0.39% 줄었습니다. 최대 48대에서 측정 비용과 구간 폭을 유지했고 통합 3,168개 종료 조건 모두 관측 포함률이 95% 이상이었습니다.

자동 선택은 실험용입니다. 과거 taper에 두 지표 모두 뒤진 35개 중 새 배정에서 33개가 재현됐고 자동 선택 후 20개가 남았습니다. 개발용 칩 구성을 하나씩 제외하고 선택 규칙을 다시 학습했을 때는 두 평균 오차가 모두 늘었습니다. 기존 칩 기록을 재배정한 결과입니다.

## 보정을 보류했을 때 편향이 커진 이유

칩 구성, 기록 9개의 구간, 목표 오차, 종료 대수가 같은 경우를 한 조건으로 봅니다. 각 칩에서 기록 36쌍의 비트 불일치율을 평균한 뒤 전체 칩에 대해 평균한 값이 참값입니다. 절대 편향과 RMSE가 모두 높으면 열세로 셉니다.

[직전 연구](margin48.md)에서 margin이 taper에 뒤진 35개 중 29개는 두 난수열에서 재현됐고 19개는 다중 비교를 고려해도 악화가 뚜렷했습니다. [과거 오차 분해표](../../results/select48/history.csv)에서 MSE 증가분 중 50.10%는 편향 제곱, 26.74%는 마지막 보정량의 분산, 23.16%는 기존 오차와 보정량의 공분산 두 배에서 나왔습니다.

- 36대 종료에 22개가 몰렸습니다. 목표 0.4%p의 10개와 0.2%p의 9개가 35개 전체 MSE 증가분의 79.70%를 차지했습니다. 0.2%p의 9개는 모두 과소 추정했고 분산도 커졌습니다. 기존 오차와 추가 보정이 같은 방향으로 움직이는 경향이 있었습니다. 이 공분산 항이 9개 MSE 증가분의 58.4%를 설명했습니다.
- 나머지는 24대 종료 12개와 48대 종료 1개입니다. 24대에서는 분산이 합계로 줄었지만 편향 제곱이 더 크게 늘었습니다.
- 기존 408개 가운데 두 조합에서 일괄 보류의 영향을 받는 조건은 68개입니다. taper 대비 열세 18개와 우세 26개가 모두 동률로 바뀌었습니다. 열세 18개에서 절대 편향 합계가 0.06545%p 줄었지만 나머지 50개에서는 0.19553%p 늘었습니다. 차이 0.13008%p를 408개로 나누면 평균 절대 편향이 0.058004%p에서 0.058323%p로 증가해 taper의 0.058278%p보다 커진 이유를 알 수 있습니다.

## 새 배정에서의 비교

[자동 선택기](../../src/select48_external.py)는 관측 점수와 보정의 방향·크기를 보고 margin과 taper 중 하나를 점추정으로 채택합니다. 어느 쪽이든 구간의 중점 이동량과 폭은 margin과 같습니다. 제조사, 구성 이름, 기록 구간 이름, 전체 평균은 선택에 사용하지 않습니다. XMC는 기존 방법을 유지합니다.

아래 수치는 새 배정에서 계산했습니다. margin은 항상 마지막 보정을 적용합니다. defer40은 목표 0.4%p의 36대 종료에서만, defer는 0.4·0.2%p의 36대 종료에서 보류합니다. never는 항상 taper 점추정과 margin 구간 설정을 사용합니다. 오차와 폭의 단위는 %p입니다.

| 조건 수와 방식 | 평균 절대 편향 | 평균 RMSE |
|---|---:|---:|
| 408 · taper | 0.057890 | 0.216920 |
| 408 · margin | 0.057586 | 0.215803 |
| 408 · defer40 | 0.057761 | 0.215727 |
| 408 · defer | 0.057940 | 0.215674 |
| 408 · select | **0.057436** | **0.214823** |

각 조건에 같은 가중치를 주었습니다. 다음 표는 margin에서 select로 바뀐 결과입니다. 마지막 열은 두 오차가 함께 작아지거나 커진 조건 수입니다. 집단 간에는 중복이 있습니다.

| 집단 | 평균 절대 편향 | 평균 RMSE | 동시 개선 / 악화 |
|---|---:|---:|---:|
| loss35 | 0.088701 → 0.088053 | 0.225593 → 0.224020 | 21 / 1 |
| prior207 | 0.053537 → 0.053601 | 0.212457 → 0.211588 | 101 / 23 |
| previous (408) | 0.057586 → 0.057436 | 0.215803 → 0.214823 | 198 / 42 |
| established (456) | 0.055705 → 0.055485 | 0.215051 → 0.214039 | 228 / 45 |
| additional (48) | 0.038020 → 0.037542 | 0.208909 → 0.207749 | 29 / 4 |
| combined (504) | 0.054021 → 0.053776 | 0.214466 → 0.213440 | 257 / 49 |

두 난수열을 따로 보더라도 35개, 408개, 456개와 추가 48개에서 두 평균 오차가 모두 줄었습니다. [짝 비교](../../results/select48/pairs.csv)는 1,512쌍에 각각 세 통계량을 사용했습니다. 다중 비교를 고려해도 margin보다 두 지표가 모두 개선된 경우는 504개 중 202개, 악화된 경우는 15개입니다. 고정 35개에서는 각각 18개와 0개입니다. 이는 배정에 따른 모의실험 오차를 반영합니다.

504개에서 taper 대비 열세는 39개에서 24개로 줄었지만 새로 생긴 열세도 5개입니다. 36대 두 조합의 일괄 보류는 이 수를 19개로 더 줄이는 대신 두 평균 오차가 select보다 높았습니다. 기존 우세 207개에서 taper에 두 지표 모두 뒤진 경우는 없었지만 margin보다 평균 절대 편향이 늘었습니다. 기존 456개 중 24대 종료 152개에서는 평균 절대 편향이 0.052979%p에서 0.053180%p로 늘었습니다. 36대와 48대에서는 두 평균 오차가 모두 줄었습니다. 504개에서 joint 대비 열세는 66개에서 33개로 줄고 partial 대비 열세는 25개에서 27개로 늘었습니다.

## 해결되지 않은 9개

[기존 열세 중 36대 종료](../../results/select48/breakdown.csv)에서 0.4%p의 10개 중 taper 대비 열세는 9개에서 3개로 줄었습니다. 0.2%p에서는 9개 모두 남았습니다. 이 9개에서 보정을 90.19% 적용했지만 참값에 가까운 쪽을 고른 비율은 43.79%였습니다. 항상 보류했을 때의 62.23%보다 낮습니다. 기존 오차와 적용한 보정량의 공분산 두 배를 합한 값도 0.01163%p²로 양수였습니다. 평균 절대 편향은 0.098235%p로 taper의 0.093282%p보다 높았습니다. 9개는 모두 조건부 배정에서 평가했습니다. 42개 구성·구간의 일반 배정에서는 0.2%p로 36대에 종료한 경우가 한 번도 없었습니다.

504개의 [평균 보정 적용률](../../results/select48/selection.csv)은 67.59%였습니다. 참값에 가까운 쪽을 고른 비율은 자동 선택 65.52%, 항상 보정 54.04%였습니다. 자연 종료에서 자동 선택의 일치율은 73.14%였습니다. 개별 배정에서 참값에 가까운 쪽을 더 자주 선택해도 조건 전체의 편향이 커질 수 있습니다.

## 포함률, 비용과 학습 구성 제외 검증

종료 대수마다 통합 조건의 최솟값을 제시합니다. 하한은 3,168개 조건을 한꺼번에 보정한 단측 윌슨 하한입니다. 무효 구간은 없었습니다.

| 자료 | 종료 대수 | 조건 수 | 최저 관측 포함률 | 최저 동시 하한 | 평균 폭 |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 96.03% | 95.90% | 0.30292 |
| XMC | 36 | 888 | 95.75% | 95.54% | 0.30803 |
| XMC | 48 | 888 | 95.81% | 95.53% | 0.30993 |
| AuthentiMem | 24 | 168 | 97.28% | 96.26% | 1.24500 |
| AuthentiMem | 36 | 168 | 96.91% | 96.30% | 1.19750 |
| AuthentiMem | 48 | 168 | 97.47% | 97.23% | 1.10000 |

외부 평균 폭은 1.18083%p로 taper의 1.24667%p보다 좁았습니다. 평균 포함률은 margin 99.08%, select 99.10%였습니다. [XMC 비용 288쌍](../../results/select48/cost.csv)은 margin과 같았습니다. fixed46 대비 XMC2015 전원 주기는 30.46%, XMC2016 모형 비용은 28.68% 줄었습니다. 외부 자연 종료에서는 평균 45.08대와 판독 306.24회가 필요했습니다. 이때 평균 절대 편향은 0.054091%p에서 0.053769%p로, 평균 RMSE는 0.194274%p에서 0.193153%p로 줄었습니다.

**기종이나 구성이 달라질 때의 일반화는 확인되지 않았습니다.** 추가 [8분할 검증](../../results/select48/folds.csv)에서는 개발용 구성 하나에 속한 두 기록 구간을 모두 제외하고 선택 규칙과 문턱값을 다시 학습했습니다. 기존 점추정식과 폭은 그대로 두었습니다. 평가한 192개에서 margin 대비 평균 절대 편향은 0.071938%p에서 0.073200%p로, 평균 RMSE는 0.221976%p에서 0.222132%p로 늘었습니다. thin_low, thin_high, middle20, upper20에서 두 오차가 함께 늘었습니다. 최저 관측 포함률은 96.96%였습니다. 마지막 선택 단계만 다시 학습한 진단이므로 새 하드웨어 성능을 보장하지 않습니다.

## 재현

외부 구성·구간마다 난수열당 일반 배정 50,000건을 사용했습니다. 다섯 희소 종료의 종료별 평가에만 난수열당 독립적인 조건부 배정 3,000건을 사용했습니다. 새로 추가한 제외 방식 두 가지의 48개 조건도 같은 칩을 사용합니다. 개발용 8개 구성과 기존 열세 표시를 학습에 반영하고 두 예비 배정을 모두 사용해 평가 전에 [계수](../../results/select48/parameters.csv)를 고정했습니다.

아래 명령은 저장소 최상위에서 Python 3.11 이상으로 실행할 수 있습니다. 표준 라이브러리만 필요합니다. 이 측정 설계는 전체 후보가 97대 이상일 때 최대 48대를 측정합니다.

```sh
python3 src/select48.py --view aggregate --group loss35
python3 src/select48.py --view aggregate --cohort previous
python3 src/select48.py --view breakdown --group loss35 --reference taper --stop 36
python3 src/select48.py --view external_stops --method select
python3 src/select48.py --view stops --method select
python3 src/select48.py --view history --group loss35 --format csv
python3 src/select48.py --view aggregate --cohort established
python3 src/select48.py --view aggregate --cohort additional
python3 src/select48.py --view selection --cohort combined --group ordinary
python3 src/select48.py --view decisions --change thin_low --stop 36 --target-rmse 0.2
python3 src/select48.py --view pairs --reference margin --format csv
python3 src/select48.py --view folds --method select --format csv
python3 src/select48.py --view budget
python3 src/select48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/select48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
python3 src/select48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24
```

전체 재현에는 [의존성](../../requirements.txt)과 [AuthentiMem data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download)가 필요합니다. XMC에는 C++17이 필요합니다. 외부 자료를 읽는 명령에서 `--portable`을 사용하면 느린 NumPy 방식으로 대체할 수 있습니다. Python 3.12, NumPy 1.26.4, SciPy 1.13.1에서 계수를 재현했습니다. 수치 라이브러리에 따라 최적화 결과가 달라질 수 있습니다.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/select48_study.py --workers 3
python3.12 -B src/select48_pilot.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/select48_mixture.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/select48_folds.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/select48_report.py
python3.12 -B -m unittest discover -s tests -p test_select48.py
```
