# 칩 구성 제외 검증과 보정 방향 조절

[English](../en/shrink48.md) · [검증 계획](validation/SHRINK48_PLAN.md) · [보정식](validation/SHRINK48_POLICY.md) · [CLI](../../src/shrink48.py) · [결과표](../../results/shrink48/)

**기존 열세 9개 모두 새 배정 두 묶음에서 절대편향과 RMSE가 줄었습니다.** 한 구성씩 제외하고 재학습했을 때 새 배정의 평균 절대편향은 직전보다 2.35%, 평균 RMSE는 0.95% 줄었습니다. 편향 개선이 특정 구성에 크게 의존해 실험용으로 유지합니다.

## 두 오차가 함께 커진 이유

목표 0.2%p·36대 종료의 [기존 열세 9개](../../results/shrink48/history.csv)는 모두 낮은 점수의 칩이 줄어든 구성이었습니다. taper가 이미 전체 평균을 낮게 추정했고 select가 평균 편향을 −0.093282에서 −0.098235%p로 더 낮췄습니다. 마지막 보정 적용률은 90.19%인데 더 정확한 후보를 고른 비율은 43.79%였습니다. 항상 taper를 유지했을 때는 62.23%였습니다. 각 조건에 같은 가중치를 줬습니다.

taper의 오차를 $e$, select가 가한 보정량을 $d$라 두면 전체 평균제곱오차 증가분의 52.1%가 두 값의 공분산을 두 배 한 항에서 나왔습니다. 편향 제곱 증가가 32.3%, 보정량 분산이 15.6%였습니다. 보정 계수가 0일 때 평균제곱오차의 기울기 $2E[ed]$가 9개 모두 양수였습니다. 같은 방향으로 보정량만 줄이면 이 자료에서 taper보다 평균제곱오차가 계속 큽니다.

[기존 구성 제외 실험](../../results/select48/folds.csv)에서 select는 margin보다 평균 편향 제곱이 0.000310%p² 커진 반면 분산은 0.000231%p²만 줄었습니다. 평균 절대편향 순증가분의 98.7%가 `thin_low`, `thin_high`, `middle20`, `upper20`에서 나왔습니다. 8회 재학습 과정에서 목표·종료 대수별로 선택한 모델과 문턱값 조합이 7~8종으로 바뀌었습니다. 남은 구성 7종으로 모델 6개와 양방향 문턱값 각 33개를 탐색한 점이 불안정성의 원인일 수 있습니다. 이 실험만으로 탐색 규모의 인과 효과를 분리할 수는 없습니다.

## 보정 방식을 어떻게 바꿨나요

[새 추정식](../../src/shrink48_external.py)은 파일럿을 참고해 정한 고정식 `anchor`에서 시작합니다. 0.2%p·36대에서는 관측한 중간 점수 비율, 추정 수준, 기존 후보 간 차이를 사용해 taper보다 올리거나 내릴 수 있습니다. 이후 [정규화 회귀](../../src/shrink48_pilot.py)로 목표·종료 대수별 계수 3개를 추정합니다. 각 파일럿 구간의 평균 보정량이 커지면 손실에 더 큰 벌점을 줍니다. 추가 측정, 정답 평균, 칩 번호, 구성명이나 제조사 정보는 필요 없습니다. 새 점추정값에 기존 margin의 이동량을 더해 구간 중점을 정합니다.

[검증 설계](../../validation/SHRINK48_PLAN.md)는 `37a62e8`, [계수](../../results/shrink48/parameters.csv)는 새 배정을 채점하기 전 `5bd094e`에서 고정했습니다. 파일럿에서 taper 점추정에 margin 구간을 적용한 대조군의 이름은 채점 후 `never`로 명확히 했습니다. 외부 배정의 `taper`는 원래 구간을 씁니다.

## 같은 배정에서의 정확도 비교

[조건별 평균](../../results/shrink48/aggregate.csv)은 직전 select와 신규 shrink를 비교합니다. 오차와 구간 폭의 단위는 %p입니다. 한 조건은 칩 구성, 부팅 구간, 목표, 종료 대수의 조합입니다. 자연 종료 행은 구성·구간·목표 안에서 실제 종료 빈도를 반영합니다. 비교 대상끼리 중복이 있습니다. 마지막 열은 두 오차가 함께 줄거나 함께 커진 조건 수입니다.

| 비교 대상 | 조건 수 | 평균 절대편향, 직전 → 신규 | 평균 RMSE, 직전 → 신규 | 동시 개선 / 악화 |
|---|---:|---:|---:|---:|
| 0.2%p·36대 기존 열세 | 9 | 0.095626 → 0.085196 | 0.224330 → 0.213441 | 9 / 0 |
| 동일 목표·대수의 나머지 | 33 | 0.068464 → 0.075087 | 0.219903 → 0.215727 | 8 / 8 |
| 기존 동시 열세 | 35 | 0.086974 → 0.085482 | 0.223609 → 0.221911 | 16 / 14 |
| 초기 비교 대상 | 408 | 0.057493 → 0.055767 | 0.214577 → 0.213073 | 208 / 131 |
| 직전 비교 대상 | 504 | 0.053772 → 0.051442 | 0.213216 → 0.211485 | 269 / 139 |
| 추가 구성 2종 | 48 | 0.049380 → 0.048707 | 0.209248 → 0.207444 | 24 / 19 |
| 외부 종료 조건 전체 | 552 | 0.053390 → 0.051204 | 0.212871 → 0.211133 | 293 / 158 |
| 자연 종료 | 184 | 0.053732 → 0.049193 | 0.192274 → 0.189960 | 107 / 53 |

외부 552개에서 평균 절대편향은 4.09%, 평균 RMSE는 0.82% 줄었습니다. [다중비교를 반영한 짝 비교](../../results/shrink48/pairs.csv)에서 select 대비 동시 개선 246개, 악화 114개가 뒷받침됐습니다. taper 대비 동시 열세는 31개에서 91개로 늘었고 이 중 76개는 새 열세입니다. [추가 구성](../../results/shrink48/compositions.csv) 중 `low10_middle9_upper1`은 두 평균 모두 개선됐고 `low1_middle10_upper9`는 모두 악화했습니다.

고정식만 사용한 552개 평균은 0.051001·0.211941%p입니다. 여기에 학습 항을 더하면 RMSE가 줄고 절대편향은 증가했습니다. 기존 9개에서는 taper 대비 동시 개선이 8개에서 9개로 늘었지만 평균 RMSE는 0.213266에서 0.213441%p로 증가했습니다. 개선의 상당 부분은 고정식에서 나왔습니다.

## 희소 종료 별도 검증

일반 배정에서는 0.2%p·36대 종료가 한 번도 발생하지 않았습니다. 구성·구간별로 일반 배정 50,000회씩 두 묶음을 사용했습니다. 희소 종료 5종의 대수별 정확도와 포함률은 각 묶음에서 조건부로 따로 뽑은 3,000회씩으로 계산했습니다. 자연 종료와 비용에는 일반 배정만 반영했습니다.

기존 9개에서 taper는 새 배정 평균 0.090762·0.218902%p였습니다. 동시 구간이 뒷받침한 두 오차 개선은 taper 대비 6개, select 대비 8개였습니다. 한 조건은 taper 대비 편향 개선이 0.000029%p에 불과했습니다. 나머지 33개는 select보다 평균 절대편향이 9.67% 커졌습니다. `upper20`과 `low5_upper15`는 두 부팅 구간 모두 taper보다 두 오차가 커졌습니다.

주 평가를 마친 뒤 `7318f20`에서 [추가 검증](../../results/shrink48/repeat.csv)을 정하고, 기존 9개와 새 열세 4개를 조건당 18,000회씩 다시 뽑았습니다. 9개 모두 두 비교 대상보다 두 오차가 다시 줄었고 각 기준에서 8개가 다중비교 후에도 뒷받침됐습니다. 불확실한 조건은 `low12_middle6_upper2`의 11~19회 구간입니다. 새 열세 4개는 taper가 이미 높게 추정했는데 신규 보정이 평균을 더 올렸습니다. 3개는 taper보다, 4개는 select보다 두 오차가 모두 컸습니다. 추가 검증은 26개 짝 비교를 따로 보정했고 주 평가와 합산하지 않았습니다.

## 칩 구성 하나씩 제외하기

두 파일럿에서 해당 구성의 두 부팅 구간을 함께 빼고 select와 shrink를 각각 다시 학습했습니다. [192개 비교](../../results/shrink48/fold_summary.csv)는 두 방식에 같은 배정을 사용했습니다. 아래 대수별 세 행은 새 배정의 세부 결과입니다.

| 재학습 평가 자료 | 조건 수 | 평균 절대편향, 직전 → 신규 | 평균 RMSE, 직전 → 신규 | 동시 개선 / 악화 |
|---|---:|---:|---:|---:|
| 기존 파일럿 | 192 | 0.073200 → 0.071446 | 0.222132 → 0.219999 | 96 / 51 |
| 새 배정 | 192 | 0.073267 → 0.071547 | 0.222300 → 0.220189 | 94 / 52 |
| 24대 | 64 | 0.079514 → 0.077186 | 0.243909 → 0.242820 | 37 / 13 |
| 36대 | 64 | 0.078540 → 0.077532 | 0.228940 → 0.225648 | 31 / 18 |
| 48대 | 64 | 0.061748 → 0.059924 | 0.194051 → 0.192099 | 26 / 21 |

[재학습 전후의 예측값 차이](../../results/shrink48/sensitivity.csv)를 제곱평균제곱근으로 계산하면 0.007620에서 0.001575%p로 79.3% 줄었습니다. 이는 학습 구성 누락에 대한 민감도입니다. 전체 학습 대비 평균 절대편향 증가폭은 0.001253에서 0.000201%p로, 평균 RMSE 증가폭은 0.001009에서 0.000121%p로 줄었습니다.

`thin_high`, `random20`, `upper20`에서는 두 평균이 모두 커졌습니다. 사후 점검으로 기존 8개 제외 검증의 집계에서 `middle20`을 빼자 나머지 168개 평균 절대편향은 0.073459에서 0.074045%p로 늘고 RMSE는 0.224761에서 0.223532%p로 줄었습니다. 재학습한 범위는 마지막 보정 단계뿐입니다. 기반 모델, 고정식과 규제 강도 선정에 과거 결과를 참고했습니다. 구성 간 칩이 겹치므로 새 칩에 대한 일반화는 검증되지 않았습니다.

## 포함률과 비용

두 배정을 합친 3,216개 종료 조건과 각 배정 묶음에서 모두 관측 포함률 95% 이상을 달성했습니다. 단측 Wilson 하한은 0.05를 3,216으로 나누어 조정했습니다. [별도 재학습 192개](../../results/shrink48/refit_stops.csv)의 통합 최저 포함률은 97.33%, 조정 하한 최솟값은 96.51%였습니다. 기록된 패널에서 무작위 배정을 반복할 때의 불확실성을 나타냅니다.

| 패널 | 종료 대수 | 조건 수 | 최저 포함률 | 조정 하한 최솟값 | 평균 폭 |
|---|---:|---:|---:|---:|---:|
| XMC | 24 | 888 | 96.05% | 95.91% | 0.30292 |
| XMC | 36 | 888 | 95.84% | 95.64% | 0.30803 |
| XMC | 48 | 888 | 95.78% | 95.27% | 0.30996 |
| AuthentiMem | 24 | 184 | 97.35% | 96.34% | 1.24500 |
| AuthentiMem | 36 | 184 | 97.33% | 96.32% | 1.19750 |
| AuthentiMem | 48 | 184 | 97.63% | 97.28% | 1.10000 |

외부 평균 폭은 1.18083%p로 직전과 같고 taper보다 5.28% 좁습니다. 평균 포함률이 99.15%라 과대 포함은 남았습니다. 일반 배정은 평균 45.10대와 기록 306.29회를 사용했습니다. 예약 칩을 포함한 최대치는 48대입니다. [XMC 비용표](../../results/shrink48/cost.csv) 288행은 select와 일치했습니다. fixed46 대비 XMC2015는 부팅 횟수 30.45%, XMC2016은 모형상 비용 28.45%를 절감했습니다.

## 재현 방법

저장소 최상위에서 Python 3.11 이상으로 실행하시면 됩니다. CLI는 표준 라이브러리를 사용합니다.

```sh
python3 src/shrink48.py --view aggregate --group focus9
python3 src/shrink48.py --view aggregate --group other33
python3 src/shrink48.py --view aggregate --cohort combined
python3 src/shrink48.py --view aggregate --cohort combined --group ordinary
python3 src/shrink48.py --view history --format csv
python3 src/shrink48.py --view repeat --group focus9 --reference taper
python3 src/shrink48.py --view fold_summary --sample pilot --change all
python3 src/shrink48.py --view fold_summary --change all
python3 src/shrink48.py --view fold_summary --group without_one --change middle20
python3 src/shrink48.py --view sensitivity --change all
python3 src/shrink48.py --view external_stops --method shrink
python3 src/shrink48.py --view refit_stops --method shrink_refit
python3 src/shrink48.py --view stops --method shrink
python3 src/shrink48.py --view budget
python3 src/shrink48.py --schedule --total 345 --target-rmse 0.3 --seed 123
python3 src/shrink48.py --input examples/center48.json --scope external --total 345 --target-rmse 0.5 --stop 24
```

전체 재현에는 [분석용 패키지](../../requirements.txt), C++17과 [AuthentiMem 원자료](https://sourceforge.net/projects/authentimem/files/data.mat/download)가 필요합니다. 외부 표집에는 느린 `--portable` 옵션도 있습니다. 라이브러리 버전에 따라 최적화 결과가 달라질 수 있습니다.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/shrink48_study.py --workers 3
python3.12 -B src/shrink48_pilot.py --data raw/authentimem/data.mat --workers 3
python3.12 -B src/shrink48_mixture.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/shrink48_report.py
python3.12 -B src/shrink48_repeat.py --data raw/authentimem/data.mat --workers 5
python3.12 -B -m unittest discover -s tests -p test_shrink48.py
```
