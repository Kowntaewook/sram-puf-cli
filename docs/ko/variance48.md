# XMC 분산 억제와 제조사 정보 없는 외부 구간 추정

[보고서 목록](README.md) · [English](../en/variance48.md) · [직전 실험](strata48.md) · [XMC 계획](validation/VARIANCE48_PLAN.md) · [외부 계획](validation/VARIANCE48_EXTERNAL.md) · [후속 계획](validation/VARIANCE48_MIXTURE.md) · [결과표](../../results/variance48/)

**XMC2015 구간 11의 열세 11개에서 두 오차와 분산이 모두 줄었습니다.** 최종 비교에서 XMC 2,664개와 외부 72개 종료 조건이 모두 관측 포함률 95%를 넘었습니다. 외부 후속 방식은 과거 점수 비율 두 개를 사용합니다. 낮은 점수의 칩이 줄면 편향이 커졌습니다. 모든 실험은 이미 관찰한 칩에 다시 무작위 배정한 결과입니다.

## 실제 종료 대수별 최저 포함률

| 모집단 | 조건 수 | 24대 | 36대 | 48대 | 최저 보정 하한 | 95% 이상 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| XMC | 2,664 | 97.29% | 97.03% | 97.02% | 96.64% | 2,664 |
| original | 24 | 99.28% | 99.57% | 99.44% | 98.90% | 24 |
| thin_low | 24 | 98.50% | 98.66% | 98.59% | 98.29% | 24 |
| thin_high | 24 | 98.98% | 99.60% | 99.61% | 98.54% | 24 |

종료 대수마다 [XMC](../../results/variance48/stops.csv)는 888개, [외부](../../results/variance48/mixture_summary.csv)는 구성별 8개 조건을 평가했습니다. 단측 윌슨 하한에는 방법별로 XMC의 기존 조건 묶음 안에서, 외부는 각 구성의 24개 안에서 본페로니 보정을 적용했습니다. 이 하한은 모의실험의 표본 불확실성을 보여 줍니다. 방법 선택이나 향후 생산분의 불확실성까지 반영하지는 않습니다.

## XMC2015 구간 11에서 분산이 커진 이유

기존 오차를 e, 추가 이동량을 u라고 하면 분산 변화는 Var(u) + 2 Cov(e,u)입니다. 여기에 편향 제곱의 변화를 더하면 평균제곱오차의 변화가 됩니다. [직전 비교](../../results/variance48/historical.csv)의 완전 학습 조건 중 구간 11의 20개에서만 공분산이 양수였습니다. 그중 11개는 이미 양수인 편향도 커졌습니다. 목표별·종료별 조건은 서로 중복됩니다.

- refined에서 strata로 바뀔 때 11개의 평균제곱오차는 평균 0.00019732%p² 증가했습니다. 이동량 자체의 분산이 0.00013411, 공분산의 두 배가 +0.00005693, 편향 제곱 증가분이 0.00000628이었습니다. 증가분의 96.82%가 분산에서 나왔습니다.
- [새 이동량](../../src/variance48_method.py)의 분산은 0.00006552%p²였고 기존 오차와의 공분산 두 배는 −0.00026412였습니다. 원래 오차를 상쇄해 분산이 0.00019860%p² 줄었습니다. strata 대비 평균 분산은 **7.91%**, 절대 편향은 **13.89%**, RMSE는 **4.43%** 감소했습니다.

[계수 추정](../../src/variance48_fit.py)에는 기존 측정값에서 구한 표준화 항 93개와 조건별 과거 예비 배정 2,800개를 사용했습니다. 희소 조건에서는 배정을 재사용했습니다. 문제의 11개에서 나타나는 과도한 분산 증가, 두 오차의 동시 증가, 학습·평가 평균 격차와 최대 격차에 벌점을 줬습니다. 이전 열세 4개씩은 완전 학습과 누락 10개의 평균에서 각각 벌점을 줬으므로 개별 누락 조건에서는 악화할 수 있습니다. 학습 후 추가 이동량은 기존 반폭의 20%로 제한합니다. 기존 대체식은 유지합니다. 실시간 추정에 부팅 구간 번호와 참평균은 들어가지 않습니다.

### 같은 배정에서 비교한 XMC 결과

[새 배정](https://github.com/Kowntaewook/sram-puf-cli/commit/614def55175a902ea5eedab5e47b423be13285be)에서 직전 strata와 새 variance를 비교했습니다. 각 조건에서 부호 오차 평균의 절댓값과 RMSE를 구하고 조건별로 같은 비중을 줘 평균했습니다. 단위는 %p이며 그룹 간 중복이 있습니다.

| 구분 | 조건 수 | 평균 절대 편향 | 평균 RMSE | 동시 개선 / 악화 | 분산 감소 |
| --- | ---: | ---: | ---: | ---: | ---: |
| loss11 | 11 | 0.010100 → 0.008697 | 0.050890 → 0.048637 | 11 / 0 | 11 |
| loss11 × 10 | 110 | 0.010347 → 0.008945 | 0.051196 → 0.048963 | 110 / 0 | 110 |
| XMC2015 02 | 4 | 0.052502 → 0.040553 | 0.070531 → 0.062183 | 4 / 0 | 0 |
| XMC2016 02 | 4 | 0.002881 → 0.002656 | 0.045989 → 0.045515 | 4 / 0 | 4 |
| prior109 | 109 | 0.017674 → 0.016314 | 0.052508 → 0.051374 | 65 / 4 | 72 |
| complete | 176 | 0.016565 → 0.015590 | 0.052517 → 0.051481 | 94 / 8 | 121 |
| deletion | 1,760 | 0.017426 → 0.016505 | 0.052870 → 0.051840 | 936 / 103 | 1,216 |
| supplement | 1,872 | 0.024872 → 0.023515 | 0.057964 → 0.056853 | 875 / 356 | 1,357 |
| block_01 | 8 | 0.032706 → 0.032711 | 0.066589 → 0.066582 | 2 / 0 | 6 |

문제의 11개 모두 이전 refined와 비교해도 두 오차가 줄었고 10개는 분산도 작아졌습니다. 기존 개선 109개 중 97개는 refined보다 여전히 두 오차가 작으며 둘 다 커진 조건은 없었습니다. 완전 학습 176개 중 [새 동시 악화 8개](../../results/variance48/diagnosis.csv)는 XMC2016 구간 08의 3개, XMC2015 구간 03과 XMC2016 구간 06의 각 2개, XMC2015 구간 08의 1개입니다. 절대 편향 차이와 평균제곱오차 차이의 대응 구간이 모두 같은 방향으로 0을 벗어난 경우는 동시 개선 94개 중 88개와 동시 악화 8개 중 2개였습니다. 문제의 11개는 모두 88개에 포함됩니다.

strata 대비 완전 학습 176개에서 평균 절대 편향은 5.89%, RMSE는 1.97% 줄었습니다. 구간 02 누락 조합은 XMC2015의 40개와 XMC2016의 26개에서 두 오차가 함께 줄었고 동시에 악화한 조합은 없었습니다. 학습 구간 10개를 하나씩 뺀 [최대 RMSE 격차](../../results/variance48/gaps.csv)는 XMC2015 학습에서 0.004850에서 0.004744%p로, XMC2016 학습에서 0.007618에서 0.007133%p로 감소했습니다. 각 격차는 남은 학습 조건과 반대 연도 핵심 64개 조건의 평균을 비교합니다. 기초식 두 개만 다시 학습했고 공통 보정 개발에는 두 연도를 모두 사용했습니다.

[측정량](../../results/variance48/budget.csv)과 완전 학습 평균 구간 폭 0.331014%p는 strata와 같습니다. fixed46 대비 XMC2015 전원 주기는 평균 3,236.10회에서 2,250.22회로 30.47% 줄었습니다. XMC2016 모형상 비용은 1,906,330원에서 1,362,978원으로 28.50% 줄었습니다. 평균 대수는 각각 32.40대와 33.18대였습니다. 패널마다 18만 회 비용을 점검했습니다.

## 외부 반도체 추정

[AuthentiMem](https://sourceforge.net/projects/authentimem/files/)의 같은 칩 345개에서 RTNV 2~10열과 11~19열을 사용했습니다. 남은 칩에서 9개 기록의 36개 쌍에 대한 불일치율을 평균한 값이 참값입니다. 비교 대상 중 기존 adaptive만 제조사 이름과 대수를 사용합니다. [새 추정식](../../src/variance48_external.py)에는 사전 지정한 칩의 쌍별 평균, 배정한 세 기록, 종료 전까지 실제로 읽은 추가 점수와 측정 계획을 사용합니다. 두 구간 모두 개발에 활용했습니다.

**첫 비교**에서 [고정한](https://github.com/Kowntaewook/sram-puf-cli/commit/3c5e8d078086f5d8e6e6ce3f4c6bd090232edeff) shape는 관측 산포와 왜도, 0.1% 미만 점수의 비율에 사전에 추정한 계수를 적용합니다. bands는 1% 미만, 1% 이상 3% 미만, 9% 이상인 칩의 과거 비율을 사용합니다. 두 구간의 칩 수는 각각 80개, 91개, 9개로 일치했습니다. 두 방식은 [종료 조건 24개](../../results/variance48/external_summary.csv)를 모두 통과했습니다. 하지만 낮은 점수의 칩 80개 중 40개를 무작위로 빼자 [일반 배정 8개 조합](../../results/variance48/stress.csv)이 모두 미달했습니다. 최저 포함률은 각각 45.23%, 33.73%였습니다. 이 실패 결과도 보존했습니다.

**탐색적 후속 실험**에서는 구성 변경 결과를 확인한 뒤 [partial을 고정했습니다](https://github.com/Kowntaewook/sram-puf-cli/commit/c6b5ecefbcfcfb82e5bb541b5f645b2444c0c4bb). M은 사전 지정 칩의 평균, D는 [직전 방식](strata48.md)에서 종료 시점을 유지하는 블록 재배열 보정량입니다. L과 H는 사전 지정 칩에서 관측한 3% 미만과 9% 이상인 칩의 비율입니다. 전체 평균 추정식은 다음과 같습니다.

`M + 0.15 D + 3.45 (L − 171/345) − 5.5 (H − 9/345)`

1% 미만 항을 별도로 두지 않고, 중점 이동량을 4분의 1로 줄였으며 bands의 반폭에 0.27%p를 더했습니다. 구성 변화 시 포함률을 확보하기 위해 폭을 일부 늘렸습니다. 측정 전에 방식을 정합니다. CLI의 `verification_pct`는 전체 평균 추정값이고 `conditional_center_pct`는 구간 중점입니다. `_stop`으로 끝나는 행은 같은 구간의 중점에 대해 오차를 계산합니다.

### 원래 패널의 후속 결과

[대응 비교](../../results/variance48/mixture.csv)의 ordinary는 실제 종료 빈도를 반영한 구간·목표 8개 조합에 같은 비중을 줬고 stops는 종료 대수까지 구분한 24개 조건에 같은 비중을 줬습니다. 오차와 폭의 단위는 %p입니다.

| 구분 | 방법 | 절대 편향 | RMSE | 폭 | 최저 포함률 |
| --- | --- | ---: | ---: | ---: | ---: |
| ordinary | blocks | 0.001738 | 0.425305 | 2.168357 | 97.70% |
| ordinary | adaptive | 0.000608 | 0.343155 | 1.615014 | 97.12% |
| ordinary | bands | 0.000328 | 0.184570 | 0.983815 | 99.06% |
| ordinary | partial | 0.000365 | 0.241987 | 1.523815 | 99.73% |
| stops | blocks | 0.276937 | 0.633806 | 3.055249 | 97.67% |
| stops | adaptive | 0.221823 | 0.501350 | 2.216782 | 96.48% |
| stops | bands | 0.151180 | 0.252657 | 1.035448 | 98.64% |
| stops | partial | 0.040995 | 0.245916 | 1.575448 | 99.28% |
| stops | adaptive_stop | 0.054454 | 0.437239 | 2.216782 | 96.48% |
| stops | partial_stop | 0.038083 | 0.245975 | 1.575448 | 99.28% |

adaptive 대비 종료 조건별 평균 절대 편향은 **81.52%**, RMSE는 **50.95%**, 폭은 **28.93%** 줄었습니다. 원래 패널의 24개 조건 모두 RMSE와 폭이 줄었습니다. 절대 편향은 23개에서 줄었으며 11~19열, 0.2%p, 48대에서 0.000034에서 0.000054%p로 증가했습니다. 제조사 정보 없는 기존 blocks와 비교하면 모든 조건에서 세 지표가 함께 줄었습니다. 일반 배정의 평균 폭은 adaptive보다 5.65% 좁았습니다. 일반 배정의 미세한 편향 차이는 모의실험 표본 변동의 영향을 받습니다. 평균 45.25대, 기록 306.76개로 측정량은 동일했습니다. 과거 비율 확보 비용은 제외했고 XMC 단가도 적용하지 않았습니다.

### 칩 구성이 달라질 때

모집단에서 3% 미만과 9% 이상인 실제 비율을 l과 h라고 할 때 일반 무작위 배정의 보정 편향 기댓값은 `3.45 (l − 171/345) − 5.5 (h − 9/345)`입니다. 블록 재배열 보정은 허용된 순열에서 평균이 0입니다. 이 기댓값은 종료 대수를 고정하기 전에 적용됩니다.

- thin_low에서 305개 중 131개가 3% 미만, 9개가 9% 이상이었습니다. 예상 편향은 −0.24701%p이고 관측 평균 부호 편향은 −0.24684%p였습니다. 종료 조건별로 adaptive보다 평균 절대 편향은 0.14534에서 0.29085%p로 늘었고 RMSE는 0.41796에서 0.36970%p로 줄었습니다. 일반 배정의 RMSE는 0.33692에서 0.33827%p로 소폭 증가했습니다.
- thin_high에서 높은 점수 9개 중 4개를 제외했습니다. 비율은 171/341과 5/341입니다. 예상 편향은 +0.08289%p, 관측 편향은 +0.08154%p였습니다. 종료 조건별 평균에서는 두 오차가 모두 adaptive보다 작았습니다. 일반 배정의 편향은 여전히 남습니다.

세 구성에서 partial의 관측 포함률은 최소 98.50%로 일부는 100%에 가깝습니다. 구간이 보수적이며 과거 점수 비율에 여전히 의존합니다. 새로운 칩이나 더 큰 구성 변화에서의 포함률은 확인하지 못했습니다.

### 표집과 재현 방법

종료 빈도와 비용, 전체 추정에는 일반 배정만 사용합니다. 0.2·0.3%p의 24·36대 종료와 0.4%p의 24대 종료에는 [조건부 표집](../../src/strata48_rare.py)을 사용합니다. 첫 실험은 구간과 난수열별로 일반 배정 10만 건, 희소 조건별 채택 6천 건을 사용했습니다. 후속 실험은 구성마다 새 난수열 두 개를 사용해 각 5만 건과 3천 건씩을 평가했습니다. 0.5·0.4·0.3·0.2%p에 각각 24·24·30·36대를 사전 지정합니다. 종료 대수 k가 지정 대수 n보다 작을 수 있습니다. 실제로는 max(n,k)대와 9n + 3 max(0,k−n)개 기록을 사용하며 최대 48대입니다.

[CLI](../../src/variance48.py)는 Python 3.11 이상과 표준 라이브러리로 오프라인에서 실행됩니다. 실시간 계산은 모집단이 96대보다 커야 합니다. 예시는 입력 형식을 보여 주는 용도입니다. 외부 입력에서는 제조사 정보를 빼고 XMC는 학습 연도를 지정해 주세요.

```sh
python3 src/variance48.py --group loss11
python3 src/variance48.py --view historical --family complete --group loss11
python3 src/variance48.py --view diagnosis --group loss11
python3 src/variance48.py --group total
python3 src/variance48.py --group prior109
python3 src/variance48.py --family deletion --group loss11
python3 src/variance48.py --view stops
python3 src/variance48.py --view gaps
python3 src/variance48.py --view budget
python3 src/variance48.py --view external_summary --group stops
python3 src/variance48.py --view stress --change thin_low
python3 src/variance48.py --view mixture_summary --change original --group stops
python3 src/variance48.py --view mixture_summary --change original --group ordinary
python3 src/variance48.py --view mixture_summary --method partial --group 24
python3 src/variance48.py --view mixture --change thin_low --stop 36 --method partial
python3 src/variance48.py --schedule --total 143 --target-rmse 0.5 --seed 42
python3 src/variance48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope xmc --source XMC2015
python3 src/variance48.py --input examples/center48.json --total 143 --target-rmse 0.5 --stop 24 --scope external --estimator partial
```

저장소 최상위에서 실행해 주세요. 전체 재현에는 [실험 의존성](../../requirements.txt), C++17 컴파일러 및 `raw/authentimem/`에 보관한 원본 [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download)가 필요합니다. 로더에서 SHA-256을 점검합니다.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/variance48_fit.py
python3.12 -B src/variance48_study.py --workers 4
python3.12 -B src/variance48_replay.py --data raw/authentimem/data.mat --workers 4
python3.12 -B src/variance48_mixture.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/variance48_report.py
python3.12 -B -m unittest discover -s tests -p test_variance48.py
```
