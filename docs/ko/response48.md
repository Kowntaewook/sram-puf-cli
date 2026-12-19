# 희소 종료와 칩 구성 변화에 따른 편향 보정

[보고서](README.md) · [English](../en/response48.md) · [직전 비교](shift48.md) · [XMC 계획](validation/RESPONSE48_PLAN.md) · [외부 계획](validation/RESPONSE48_EXTERNAL.md) · [후속 계획](validation/RESPONSE48_STABLE.md) · [결과표](../../results/response48/)

**직전 방식과 비교하면 XMC 2개와 외부 19개 모두에서 두 오차가 줄었습니다.** XMC 완전 학습 176개에서 평균 절대 편향은 4.56%, 평균 RMSE는 0.70% 줄었습니다. 외부 기존 구성의 종료 조건 192개에서는 각각 4.46%, 0.86% 줄었습니다. 두 오차가 함께 늘어난 조건은 XMC 3개, 외부 25개입니다. 48대 한도와 측정 비용, 구간 폭을 유지한 상태에서 종료별 합산 조건 2,976개 모두 관측 포함률이 95%를 넘었습니다.

남은 칩 각각에 대해 9회 기록의 36쌍에서 불일치율을 구하고 전체 칩 평균을 추정합니다. 절대 편향은 조건별 평균 오차의 절댓값입니다. RMSE도 각 조건에서 먼저 구한 뒤 평균합니다. 단위는 %p입니다. 두 지표가 모두 같은 방향으로 움직일 때만 동시 개선·악화로 셉니다. 일부 집단은 겹칩니다. 각 실험 안에서 같은 배정으로 방법을 비교하고, 실험 간에는 기존 칩을 새로 배정했습니다.

## XMC 두 조건에서 오차가 함께 커진 이유

[과거 열세 두 건](../../results/response48/historical.csv)은 모두 08 구간, 목표 0.5%p, 48대 종료였습니다. 일반 배정에서 여기에 도달한 비율은 각각 0.143%, 1.325%였습니다. 두 연도에서 각각 별도 조건부 배정 18만 회로 검증했습니다. 기존 오차 e에 보정량 u를 더할 때 평균제곱오차 변화는 Var(u) + 2 Cov(e,u) + 편향 제곱의 변화입니다. 표는 variance → shift 비교이며 뒤 네 열의 단위는 10⁻⁶ %p²입니다.

| 연도 | 부호 편향 | Var(u) | 2 Cov(e,u) | 분산 변화 | 편향 제곱 변화 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2015 | −0.001705 → −0.004694 | 59.42 | −69.99 | −10.57 | +19.13 |
| 2016 | +0.000186 → −0.003214 | 72.54 | −71.71 | +0.83 | +10.29 |

직전 보정이 두 평균을 약 0.003%p씩 낮췄습니다. 2015년은 분산 감소보다 편향 제곱 증가가 컸고, 2016년은 편향이 0을 지나 음수가 됐으며 분산은 거의 그대로였습니다. 두 연도 모두 학습 구간 10개를 하나씩 뺀 비교에서 7번씩 재현됐습니다. 과거 배정에서 직전 보정량의 44%만 적용하면 두 연도 08 구간은 개선됐지만 같은 목표와 종료 대수의 04 구간은 두 오차가 모두 커졌습니다.

[평가 전 고정한 XMC 방식](https://github.com/Kowntaewook/sram-puf-cli/commit/cbe059579bd460cdcb49ae7f8aadd1c2ce87b023)은 직전 추가 보정량을 반폭으로 나눈 비율을 사용합니다. 기존 93개 항에 이 비율, 절댓값, 제곱, 상호작용 16개를 추가했습니다. 112개 중 반올림 후 111개를 사용합니다. [예비 학습](../../src/response48_fit.py)은 조건당 2,800개 배정을 사용하고 희소 표본 일부를 재사용합니다. 새 보정 한도는 반폭의 15%이며 대체식은 유지했습니다. 두 연도가 개발에 쓰였고 구간 누락 검증에서는 기초식 두 개만 다시 학습했습니다.

### XMC의 shift → response 비교

[집계표](../../results/response48/summary.csv)는 이전 실험에서 정한 집단을 추적합니다. complete는 일반·조기·대수별 종료를 포함한 완전 학습, deletion은 학습 구간을 하나씩 뺀 결과입니다. holdout은 첫 구간, supplement는 추가 구간입니다.

| 집단 | 조건 수 | 절대 편향 | RMSE | 동시 개선 / 악화 |
| --- | ---: | ---: | ---: | ---: |
| loss2 | 2 | 0.004104 → 0.000780 | 0.056548 → 0.055974 | 2 / 0 |
| loss2 × 10 | 20 | 0.005728 → 0.004027 | 0.057114 → 0.056573 | 15 / 2 |
| loss8 | 8 | 0.011663 → 0.010243 | 0.050842 → 0.050476 | 3 / 0 |
| loss11 | 11 | 0.007475 → 0.006404 | 0.048459 → 0.048340 | 11 / 0 |
| loss2015 | 4 | 0.039645 → 0.036011 | 0.061885 → 0.060308 | 4 / 0 |
| loss2016 | 4 | 0.002495 → 0.002406 | 0.044991 → 0.044762 | 3 / 0 |
| prior104 | 104 | 0.015405 → 0.014431 | 0.050745 → 0.050205 | 67 / 0 |
| complete | 176 | 0.015287 → 0.014590 | 0.051068 → 0.050708 | 95 / 3 |
| deletion | 1760 | 0.016125 → 0.015433 | 0.051420 → 0.051054 | 985 / 81 |
| holdout | 8 | 0.032703 → 0.032706 | 0.066550 → 0.066548 | 0 / 0 |
| supplement | 1872 | 0.023280 → 0.021904 | 0.056422 → 0.056060 | 1003 / 316 |

두 난수열 모두 기존 2개의 두 오차가 줄었습니다. [다중 비교를 보정한 구간](../../results/response48/diagnosis.csv)에서도 2015년은 두 개선이 확인됩니다. 2016년은 RMSE 감소가 0.000022%p로 작고 MSE 차이 구간이 0을 포함합니다. 완전 학습의 동시 개선 95개 중 92개에서 두 차이의 구간이 모두 0을 벗어났습니다. variance와 비교하면 기존 104개 중 103개는 두 오차 개선을 유지했고 1개는 지표별 방향이 갈렸습니다.

새 동시 악화 3개의 절대 편향 증가량은 모두 0.000020%p 미만이며 편향 차이의 보정 구간은 모두 0을 포함합니다. RMSE 증가는 2015/04·0.2·36대에서 0.000278%p, 2015/11·0.4·48대에서 0.000143%p, 2016/07·0.2·일반 배정에서 0.000146%p입니다. 첫째와 셋째는 두 난수열에서 모두 악화했습니다. 누락 시 [최대 RMSE 격차](../../results/response48/gaps.csv)는 2015년 학습에서 0.004593 → 0.004446%p, 2016년 학습에서 0.006903 → 0.006022%p로 줄었습니다.

## 외부 19개 조건이 악화한 이유

[이전 비교](../../results/response48/external_history.csv)는 AuthentiMem 2–10회와 11–19회 기록에서 partial → tilt_free의 변화입니다. 19개 전부 조기 종료였고 17개는 평균적으로 과대 추정했습니다. 평균 절대 편향은 0.045686 → 0.100242%p, RMSE는 0.209501 → 0.249533%p로 늘었습니다. 평균제곱오차 증가의 60.0%는 편향 제곱 증가에서 나왔습니다. 목표 0.3%p에서는 분산이 소폭 줄었고, 목표 0.2%p에서는 특히 36대에서 분산도 크게 늘었습니다.

| 목표 | 종료 대수 | 조건 수 | 편향 제곱 변화 | 분산 변화 |
| ---: | ---: | ---: | ---: | ---: |
| 0.2 | 24 | 3 | +0.003730 | +0.008160 |
| 0.2 | 36 | 7 | +0.017554 | +0.015634 |
| 0.3 | 24 | 5 | +0.007759 | −0.000665 |
| 0.3 | 36 | 4 | +0.005638 | −0.000105 |

### 절대 편향 11.31% 증가의 의미

upper20은 345대에서 점수 6% 이상 9% 미만인 칩 20대를 뺀 구성입니다. tilt_free의 부호 편향은 24개 모두 양수였습니다. 다른 입력을 고정하면 해당 구간 관측 비율의 [기존 계수](../../src/shift48_external.py)가 48대의 0.965에서 목표 0.2%p·24대의 0.109로 줄어듭니다. 희소 조기 종료에서 상단 칩 감소를 직접 반영하는 정도가 약해졌습니다. 연관된 다른 특성도 함께 바뀌므로 이 계수 하나로 전체 변화를 설명하기는 어렵습니다.

종료 대수별로 같은 가중치를 주면 절대 편향은 **0.096750 → 0.107696%p(+11.31%)**였습니다. 24대와 36대의 증가분 0.03377·0.01842%p가 48대의 감소분 0.01935%p보다 컸습니다. 실제 종료 빈도를 반영한 일반 배정에서는 **0.104849 → 0.105477%p(+0.60%)**였습니다. 일반 배정 오차는 조건부 추출을 섞지 않고 별도로 계산했습니다.

## 외부에서 두 방식 비교

[첫 방식 response](https://github.com/Kowntaewook/sram-puf-cli/commit/32a6408ddcfca64508fb59b0b63d86e4acd4d16a)는 관측 평균과 산포, 점수대별 비율, 종료 대수와 목표의 상호작용 등 126개 항으로 전체 평균을 직접 추정합니다. 조기 종료 대수보다 이미 비용을 지불한 예약 대수가 많으면 그 기록도 씁니다. 추가 측정, 제조사, 칩 ID, 과거 비율 입력이 필요 없습니다. 전체 칩 수는 구간 반폭에 사용합니다. 표본 범위를 벗어날 수 있으며 결과를 0–100%로 제한합니다. 계수에는 기존 데이터의 정보가 남습니다.

[첫 비교](../../results/response48/aggregate.csv)에서 두 난수열 모두 기존 19개의 두 지표가 tilt_free보다 낮았습니다. 19개 평균 절대 편향은 43.33%, RMSE는 15.72% 줄었습니다. partial보다 두 오차가 모두 큰 조건은 8개 남았습니다. 192개 전체에서는 5.71%, 1.58% 줄었고 동시 개선 79개와 동시 악화 40개였습니다. 악화 40개 중 35개는 기존 개선 111개에 속했습니다. thin_low에서는 두 평균이 모두 커졌습니다. upper20에서는 절대 편향 0.108458 → 0.093507%p, RMSE 0.212653 → 0.210268%p였습니다. 첫 학습 제외 3개 구성은 종료별 균등 평균에서 두 지표가 좋아졌지만 일반 배정 RMSE는 0.43% 늘었습니다.

[후속 방식 stable](https://github.com/Kowntaewook/sram-puf-cli/commit/782a92deb2e12b92a314250bf79d06d60e4ff449)은 tilt_free에 같은 126개 항으로 학습한 잔차 보정을 더합니다. [학습 목적함수](../../src/response48_pilot.py)는 기존 19개, 이전 개선 111개, 구성별·종료별 평균, 일반 배정 RMSE의 악화에 벌점을 줍니다. 조건마다 개선을 보장하지는 않습니다. 두 방식 모두 기존 8개 구성과 두 기록 구간을 개발에 썼습니다. 구성과 구간마다 일반 배정 16,000회와 희소 조건별 1,600회를 사용하고 여러 벌점 가중치를 탐색했습니다.

평가에서는 난수열·구간·구성마다 일반 배정 50,000회와 희소 조건 5개 각각 독립 조건부 배정 3,000회를 사용했습니다. 두 난수열은 시행 수 기준으로 합쳤습니다. 다음 세 집단을 구분했습니다.

- **known**은 원래 345대와 1% 미만 80대 중 40대를 뺀 thin_low 등 기존 8개 구성입니다.
- **held**는 저점 15대와 상단 5대, 저점 5대와 상단 15대, 중간 10대와 상단 10대를 뺀 세 구성입니다. 첫 학습에서 제외했으며 stable 설계 전 결과를 확인했습니다.
- **new**는 저점 10대와 중간 10대, 중간 15대와 상단 5대를 뺀 두 구성으로 stable 고정 후 처음 평가했습니다. 저점은 1% 미만, 중간은 1% 이상 3% 미만, 상단은 6% 이상 9% 미만입니다. held와 new는 첫 기록 구간에서 골라 두 구간에서 같은 칩을 빼고 325대를 남겼습니다.

### 후속 실험의 tilt_free → stable 비교

| 집단 | 조건 수 | 절대 편향 | RMSE | 동시 개선 / 악화 |
| --- | ---: | ---: | ---: | ---: |
| known / loss19 | 19 | 0.100076 → 0.083646 | 0.250075 → 0.236408 | 19 / 0 |
| known / prior111 | 111 | 0.082291 → 0.081666 | 0.231420 → 0.230308 | 38 / 21 |
| known / ordinary | 64 | 0.066371 → 0.065323 | 0.206242 → 0.205033 | 23 / 5 |
| known / stops | 192 | 0.078529 → 0.075026 | 0.228531 → 0.226567 | 75 / 25 |
| known / 24 | 64 | 0.083878 → 0.079424 | 0.251133 → 0.248734 | 25 / 8 |
| known / 36 | 64 | 0.088471 → 0.083425 | 0.234254 → 0.233054 | 26 / 11 |
| known / 48 | 64 | 0.063239 → 0.062227 | 0.200208 → 0.197911 | 24 / 6 |
| held / ordinary | 24 | 0.037239 → 0.035138 | 0.188724 → 0.189320 | 10 / 1 |
| held / stops | 72 | 0.045718 → 0.041679 | 0.212088 → 0.212169 | 26 / 10 |
| new / ordinary | 16 | 0.078583 → 0.081869 | 0.198384 → 0.195007 | 2 / 1 |
| new / stops | 48 | 0.071887 → 0.067502 | 0.225700 → 0.221101 | 16 / 5 |

두 난수열 모두에서 19개 전부 두 지표가 개선됐습니다. 이 집단의 평균 절대 편향은 16.42%, 평균 RMSE는 5.47% 줄었습니다. [partial과 비교](../../results/response48/stable_aggregate.csv)하면 stable은 19개 중 15개, 전체 192개 중 17개가 여전히 두 지표 모두 열세입니다. 기존 개선 111개 중 109개는 두 오차 개선을 유지했고 이 집단에서 partial 대비 동시 악화는 없었습니다. 아래는 모두 같은 후속 배정에서 비교한 값입니다.

| 방식 | 192개 절대 편향 | 192개 RMSE | tilt_free 대비 동시 악화 | 19개 중 partial 대비 동시 악화 |
| --- | ---: | ---: | ---: | ---: |
| tilt_free | 0.078529 | 0.228531 | — | 19 |
| constant | 0.077108 | 0.229196 | 30 | 7 |
| early_only | 0.077461 | 0.223014 | 16 | 7 |
| response | 0.073827 | 0.225080 | 39 | 7 |
| stable | 0.075026 | 0.226567 | 25 | 15 |

constant는 목표 0.2·0.3%p의 24·36대에서 0.05%p를 빼고, early_only는 이때만 response를 씁니다. 나머지는 tilt_free입니다. early_only는 thin_low의 종료별 평균 절대 편향과 RMSE를 0.185523%p와 0.304999%p까지 높였습니다. 이 다섯 방식 중 192개 평균 절대 편향은 response, 평균 RMSE는 early_only가 가장 작았습니다. 기존 개선을 유지하려는 목적에는 prior111과 thin_low에서도 두 평균을 낮춘 stable을 권합니다. 방식은 측정 전에 고릅니다.

- [upper20](../../results/response48/stable_summary.csv)의 종료별 평균은 절대 편향 **0.107886 → 0.093584%p(13.26% 감소)**, RMSE **0.212602 → 0.211117%p(0.70% 감소)**였습니다. 24·36·48대 각각에서 두 평균이 줄었습니다. partial은 0.097302%p와 0.260211%p였습니다. 일반 배정에서는 tilt_free보다 절대 편향이 9.53% 줄고 RMSE는 0.14% 늘었습니다.
- thin_low는 0.172141 → 0.170674%p와 0.295185 → 0.293539%p였습니다. 36대만 보면 둘 다 늘었습니다. 기존 8개 구성 중 6개에서 두 평균이 모두 줄었고 low20은 절대 편향, thin_high는 RMSE가 소폭 늘었습니다.
- held에서 평균 RMSE는 0.038% 늘었습니다. new는 두 구성 모두 종료별 균등 평균에서 두 지표가 좋아졌습니다. 합치면 절대 편향 6.10%, RMSE 2.04% 감소입니다. 일반 배정의 절대 편향은 4.18%, 48대 절대 편향은 5.53% 늘었습니다. 외부의 [조건별 차이](../../results/response48/stable_diagnosis.csv)는 관측값이며 개별 차이의 유의성은 검정하지 않았습니다.

## 포함률과 측정 비용

무효 구간은 실패로 처리했습니다. 각 종료 대수마다 [XMC](../../results/response48/stops.csv) 888개와 [외부](../../results/response48/stable.csv) 104개 합산 조건 중 가장 낮은 관측 포함률입니다. 외부 첫 실험도 264개 전부 통과했고 최저 포함률은 99.20%였습니다.

| 추정식 | 24대 | 36대 | 48대 | 최저 보정 윌슨 하한 |
| --- | ---: | ---: | ---: | ---: |
| XMC response | 97.64% | 97.49% | 97.44% | 97.04% |
| AuthentiMem stable | 99.36% | 99.18% | 99.39% | 99.06% |

단측 윌슨 하한은 기존 XMC 평가 묶음별, 외부는 구성별 24개 종료 조건에 대해 보정했습니다. 구간 폭은 그대로 유지했습니다. XMC 완전 학습 평균 0.331009%p, 기존 외부 종료 조건 평균 1.572993%p입니다. 여전히 과대 포함이 있습니다. 기존 칩 재배정 결과이므로 신규 칩이나 다른 제조사에서 같은 포함률을 보장할 수 없습니다.

측정을 추가하지 않았고 같은 배정에서 측정 비용과 종료 일정이 모두 일치했습니다. 최대 48대입니다. [XMC 패널별 일반 비용 배정 18만 회](../../results/response48/budget.csv)에서 평균 32.39대와 33.21대를 사용했습니다. fixed46 대비 2015년 전원 주기는 3,235.96 → 2,249.72회(30.48% 절감), 2016년 비용 모형은 1,906,433 → 1,364,220원(28.44% 절감)이었습니다. 외부 기존 구성은 평균 44.91대와 305.73회 판독을 사용했습니다. 예약 대수는 종료 대수보다 클 수 있습니다.

## CLI 실행

저장한 결과 조회와 단건 계산은 표준 라이브러리로 실행합니다. 적용 대상과 외부 추정식은 측정 전 선택해 주세요. 예시 JSON은 입력 형식을 보여 줍니다.

```sh
python3 src/response48.py --group loss2
python3 src/response48.py --view historical --family complete --group loss2
python3 src/response48.py --view diagnosis --group loss2
python3 src/response48.py --family deletion --group loss2
python3 src/response48.py --view gaps
python3 src/response48.py --view budget
python3 src/response48.py --view stops --method response
python3 src/response48.py --view external_history --group loss19
python3 src/response48.py --view external_history --change upper20
python3 src/response48.py --view aggregate --group loss19
python3 src/response48.py --view external_summary --change upper20 --group stops
python3 src/response48.py --view stable_aggregate --group loss19
python3 src/response48.py --view stable_aggregate --method stable
python3 src/response48.py --view stable_aggregate --group stops --cohort new
python3 src/response48.py --view stable_summary --group stops --change upper20
python3 src/response48.py --view stable_diagnosis --group loss19
python3 src/response48.py --view stable --method stable --change thin_low --stop 36 --target-rmse 0.2
python3 src/response48.py --schedule --total 143 --target-rmse 0.5 --seed 123
python3 src/response48.py --input examples/center48.json --scope xmc --source XMC2016 --total 143 --target-rmse 0.5 --stop 24
python3 src/response48.py --input examples/center48.json --scope external --estimator stable --total 143 --target-rmse 0.5 --stop 24
```

전체 재현에는 [의존 패키지](../../requirements.txt), C++17 컴파일러와 `raw/authentimem/`에 둔 원본 [data.mat](https://sourceforge.net/projects/authentimem/files/data.mat/download)가 필요합니다. 읽을 때 체크섬을 확인합니다.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B src/response48_fit.py
python3.12 -B src/response48_study.py --workers 4
python3.12 -B src/response48_pilot.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/response48_mixture.py --data raw/authentimem/data.mat --workers 5
python3.12 -B src/response48_pilot.py --data raw/authentimem/data.mat --workers 3 --stable
python3.12 -B src/response48_mixture.py --data raw/authentimem/data.mat --workers 6 --stable
python3.12 -B src/response48_report.py
python3.12 -B -m unittest discover -s tests -p test_response48.py
```
