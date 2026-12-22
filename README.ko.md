# SRAM PUF 측정 설계와 비용 최적화 · CLI

[English](README.md) · [실험 보고서](docs/ko/README.md) · [검증 계획](docs/ko/validation/README.md) · [수식과 재현 명세](METHODS.ko.md) · [XMC 연도 변화와 UNO 기록 위치 검증](docs/ko/transfer48.md) · [연속 부팅과 온도 표기 없는 UNO 검증](docs/ko/balance48.md) · [연속 부팅의 편향 보정](docs/ko/center48.md) · [종료 대수별 보정](docs/ko/tail48.md) · [편향과 RMSE](docs/ko/moment48.md) · [홀드아웃 검증](docs/ko/stable48.md) · [구간 폭 축소](docs/ko/narrow48.md) · [새 부팅 구간](docs/ko/bridge48.md) · [연도별 편향과 구간 폭](docs/ko/scale48.md) · [조건별 구간 폭](docs/ko/local48.md) · [오차 예측](docs/ko/trim48.md) · [편향 가중치](docs/ko/guard48.md) · [연도 간 전이](docs/ko/fold48.md) · [조건별 오차 제어](docs/ko/paired48.md) · [학습 구간 누락 검증](docs/ko/resilient48.md) · [추정식 자동 선택](docs/ko/switch48.md) · [추정식 선택 정확도](docs/ko/rank48.md) · [잔차 보정과 독립 검증](docs/ko/residual48.md) · [종료 대수별 포함률](docs/ko/strata48.md) · [분산 억제와 제조사 정보 없는 추정](docs/ko/variance48.md) · [칩 구성 변화 검증](docs/ko/shift48.md) · [희소 종료와 칩 구성 보정](docs/ko/response48.md) · [보정 강도와 두 오차](docs/ko/joint48.md) · [구간 폭 축소와 외부 추정 오차](docs/ko/taper48.md) · [조기 종료 후의 편향·분산과 비대칭 구간](docs/ko/margin48.md) · [조기 종료 후 마지막 보정의 자동 선택](docs/ko/select48.md) · [칩 구성 제외 검증과 보정 방향 조절](docs/ko/shrink48.md) · [중간 점수 칩을 뺀 구성에 대한 의존도](docs/ko/pool48.md) · [자연 종료와 48대 종료 편향](docs/ko/natural48.md) · [칩 구성을 제외한 보정식 재학습](docs/ko/robust48.md) · [보정량 제한과 구간 폭 검증](docs/ko/range48.md) · [M3 독립 검증](docs/ko/m3_48.md) · [결과표](results/m3_48/)

전원을 다시 켰을 때 같은 칩의 SRAM에서 얼마나 많은 비트가 바뀔까요? 이 CLI는 공개된 STM32와 XMC4500 기록을 이용해 **평균 비트 불일치율을 얼마나 적은 측정으로 정확하게 추정할 수 있는지** 비교합니다. TalTech 자료에서는 기존 보정 모델이 새 칩에서도 효과가 있는지 검증했습니다. 연구 분야는 임베디드 하드웨어 보안의 SRAM PUF 신뢰성 평가입니다.

실제 활용 사례로 [NXP의 LPC55Sxx](https://www.nxp.com/docs/en/application-note/AN12324.pdf#page=3)는 SRAM 시작 패턴과 보조 정보를 이용해 장치 고유의 루트 키를 만듭니다. 여기서 분석하는 자료로는 암호 키의 안전성이나 복원 성공률을 판단할 수 없습니다. 이 도구는 전력 부채널 신호나 디지털 증거를 분석하지 않습니다.

저장소를 복제한 후에는 별도 측정 장비나 계정, 인터넷 연결 없이 Python 표준 라이브러리만으로 실행할 수 있습니다. Python 3.11 이상을 권장합니다.

## 최신 결과

[48대에서 하한·상한 미달률 격차와 구간 폭 줄이기](docs/ko/equal48.md) · [검증 계획](docs/ko/validation/EQUAL48_PLAN.md) · [희소 101개 추적](results/equal48/history.csv) · [팀 이슈 #3](https://github.com/Kowntaewook/sram-puf-cli/issues/3)

**실사용 48대에서 equal48은 전체 최대 격차를 1.4950에서 1.0000%p로, 평균 폭을 2.71% 줄였습니다.** 실행 16의 같은 배정에서 lower48보다 하한 미달은 4,881건, 상한 미달은 5,192건 줄고 과대 포함은 0.0425%p 늘었습니다. 종료 대수별 최저 포함률은 전체 96.1375%, 비어 있지 않은 희소 조건 96.4269%였고 비용, 점추정치, 경보는 같았습니다.

선택안 compact는 평균 폭을 3.29%, 과대 포함을 0.0181%p 줄였고 최대 격차는 0.9975%p였습니다. lower48보다 하한 미달은 7,274건 늘고 상한 미달은 2,986건 줄었습니다. 두 방식 모두 희소 평균 격차는 줄었지만 희소 최대 격차는 0.6536%p로 같았습니다. 같은 기기를 재배정해 검증한 결과입니다.

[48대 상한을 유지하면서 하한 미달과 평균 폭 줄이기](docs/ko/lower48.md) · [검증 계획](docs/ko/validation/LOWER48_PLAN.md) · [희소 97개 추적](results/lower48/history.csv) · [팀 이슈 #2](https://github.com/Kowntaewook/sram-puf-cli/issues/2)

**새 배정에서 lower48은 실사용 48대 하한 미달을 16.89%, 평균 구간 폭을 1.55% 줄였습니다.** risk48의 상한과 점추정치, 비용, 경보를 그대로 유지했습니다. 희소 평균 폭은 2.52% 줄었습니다. 종료 대수별 최저 포함률은 전체 96.21%, 비어 있지 않은 희소 조건 96.43%였습니다.

기존 희소 악화 97개 중 41개는 격차가 줄고 35개는 커졌으며 21개는 같았습니다. 48대 평균 포함률이 0.0950%p 올라 과대 포함이 늘었고 전체 조건의 최대 격차도 1.3225에서 1.3550%p로 커졌습니다. 같은 기기를 재배정한 검증이며 신규 기종 검증은 남아 있습니다.

[희소 표본 위험도에 따른 하한·상한 조절](docs/ko/risk48.md) · [검증 계획](docs/ko/validation/RISK48_PLAN.md) · [조건별 결과](results/risk48/conditions.csv) · [팀 이슈 #1](https://github.com/Kowntaewook/sram-puf-cli/issues/1)

**새 배정에서 risk48은 limit48보다 상한 미달을 4.47%, 희소 표본의 최대 격차를 7.44% 줄였습니다.** 실사용 48대에서 평균 구간 폭은 전체 3.36%, 희소 표본 1.94% 줄었습니다. 종료 대수별 최저 관측 포함률은 전체 96.1875%, 비어 있지 않은 희소 조건 96.4705%였습니다. 비용과 RMSE, 경보 판정은 그대로입니다.

상한 미달은 6,150건 줄고 하한 미달은 11,659건 늘었습니다. 희소 조건 296개 중 97개는 격차가 커졌습니다. 같은 기기를 다시 배정한 결과이며 새 기종에서의 성능은 확인되지 않았습니다.

[하한 미달과 양쪽 미달률의 최대 격차 개선](docs/ko/limit48.md) · [검증 계획](docs/ko/validation/LIMIT48_PLAN.md) · [조건별 비교](results/limit48/conditions.csv) · [손실 추적](results/limit48/losses.csv)

**limit48은 새 배정에서 하한 미달을 9.90%, 양쪽 미달률의 최대 격차를 63.30% 줄였습니다.** 실사용 48대 592개 조건에서 최대 격차는 3.5625에서 1.3075%p로 줄었습니다. 평균 폭은 전체 3.12%, 희소 표본 2.43% 줄었습니다. 종료 대수별 최저 관측 포함률은 전체 96.025%, 비어 있지 않은 희소 표본 96.473%였습니다. 비용과 RMSE, 경보는 within48과 같았습니다.

상한 미달은 27,014건 늘었고 희소 표본의 최대 격차는 0.7072에서 0.8487%p로 커졌습니다. 모든 기록 조합을 개발에 사용했습니다. 기존 기기를 재배정한 결과이며 새 기종에서의 일반화는 확인되지 않았습니다.

[측정 조건별 하한·상한 미달 균형 검증](docs/ko/within48.md) · [검증 계획](docs/ko/validation/WITHIN48_PLAN.md) · [기존 225조건](results/within48/history.csv) · [손실 추적](results/within48/losses.csv)

**within48은 48대 조건 592개 모두에서 구간 폭을 줄였습니다.** 직전 방식과 같은 새 배정에서 평균 폭은 전체 9.10%, 희소 표본 6.92% 줄었습니다. 이전에 양쪽 미달률 격차가 커진 희소 225개 조건의 평균 격차는 0.2881에서 0.1783%p로 줄었습니다. 119개 개선, 71개 악화, 35개 동일입니다.

전체·희소 종료 조건의 최저 관측 포함률은 각각 96.10%와 96.40%였습니다. RMSE, 비용, 경보는 같습니다. 상한 미달은 2,482건 줄고 하한 미달은 19,878건 늘었습니다. 기존 225개 밖의 희소 71개에서는 평균 격차가 커졌습니다. 같은 기기를 재배정한 결과입니다.

[48대 구간의 하한·상한 미달 균형 검증](docs/ko/sides48.md) · [검증 계획](docs/ko/validation/SIDES48_PLAN.md) · [양쪽 격차](results/sides48/balance.csv) · [손실 추적](results/sides48/losses.csv)

**sides48은 새 배정에서 48대 조건 592개 모두의 구간 폭을 줄였습니다.** 평균 폭은 6.04%, 희소 표본의 평균 폭은 12.45% 줄었습니다. 종료 대수별 최저 포함률은 전체 96.23%, 희소 96.14%였습니다. 측정 비용과 RMSE, 48대 경보 재현율 33.80%와 정밀도 65.42%는 같은 배정에서 기존 방식과 동일했습니다.

48대 희소 표본의 합산 포함률은 99.90%에서 99.68%로 낮아졌습니다. 하한·상한 미달률의 합산 격차는 0.0745에서 0.0078%p로 줄었지만 개별 희소 조건 296개 중 225개에서 격차가 커졌습니다. 같은 기기의 기록을 재배정한 검증입니다.

[48대 과대 포함과 상한 미달 개선](docs/ko/tailfit48.md) · [검증 계획](docs/ko/validation/TAILFIT48_PLAN.md) · [희소 표본](results/tailfit48/sparse.csv) · [손실 추적](results/tailfit48/losses.csv)

**tailfit48은 새 배정에서 48대 조건 592개 모두의 구간 폭을 줄였습니다.** 평균 폭은 0.40693에서 0.29891%p로 26.55% 줄었고 평균 포함률은 99.50%에서 99.21%로 낮아졌습니다. 전체 종료 조건과 희소 표본이 있는 종료 조건의 최저 포함률은 각각 96.14%와 96.38%였습니다. 측정 비용과 점추정 오차는 그대로이고, 48대 경보 재현율 33.84%와 정밀도 65.48%도 유지했습니다.

기존 상한 손실 54,175건 중 45,167건을 복구했습니다. 새 배정에서는 전체 상한 미달이 51.52% 줄었지만 하한에서 128,369건을 새로 놓쳤습니다. 평균 포함률은 여전히 95%보다 높습니다. 같은 기기의 기록을 다시 배정한 검증이며 새 기종에서의 성능은 확인하지 못했습니다.

[희소 표본 포함률과 하한 손실](docs/ko/recover48.md) · [검증 계획](docs/ko/validation/RECOVER48_PLAN.md) · [대수별 포함률](results/recover48/sparse.csv) · [경보 성능](results/recover48/detector.csv)

**recover48은 기존 하한 손실 62,726건 중 62,725건을 복구했습니다.** 같은 기기의 새 배정에서 48대 희소 포함률이 83.42%에서 99.90%로 개선됐습니다. 재현율은 23.93%에서 33.78%로, 정밀도는 57.27%에서 65.36%로 올랐습니다. 48대 조건 592개 모두에서 폭이 줄었고 평균 감소율은 20.86%입니다. 측정 일정과 48대 상한, 점추정 오차는 그대로입니다.

최저 관측 포함률은 전체 종료 조건에서 96.13%, 희소 사건이 있는 종료 조건에서 96.59%였습니다. 48대 평균 포함률은 99.50%까지 올라 과대 포함이 커졌습니다. 이번 방식은 과거 배정으로 학습한 모델을 사용합니다. 추가 기록 조합의 정밀도 개선 폭은 0.19%p에 그쳤고, 새 기기에서의 일반화는 아직 확인하지 못했습니다.

[48대 경보 재현율과 상한 미달 분석](docs/ko/recall48.md) · [검증 계획](docs/ko/validation/RECALL48_PLAN.md) · [손실 추적](results/recall48/losses.csv) · [경보 성능](results/recall48/detector.csv)

**recall48은 중앙값이 높을 때 상한을 추가로 줄이던 규칙을 없애 기존 상한 손실 37,894건을 모두 복구했습니다.** 같은 기기의 새 배정에서 48대 경보 재현율이 5.22%에서 23.97%로 올랐고 정밀도는 71.91%에서 57.20%로 낮아졌습니다. 48대 평균 폭은 3.03% 줄고 포함률은 98.0315%에서 97.9584%로 바뀌었습니다. 종료 1,789개와 실사용 1,640개 조건 모두에서 관측 포함률과 보정 하한이 95%를 넘었습니다. 비용과 RMSE는 유지했습니다.

48대 조건 592개 중 44개에서는 폭이 늘었고 하한 쪽 신규 손실이 62,726건 발생했습니다. 전체 상위 3대 중 1대 이하만 관측한 표본에서 포함률은 80.11%에서 83.25%로 개선됐지만 여전히 95% 미만입니다.

[경보 보류와 구간 축소를 따로 조절하기](docs/ko/duet48.md) · [검증 계획](docs/ko/validation/DUET48_PLAN.md) · [48대 비교](results/duet48/cohorts.csv) · [손실 추적](results/duet48/losses.csv)

**duet48은 같은 기기를 새로 배정한 실험에서 48대 592개 조건 모두의 평균 폭을 줄였습니다.** 48대 전체에서 4.25%, 이전에 넓어졌던 160개에서 10.41% 감소했습니다. 비용과 RMSE를 유지하면서 종료 1,789개와 실사용 1,640개 조건 모두에서 관측 포함률과 보정 하한이 95%를 넘었습니다. 과거 축소 손실 7,871건 중 7,842건을 회복했습니다. 새 배정에서는 48대에서 gate48 대비 8,320건을 구제하고 38,038건을 새로 놓쳤습니다. 평균 포함률은 98.1535%에서 98.0280%로 낮아졌고 최저 포함률은 96.1350%에서 96.3350%로 올랐습니다. 48대 경보 정밀도는 72.00%, 재현율은 5.18%였습니다.

[측정 대수별 경보 선택](docs/ko/gate48.md) · [검증 계획](docs/ko/validation/GATE48_PLAN.md) · [결과](results/gate48/summary.csv) · [폭 증가 조건](results/gate48/tradeoffs.csv)

**gate48은 비용과 RMSE를 유지하면서 평균 구간 폭을 0.83924에서 0.80243%p로 4.39% 줄였습니다.** 같은 기기를 새로 배정했을 때 종료 1,789개와 실사용 1,640개 조건의 관측 포함률과 보정 하한이 모두 95% 이상이었습니다. 혼합 실사용 1,632개 조건의 평균 포함률은 98.169%에서 98.111%로 낮아졌습니다. 24·30·36대에서 경보를 적용하고 48대에서 보류해 정밀도는 48.72%에서 63.57%로 올랐고 재현율은 51.51%에서 49.93%로 내려갔습니다. 48대 160개 조건에서는 폭이 늘었습니다. 전체 평균 폭은 기존 신호가 없던 표본에서 별도로 구간을 줄인 덕분에 감소했습니다.

[상위 점수 기기 누락 위험 분석](docs/ko/upper48.md) · [검증 계획](docs/ko/validation/UPPER48_PLAN.md) · [결과표](results/upper48/) · [경보 성능](results/upper48/detector.csv)

**upper48은 비용과 RMSE를 유지하면서 혼합 구성의 실사용 1,632개 조건에서 평균 폭을 9.77% 줄였습니다.** 새 배정의 종료 1,789개와 실사용 1,640개 조건에서 관측 포함률과 보정 하한이 모두 95% 이상이었습니다. 과거 24대 미달 두 사건이 회복됐고 이전에 폭이 늘었던 2,240행 모두 radius48 이하가 됐습니다. 경보 정밀도는 24대에서 85.86%, 48대에서 5.85%였습니다. 기존 기기에 다시 무작위 배정한 검증입니다.

### 이전 혼합 구성 비교

[혼합 구성과 저분산 환경 검증](docs/ko/blend48.md) · [검증 계획](docs/ko/validation/BLEND48_PLAN.md) · [결과표](results/blend48/) · [기존 미달 6건](results/blend48/misses.csv)

**blend48은 비용과 RMSE를 유지하면서 평균 구간 폭을 mix57에서 6.10%, mix66에서 34.06%, M3에서 1.00% 줄였습니다.** 기존 구간에 새로 무작위 배정한 실사용 대수별 결과입니다. 추가 구간을 포함해 새 배정의 종료 대수별 1,789개와 실사용 대수별 1,640개 조건이 관측 포함률과 보정 하한 모두 95% 이상이었습니다. 과거 배정의 하한 미달 6건은 해소했고 다른 24대 종료 두 사건에서 새로 하한이 미달했습니다. 같은 기기를 재사용한 검증입니다.

### 이전 비교

[같은 비용에서 구간 폭 줄이기](docs/ko/radius48.md) · [검증 계획](docs/ko/validation/RADIUS48_PLAN.md) · [결과표](results/radius48/) · [추가 정밀 검증](results/radius48/precision.csv)

**기존 51개 구성에서 radius48은 점추정과 측정 횟수를 유지하면서 평균 구간 폭을 20.39% 줄였습니다.** 첫 실행의 실제 사용 대수별 평균 포함률은 99.38%에서 98.88%로 내려갔습니다. 57개 혼합 구성에서도 폭은 19.56% 줄었지만 평균 포함률은 99.31%로 높았습니다. 48대 한도에서 가능한 모든 종료·실사용 대수 조건의 관측 포함률이 95% 이상이었습니다. 추가 기록 조합 50개에서 다중 비교를 보정한 하한은 6건이 미달했습니다. 같은 기기로 반복 수를 늘린 별도 정밀 검증에서는 1,150개 하한이 모두 통과했습니다.

### 이전 구간 추정 방식

[현재 측정값으로 정하는 신뢰구간](docs/ko/flex48.md) · [검증 계획](docs/ko/validation/FLEX48_PLAN.md) · [결과표](results/flex48/)

**이전 59.52% 조건의 포함률이 같은 표본에서 98.62%로 상승했습니다.** 새 CLI `flex48`은 345개 위치의 배정표 없이 현재 측정값으로 구간 폭을 계산합니다. 기존 51개 구성과 신규 항목 16개를 포함한 57개 혼합 구성 모두 두 실행에서 종료 대수별 288개와 실제 사용 대수별 264개 조건을 전부 통과했습니다. 기존 구성에서 실제 사용 대수별 평균 폭은 0.444%p에서 1.072%p로 늘었고 비용과 점추정은 grouped와 같았습니다. 새 두 출처는 각각 24대 미만이라 단독으로는 조기 종료를 검증할 수 없었습니다.

[고정 추정법의 외부 검증](docs/ko/external51.md) · [검증 계획](docs/ko/validation/EXTERNAL51_PLAN.md) · [결과표](results/external51/)

**block48과 quota48의 독립 재현 여부는 미확인입니다.** 신규 자료인 Nordic 12대와 ESP32 7대에는 기존 345개 위치에 필요한 부품·칩 정보가 없어 소규모 측정법을 따로 검증했습니다. 51개 항목을 섞어 표본 배정을 바꾼 보조 실험에서는 좁은 반폭을 적용했을 때 두 실행 모두 종료 대수별 288개 조건 중 55개만 통과했습니다. 평균 약 35개 항목과 276개 기록을 사용했고 최대 48개를 지켰습니다.

[부품 내 칩 번호에 따른 표본 추출과 순서 의존성](docs/ko/block48.md) · [검증 계획](docs/ko/validation/BLOCK48_PLAN.md) · [결과표](results/block48/)

**원래 칩 번호를 유지했을 때 block48은 평균 41.24대와 294.72회로 기존 측정량을 유지하면서 평균 RMSE를 0.127974에서 0.085540%p로 줄였습니다.** 구간 폭은 31.52% 감소했고 두 실행 모두 실제 대수별 264개 조건에서 95% 이상이었습니다. 관측 절대 편향은 줄었지만 두 방식 모두 설계상 편향은 0입니다. 원본 결정 대수별 평균 RMSE는 lean48보다 4.40% 낮았고 자연 종료 RMSE는 11.00% 높았습니다.

실행 중 과거 점수를 쓰지 않습니다. 같은 345대의 네 구간 산포로 배정표를 정했습니다. 부품 내 칩 번호를 섞었을 때 176개 실제 대수 조건 모두 95%에 미달했습니다. 실측 명령의 기본값은 quota48입니다. 부품과 칩 번호의 대응을 확인했을 때만 block48을 선택해 주세요.

### 이전 부품 목록 실험

[보드별 과거 기록 없이 평균 불일치율 추정하기](docs/ko/quota48.md) · [검증 계획](docs/ko/validation/QUOTA48_PLAN.md) · [결과표](results/quota48/)

**quota48은 실행할 때 보드별 과거 기록을 조회하지 않고 평균 41.24대, 294.72회를 사용했습니다.** 최대 48대였고 실제 측정 대수별 264개 조건 모두 포함률이 95% 이상이었습니다. 최저치는 97.22%였습니다. 원본의 결정 대수별 240개 조건에서 lean48 대비 구간 폭은 44.05%, 평균 절대 편향은 92.12% 줄었습니다. 평균 RMSE는 0.127974%p로 43.02% 늘었습니다. 직전 추가 조합에서 두 오차가 늘었던 9개는 모두 절대 편향이 줄고 RMSE가 늘었습니다.

첫 3대로 목표 대수를 정하는 일정으로 변경했습니다. 부품 목록이 필요하며 같은 패널 네 구간의 산포로 배정과 구간 폭을 미리 정했습니다. even은 이 표 없이도 동작합니다. 같은 345대를 재표집했으므로 새로운 제조 로트에서의 성능은 별도 검증이 필요합니다.

### 이전 과거 기록 절감 비교

[반복 측정에 필요한 과거 기록 줄이기](docs/ko/lean48.md) · [검증 계획](docs/ko/validation/LEAN48_PLAN.md) · [결과표](results/lean48/)

**과거 기록 3,105회 중 2,103회 또는 2,115회를 사용해 원본 240개 종료 조건에서 native48 대비 평균 절대 편향을 23.13%, 평균 RMSE를 10.81% 줄였습니다.** 최저 포함률은 99.80%였습니다. 구간 폭과 현재 측정량은 그대로 유지했습니다. 평균 46.18대와 309.54회, 최대 48대입니다. 기존 열세 46개를 새 배정에서 재검사한 결과 31개는 두 지표가 모두 줄었고 15개는 native48보다 편향이 컸습니다.

같은 345대의 과거와 현재를 보드별로 연결하는 회고적 검증입니다. 약 32% 절감은 추정에 사용하는 과거 기록 수 기준입니다. 새 기록 조합 2개의 종료 조건 24개 중 9개에서는 두 오차가 모두 늘었습니다. 과대 포함도 남았습니다.

### 이전 원본 분포 비교

[분산을 조정하지 않은 원본 기록의 추정](docs/ko/native48.md) · [검증 계획](docs/ko/validation/NATIVE48_PLAN.md) · [결과표](results/native48/)

**AuthentiMem 원본 20개 구간에서 자연 종료의 평균 절대 편향은 0.23144에서 0.01266%p로, 평균 RMSE는 0.33630에서 0.08962%p로 줄었습니다.** band48 대비 종료 대수별 240개 조건 모두에서 RMSE가 줄었고 194개에서는 두 오차가 함께 줄었습니다. 24·36·48대 종료의 최저 포함률은 각각 98.50%, 98.40%, 98.13%였습니다. 구간 폭을 유지했고 측정량도 평균 46.18대, 309.54회로 같았습니다.

같은 345대에 대한 별도 기준 기록이 각 9회씩 있을 때의 반복 측정 결과입니다. 기존에 편향이 커진 여섯 조건은 새 모의 배정에서 모두 개선됐고, 대응하는 원본에서는 네 조건에서 두 오차가 함께 줄었습니다. 보고서에서 두 평가와 남은 열세를 구분했습니다.

### 이전 저분산 보정 연구

[36대 종료의 분산과 첫 기록을 포함한 구간의 편향](docs/ko/band48.md) · [검증 계획](docs/ko/validation/BAND48_PLAN.md) · [결과표](results/band48/)

**학습에서 뺀 두 원래 기록 구간에서 36대 RMSE가 공동 학습보다 28.81%, 33.86% 낮았습니다.** 같은 한 구간을 학습한 order48과 비교해 12개 짝비교에서 모두 RMSE가 줄었고 5개에서 절대 편향 감소까지 통계적으로 확인했습니다. 구간 폭과 예약 포함 최대 48대의 비용을 유지했고 두 배정 모두 기존 55개 종료 조건의 최저 포함률이 95%를 넘었습니다.

기록 01~09의 별도 일반 배정 40만 회에서 절대 편향은 0.034282에서 0.000115%p로 줄었습니다. selective48보다 편향이 작다는 근거는 충분하지 않았습니다. 같은 345대의 모의 자료로 추가한 기록 조합 16개 중 13개에서 자연 종료의 두 오차가 모두 줄었습니다.

### 이전 기록 구간 제외 연구

[학습에서 제외한 기록 구간의 추정](docs/ko/order48.md) · [검증 계획](docs/ko/validation/ORDER48_PLAN.md) · [결과표](results/order48/)

**학습과 평가 기록을 분리했을 때 36대 RMSE가 0.107087에서 0.030576%p로 줄었습니다.** 앞뒤 구간을 바꿔도 0.100106에서 0.032988%p로 줄었습니다. 같은 한 구간만 학습한 align48과 비교해 4개 구간 조합의 자연 종료·24대·36대에서 절대 편향과 RMSE가 모두 줄었습니다.

기존 구간 폭과 예약 포함 최대 48대의 비용을 유지했습니다. 두 번째 배정에서 표본이 부족한 5개 조건은 별도로 검증했습니다. 보충 검증을 포함해 55개 종료 조건의 최저 포함률은 95.795%였습니다. 같은 345대에서 산포를 조정한 모의 실험입니다. 두 구간을 모두 학습한 기존 모델은 원래 두 구간에서 36대 RMSE가 더 낮았습니다.

### 직전 종료별 보정 연구

[자연 종료와 대수별 오차의 공동 개선](docs/ko/align48.md) · [검증 계획](docs/ko/validation/ALIGN48_PLAN.md) · [결과표](results/align48/)

**구간과 비용을 유지하며 24대와 36대 점추정값을 함께 보정했습니다.** 두 새 배정에서 직전 selective48 대비 자연 종료 48개 조건 평균 절대 편향은 11.82%, RMSE는 2.22% 줄었습니다. 종료 대수별 55개 모두 두 배정에서 95%를 넘었으며 최저 포함률은 95.845%였습니다.

같은 보드의 두 모의 구간을 사용했습니다. 앞 구간의 일반 36대 종료는 15/16과 7/8만 포함됐습니다. 별도로 모은 6,000건은 98.12%였습니다. 확대 짝비교 6개 중 4개에서 두 오차 감소가 통계적으로 확인됐습니다. 반대 기록 구간만 학습하면 36대 성능이 떨어졌습니다.

### 직전 36대 보정 실험

[36대 희소 종료의 선택 편향 보정](docs/ko/selective48.md) · [검증 계획](docs/ko/validation/SELECTIVE48_PLAN.md) · [결과표](results/selective48/)

**첫 24대에 극단적인 값이 들어가면 36대까지 측정할 가능성이 높아집니다.** 저분산 모의 조건 두 곳에서 이 선택 편향을 보정했습니다. 같은 보드의 새 배정에서 직전 drift48 대비 두 조건 평균 절대 편향은 0.076461→0.003999%p, RMSE는 0.106043→0.039674%p, 전체 폭은 0.568824→0.380587%p로 줄었습니다. 조건부 배정 각 3,000건의 포함률은 98.30%, 97.40%입니다.

48대 한도에서 추가 측정 없이 평가 가능한 종료 조건 55개 모두 95%를 넘었습니다. 일반 배정만 보면 첫 희소 조건은 12건 중 11건이 포함됐습니다. 자연 종료 48개 조건 평균 절대 편향은 0.000340→0.000362%p로 소폭 늘었습니다. 신규 기기에서의 검증은 남아 있습니다.

### 직전 M3 저분산 실험

[저분산 자동 선택 보고서](docs/ko/drift48.md) · [검증 계획](docs/ko/validation/DRIFT48_PLAN.md) · [결과표](results/drift48/)

**예약 보드의 측정값이 좁게 모이면 단순평균으로 전환합니다.** M3의 기존 보정은 실제 평균 5.688%를 3.970%로 낮춰 모든 구간이 기준값을 놓쳤습니다. 같은 배정에서 평균 절대 편향은 1.717765→0.000037%p, RMSE는 1.717825→0.020962%p, 전체 폭은 1.23250→0.11118%p로 줄었습니다.

새 배정에서도 24대 종료의 최저 포함률은 98.63%였습니다. 예약을 합쳐 최대 36대이며 fixed46 대비 부팅 37.16% 절감을 유지했습니다. 기존 AuthentiMem 배정은 전부 기존 보정을 선택했습니다. 가상 분포의 36대 희소 조건 두 곳에서는 오차가 커졌습니다. M3는 이 규칙의 개발 자료이고 36·48대 종료에 도달하지 않습니다.

### 최초 독립 검증

[IoT-LAB M3 보드 154대 독립 검증](docs/ko/m3_48.md) · [결과표](results/m3_48/)

**모델을 고정하고 신규 기종에서 검증한 결과, 95% 포함률을 달성하지 못했습니다.** 모든 배정에서 24대에 종료가 결정됐습니다. 평가 가능한 8개 조건 모두 robust와 balanced의 포함률이 0%였습니다. 나머지 16개 조건에는 도달할 수 없었습니다. robust 대비 평균 절대 편향과 RMSE는 약 0.04%씩 늘었습니다. 폭은 1.00% 줄었지만 모든 구간이 전체 평균보다 낮았습니다.

예약 칩을 포함해 최대 36대를 사용했고 fixed46 대비 계산상 부팅 횟수가 37.16% 줄었습니다. M3에서 같은 정확도로 비용을 절감할 수 있는지는 입증되지 않았습니다. 아래 개선 결과는 기존 개발 자료에 해당합니다.

### 이전 외부 보정 실험

[보정량 제한과 구간 폭 검증](docs/ko/range48.md) · [비교표](results/range48/balance/aggregate.csv)

자연 종료 200개 조건에서 후속 방식 `balanced`는 직전 `robust`보다 평균 절대 편향이 0.18%, 평균 RMSE가 0.29% 낮았습니다. 같은 측정 비용에서 평균 구간 폭은 1.1210에서 1.0747%p로, 평균 포함률은 98.69%에서 98.40%로 낮아졌습니다. 합산한 종료 대수별 포함률은 외부 888개와 기존 XMC 2,664개 조건에서 모두 95% 이상이었습니다.

29개 조건에서는 두 오차가 모두 증가했습니다. 학습 구성 두 개를 뺀 경우 절대 편향은 `guard`보다 여전히 0.73% 높았습니다. 기존 칩 기록을 다시 배정한 결과입니다. `--balanced`로 후속 평가를, 옵션 없이 첫 평가를 확인하실 수 있습니다.

### 이전 비교

[칩 구성을 제외한 보정식 재학습](docs/ko/robust48.md)

**새 보정식은 자연 종료 200개 조건에서 직전 natural 대비 평균 절대 편향을 0.43%, RMSE를 0.08% 줄였습니다.** 두 구성을 빼고 다시 학습한 동일 56개 조건에서는 각각 2.59%, 0.165% 줄었습니다. 최대 48대, 비용, 구간 폭을 유지했고 종료 대수별 3,456개 조건의 합산 최저 관측 포함률은 95.778%였습니다.

200개 중 56개에서는 두 오차가 함께 늘었습니다. 두 구성 제외 시 절대 편향은 이전 기준 guard보다 1.09% 높았습니다. [이번 비교](results/robust48/followup/aggregate.csv)에서는 기존 칩 기록을 다시 배정했습니다.

### 직전 자연 종료 비교

[자연 종료와 48대 종료 편향](docs/ko/natural48.md)

**자연 종료 200개 조건에서 직전 guard 대비 평균 절대편향이 1.89%, 평균 RMSE가 0.83% 줄었습니다.** 48대 종료에서도 두 평균이 낮아졌습니다. 같은 배정에서 shrink에 두 지표 모두 뒤진 조건은 600개 중 145개에서 62개로 줄었습니다. 최대 48대, 구간 폭, 비용을 유지했고 종료 조건 3,312개 모두 관측 포함률 95%를 넘었습니다.

마지막 단계 학습에서 두 구성을 제외했을 때는 절대편향이 늘었습니다. [이번 비교](results/natural48/aggregate.csv)는 기존 칩 기록을 새로 배정한 결과입니다. 신규 칩에서의 성능은 아직 확인하지 못했습니다.

### 이전 중간 점수대 비교

[중간 점수 칩을 뺀 구성에 대한 의존도](docs/ko/pool48.md)

**직전 shrink 대비 외부 종료 조건 600개의 평균 절대편향은 0.89%, 평균 RMSE는 0.49% 줄었습니다.** 평가 대상과 middle20을 마지막 단계 학습에서 함께 제외한 168개에서도 각각 0.83%, 0.27% 줄었습니다. 최대 48대와 구간 폭, 측정량을 유지했고 종료 조건 3,264개 모두 통합 관측 포함률이 95%를 넘었습니다.

자연 종료에서는 절대편향이 0.76% 늘고 RMSE가 0.43% 줄었습니다. [후속 비교](results/pool48/guard_aggregate.csv)는 같은 칩 기록에서 배정을 바꾼 실험입니다. 새 보정식은 실험용입니다.

### 이전 칩 구성 제외 실험

[칩 구성 제외 검증과 보정 방향 조절](docs/ko/shrink48.md)

**목표 0.2%p·36대의 기존 열세 9개 모두 두 오차가 줄었습니다.** 직전 select 대비 9개 평균 절대편향은 10.91%, 평균 RMSE는 4.85% 줄었습니다. 구성 제외 재학습 192개에서도 각각 2.35%, 0.95% 줄었습니다. 비용과 구간 폭을 유지하면서 최대 48대 안에서 종료 조건 3,216개 모두 관측 포함률 95%를 넘겼습니다.

새 CLI는 실험용입니다. 외부 552개 중 158개는 두 오차가 모두 커졌습니다. 구성 제외 결과를 집계할 때 middle20을 빼면 평균 절대편향은 늘었습니다. 기존 칩을 재배정한 실험입니다. [짝 비교표](results/shrink48/pairs.csv)와 [추가 검증](results/shrink48/repeat.csv)에서 확인하실 수 있습니다.

### 이전 자동 선택 실험

[조기 종료 후 마지막 보정의 자동 선택](docs/ko/select48.md)

**관측값으로 보정 여부를 선택해 기존 외부 408개 조건의 두 평균 오차를 줄였습니다.** 항상 보정할 때보다 평균 절대 편향은 0.26%, RMSE는 0.45% 줄었습니다. 문제가 된 36대 종료 두 조합에서 일괄 보류할 때보다 각각 0.87%, 0.39% 줄었습니다. 최대 48대에서 측정 비용과 구간 폭을 유지했고 통합 3,168개 종료 조건 모두 관측 포함률이 95% 이상이었습니다.

자동 선택은 실험용입니다. 과거 taper에 두 지표 모두 뒤진 35개 중 새 배정에서 33개가 재현됐고 자동 선택 후 20개가 남았습니다. 개발용 칩 구성을 하나씩 제외하고 선택 규칙을 다시 학습했을 때는 두 평균 오차가 모두 늘었습니다. 기존 칩 기록을 재배정한 결과입니다.

### 이전 비대칭 구간 비교

[조기 종료 후의 편향·분산과 비대칭 구간](docs/ko/margin48.md)

**최대 48대에서 종료 대수별 3,120개 조건 모두 관측 포함률이 95% 이상이었습니다.** 직전 taper 대비 XMC 점추정을 유지하고 폭을 2.50% 줄였습니다. AuthentiMem 456개 조건에서는 평균 구간 폭이 5.28%, 평균 절대 편향이 0.68%, 평균 RMSE가 0.53% 줄었습니다. 평균 포함률은 99.44%에서 99.06%로 낮아졌습니다. 추가 측정 비용은 없습니다.

과거 joint에 뒤진 47개 중 새 배정에서 44개가 재현됐고 보정 후에는 19개가 남았습니다. partial에 뒤진 8개 중에는 7개가 남았습니다. 외부 전체에서 taper보다 두 오차가 함께 커진 조건은 35개였습니다. 같은 칩을 재배정한 결과입니다.

### 이전 구간 폭 축소 결과

[구간 폭 축소와 외부 추정 오차](docs/ko/taper48.md)

**48대 이내에서 종료 대수별 3,072개 조건 모두 관측 포함률 95% 이상을 달성했습니다.** XMC는 점추정을 유지하고 폭을 6.00% 줄였습니다. AuthentiMem 408개 조건에서 직전 joint보다 평균 구간 폭은 20.74%, 평균 절대 편향은 1.21%, 평균 RMSE는 0.69% 줄었습니다. 이전에 지정한 31개 중 두 오차가 모두 줄어든 조건은 21개이며 함께 커진 조건은 없었습니다. 외부 전체에서는 47개 조건에서 두 오차가 모두 늘었습니다. 기존 칩을 재배정한 결과입니다.

직전의 열세 13개·7개·11개에서 같은 배정의 기준 방식에 동시 열세인 조건은 각각 12→4개, 5→0개, 11→8개로 줄었습니다. 외부 평균 포함률은 99.92%에서 99.42%로 낮아졌습니다. 추가 측정 비용은 없습니다.

### 이전 보정 강도 비교

[보정 강도와 두 오차 비교](docs/ko/joint48.md)

**XMC 3개 모두 두 오차가 줄었습니다. 같은 새 배정에서 외부 25개 중 tilt_free 대비 동시 열세는 24개에서 13개로, 외부 15개 중 partial 대비 동시 열세는 14개에서 11개로 줄었습니다.** XMC 완전 학습 176개 평균 절대 편향과 RMSE는 0.68%, 0.11% 줄었습니다. 외부 기존 종료 조건 192개에서는 2.48%, 0.92% 줄었습니다. 48대 한도와 비용, 구간 폭을 유지하면서 종료별 합산 조건 3,024개 모두 관측 포함률 95% 이상을 달성했습니다. 기존 칩을 다시 배정한 결과입니다.

XMC 확인 실험은 `--scaled`로 조회합니다. 완전 학습 176개에서 동시 악화는 없었고, 외부 기존 192개에서는 stable보다 두 오차가 모두 큰 조건이 13개였습니다.

### 직전 희소 종료와 칩 구성 검증

[희소 종료와 칩 구성 변화에 따른 편향 보정](docs/ko/response48.md)에서 XMC 2개와 외부 19개 모두 직전 방식보다 두 오차가 줄었습니다. XMC 176개 평균 절대 편향과 RMSE는 각각 4.56%, 0.70% 줄었고 기존 외부 종료 조건 192개에서는 4.46%, 0.86% 줄었습니다. 상단 점수 칩 20대를 뺐을 때 절대 편향은 13.26% 줄었습니다.

측정 비용과 폭을 유지하고 최대 48대에서 종료 조건 2,976개 모두 관측 포함률 95%를 넘겼습니다. XMC 3개와 기존 외부 25개에서 두 오차가 늘었으며, 외부 19개 중 15개는 더 오래된 partial 기준보다 두 오차가 큽니다. 같은 칩을 다시 배정한 결과입니다.

### 직전 칩 구성 변화 검증

[칩 구성이 바뀔 때의 검증](docs/ko/shift48.md)에서 직전 XMC 열세 8개 모두 분산과 RMSE가 줄고 7개는 절대 편향도 줄었습니다. 완전 학습 176개의 평균 절대 편향은 2.01%, RMSE는 0.80% 줄었고 새로 두 오차가 함께 늘어난 조건은 2개였습니다.

외부 패널에서 과거 비율을 직접 입력하지 않는 `tilt_free`는 `partial` 대비 192개 종료 조건의 평균 절대 편향과 RMSE를 각각 26.80%, 15.97% 줄였습니다. 8개 구성 중 7개에서 두 평균이 모두 줄었습니다. 6% 이상 9% 미만 칩 20개를 뺐을 때는 절대 편향이 늘었습니다. 최대 48대, 비용, 구간 폭을 유지했고 최저 관측 포함률은 XMC 2,664개 조건에서 97.28%, 외부에서 99.17%였습니다. 같은 칩을 재사용한 탐색적 결과입니다.

### 직전 분산 억제 검증

[분산 억제와 외부 검증](docs/ko/variance48.md)에서 XMC2015 구간 11의 열세 11개와 누락 조합 110개 모두 분산·절대 편향·RMSE가 감소했습니다. 완전 학습 176개에서 평균 절대 편향은 5.89%, RMSE는 1.97% 줄었습니다. 8개에서는 두 오차가 증가했습니다.

최대 48대와 기존 측정량을 유지했습니다. XMC 2,664개와 외부 72개 종료 조건의 최저 관측 포함률은 각각 97.02%, 98.50%였습니다. 제조사 정보 없이 과거 점수 비율 두 개를 활용하는 `partial`은 원래 외부 패널에서 제조사 정보를 쓴 `adaptive`보다 평균 폭이 일반 배정에서 5.65%, 종료 조건별 평균에서 28.93% 좁았습니다. 낮은 점수의 칩을 절반 빼면 포함률은 유지해도 편향이 커졌습니다. 같은 칩에서 얻은 탐색적 결과입니다.

### 직전 종료 대수별 검증

[종료 대수별 검증](docs/ko/strata48.md)에서 XMC 2,664개 조건과 외부 AuthentiMem 24개 조건 모두 관측 포함률 95%를 넘겼습니다. 최대 48대와 기존 측정 비용을 유지했습니다. XMC 완전 학습 176개 조건에서 평균 절대 편향은 8.40%, RMSE는 3.03% 줄었고, 11개에서는 둘 다 늘었습니다.

외부 적응형 구간에는 제조사별 전체 대수와 사전 지정한 칩의 제조사 정보가 필요합니다. 일반 배정에서 평균 폭은 39.59% 줄었습니다. 24·36대 종료에서 폭이 늘어 종료 조건별로 같은 비중을 주면 감소 폭은 0.92%입니다. 같은 칩에 새로 무작위 배정한 결과이며 미관측 기종의 포함률은 아직 확인하지 못했습니다.

### 이전 잔차 보정 실험

[잔차 보정 후속 실험](docs/ko/residual48.md)에서 **기존 열세 4개와 해당 학습 구간 누락 조합 40개**의 절대 편향과 RMSE가 모두 줄었습니다. XMC 전체 176개에서 평균 절대 편향은 18.30%, 평균 RMSE는 5.08% 줄었습니다. 기존 비용, 구간 폭과 48대 한도를 유지했습니다. 누락 1,760개의 최저 관측 포함률은 97.28%였습니다. XMC2016 구간 02의 네 조건에서는 두 오차가 함께 늘었습니다.

**초기 부팅 보완 방식은 외부 검증에 실패했습니다.** [AuthentiMem](https://sourceforge.net/projects/authentimem/files/) 345개 칩의 2~10열에서 기존 방식의 최저 포함률은 5.38%였습니다. 측정 전에 정한 별도 외부용 방식에서는 평균 폭이 0.4283에서 2.7060%p로 늘고 목표별 최저 포함률은 98.16%가 됐습니다. 목표 0.4%p에서 24대로 종료한 경우만 보면 75.18%였습니다.

### 이전 추정식 선택 정확도 검증

[XMC 추정식 선택 정확도](docs/ko/rank48.md)가 **57.79%에서 61.83%**로 올랐습니다. 기존 열세 38개 중 33개에서 두 오차가 함께 줄었습니다. 전체 176개에서 평균 절대 편향은 1.88%, 평균 RMSE는 0.81% 줄었습니다. 학습 구간 누락 1,760개의 최저 관측 포함률은 95.80%였으며 기존 비용, 구간 폭과 48대 한도를 유지했습니다. 두 오차가 모두 커진 곳은 완전 학습 4개와 누락 83개입니다. 별도 초기 부팅 구간에서는 최저 포함률이 2.86%로 떨어졌습니다. 이후 공통식으로 전환하는 규칙을 추가하고 같은 구간을 다시 배정했을 때 최저 99.58%를 관측했습니다.

### 직전 자동 선택 검증

[XMC 추정식 자동 선택](docs/ko/switch48.md)으로 기존 열세 **56개 중 46개**에서 직전 보정식보다 두 오차가 함께 줄었습니다. 전체 176개에서 평균 절대 편향은 **4.01%**, 평균 RMSE는 **0.83%** 줄었습니다. 학습 구간 누락 1,760개는 모두 관측 포함률 **95.841% 이상**이었고 구간 폭, 비용과 최대 48대 한도를 유지했습니다. 더 이전 혼합식과 비교하면 56개 중 21개는 두 오차가 줄고 29개는 늘었습니다. 기존 두 패널에서 다시 배정한 내부 검증입니다.

### 직전 학습 구간 누락 검증

[XMC 학습 구간 누락 검증](docs/ko/resilient48.md)에서 연도별로 학습 구간을 하나씩 빼고 대조군과 후보를 다시 학습했습니다. 1,760개 조건의 평균 절대 편향은 **27.07%**, RMSE는 **9.00%**, 평균 구간 폭은 **1.28%** 줄었습니다. 최저 관측 포함률은 **95.651%**였습니다. 최대 48대와 기존 비용은 그대로입니다. 구간 누락이 없을 때 직전 방식 대비 XMC2015 열세 11개 전부와 공통식 7개 중 4개에서 두 오차가 줄었습니다. 연도 제외의 다른 56개에서는 두 오차가 커졌습니다. 기존 두 패널에서 다시 배정한 내부 검증입니다.

### 직전 조건별 오차 검증

[XMC 연도 제외와 공통식의 오차 제어](docs/ko/paired48.md)에서 연도 제외 열세 **28개 전부**와 공통식 열세 **46개 중 39개**의 두 오차가 함께 줄었습니다. 176개 전체에서 연도 제외 혼합식은 평균 절대 편향·RMSE·폭을 **7.19%, 9.10%, 12.07%**, 공통식은 **4.92%, 0.46%, 1.18%** 줄였습니다. 합산 최저 포함률은 각각 **95.566%, 95.188%**입니다. 기존 비용과 최대 48대 한도를 유지했습니다. 혼합식은 두 오차가 증가한 11개 조건이 남았고, 학습 구간이 빠지면 편향이 커질 수 있습니다. 같은 두 패널을 다시 배정한 내부 검증입니다.

### 직전 연도 제외 실험

[XMC 연도 간 전이 검증](docs/ko/fold48.md)에서 상대 연도로 5개 계수를 재학습해 기존 128개 조건의 평균 절대 편향을 **66.35%**, RMSE를 **40.25%** 줄였습니다. 176개 중 한 곳이 95% 포함률에 미달해 목표 0.2%p의 반폭을 늘렸습니다. 별도 후속 검증의 최저 포함률은 **95.253%**였고 평균 99.576%로 과대 포함이 남았습니다. 두 연도를 함께 쓴 공통식은 이전 7개 중 6개에서 두 오차를 함께 줄이고 전체 평균 폭을 **2.71%** 좁혔습니다. 비용과 최대 48대 한도는 유지했고 설계 과정에서 두 패널을 모두 살펴봤습니다.

### 직전 편향 가중치 실험

[XMC 편향 가중 보정](docs/ko/guard48.md)은 직전 연도 공통식보다 평균 절대 편향·RMSE·폭을 **64.43%, 21.38%, 25.90%** 줄였습니다. 평균 관측 포함률은 98.496%에서 97.187%로 낮아졌고 176개 조건의 합산 최저는 95.229%였습니다. 기존 22개에서 두 오차가 함께 개선된 조건은 local_year 대비 22개, trim_year 대비 21개입니다. 측정 비용과 최대 48대는 그대로입니다. 두 연도를 모두 개발에 썼고, 평가 연도를 빼고 중심을 다시 학습하면 두 오차가 크게 늘었습니다.

[XMC 중앙값 편차 제한과 절대 오차 예측](docs/ko/trim48.md)을 적용해 직전 편향이 증가한 여섯 조건에서 평균 절대 편향을 **49.35%**, RMSE를 **12.91%**, 폭을 **11.15%** 줄였습니다. 범위별 176개 조건에서 전체 학습, 연도 공통식, 구간 제외의 평균 폭은 각각 **11.30%, 13.96%, 10.11%** 줄었습니다. 추산 비용과 최대 48대 한도를 유지했고 합산 최저 관측 포함률은 **95.32%**였습니다. 평균 포함률은 여전히 98.17~98.56%입니다. 두 연도를 모두 살펴보고 설계했으며 일부 조건에서는 오차가 증가했습니다.

### 직전 조건별 구간 폭 실험

[XMC 조건별 구간 폭](docs/ko/local48.md)을 적용해 연도 제외 XMC2016 부팅 구간 11의 세 조건에서 평균 절대 편향을 **68.31%**, RMSE를 **5.71%**, 폭을 **9.12%** 줄였습니다. 범위별 176개 조건에서 전체 학습, 연도 제외, 구간 제외의 평균 폭은 각각 **11.60%, 8.58%, 8.37%** 줄었습니다. 추산 비용과 최대 48대 한도를 유지했고 최저 관측 포함률은 **95.33%**였습니다. 평균 포함률은 여전히 98.5%를 넘고 기존 14개 중 다른 여섯 조건의 절대 편향은 늘었습니다. 두 패널을 모두 살펴보고 설계한 결과입니다.

### 직전 연도 제외 실험

[XMC 연도별 편향과 구간 폭 보정](docs/ko/scale48.md)에서 연도 제외 기존 14개의 평균 절대 편향은 **43.79%**, 평균 RMSE는 **5.53%** 낮아졌습니다. 14개 모두 RMSE가 낮아졌고 11개는 두 지표가 함께 개선됐습니다. 기존 측정비와 최대 48대를 유지하면서 전체 학습·연도 제외·구간 제외 순으로 폭을 **20%, 25%, 27%** 줄였습니다. 세 범위 모두 176개 전부 관측 포함률 95% 이상이며 최저치는 **95.31%**입니다. 평균 포함률은 여전히 98%를 넘으며, 두 패널의 탐색 결과를 반영한 검증입니다.

### 이전 부팅 구간 실험

[새 부팅 구간의 XMC 추정 실험](docs/ko/bridge48.md)에서는 XMC2015의 88개 조건에서 평균 절대 편향이 **25.98%**, 평균 RMSE가 **24.50%** 감소했습니다. 기존 열세 22개는 모두 두 지표가 개선됐고 평균 감소율은 각각 **39.38%**, **22.00%**입니다. 두 집단 중 13개는 중복됩니다. 부팅 구간을 제외한 176개 조건의 최저 관측 포함률은 **99.274%**입니다. 구간 폭과 측정 비용, 최대 48대 한도는 유지했습니다. XMC2015 02 구간의 두 조건에서는 두 오차가 함께 커졌습니다. 기존 두 패널에서 배정을 새로 추출한 결과입니다.

### 이전 구간 폭 축소 실험

[XMC 구간 폭 축소 실험](docs/ko/narrow48.md)에서는 기존 측정비와 최대 48대 한도를 유지하면서 구간 폭을 **45%** 줄였습니다. 같은 배정에서 176개 평균 절대 편향은 **80.7%**, 평균 RMSE는 **27.7%** 감소했습니다. 176개 모두 RMSE가 줄었고 기존 동시 악화 14개 중 13개를 포함해 160개에서 두 지표가 함께 개선됐습니다.

최소 관측 포함률은 전체 학습 97.57%, 연도·구간 제외 중 95.73%였습니다. 전체적으로 제외 시 편향 격차가 줄었지만, XMC2015에서는 구간을 뺀 직전 방식보다 편향이 커졌습니다. 두 패널과 분할 결과를 모두 개발에 사용했습니다.

### 이전 홀드아웃 검증

[XMC 홀드아웃 검증](docs/ko/stable48.md)에서 같은 배정의 직전 방식과 비교해 176개 평균 절대 편향을 **42.7%**, 평균 RMSE를 **4.3%** 줄였습니다. 기존 열세 22개 중 21개에서 절대 편향이, 16개에서 두 지표가 함께 줄었습니다. 전체 중 14개에서는 두 지표가 모두 커졌습니다.

최소 관측 포함률은 전체 학습 **99.02%**, 연도·구간 제외 중 **98.64%**로 보수적이었습니다. 최대 48대에서 직전 측정비와 폭을 유지했습니다. 두 패널 모두 개발에 사용한 자료로, 연도나 구간을 제외했을 때의 민감도를 확인했습니다.

### 이전 구간 중심 보정

[XMC 구간 중심 보정](docs/ko/moment48.md)으로 기존 열세 28개와 대수별 72개 모두에서 절대 편향과 RMSE를 함께 낮췄습니다. 28개 평균 절대 편향은 **66.8%**, 평균 RMSE는 **52.3%** 줄었습니다. 최대 48대에서 직전 측정비를 유지하며 구간 폭을 10% 더 줄였습니다.

176개 조건 모두 관측 포함률이 95% 이상이었습니다. 최솟값도 97.59%여서 기존 허용 범위의 상한을 넘었습니다. 22개에서는 절대 편향이 커졌습니다. 같은 자료에 맞춘 결과이며 연도나 같은 부팅 구간을 빼고 다시 학습하면 편향이 크게 늘었습니다.

### 이전 종료 대수별 보정

[종료 대수와 비트 변동을 반영한 보정](docs/ko/tail48.md)으로 기존 열세 17개 모두에서 절대 편향을 줄였습니다. 같은 배정에서 17개 평균은 **0.03082→0.01314%p**가 됐습니다. 대수별 72개 평균은 19.4% 줄었으나 28개에서는 증가했고 평균 RMSE도 소폭 올랐습니다. 최대 48대에서 측정비와 전체 평균 폭 1.137%p를 유지했습니다.

두 시드를 합친 윌슨 구간 기준으로 일반 배정은 대수별 68/72개, 사전 지정한 여섯 조건을 별도 검증하면 72/72개, 추가 부팅 구간은 56/56개가 통과했습니다. 기존 미달 10개의 관측 포함률은 여전히 94.666~94.862%였습니다. 같은 XMC 보드를 다시 배정한 결과입니다.

### 직전 가중 보정

[XMC 구간 중심의 가중 보정](docs/ko/center48.md)으로 기존 열세 20개의 평균 절대 편향을 **0.03236→0.01459%p**로 줄였습니다. 전체 24개 조건에서 모두 직전 방식보다 감소했습니다. 최대 48대에서 비용과 평균 폭 1.137%p를 유지했습니다. 대수별 포함률은 일반 배정에서 67/72개, 미리 지정한 여섯 조건에 별도 표본을 적용하면 72/72개가 통과했습니다. 대수별로 나누면 17개에서 절대 편향이 증가했습니다. 추가 구간의 전체 판정은 46/56개가 통과했습니다.

### 이전 연속 부팅 및 UNO 측정

[XMC 연속 부팅](docs/ko/balance48.md)은 일반 배정에서 대수별 68/72개를 통과했습니다. 미리 정한 희소 조건 여섯 곳을 별도로 평가하면 같은 배정에서 **57/72→72/72개**로 늘었습니다. 관측 포함률은 94.758~95.233%였으며 Wilson 구간 전체가 94.5~95.5% 안에 드는지로 판정했습니다. 최대 48대에서 비용을 유지하며 평균 폭을 1.277→1.137%p로 줄였습니다. 전체 24개 조건 중 20개에서 절대 편향이 커졌습니다.

[온도 표기 없는 UNO](results/balance48/exact.csv)는 모의 배정에서 **14/14개**를 통과했습니다. 무작위 5대에서 기록을 모두 읽어 47개에서 45개로 줄였고 전체 쌍 계산은 88개에서 180개로 늘었습니다. 각 조건에서 252개 조합 중 240개가 참값을 포함했습니다. 같은 자료로 계수를 정했고 순서 교환 결과가 서로 겹칩니다.

### 이전 측정 방식

[두 연도 공통 보정](docs/ko/transfer48.md)은 기존 간격으로 부팅한 XMC 자료에서 희소 조건 하나의 별도 검증을 포함해 종료 대수별 24개 조건을 모두 통과했습니다. 일반 배정만으로는 23개입니다. 같은 측정 비용으로 평균 폭을 2016년 1.674→0.869%p, 2015년 1.495→0.885%p로 줄였습니다. 연속 부팅에는 별도 방식을 적용해 대수별 72개 중 55개를 통과했습니다.

[UNO 선별 방식](results/transfer48/uno.csv)은 특이 보드의 두 번째 기록을 7번으로 옮겼을 때 포함률을 59.78%에서 95.13%로 높였습니다. 10대에서 평균 45.94개 기록을 사용했습니다. 전체 보드의 온도 표기가 틀렸을 때는 [별도 47개 기록 설계](results/transfer48/blind.csv)가 95.17%였습니다. 측정 전에 방식을 선택해 주세요. 두 연도와 UNO 자료 모두 개발 과정에서 확인했습니다.

## 이전 결과와 실행 예시

[기존 XMC 비용 절감안](docs/ko/portable48.md)은 46대 × 7회 검증에 비해 평균 추가 비용을 87.31% 줄였으나 구간 폭이 0.91%p에서 2.70%p로 늘었습니다. [새 방식](docs/ko/precision48.md)은 같은 측정비로 XMC2016 배정 800만 건에서 평균 폭을 1.674%p까지 줄였습니다. 전체와 조기 종료 조건은 각각 4개 모두 통과했습니다. 종료 대수별 12개 조건 중 통과 수는 5개에서 11개로 늘었습니다. 목표 0.5%p에서 48대까지 간 경우 Wilson 하한이 94.4899%로 미달했습니다. 별도 비교에서 512회 고정 방식은 평균 폭이 0.909%p로 더 좁았으나 대수별로는 6개만 통과했습니다.

Arduino UNO 10대의 온도 실험에서는 가장 낮은 두 온도를 확보하고 서로 다른 쌍을 뽑아 포함률을 90.79%에서 95.31%로 높이고 폭을 5.36%p에서 2.07%p로 줄였습니다. 특이 기록을 저온 밖으로 옮기면 69.23%로 떨어졌고, XMC의 종료 대수별 선택 방식도 2015년 자료에서는 조기 종료 4개 중 1개만 통과했습니다. 새 기종에 그대로 적용할 수 있다는 근거는 아직 부족합니다.

```sh
python3 src/drift48.py --phase repeat
python3 src/drift48.py --view history
python3 src/drift48.py --view follow --kind conditional
python3 src/m3_48.py --group natural
python3 src/m3_48.py --view stops --method balanced
python3 src/m3_48.py --view savings --target all
python3 src/range48.py --balanced
python3 src/range48.py --balanced --group loss56
python3 src/range48.py --balanced --view matched --phase replay --scheme double --group ordinary
python3 src/range48.py --balanced --view external_stops --method balanced
python3 src/range48.py
python3 src/robust48.py
python3 src/robust48.py --group loss48
python3 src/robust48.py --group 24
python3 src/robust48.py --view matched --cohort matched --phase replay --group ordinary
python3 src/robust48.py --view recheck --method robust
python3 src/natural48.py
python3 src/natural48.py --group 48
python3 src/natural48.py --group loss146
python3 src/natural48.py --view transitions --transition new
python3 src/natural48.py --view external_stops --method natural
python3 src/pool48.py --view aggregate --cohort combined
python3 src/pool48.py --view aggregate --group loss158
python3 src/pool48.py --view aggregate --group other33
python3 src/pool48.py --view fold_summary --scheme double --change all
python3 src/pool48.py --view external_stops --method guard
python3 src/shrink48.py --view aggregate --group focus9
python3 src/shrink48.py --view fold_summary --change all
python3 src/shrink48.py --view sensitivity --change all
python3 src/shrink48.py --view external_stops --method shrink
python3 src/shrink48.py --view stops --method shrink
python3 src/select48.py --view aggregate --group loss35
python3 src/select48.py --view aggregate --cohort previous
python3 src/select48.py --view breakdown --group loss35 --reference taper --stop 36
python3 src/select48.py --view external_stops --method select
python3 src/select48.py --view stops --method select
python3 src/margin48.py --view aggregate --group loss47
python3 src/margin48.py --view aggregate --group loss8
python3 src/margin48.py --view external_stops --method margin
python3 src/margin48.py --view stops --method margin
python3 src/taper48.py --view aggregate --group loss13
python3 src/taper48.py --view aggregate --group loss7
python3 src/taper48.py --view aggregate --group loss11
python3 src/taper48.py --view external_stops --method taper
python3 src/taper48.py --view stops --method taper
python3 src/joint48.py --scaled --group loss3
python3 src/joint48.py --scaled --view stops --method joint
python3 src/joint48.py --view aggregate --group loss25
python3 src/joint48.py --view aggregate --group loss15
python3 src/response48.py --group loss2
python3 src/response48.py --view stable_aggregate --group loss19
python3 src/response48.py --view stable_summary --change upper20 --group stops
python3 src/response48.py --view stops --method response
python3 src/shift48.py --group loss8
python3 src/shift48.py --view stops --method shift
python3 src/shift48.py --view aggregate --method tilt_free
python3 src/shift48.py --view ablation_summary --change thin_low --group stops
python3 src/variance48.py --group loss11
python3 src/variance48.py --view stops
python3 src/variance48.py --view mixture_summary --change original --group stops
python3 src/strata48.py --group total
python3 src/strata48.py --view gaps
python3 src/strata48.py --view external_summary --group stops --width adaptive
python3 src/residual48.py --refined --group total
python3 src/residual48.py --view external --method external_mean
python3 src/rank48.py --group total
python3 src/rank48.py --view omissions --group total --omit any
python3 src/switch48.py --group loss56
python3 src/switch48.py --view omissions --group total --omit any
python3 src/resilient48.py --group total
python3 src/resilient48.py --view omissions --group total --omit any
python3 src/paired48.py --view blend_summary --group transfer28
python3 src/paired48.py --group shared46 --method paired_year
python3 src/fold48.py --group total --method fold_excluded
python3 src/fold48.py --view followup --chip XMC2015_block_02 --target-rmse 0.2
python3 src/fold48.py --group seven --method fold_year
python3 src/guard48.py --group window02 --method guard_year
python3 src/guard48.py --group prior22 --method guard_year
python3 src/trim48.py --group focus6 --method trim_year
python3 src/trim48.py --group other8 --method trim_year
python3 src/local48.py --group focus3 --method local_year
python3 src/local48.py --group total --method local_window
python3 src/scale48.py --group prior22
python3 src/scale48.py --group prior14
python3 src/bridge48.py --group prior22
python3 src/bridge48.py --group XMC2015
python3 src/narrow48.py --group focus14
python3 src/narrow48.py --group total
python3 src/stable48.py --group focus22
python3 src/stable48.py --group total
python3 src/moment48.py --group focus28
python3 src/moment48.py --group total
python3 src/tail48.py --group focus17
python3 src/tail48.py --view diagnosis --group miss10
python3 src/center48.py --group focus20
python3 src/center48.py --view diagnosis --focus
python3 src/balance48.py
python3 src/balance48.py --view changes
python3 src/transfer48.py
python3 src/transfer48.py --view uno --chip OneBoard7
python3 src/precision48.py --view repeat --method staged --stop early
python3 src/precision48.py --view follow_uno --method distinct
python3 src/portable48.py --view diagnosis
python3 src/portable48.py --view check --policy primary --stop early
python3 src/portable48.py --view lean_cost --stop all
```

저장소를 복제한 뒤 `puf.py`가 있는 폴더에서 다음 명령어를 실행하세요.

```sh
python3 puf.py compare
python3 src/equal48.py --view changes --repeat 16 --source mixed --group paid --stop 48
python3 src/lower48.py --view changes --repeat 15 --source mixed --group paid --stop 48
python3 src/risk48.py --view changes --repeat 14 --source mixed --group paid --stop 48
python3 src/limit48.py --view changes --repeat 13 --source mixed --group paid --stop 48
python3 src/within48.py --view changes --repeat 12 --source mixed --group paid --stop 48
python3 src/sides48.py --view changes --repeat 11 --source mixed --group paid --stop 48
python3 src/tailfit48.py --view changes --repeat 10 --source mixed --group paid --stop 48
python3 src/recover48.py --view changes --repeat 9 --source mixed --group paid
python3 src/recall48.py --view summary --repeat 8 --source mixed --group paid --stop 48
python3 src/duet48.py --view summary --repeat 7 --source mixed --group paid --stop 48
python3 src/gate48.py --view summary --repeat 6 --source mixed --group paid --stop all
python3 src/upper48.py --repeat 5 --method upper48 --group paid --stop all
python3 src/blend48.py --panel check --method blend48 --group paid --stop all
python3 src/radius48.py --panel fresh --method radius48 --group stops --stop all
python3 src/flex48.py --view overall --method flex48 --group stops
python3 src/flex48.py --view diagnosis --repeat 1
python3 src/external51.py --view overall --source mix --group paid --stop all
python3 src/block48.py --phase raw --group stops --repeat 0
python3 src/block48.py --view paid --method block48 --stop 36 --format csv
python3 src/quota48.py --phase raw --group stops
python3 src/quota48.py --view paid --method quota48 --stop 36 --format csv
python3 src/lean48.py --phase raw --group stops
python3 src/lean48.py --phase raw --group loss46
python3 src/lean48.py --view history
python3 src/native48.py --phase raw
python3 src/native48.py --view stress
python3 src/band48.py --view precision --stop 36
python3 src/band48.py --view zoom
python3 src/band48.py --phase completed
python3 src/order48.py --view precision --stop 36
python3 src/order48.py --phase completed
python3 src/align48.py --group natural
python3 src/align48.py --view precision --phase pooled
python3 src/selective48.py --phase fresh
python3 src/selective48.py --phase fresh --group stops
python3 puf.py bias
python3 puf.py adaptive --chip XMC2016 --target-rmse 0.4
python3 puf.py correct --scores examples/xmc2016_scores.json --reference 101
python3 puf.py correct --trials 50000
python3 src/guard.py --scores examples/taltech_p6_scores.json --reference 9
python3 src/relative.py --scores examples/taltech_p6_scores.json --reference 9
python3 src/relative.py --peaks
python3 src/robust.py --view summary
python3 src/robust.py --scores examples/xmc2016_scores.json --reference 9
python3 src/rounds.py --view prior62
python3 src/rounds.py --scores examples/xmc2016_scores.json --reference 9
python3 src/joint.py --view focus29
python3 src/early.py --view summary
python3 src/evidence.py --view main7
python3 src/transfer.py --view summary
python3 src/damping.py --view summary
python3 src/selector.py --sample rfaudit --view controls
python3 src/refine.py --view focus
python3 src/compact.py
python3 src/route.py
python3 src/shape.py
python3 src/margin.py
python3 src/residual.py
python3 src/efficiency.py
python3 src/intervals.py --view overview
python3 src/intervals.py --view early --chip XMC2016
python3 src/interval_extension.py --view rare --target-rmse 0.2
python3 src/interval_extension.py --view audit --method cf_288
python3 src/budget48.py
python3 src/conditional48.py
python3 puf.py optimize --budget 1000000
python3 puf.py optimize --budget 1000000 --exact --top 1
python3 puf.py optimize --chip all --budget 1500000 --top 1
python3 puf.py optimize --help
```

## 첫 부팅 기록 선택과 적응형 종료

`bias`와 `adaptive`는 보드당 101회 기록이 있는 XMC4500의 두 연도 자료를 사용합니다. 101회에서 만들 수 있는 모든 회차 쌍의 평균을 기준으로 채점합니다. 기존 `compare`와 `optimize`는 선택한 9회 안의 평균을 기준으로 하므로 오차를 직접 비교하지 마세요.

```sh
python3 puf.py bias --chip XMC2016 --all-designs --format csv
python3 puf.py adaptive --chip XMC2016 --target-rmse 0.4 --trials 50000 --seed 20261216
python3 puf.py adaptive --target-rmse 0.2 --format json
```

- `bias`는 후보 회차 중 1번만 2번으로 교체합니다. 48대 × 3회 균형 배정에서 추정 오차(RMSE)가 2015년 38.36%, 2016년 23.71% 감소했습니다. 이 수치는 추정 정확도의 변화입니다. 칩 자체의 불일치율이 줄었다는 뜻은 아닙니다.
- `adaptive`는 24대와 36대에서 보드를 더 측정할지 결정하며 최대 48대까지 진행합니다. 목표 RMSE의 단위는 퍼센트포인트(%p)입니다. 기본값은 0.4%p, 연도별 10,000회 모의실험입니다. `--chip`을 생략하면 두 연도를 모두 보여 줍니다.
- 2015년 자료의 편향을 종료 기준에 반영해 2016년 자료에서 5만 회 모의실험을 했습니다. 2번 기록부터 사용하고 목표를 0.4%p로 두면 **평균 33.70대에서 종료했고 RMSE는 0.3435%p**였습니다. 개별 실험의 21.54%는 절대오차가 목표를 넘었습니다. 종료 기준은 정확도를 보장하지 않습니다.

[실험 설계와 한계](docs/ko/boot.md) · [첫 기록 교체 결과](results/boot_bias.csv) · [종료 기준별 결과](results/adaptive.csv)

## 종료 후 보정을 적용할까요?

`correct`는 측정을 마친 시점에 보드별 점수가 얼마나 흩어져 있는지 확인합니다. XMC2015에서 학습한 범위와 과거 보드 분할 검증 결과를 기준으로 선형 보정을 적용하거나 원래 평균을 유지합니다. 칩 이름이나 평가 자료의 정답은 판단에 쓰지 않습니다.

```sh
python3 puf.py correct --scores examples/xmc2016_scores.json --reference 101
python3 puf.py correct --scores examples/stm32_scores.json --reference 9
python3 puf.py correct --reference 9 --target-rmse 0.4 --trials 50000
python3 puf.py correct --chip XMC2016 --reference 101 --format json
```

점수 파일은 24대, 36대 또는 48대의 보드별 평균 비트 불일치율을 측정 순서대로 나열한 JSON 배열입니다. 4%는 `4`로 넣으세요. 보드당 세 기록과 12대 단위 균형 배정을 전제로 합니다. 점수 파일을 생략하면 같은 모의실험에서 네 가지 추정 방식을 비교합니다.

목표 0.4%p에 5만 회 반복했을 때 XMC2016의 101회 기준 RMSE는 무보정 0.3437%p, 자동 선택 0.2484%p, 항상 선형 보정 0.1741%p였습니다. STM32의 9회 기준에서는 99.746%를 보류했으며, 자동 선택 오차가 무보정보다 0.0001%p가량 컸습니다. 개별 시행에서 개선을 보장할 수 없습니다.

[보정 조건과 실제 입력 예시](docs/ko/correction.md) · [전체 비교표](results/correction.csv) · [조건별 효과](results/correction_conditions.csv)

## TalTech 독립 외부 검증

XMC2015 모델과 평가 기준을 [측정 파일을 받기 전에 고정](docs/ko/validation/TALTECH_PROTOCOL.md)했습니다. TalTech의 칩 50개에서 P6 메모리의 2~10회차를 사용했습니다. 목표 0.4%p에서 **무보정 RMSE는 0.0474%p, 자동 선택 RMSE는 0.3799%p**였습니다. 보정을 적용한 46,958회 모두 절대오차가 커졌습니다. 5만 회 모두 첫 판단 시점인 칩 24개에서 종료했습니다. 여러 종료 시점 중 하나를 선택하는 효과는 확인할 수 없었습니다.

첫 명령은 저장된 결과를 표시하고, 두 번째 명령은 저장소의 집계로 20개 조건을 다시 계산합니다. 기존 모델과 실행 파일의 해시를 확인하므로 이 실험은 별도 CLI로 실행해 주세요.

```sh
python3.12 -B -S src/taltech.py
python3.12 -B -S src/taltech.py --run --all --format csv
```

[결과와 원본 재현 방법](docs/ko/taltech.md) · [입력 검사와 제외 사유](data/taltech/audit.csv) · [평가 결과](results/taltech.csv) · [보정 판단별 결과](results/taltech_conditions.csv)

## 오차를 키울 수 있는 보정 자동 보류

새 점수의 보정 여부는 `src/guard.py`로 확인하실 수 있습니다. 기존 `puf.py correct`가 보정을 선택하면, 같은 표준오차 구간에서 과거에 관측한 평균들과 비교합니다. 그 범위 안에 보정 전보다 보정 후에 더 가까워지는 값이 하나도 없으면 원래 평균을 유지합니다. 칩 이름이나 평가용 정답은 입력받지 않습니다.

```sh
python3.12 -B -S src/guard.py --scores examples/taltech_p6_scores.json --reference 9
python3.12 -B -S src/guard.py --scores examples/xmc2016_scores.json --reference 101 --format json
python3.12 -B -S src/guard.py
python3.12 -B -S src/guard.py --all --format csv
```

목표 0.4%p에서 TalTech P6의 기존 보정 46,958건을 모두 보류해 RMSE가 0.3799%p에서 무보정 수준인 0.0474%p로 낮아졌습니다. XMC2016의 9회 기준에서는 47,092건 중 574건을 추가로 보류해 0.2336%p에서 0.2318%p로 낮아졌습니다.

**TalTech 결과를 확인한 뒤 설계한 탐색적 규칙입니다.** P6의 측정값과 기준값을 함께 2%p 낮춘 실험에서는 기존 오차를 막지 못했습니다. 기존 외부 검증 모델과 결과는 그대로 보존했습니다.

[실패 원인과 보류 규칙의 한계](docs/ko/guard.md) · [32개 조건 비교](results/guard.csv) · [다른 보류 규칙](results/guard_alternatives.csv) · [시드와 평균 수준 변경 실험](results/guard_stress.csv)

## 평균 수준이 달라져도 같은 판단을 유지하려면

`src/relative.py`는 현재 평균에서 최솟값과 최댓값까지의 거리, 같은 대수에서 관측한 과거 추정 오차로 보정 여부를 판단합니다. 기존 `src/guard.py`의 절대적인 평균 범위 검사를 대체합니다. 두 프로그램의 결과를 따로 비교하실 수 있습니다.

```sh
python3.12 -B -S src/relative.py --scores examples/taltech_p6_scores.json --reference 9
python3.12 -B -S src/relative.py --scores examples/xmc2016_scores.json --reference 101 --format json
python3.12 -B -S src/relative.py --all
python3.12 -B -S src/relative.py --peaks
python3.12 -B -S src/relative.py --shifts --all --format csv
```

모든 점수와 채점 기준에 같은 상수를 더한 1,260만 쌍의 비교에서 새 방식은 종료 대수와 보류 판단을 그대로 유지했습니다. 기존 중점 방식의 판단은 1,626,855번 바뀌었습니다. 목표 0.4%p에서 TalTech P6를 2%p 낮춘 경우 RMSE는 기존 0.37993%p, 새 방식 0.04742%p였습니다.

평균 수준이 일정하면 기존 방식이 유리할 수 있습니다. 이동 전 XMC2016의 9회 기준에서는 기존 0.23179%p, 새 방식 0.25677%p였습니다. `--peaks`로 원래 자료와 시험한 이동량 중 가장 큰 RMSE를, `--shifts`로 각 이동량의 결과를 확인하세요.

[판정 근거와 한계](docs/ko/relative.md) · [원래 자료 비교](results/relative.csv) · [이동별 결과](results/relative_shifts.csv) · [조건별 최대 오차 비교](results/relative_peaks.csv)

## 분산과 분포 모양이 달라질 때의 보정

`src/robust.py`는 양끝의 큰 값이 표본평균에 미치는 영향을 제한하고 XMC2015에서 추정한 차이를 반영합니다. 작은 값 쪽만 두드러질 때는 같은 회차 조합을 쓴 보드들의 점수가 얼마나 비슷한지에 따라 보정량을 줄이거나 보류합니다. **12대 단위로 같은 순서의 회차 조합을 반복한 자료**를 측정 순서대로 넣어 주세요.

```sh
python3 src/robust.py --scores examples/xmc2016_scores.json --reference 101 --format json
python3 src/robust.py --view summary
python3 src/robust.py --view recovery
python3 src/robust.py --view variance --all --format csv
python3 src/robust.py --view shape --target-rmse 0.4
python3 src/robust.py --view recheck
```

직전 상대 편차 방식이 중점 방식보다 부정확했던 원래 23개 조건에서 **새 보정은 중점 대비 9개 개선, 14개 동률**이었습니다. 목표 0.4%p에서 XMC2016의 9회 기준 RMSE는 직전 0.25677%p에서 0.21105%p로, 101회 기준은 0.24835%p에서 0.11845%p로 낮아졌습니다.

가상 변환 340개 조건에서는 직전 방식보다 179개 개선, 149개 동률, 12개 악화였습니다. 중점 방식과 비교하면 49개 개선, 229개 동률, 62개 악화였습니다. 특히 XMC2016의 표준편차를 0.75배로 줄이거나 큰 값 쪽을 넓히면 중점 방식이 더 정확한 조건이 있었습니다. 기존 자료에서 설계한 실험용 후보이며 새 하드웨어에서의 효과는 검증이 필요합니다.

[보정식과 실패 사례](docs/ko/robust.md) · [실험 계획](docs/ko/validation/DISTRIBUTION_PLAN.md) · [비교 요약](results/robust/summary.csv) · [열세 조건 재검산](results/robust/recheck.csv)

## 중점 방식보다 오차가 컸던 62개 조건의 재검증

`src/rounds.py`는 같은 부팅 회차를 공유하는 보드들의 점수가 함께 높아지는지 확인합니다. 극단값이 보이지 않아도 회차별 차이가 뚜렷하면 보정할 수 있습니다. 점수 범위가 넓으면 중앙값과 양끝의 중간값에 주는 비중을 조절합니다. **9회 기준에 적용하며 101회 기준에서는 기존 꼬리 보정을 유지합니다.** 12대씩 같은 균형 배정 순서를 지킨 점수를 입력해 주세요.

```sh
python3 src/rounds.py --scores examples/xmc2016_scores.json --reference 9 --format json
python3 src/rounds.py --view summary
python3 src/rounds.py --view causes --target-rmse 0.4
python3 src/rounds.py --view prior62 --repeat
python3 src/rounds.py --view new-loss
python3 src/rounds.py --view fresh --format csv
```

기존 열세 62개 중 55개에서 중점 방식보다 RMSE가 낮아졌습니다. 7개가 여전히 뒤졌고 다른 278개 중 22개에서 새로 뒤져, **가상 분포 340개 중 중점보다 부정확한 조건이 62개에서 29개로 줄었습니다.** 원본 32개는 중점 대비 28개 개선, 4개 동률이었습니다.

목표 0.4%p에서 XMC2016 상단 확대 시 RMSE는 중점 0.21991%p, 직전 꼬리 보정 0.24854%p, 수정안 0.21019%p였습니다. 다만 절대오차가 목표를 넘은 비율은 중점 7.020%, 수정안 9.918%였습니다. 새 변환 강도로 시험한 168개에서도 11개는 중점이 유리했습니다. 새 칩에서의 독립 검증은 별도로 필요합니다.

[원인 분석과 수정안](docs/ko/rounds.md) · [기존 손실 분해](results/round/causes.csv) · [비교 요약](results/round/summary.csv) · [새 강도 검증](results/round/fresh.csv)

## RMSE와 목표 오차 초과율을 함께 낮출 수 있나요?

직전 회차 보정이 중점 방식에 뒤진 **기존 7개와 신규 22개**를 고정해 비교했습니다. XMC2016에서는 일찍 종료한 표본의 과소추정이 컸고, P6와 RF에서는 불필요한 보정이 오차를 키웠습니다. 측정 대수는 그대로 두고 회차 배정표와 종료 시점에 따라 보정량을 조절했습니다.

| 고정 29개 조건의 평균 | RMSE(%p) | 목표 오차 초과율 |
|---|---:|---:|
| 중점 방식 | 0.084348 | 1.197% |
| 직전 회차 보정 | 0.085426 | 1.620% |
| 점수 전용 보정 | 0.083911 | 1.360% |
| 배정표를 활용한 보정 | **0.081814** | **1.110%** |

배정표를 활용했을 때 직전보다 RMSE는 29개 모두에서 낮아졌습니다. 초과율은 16개에서 낮아졌고 12개에서 같았으며 1개에서 높아졌습니다. **전체 가상 340개 중 중점보다 RMSE가 높은 조건은 17개 남았습니다.** 모두 고정 29개 밖에서 생긴 열세입니다. 같은 칩을 재사용했으므로 다른 칩에서도 효과가 유지되는지는 추가 검증이 필요합니다.

```sh
python3 src/joint.py --view focus29
python3 src/joint.py --view causes --target-rmse 0.2
python3 src/joint.py --view focus29 --sample confirm
python3 src/joint.py --view losses --sample holdout
python3 src/joint.py --scores examples/joint_scores.json --reference 9 --order 3 4 5 7 2 6 8 1 9
```

`--order`는 예제 점수를 얻을 때 사용한 배정표입니다. 직접 측정한 자료에서는 설계 위치 1~9에 실제 배정한 회차 번호를 넣어 주세요. 배정표가 없으면 이 옵션을 생략해 주세요. 12대 균형 배정 순서를 반복한 점수가 필요합니다. 기존 명령과 101회 기준의 보정은 유지했습니다.

[원인 분석과 검증 결과](docs/ko/joint.md) · [고정 29개 비교표](results/joint/focus29.csv) · [전체 요약](results/joint/summary.csv)

## 24대에서 종료한 경우의 보정과 재검증

배정표가 있는 9회 기준에서 24대에 측정이 끝났을 때, 중앙부 점수의 비중과 회차별 추가 보정량을 조절했습니다. 보드 수와 판독 횟수는 그대로입니다.

| 기준 가상 분포 340개 | 평균 RMSE(%p) | 평균 초과율 | 중점 대비 RMSE 열세 | 중점 대비 초과율 열세 |
|---|---:|---:|---:|---:|
| 중점 방식 | 0.111816 | 3.8356% | — | — |
| 직전 배정표 보정 | 0.101181 | 2.8078% | 17 | 23 |
| 24대 종료 보완 | **0.099866** | **2.6945%** | **0** | **7** |

**기존 29개 모두에서 중점보다 낮은 RMSE를 유지했습니다.** 이 29개를 직전 보정과 비교하면 RMSE는 20개에서 낮아지고 9개에서 높아졌습니다. 초과율은 10개에서 낮아지고 18개에서 같았으며 1개에서 높아졌습니다.

추가로 모든 조건을 5만 회씩 비교했을 때 가상 340개에서 중점 대비 RMSE 열세는 20개에서 0개로, 초과율 열세는 28개에서 19개로 줄었습니다. 새 분포 변환 156개에서는 두 평균이 낮아졌지만 초과율 열세가 8개에서 10개로 늘었습니다. 같은 칩으로 배정과 분포를 바꾼 결과입니다.

```sh
python3 src/early.py --view rmse17
python3 src/early.py --view exceed23
python3 src/early.py --view focus29 --sample precision
python3 src/early.py --view new-loss
python3 src/early.py --view losses --sample stress
python3 src/early.py --scores examples/joint_scores.json --reference 9 --order 3 4 5 7 2 6 8 1 9
```

이번 `exceed23`은 직전 배정표 보정에서 발생한 초과율 열세입니다. 앞 단계의 `joint.py --view exceed23`과 11개만 겹칩니다. 배정표를 모르면 `--order`를 생략해 주세요.

[원인 분석과 검증 결과](docs/ko/early.md) · [고정 64개 조건](results/early/focus.csv) · [열세 변화](results/early/transitions.csv) · [전체 요약](results/early/summary.csv)

## 반복 측정 차이와 회차별 집단 분리 검증

같은 조합을 쓴 두 블록의 점수 차이와 지정 회차를 공유한 집단의 분포를 확인해 24대 종료 보정을 조절했습니다. 추가 측정 없이 직전 방식과 비교했습니다.

| 조건 | 중점 대비 RMSE 열세 | 중점 대비 초과율 열세 | 평균 초과율 |
|---|---:|---:|---:|
| 기준 가상 340개 | 0 → 0 | 7 → **3** | 2.6945% → 2.6845% |
| 기존 29개 | 0 → 0 | 2 → **0** | 1.0959% → 1.0848% |
| 비대칭 변환 156개 | 8 → **0** | 10 → **4** | 3.1596% → 3.1242% |

기준 340개 중 직전보다 RMSE가 높아진 경우는 194개입니다. 추가 시드에서 비대칭 변환의 초과율 열세는 10개로 같았습니다. XMC2016을 제외하면 기준과 비대칭 변환 모두 직전보다 두 평균이 소폭 높아졌습니다. 새 칩에서의 검증이 필요해 보완식은 별도 명령으로 제공합니다.

```sh
python3 src/evidence.py --view main7
python3 src/evidence.py --view stress8
python3 src/evidence.py --view stress10
python3 src/evidence.py --sample stress --view new-loss
python3 src/evidence.py --sample recheck --view summary
python3 src/evidence.py --sample curve --view losses
```

[원인 분석과 비교 검증](docs/ko/evidence.md) · [고정 22개](results/evidence/focus.csv) · [전체 요약](results/evidence/summary.csv) · [패널별 비교](results/evidence/panels.csv)

## XMC2016을 제외한 보정 효과와 194개 열세 분석

`evidence`가 `early`보다 RMSE가 높았던 194개 중 165개는 반복 차이를 근거로 기본 보정을 줄인 단계에서 손실이 가장 컸습니다. 새 `transfer`는 종료한 24대의 중앙부 폭과 회차별 집단의 분리 정도에 따라 보정량을 조절합니다. 측정 대수는 그대로입니다.

**XMC2016을 제외한 가상 292개**에서 이전 두 방식보다 평균 RMSE와 목표 초과율이 모두 낮아졌습니다.

| 방법 | 평균 RMSE(%p) | 평균 초과율 |
|---|---:|---:|
| `early` | 0.091249 | 2.0583% |
| `evidence` | 0.091292 | 2.0591% |
| `transfer` | **0.090875** | **2.0371%** |

기준 가상 340개에서 `early` 대비 RMSE 열세는 **194개에서 21개**로 줄었습니다. 기존 193개가 회복됐고 20개가 새로 생겼습니다. 중점보다 낮은 RMSE는 기존 29개를 포함한 340개에서 유지됐습니다. 새 난수로 검증했을 때는 P6 표준편차 2배의 네 목표에서 중점보다 RMSE가 높았습니다. 50만 회로 늘리면 중점보다 낮아졌지만 `evidence`보다 높았습니다. P6의 초과율도 일관되게 개선되지는 않았습니다.

```sh
python3 src/transfer.py --view regressed194
python3 src/transfer.py --view new-loss --against early
python3 src/transfer.py --sample replay --view panels
python3 src/transfer.py --sample radial --view weights
python3 src/transfer.py --sample p6 --view summary
```

[분석과 재현 방법](docs/ko/transfer.md) · [고정 194개](results/transfer/focus.csv) · [전체 요약](results/transfer/summary.csv) · [패널별 비교](results/transfer/panels.csv) · [P6 후속 검사](results/transfer/p6.csv)

## 고분산과 두 봉우리 분포에서 기본 보정 조절하기

24대 종료 시 직전 방식의 기본 보정을 그대로 증폭하면 일부 조건에서 과소추정이 늘었습니다. `damping`은 관측한 점수의 사분위 범위, 표준편차와 양쪽 끝에 점수가 모인 정도를 확인해 기본 보정의 비중을 조절합니다. 추가 측정은 필요하지 않습니다.

기준 가상 340개에서 `early` 대비 **RMSE 열세가 21개에서 5개로, 목표 초과율 열세가 15개에서 6개로** 줄었습니다. 기존 보호 목록 29개를 포함한 340개 전부에서 중점보다 RMSE가 낮았습니다.

| 비교 집합 | 평균 RMSE(%p) | 평균 초과율 |
|---|---:|---:|
| 기준 가상 340개 | 0.099346 → 0.098288 | 2.6529% → 2.5762% |
| 새 난수로 재검증한 P6 52개 | 0.049205 → 0.048867 | 0.07961% → 0.07852% |
| 추가 분포 144개 | 0.132538 → 0.127610 | 5.8329% → 5.4539% |

화살표는 `transfer → damping`입니다. P6 표준편차 2배·목표 0.2%p의 새 100만 회에서 초과가 455건 줄었습니다. 다만 기준 340개 중 직전 `transfer`보다 RMSE가 높은 조건도 110개 있습니다. 같은 공개 칩을 재사용했고 새 기종에서의 검증은 남아 있습니다.

```sh
python3 src/damping.py --view union29
python3 src/damping.py --view focus29
python3 src/damping.py --sample p6 --view controls
python3 src/damping.py --sample p6check --view sd2
python3 src/damping.py --sample trial --view new-loss
python3 src/damping.py --sample peaks --view stages
```

`union29`는 이번 열세 21개와 15개의 합집합이고 `focus29`는 기존 보호 목록입니다. 두 목록은 6개가 겹칩니다.

[원인과 검증 방법](docs/ko/damping.md) · [고정 조건별 결과](results/damping/focus.csv) · [전체 요약](results/damping/summary.csv) · [P6 재검증](results/damping/p6check.csv)

## 종료 후 기존 보정과 분산 조절 보정 중 하나 선택하기

`selector`는 24대에서 측정이 끝나면 중앙부 재계산으로 추정값이 움직인 방향과 양 끝 점수가 전체 폭에 미친 영향을 확인합니다. 같은 관측에서 계산한 `transfer`와 `damping` 중 하나를 사용하며 추가 측정은 없습니다.

기준 가상 340개에서 `transfer` 대비 RMSE 열세는 **110개에서 18개**, 초과율 열세는 **14개에서 5개**로 줄었습니다. RF의 기존 RMSE 열세 97개 중 84개가 우위로 바뀌었고 8개는 동률, 5개는 여전히 열세였습니다.

| 새 난수로 RF 208개를 조건마다 10만 회 검증한 결과 | 평균 RMSE(%p) | 평균 목표 초과율 |
|---|---:|---:|
| 기존 보정 `transfer` | 0.08102316 | 0.760442% |
| 분산 조절 `damping` | 0.08054541 | 0.746942% |
| 자동 선택 `selector` | **0.08052584** | **0.746486%** |

자동 선택으로 직전 방식보다 2,080만 회 중 초과가 95건 줄었습니다. RF m2_a에서는 10건 늘었습니다. 새 가상 340개에서도 평균 두 지표가 낮아졌으나 초과율 감소는 반복 오차에 비해 작았습니다. 같은 칩을 재배정한 결과이므로 새 기종에서의 검증은 남아 있습니다.

```sh
python3 src/selector.py --view rf97
python3 src/selector.py --view changes --against transfer
python3 src/selector.py --sample rfaudit --view uncertainty --against damping
python3 src/selector.py --sample validation --view new-loss --against midpoint
python3 src/selector.py --sample p6audit --view sd2
python3 src/selector.py --scores examples/selector_scores.json --reference 9 --order 1 2 3 4 5 6 7 8 9
```

마지막 명령은 가상 입력 예시입니다. 실제 점수를 사용하실 때는 기록한 배정표를 넣어 주세요. 배정표가 없으면 `--order`를 생략하시면 됩니다.

[원인과 검증 결과](docs/ko/selector.md) · [고정 목록](results/selector/focus.csv) · [RF 추가 검증](results/selector/rfaudit.csv) · [전체 요약](results/selector/summary.csv) · [열세 변화](results/selector/changes.csv)

## 자동 선택 후 남은 오차 줄이기

`refine`은 두 후보의 보정량이 서로 다를 때 첫 회차의 순위, 절사평균과 표본평균의 차이, 양끝 집중도에 따라 선택한 보정량을 조정합니다. 기존 배정표와 종료한 24대의 점수만 사용합니다.

기준 340개에서 `transfer` 대비 **RMSE 열세는 18개에서 1개로, 초과율 열세는 5개에서 0개로** 줄었습니다. RMSE 열세 18개 중 5개는 우위로 바뀌었고 12개는 동률입니다. 새 난수로 같은 340개를 검증했을 때는 각각 24 → 9개, 7 → 1개였습니다.

| 새 검증 집합 | 직전 선택 → 추가 조정, 평균 RMSE(%p) | 평균 목표 초과율 |
|---|---:|---:|
| 가상 340개 | 0.098338 → 0.098103 | 2.586132% → 2.575794% |
| RF 208개 | 0.080651 → 0.080543 | 0.750212% → 0.746837% |
| RF m2_a 52개 | 0.078571 → 0.078348 | 0.718731% → 0.714731% |

RF m2_a에서 `damping` 대비 기존 초과 10건 증가는 같은 배정에서 188건 감소로 바뀌었습니다. 새 520만 회에서도 직전 `selector`보다 초과가 208건 줄었습니다. 새 가상 340개 중 11개는 직전 방식보다 두 지표가 모두 높았습니다. 같은 칩을 재배정한 결과이므로 새 기종에서의 검증은 남아 있습니다.

```sh
python3 src/refine.py --view union21
python3 src/refine.py --sample rfcheck --view m2-high
python3 src/refine.py --sample fresh --view changes --against transfer
python3 src/refine.py --view pooled
python3 src/refine.py --scores examples/refine_scores.json --reference 9 --order 1 2 3 4 5 6 7 8 9
```

[원인과 검증 결과](docs/ko/refine.md) · [고정 목록](results/refine/focus.csv) · [전체 요약](results/refine/summary.csv) · [새 RF 결과](results/refine/rfcheck.csv) · [추가 100만 회 결과](results/refine/pooled.csv)

## 반도체 종류에 따라 보정 규칙을 줄여도 될까요?

XMC·STM32·TalTech를 한 집단씩 빼고 나머지 두 집단에서 기준값과 규칙을 골랐습니다. 같은 칩 50개를 공유하는 TalTech의 P6와 RF 네 구성은 함께 제외했습니다. 가상 328조건에서 집단별로 선택한 조합은 세 집단 모두 평균 RMSE가 조금 올라 두 지표를 동시에 유지하지 못했습니다. XMC의 증가폭은 재배정 표준오차보다 작았습니다.

기존 XMC2015 기준에서 64개 조합을 비교하면 `weak` 하나를 뺀 **다섯 규칙**이 평균을 유지하는 가장 작은 조합입니다. 새 배정에서 세 집단 동일 가중 평균 RMSE는 0.151219 → 0.151215%p, 초과율은 7.141168% → 7.141155%였습니다. 개선은 TalTech에 집중됐고, 기존 `transfer`보다 RMSE가 높은 조건은 5 → 13개로 늘었습니다. 여섯 규칙을 쓰는 `refine`을 유지하고 `compact`는 실험용으로 제공합니다.

```sh
python3 src/compact.py
python3 src/compact.py --view gaps --group TalTech
python3 src/compact.py --view ablations --group macro
python3 src/compact.py --view transfer --group all
python3 src/compact.py --scores examples/compact_scores.json --order 1 2 3 4 5 6 7 8 9
```

[분석과 재현 방법](docs/ko/compact.md) · [사전 검증 계획](docs/ko/validation/COMPACT_PLAN.md) · [훈련과 평가 차이](results/compact/splits.csv) · [규칙별 제거 결과](results/compact/ablations.csv)

## 기종을 몰라도 보정 방식을 선택할 수 있나요?

`route`는 기존 여섯 규칙을 바탕으로 24대에서 측정이 끝났을 때 양끝의 점수 개수와 하단 집중도, 표준오차, 첫 회차 순위를 확인합니다. 기종명과 전체 평균을 입력하지 않아도 됩니다.

새 홀드아웃의 가상 328조건에서 여섯 규칙 대비 평균 RMSE는 0.191550 → 0.191523%p, 평균 목표 초과율은 15.032841% → 15.032183%였습니다. XMC·STM32·TalTech 모두 두 지표를 유지했습니다. RMSE가 낮아진 23개와 초과율이 낮아진 6개는 모두 두 봉우리 변환에서 나왔습니다. 원본 28개에서는 차이가 없었고, 추가 분포에서는 RMSE가 악화된 조건도 있었습니다.

기존 XMC2015 기준으로 직전 배정을 재생했을 때 다섯 규칙으로 바꾸면서 P6에서 생긴 `transfer` 대비 RMSE 열세 8개가 모두 해소됐습니다. 새 배정에서는 같은 8개에서 다섯 규칙도 열세가 없었습니다. 새 반도체에서의 독립 검증은 남아 있습니다.

```sh
python3 src/route.py
python3 src/route.py --against compact
python3 src/route.py --view events
python3 src/route.py --view transfer --sample prior --lane fixed
python3 src/route.py --scores examples/compact_scores.json --order 1 2 3 4 5 6 7 8 9
```

[원인 분석과 검증 결과](docs/ko/route.md) · [사전 계획](docs/ko/validation/ROUTE_PLAN.md) · [집단별 비교](results/route/summary.csv) · [P6의 두 배정](results/route/events.csv)

## 두 봉우리 외의 분포에서도 효과가 있나요?

`shape`는 24대에서 측정이 끝나면 점수가 양끝에 얼마나 모였는지, 중앙부가 얼마나 좁은지 확인해 기존 `route`의 보정량을 조절합니다. 종료 시점은 그대로입니다.

- 개발에 사용한 배정에서 STM32와 추가 분포의 열세 18개가 해소됐습니다. 같은 조건에 새로 배정했을 때는 4개에서 열세가 남았습니다.
- 두 봉우리 변환을 제외한 새 홀드아웃 300개에서 세 집단 평균 RMSE는 **0.19096977 → 0.19093673%p**, 목표 초과율은 **14.811916 → 14.807809%**였습니다. 변화는 STM32에서만 나타났습니다.
- 두 봉우리 28개에서는 직전 방식보다 평균 초과율이 0.00417%p 올랐습니다. 기존 CLI 기본값을 유지하고 새 보정은 아래 명령으로 비교하실 수 있게 했습니다.

```sh
python3 src/shape.py
python3 src/shape.py --view focus --sample fresh
python3 src/shape.py --subset changed --against full
python3 src/shape.py --view repeat
python3 src/shape.py --scores examples/shape_scores.json --order 1 2 3 4 5 6 7 8 9 --target-rmse 0.5
```

[열세 원인과 새 배정 검증](docs/ko/shape.md) · [검증 계획](docs/ko/validation/SHAPE_PLAN.md) · [고정 18개 비교](results/shape/focus.csv) · [추가 10만 회 반복](results/shape/repeat.csv)

## XMC와 TalTech의 추정 오차도 줄어드나요?

새 보정 `margin`은 첫 회차를 포함한 집단의 분산과 절사평균을 확인합니다. 두 번의 새 기종별 홀드아웃에서 `shape`보다 XMC와 TalTech의 평균 RMSE와 목표 초과율이 모두 낮아졌고 STM32 결과는 유지됐습니다.

| 첫 번째 홀드아웃 328개 | 평균 RMSE(%p) | 평균 목표 초과율(%) |
|---|---:|---:|
| XMC 36개 | 0.283031 → 0.255775 | 31.350972 → 25.055139 |
| STM32 32개 | 0.216889 → 0.216889 | 13.088437 → 13.088437 |
| TalTech 260개 | 0.074941 → 0.074925 | 0.629942 → 0.626577 |

TalTech의 변화는 주로 RF에서 나타났으며 개선 폭이 작습니다. 두 배정에서 각각 RMSE가 높아진 조건 2개, 초과율이 높아진 조건 4개가 있었습니다. **개별 추정의 기본값인 XMC2015 고정 기준에서는 결과가 같았습니다.** 아래 예제의 `--train`은 XMC를 제외한 두 집단에서 구한 기준값을 사용합니다.

```sh
python3 src/margin.py
python3 src/margin.py --subset changed
python3 src/margin.py --sample confirm --subset changed
python3 src/margin.py --subset xmc05 --view events
python3 src/margin.py --scores examples/margin_scores.json --order 1 2 3 4 5 6 7 8 9 --target-rmse 0.5 --train STM32+TalTech
```

[원인과 두 배정의 검증 결과](docs/ko/margin.md) · [검증 계획](docs/ko/validation/MARGIN_PLAN.md) · [집단별 수치](results/margin/summary.csv) · [분기별 기여](results/margin/events.csv)

## XMC2015 기준을 고정해도 개선되나요?

24대 종료 시 상단 점수와 첫 회차의 영향을 살피고, 36·48대 종료 시 분포의 비대칭을 반영했습니다. 가상 328개 조건의 세 집단 평균은 세 번의 배정에서 모두 낮아졌습니다. 아래는 추가 배정의 결과입니다.

| XMC2015 고정 기준 | 평균 RMSE(%p) | 평균 목표 초과율(%) | 과거 340개에서 `transfer` 대비 열세(RMSE / 초과율) |
|---|---:|---:|---:|
| 직전 방식 | 0.15182162 | 7.236175 | 1 / 0 |
| 세 규칙 적용 | 0.15136416 | 7.188605 | 1 / 1 |
| 첫 회차 보정 강화 제외 | 0.15181886 | 7.235312 | 1 / 0 |

첫 회차 보정 강화를 빼면 기존 열세 수를 유지하지만 평균 개선 폭도 작아집니다. 기종별 홀드아웃에서 추적한 5개 조건 중 재확인 배정의 XMC 2개에서는 `shape`보다 초과가 각각 1건 많았습니다. 같은 칩의 재배정이므로 새 기종 검증은 남아 있습니다.

```sh
python3 src/residual.py --sample check
python3 src/residual.py --sample check --candidate without_first_gain
python3 src/residual.py --sample confirm --lane holdout --subset focus5 --against shape
```

[종료 대수별 원인과 규칙 제거 결과](docs/ko/residual.md) · [주 검증 계획](docs/ko/validation/RESIDUAL_PLAN.md) · [추가 확인](docs/ko/validation/RESIDUAL_CHECK.md) · [조건별 결과](results/residual/conditions.csv)

## 3번 연구 · 기존 정확도를 유지하면 비용을 얼마나 줄일 수 있나요?

목표 0.4%p에서 기존 적응형 추정의 RMSE와 목표 초과율을 모두 유지하는 조건으로 비용을 최소화했습니다. 보드당 2~9회인 고정 설계 521개와 적응형 후보를 기종별로 비교했습니다. 이전 배정에서 계획을 선택하고 새 배정 두 번에서 각각 5만 회씩 확인했습니다.

| 대상 | 선택한 측정 방식 | 예상 비용 전 → 후 | 절감률 |
|---|---|---:|---:|
| STM32 | 30대에 각 3회 독립 배정 | 1,620,273 → 1,049,862원 | 35.20% |
| XMC2016 | 보드별 마지막 배정 회차에서 부팅 종료 | 1,349,441 → 1,342,670원 | 0.50% |

**STM32의 비교 기준은 같은 9개 날짜에 48대를 확보해 기존 적응형 추정을 실행하는 경우입니다.** 30대 안은 RMSE가 0.283211 → 0.269602%p, 초과율이 15.579 → 13.924%로 낮아졌습니다. 48대를 모두 추정에 쓰는 별도 대조군은 RMSE 0.171571%p로 더 정확합니다. 종료 대수만 결제할 수 있다고 가정하면 기존 예상 비용은 958,481원으로 더 저렴합니다.

XMC는 추정값을 그대로 유지하며 판독 수를 18.36% 줄였습니다. 구매비가 그대로여서 총비용 감소 폭은 작습니다. 101회를 전부 보존해야 하면 절감액은 0원입니다. TalTech는 원화 단가가 없어 판독 수만 비교했습니다. 모두 공개 기록을 이용한 모의실험입니다.

```sh
python3 src/efficiency.py
python3 src/efficiency.py --chip STM32 --view split
python3 src/efficiency.py --chip XMC2016 --scenario owned
python3 src/efficiency.py --chip STM32 --view schedule --seed 42
```

[비용과 정확도 공동 최적화](docs/ko/efficiency.md) · [검증 계획](docs/ko/validation/EFFICIENCY_PLAN.md) · [비용 비교표](results/efficiency/validation.csv) · [정확도 비교표](results/efficiency/accuracy.csv)

## 4번 연구 · 일찍 멈춰도 95% 구간이 기준값을 포함하나요?

기존 추정값에 표준오차의 1.96배를 더하고 뺀 구간은 조기 종료 후 95%를 일관되게 유지하지 못했습니다. XMC2016에서 목표 0.4%p로 48대 전에 끝난 71,244건의 결과입니다. 기준값은 전체 보드의 9회 평균 비트 불일치율입니다.

| 구간을 정하는 방식 | 실제 포함률 | 포함률의 95% 윌슨 구간 | 평균 전체 폭 |
|---|---:|---:|---:|
| 기존 추정값 ± 1.96 표준오차 | 88.851% | 88.618~89.080% | 0.968%p |
| 같은 패널에서 종료 대수를 합쳐 보정 | 92.941% | 92.751~93.127% | 0.616%p |
| 같은 패널에서 종료 대수별로 보정 | **94.948%** | **94.785~95.107%** | **0.634%p** |

7개 패널과 4개 목표를 조합해 조건별로 5만 회씩 두 번 검증했습니다. **조기 종료만** 집계했을 때 포함률의 95% 윌슨 구간 전체가 사전에 정한 94.5~95.5% 안에 든 조건은 순서대로 8개, 22개, 27개였습니다. 48대까지 포함하면 8개, 28개, 28개입니다. STM32 목표 0.2%p에서는 조기 종료가 71건뿐이어서 전체 폭을 대신 썼고 52건만 포함했습니다.

보정에는 같은 패널의 알려진 기준값이 필요합니다. 평가할 기종을 제외하고 다른 기종에서 구간 폭을 정하면 전체 시행 기준 28개 조건 모두 허용 범위를 벗어났습니다. 새 칩에 95%를 보장할 수 없습니다.

```sh
python3 src/intervals.py --view overview
python3 src/intervals.py --view early --chip XMC2016 --target-rmse 0.4
python3 src/intervals.py --view stops --chip STM32 --target-rmse 0.2 --method by_stop
python3 src/intervals.py --view cost --chip STM32
```

[검증 결과와 CLI 사용법](docs/ko/intervals.md) · [고정한 검증 계획](docs/ko/validation/INTERVAL_PLAN.md) · [전체 시행](results/intervals/coverage.csv) · [조기 종료와 대수별 결과](results/intervals/stops.csv)

## 4번 후속 · 다른 기종과 드문 조기 종료에서도 95%에 가까운가요?

**STM32의 드문 조기 종료는 기존 측정량을 유지하면서 개선했습니다.** 목표 0.2%p에서 처음에는 71건 중 52건만 기준값을 포함했습니다. 같은 패널 기록을 다시 배정해 24·36대에서 멈춘 사례를 별도로 모으고, 과대 추정이 잦은 만큼 구간을 아래로 더 넓혔습니다.

| 같은 조기 종료 238,523건에서 비교 | 포함률 | 평균 폭 |
|---|---:|---:|
| 기존 통합 폭 | 67.483% | 0.650%p |
| 종료 대수별 대칭 구간 | 94.942% | 1.172%p |
| 종료 대수별 방향을 반영한 구간 | **95.026%** | **0.896%p** |

**기종을 통째로 제외했을 때 기존 점수만으로는 문제가 남았습니다.** 훈련 패널의 최대 배수와 중앙 배수 모두 0/28개를 통과했습니다. 전체 보드와 회차 쌍에서 독립적으로 288쌍을 추출하고 그 검증 평균에 구간을 붙이면 별도 재확인에서 7개 패널 모두 허용 범위에 들었습니다. 조기 종료만 보면 27/28개, 종료 대수별로는 38/43개였습니다.

독립 검증은 중복 포함 576개 기록을 요청합니다. XMC2016은 평균 약 124대, STM32는 약 81대의 기록이 필요합니다. 기존 48대 한도에서 같은 효과를 얻을 수 있다고 해석하기 어렵습니다. 새 기종의 실측 일반화도 아직 확인하지 못했습니다.

```sh
python3 src/interval_extension.py --view diagnosis --target-rmse 0.4
python3 src/interval_extension.py --view rare --target-rmse 0.2
python3 src/interval_extension.py --view audit --method cf_288
python3 src/interval_extension.py --view cost --size 288
```

[원인과 재검증 결과](docs/ko/interval_extension.md) · [기종 비교](results/interval_extension/coverage.csv) · [희소 조건](results/interval_extension/rare.csv) · [후보 선택 후 재확인](results/interval_extension/audit.csv)

## 3·4번 결합 · 기존 측정과 합쳐 48대 안에서 95% 구간을 얻을 수 있나요?

**STM32의 고정 설계는 추가 판독 없이 세 목표 모두 통과했습니다.** 목표 0.4%p에서 기존 30대 × 3회 기록을 그대로 쓰면 총비용은 1,049,862원이고, 30만 회 재배정에서 포함률은 95.164%였습니다. 기존 적응형 종료와 점추정도 그대로 유지했습니다.

| STM32 목표 0.2%p의 조기 종료 238,523건 | 포함률 | 평균 폭 | 평균 추가 비용 |
|---|---:|---:|---:|
| 기존 패널의 방향별 보정 | 95.026% | 0.896%p | 0원 |
| 공통 40대 × 8회 | 73.104% | 0.641%p | 68,007원 |
| 종료와 독립적으로 추출한 8쌍 | 95.154% | 2.980%p | 3,439원 |

같은 패널의 보정표가 있으면 기존 방식을 권합니다. 8쌍은 별도 검증 평균을 사용하며 XMC에서는 전체 포함률이 68.011%에 그쳤습니다.

**기종을 제외하고 고른 설계는 전체 28개 조건 중 24개, 조기 종료만 보면 22개를 통과했습니다.** 처음 실패한 XMC를 살펴본 뒤 보드 수를 늘린 46대 × 7회는 각각 28개, 23개였습니다. 28개는 7개 패널과 4개 목표의 조합이며 전체 결과는 네 목표가 같은 표본을 공유합니다. 통과 기준은 포함률의 95% 윌슨 구간 전체가 94.5~95.5% 안에 드는 경우입니다. 새 기종의 모든 종료 조건에서 95%를 유지하는 방법은 아직 확인하지 못했습니다.

```sh
python3 src/budget48.py --view cost --chip XMC2016 --target-rmse 0.4
python3 src/budget48.py --view coverage --method calendar
python3 src/budget48.py --view early --method holdout
python3 src/budget48.py --view rare --method reserve_8
python3 src/budget48.py --view rare-check
```

[비용 비교와 재현 방법](docs/ko/budget48.md) · [고정한 계획](docs/ko/validation/BUDGET48_PLAN.md) · [기종별 포함률](results/budget48/coverage.csv) · [추가 비용](results/budget48/cost.csv) · [사후 분석](results/budget48/sensitivity.csv)

## 48대 후속 · 조기 종료에서 미달한 다섯 조건을 개선했나요?

**같은 패널 보정표를 쓰면 다섯 조건이 두 번의 새 배정에서 모두 통과했습니다.** 기존 종료와 점추정을 유지하면서 종료 대수별로 극단값을 제외한 평균과 양쪽 오차 순위로 구간을 계산했습니다. 직전의 방향별 보정도 다섯 조건을 통과했습니다. 두 방식 모두 기존 기록을 사용해 추가 측정비가 0원이며 새 구간의 평균 폭은 기존 방향별 보정보다 6.1~71.6% 좁았습니다. 보정표를 처음 만들기 위한 자료 확보 비용은 별도입니다.

| 조기 종료 | 46대 × 7회 | 같은 패널의 새 구간 | 보정표 없이 기존 날짜 기록 활용 |
|---|---:|---:|---:|
| XMC2016 목표 0.4·0.3·0.2%p | 90.96~94.26% | 94.95~95.04% | 해당 없음 |
| STM32 목표 0.3%p | 93.21% | 95.09% | 94.91% |
| STM32 목표 0.2%p 별도 희소 표집 | 79.89% | 95.03% | 95.16% |

일반 배정만 보면 조기 종료 통과 수가 23/28개에서 27/28개로 늘었습니다. STM32 목표 0.2%p는 일반 배정에서 490건뿐이어서 별도 238,957건으로 확인했습니다. 나머지 23개 조건의 방식과 비용은 그대로입니다.

XMC 독립 8쌍은 큰 불일치가 발생한 회차를 놓쳐 표본 평균과 표준편차가 함께 작아졌습니다. 새 60만 회에서 t 구간은 67.97%, 같은 패널로 보정하면 95.05%, 2015년 자료로만 보정하면 81.32%였습니다. **새 기종에 같은 포함률을 보장할 수 없습니다.**

```sh
python3 src/conditional48.py --view focus
python3 src/conditional48.py --view pairs
python3 src/conditional48.py --view rare-cost
python3 src/conditional48.py --view precision --target-rmse 0.2 --stop 36
```

[원인 분석과 사용법](docs/ko/conditional48.md) · [일반 배정](results/conditional48/coverage.csv) · [희소 종료](results/conditional48/rare_coverage.csv) · [비용 비교](results/conditional48/cost.csv) · [추가 확인](results/conditional48/precision.csv)

## 예산별 측정 설계

`optimize`는 기본 설정에서 STM32의 판독 기록을 최대 144개까지 분석합니다. 예산은 원 단위로 입력하세요. `XMC2015`와 `XMC2016`은 같은 기종에서 서로 다른 해에 수집한 자료입니다. 칩 이름은 대소문자를 구분하지 않습니다.

```sh
python3 puf.py optimize --chip XMC2016 --budget 2000000 --owned 6 --reads 120
python3 puf.py optimize --budget 1000000 --design shared --setup-min 120
python3 puf.py optimize --budget 1000000 --board-price 29000 --hourly 22000 --staff-pct 10 --equipment-hour 2000
python3 puf.py optimize --budget 1500000 --format json > best.json
python3 puf.py optimize --budget 1000000 --top 0 --format csv > candidates.csv
python3 puf.py compare --all-windows --format csv > comparison.csv
```

- `--reads`로 분석할 판독 수의 상한을 2~144 사이로 지정합니다. `--exact`를 함께 사용하면 지정한 수만큼 정확히 분석합니다.
- `--design`에는 `all`, `shared`, `independent`, `balanced` 중 하나를 지정합니다. 측정 회차 9개를 모두 사용하면 세 방식의 결과가 같으므로 해당 조합은 한 번만 표시합니다.
- `--config my.json`으로 `cost_inputs.json`의 일부 설정을 변경할 수 있습니다. 예를 들어 `my.json`에 `{"owned_boards":12,"setup_min":45,"fixed_overhead":50000}`을 입력하세요. 명령줄에서 지정한 옵션이 설정 파일보다 우선합니다.
- 결과는 표, CSV 또는 JSON 형식으로 표준 출력에 표시합니다. 실행할 때마다 미리 계산한 설계별 평균제곱근오차(RMSE)와 입력한 비용 조건을 바탕으로 최적 조합을 선택합니다.
- 종료 코드는 성공 시 `0`, 가능한 조합이 없을 때 `1`, 옵션이 잘못된 경우 `2`입니다. `--chip all`을 사용하면 한 자료에서라도 가능한 조합이 있을 때 `0`을 반환합니다.

## 9회 기준 측정 설계 결과

판독 기록을 총 144개로 맞추고 회차 쌍을 균등하게 배정했습니다. STM32에서는 **72대 × 2회**일 때 추정 오차가 가장 작았습니다. XMC의 경우 두 해 모두 주 분석 구간에서 **48대 × 3회**일 때 추정 오차가 가장 작았습니다.

72대 × 2회 조건에서 회차별 작업량을 맞춘 대조군과 비교했을 때, 회차 쌍을 균등하게 배정하면 RMSE가 STM32에서 4.4806%, XMC 2015년 자료에서 0.0227%, 2016년 자료에서 0.1015% 감소했습니다.

STM32에서는 측정 날짜를, XMC에서는 재부팅 순번을 기준으로 회차를 구분했습니다. 결과를 해석할 때 이 차이를 고려해 주세요. 이 도구는 측정 설계의 추정 오차를 비교하며, 개별 보드의 상태나 인증 성공률을 판정하지 않습니다.

[독창성 검토](docs/ko/novelty.md) · [비용 출처와 가정](docs/ko/cost.md) · [수식과 검증](METHODS.ko.md)

## 전체 실험 재계산

기본 CLI는 추가 패키지 없이 실행할 수 있습니다. 집계표에서 이론값을 다시 계산하고 모의 표집을 수행하려면 NumPy가 필요하며, 그래프를 생성하려면 Matplotlib이 필요합니다. 전체 실험은 Python 3.12.2, NumPy 1.26.4, Matplotlib 3.9.2 환경에서 확인했습니다. 기본 CLI는 Python 3.15에서도 확인했습니다.

```sh
python3 -S -m unittest discover -s tests -p test_cli.py -v
python3 -S -m unittest discover -s tests -p test_boot.py -v
python3 -S -m unittest discover -s tests -p test_correction.py -v
python3.12 -B -S -m unittest discover -s tests -p test_taltech.py -v
python3.12 -B -S -m unittest discover -s tests -p test_guard.py -v
python3.12 -B -S src/guard_study.py
python3.12 -B -S -m unittest discover -s tests -p test_relative.py -v
python3.12 -B -S src/relative_study.py
python3.12 -B -S -m unittest discover -s tests -p test_intervals.py -v
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python src/analyze.py
.venv/bin/python src/replicate.py
.venv/bin/python src/export_boot.py
.venv/bin/python src/export_correction.py
.venv/bin/python src/diagnostics.py
.venv/bin/python src/cost.py
.venv/bin/python src/plots.py
.venv/bin/python src/compare_plots.py
.venv/bin/python -m unittest discover -s tests -v
```

위 명령어를 실행하면 `data/xmc/boot_pairs.csv`, `data/correction.json`, `examples/`, `results/`와 `figures/`의 파일이 갱신됩니다. 2026년 12월 17일에 추가한 4번 연구의 재계산 명령은 [구간 검증 문서](docs/ko/intervals.md)에 있습니다.

## 원자료부터 다시 만들기

저장소에 포함된 집계표로 실험을 재현하실 때는 이 단계를 생략하셔도 됩니다. 원자료부터 다시 만들려면 네트워크 연결과 `curl`이 필요하며, XMC 압축 파일 조각을 이어 읽을 때는 `cat`을 사용합니다. 약 4.8GB의 원자료를 내려받으므로 실행 전에 데이터 제공처의 이용 조건을 확인해 주세요.

```sh
python src/prepare.py --download
python src/check_raw.py
python src/reduce_xmc.py --year 2015 --download
python src/reduce_xmc.py --year 2016 --download
```

[STM32 원본](https://doi.org/10.5281/zenodo.7529513)의 MD5 해시를 공개된 값과 대조했습니다. 각 날짜 쌍에서 같은 메모리 주소의 비트를 비교한 결과, 전체 불일치 수는 93,262,192개였습니다. 보드 84대 모두에서 이 방식으로 구한 불일치 수가 비트 위치별 빈도로 다시 계산한 값과 일치했습니다.

[TUM 원본](https://www.ce.cit.tum.de/en/eisec/mitarbeiter/florian-wilde/publication-downloads/)은 압축 파일 조각별로 SHA-256 해시를 확인했습니다. 이미 내려받은 `.bin` 파일이 있으면 `src/reduce_xmc.py`의 `--raw` 옵션으로 해당 폴더를 지정하세요.

## 데이터와 산출물

- `data/pair_counts.csv`에는 익명 처리한 보드별로 날짜 쌍마다 비트가 다른 횟수를 집계했습니다. `data/xmc/`의 NPZ 파일에는 두 해의 13개 구간별 불일치 수, 원본 길이를 유지한 주 구간 검산표, 101회 전체 집계가 들어 있습니다. 원본 패턴과 실제 보드 ID는 포함하지 않았습니다.
- `results/`의 `replication.csv`, `replication_details.csv`, `replication_mc.csv`에서 각각 29개 분석 조건의 요약, 522개 세부 배분 결과, 50개 모의 표집 검산 결과를 확인할 수 있습니다. `pair_effect.csv`에는 효과 분해 결과를, `equal_N.csv`에는 전체 보드 수를 맞춘 비교 결과를 담았습니다.
- 오프라인 CLI는 `results/cost_candidates.csv`를 입력으로 사용합니다. 같은 폴더의 `cost_winners.csv`에는 기본 예산별 최적 조합을, `cost_cases.csv`에는 비용 가정에 따른 민감도를, `cost_frontier.csv`에는 예산 상한을 높일 때 오차가 줄어드는 지점을 정리했습니다. `base_blocks.csv`에서는 균형 배정표를 구성하는 최소 단위를 확인할 수 있습니다.
- `docs/crossref_queries.csv`와 `docs/crossref_screen.csv`에는 검색식, 논문 제목, DOI 기준 중복 제거 기록을 담았습니다. `src/literature.py`를 실행하면 두 파일을 갱신하며, 이때 인터넷 연결이 필요합니다.
- `pp`는 퍼센트포인트, `pp2`는 퍼센트포인트의 제곱, `pct`는 백분율을 뜻합니다. 최적 조합은 현재 자료에서 비교한 후보에 한해 유효합니다.

## 인용과 한계

S. Vinagrero 외, [Scientific Data 10, 333 (2023)](https://doi.org/10.1038/s41597-023-02225-9), Zenodo v1.0.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). F. Wilde, [CS2 2017](https://doi.org/10.1145/3031836.3031839), TUM PQAS 2015/2016.

Z. Ul Abideen 외, [Impact of Orientation on the Bias of SRAM-Based PUFs](https://doi.org/10.1109/MDAT.2023.3322621). [TalTech 공개 측정 자료](https://github.com/Centre-for-Hardware-Security/TALTECH-PUF/tree/73ad07da9b7459c562111cca17737d14a509f3ce)에서 추출한 집계와 분석 방법은 [외부 검증 보고서](docs/ko/taltech.md)에 정리했습니다.

자료 변환 과정은 `METHODS.ko.md`에 정리했습니다. 자료 제공자는 이번 분석 결과에 대한 해석을 검토하지 않았습니다. 이 연구는 공개 자료를 재분석해 후속 실측의 표본을 설계하는 방법을 보여 줍니다.
