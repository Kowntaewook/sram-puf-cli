# 실험 보고서

[프로젝트 안내](../../README.ko.md) · [수식과 재현 명세](../../METHODS.ko.md) · [검증 계획](validation/README.md) · [English](../en/README.md)

가장 최근 비교는 [반복 측정에 필요한 과거 기록 줄이기](lean48.md)에서 확인하실 수 있습니다. 이전 실험은 연구 순서대로 정리했습니다. 명령은 저장소 최상위에서 실행해 주세요.

## 연구 설계와 자료

- [선행연구 대조와 독창성 판단](novelty.md)
- [원화 비용 모델과 단가 근거](cost.md)
- [첫 부팅 기록 선택과 보드 단위 조기 종료](boot.md)
- [조기 종료 후 언제 보정할까요?](correction.md)
- [TalTech 칩 50개에서 검증한 SRAM PUF 추정 오차](taltech.md)

## 분포 변화에 따른 점추정 보정

- [TalTech에서 보정이 실패한 이유와 자동 보류 실험](guard.md)
- [평균을 옮겨도 보정 판단이 유지되는가](relative.md)
- [분산과 분포 모양이 달라져도 보정이 유효한가요?](robust.md)
- [중점 방식보다 부정확했던 62개 조건은 어떻게 달라졌나요?](rounds.md)
- [조기 종료 후 RMSE와 목표 오차 초과율을 함께 줄일 수 있나요?](joint.md)
- [24대에서 측정을 마쳤을 때의 보정과 두 가지 오차 비교](early.md)
- [반복 차이와 회차별 집단 분리로 24대 종료 보정 검증하기](evidence.md)
- [XMC2016을 빼도 보정 효과가 남는지 확인했습니다](transfer.md)
- [고분산과 양끝 집중에 따른 24대 종료 보정](damping.md)
- [24대 종료 후 두 보정 중 하나 선택하기](selector.md)
- [24대 종료 후 보정량을 조정하면 남은 열세가 줄어드나요?](refine.md)

## 규칙 제거와 기종 홀드아웃

- [반도체 집단별 홀드아웃과 보정 단순화](compact.md)
- [반도체가 달라질 때 종료 표본으로 보정 규칙 고르기](route.md)
- [STM32와 추가 분포의 열세를 추적한 종료 표본 보정](shape.md)
- [XMC와 TalTech의 종료 표본 보정 검증](margin.md)
- [SRAM PUF의 종료 대수별 추정 오차 분석](residual.md)

## 측정 비용과 포함률

- [기존 추정 정확도를 유지하는 측정 비용 최소화](efficiency.md)
- [조기 종료 후 95% 구간은 얼마나 자주 맞았나요?](intervals.md)
- [기종을 바꾸거나 드물게 일찍 멈추면 95% 구간이 어긋나는 이유](interval_extension.md)
- [최대 48대에서 95% 구간을 얻으려면 얼마나 더 측정해야 하나요?](budget48.md)
- [조기 종료 다섯 조건과 XMC 8쌍의 포함률을 다시 검증했습니다](conditional48.md)
- [측정 대상의 보정표 없이 조기 종료 후 포함률을 검증했습니다](portable48.md)
- [48대 한도에서 측정비를 유지하며 신뢰구간 폭 줄이기](precision48.md)
- [XMC 연도 변화와 UNO 특이 기록 위치에 따른 포함률](transfer48.md)
- [연속 부팅과 온도 표기 없는 UNO 검증](balance48.md)
- [연속 부팅의 편향 보정](center48.md)
- [XMC 종료 대수별 편향과 추가 부팅 구간의 포함률](tail48.md)
- [XMC 종료 후 절대 편향과 RMSE](moment48.md)
- [XMC 연도·부팅 구간 홀드아웃 편향 분석](stable48.md)
- [XMC 종료 후 구간 폭과 추정 오차 감소](narrow48.md)
- [새 부팅 구간의 XMC 추정 오차](bridge48.md)
- [XMC 연도별 편향과 구간 폭 보정](scale48.md)
- [XMC 조건별 구간 폭과 연도 제외 편향 증가 세 조건](local48.md)
- [XMC 중앙값 편차 제한과 절대 오차 예측](trim48.md)
- [XMC 편향 가중치와 목표별 구간 보정](guard48.md)
- [XMC 연도 간 전이와 편향 증가 일곱 조건](fold48.md)
- [XMC 연도 제외와 공통식의 오차 제어](paired48.md)
- [XMC 학습 구간 누락과 종료 대수별 편향 검증](resilient48.md)
- [XMC 혼합식과 신규 보정식 자동 선택](switch48.md)
- [XMC 추정식 선택 정확도와 학습·평가 격차](rank48.md)
- [XMC 잔차 보정과 독립 SRAM 검증](residual48.md)
- [종료 대수별 포함률과 최대 RMSE 격차](strata48.md)
- [XMC 분산 억제와 제조사 정보 없는 외부 구간 추정](variance48.md)
- [칩 구성이 바뀔 때의 절대 편향과 RMSE](shift48.md)
- [희소 종료와 칩 구성 변화에 따른 편향 보정](response48.md)
- [보정 강도를 낮춘 뒤의 절대 편향과 RMSE](joint48.md)
- [구간 폭 축소와 외부 추정 오차](taper48.md)
- [조기 종료 후의 편향·분산과 비대칭 구간](margin48.md)
- [조기 종료 후 마지막 보정의 자동 선택](select48.md)
- [칩 구성 제외 검증과 보정 방향 조절](shrink48.md)
- [중간 점수 칩을 뺀 구성에 대한 의존도](pool48.md)
- [자연 종료와 48대 종료 편향](natural48.md)
- [칩 구성을 제외한 보정식 재학습](robust48.md)
- [보정량 제한과 구간 폭 검증](range48.md)
- [IoT-LAB M3 보드 154대 독립 검증](m3_48.md)
- [M3의 저분산 편향과 보정 자동 선택](drift48.md)
- [36대 희소 종료의 선택 편향 보정](selective48.md)
- [자연 종료와 대수별 오차의 공동 개선](align48.md)
- [학습에서 제외한 기록 구간의 추정](order48.md)
- [36대 종료의 분산과 첫 기록을 포함한 구간의 편향](band48.md)
- [분산을 조정하지 않은 원본 기록의 추정](native48.md)
- [반복 측정에 필요한 과거 기록 줄이기](lean48.md)
