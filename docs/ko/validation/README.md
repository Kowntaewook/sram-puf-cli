# 검증 계획

[실험 보고서](../README.md) · [English](../../en/validation/README.md)

이 문서들은 [검증용 원본](../../../validation/)을 언어별로 정리한 자료입니다. 실험을 재현할 때는 기존 경로와 검증 해시를 사용합니다. 각 문서에서 원본을 확인하실 수 있습니다.

## 외부 자료와 분포 변화

- [TalTech 외부 검증 사전 계획](TALTECH_PROTOCOL.md)
- [분산과 분포 형태 변화 실험의 고정 조건](DISTRIBUTION_PLAN.md)
- [회차 배정과 분포 변화에 따른 보정 비교 계획](ROUND_PLAN.md)
- [넓은 표본 범위에서 양끝의 영향 재조정](BALANCED_PLAN.md)
- [RMSE와 목표 오차 초과율의 동시 비교 계획](JOINT_PLAN.md)
- [종료 대수에 따른 후속 비교](JOINT_REFINEMENT.md)
- [첫 종료 시점의 보정과 고정 집합 평가](EARLY_PLAN.md)
- [반복 차이와 회차 집단 분리를 이용한 보정 검증 계획](EVIDENCE_PLAN.md)
- [XMC2016을 제외한 패널에서의 보정 검증 계획](TRANSFER_PLAN.md)
- [분산과 양끝 집중을 반영한 기본 보정 검증 계획](DAMPING_PLAN.md)
- [보정 자동 선택 검증 계획](SELECTOR_PLAN.md)
- [선택 후 보정량 조정 검증 계획](REFINE_PLAN.md)

## 기종 홀드아웃과 잔여 오차

- [기종별 홀드아웃과 마지막 보정 규칙 제거 계획](COMPACT_PLAN.md)
- [관측값에 따른 보정 선택 검증 계획](ROUTE_PLAN.md)
- [종료 표본의 모양에 따른 보정 검증 계획](SHAPE_PLAN.md)
- [기종별 잔여 오차를 줄이기 위한 검증 계획](MARGIN_PLAN.md)
- [종료 대수별 잔여 오차와 고정 기준 검증 계획](RESIDUAL_PLAN.md)
- [첫 회차 보정 강화 제거안의 추가 확인](RESIDUAL_CHECK.md)

## 비용과 불확실성

- [비용 최소화와 기존 정확도 유지 검증 계획](EFFICIENCY_PLAN.md)
- [조기 종료 후 95% 구간의 포함률 검증 계획](INTERVAL_PLAN.md)
- [기종 전이와 희소 종료의 95% 구간 재검증 계획](INTERVAL_EXTENSION_PLAN.md)
- [STM32 0.4%p에서 48대 종료의 추가 정밀도 점검](INTERVAL_RARE_CHECK.md)
- [독립 쌍 검증 후보 선택 후의 재확인](INTERVAL_AUDIT_CHECK.md)

## 48대 한도 내 검증

- [측정 비용과 포함률을 함께 평가하는 48대 실험 계획](BUDGET48_PLAN.md)
- [최초 48대 평가 후의 민감도 분석](BUDGET48_CHECK.md)
- [48대 안에서 조기 종료 구간을 보완하는 평가 계획](CONDITIONAL48_PLAN.md)
- [XMC 36대 종료의 추가 정밀도 확인](CONDITIONAL48_CHECK.md)
- [측정 패널의 보정표를 사용하지 않는 구간의 최초 평가 계획](PORTABLE48_PLAN.md)
- [최초 결과를 확인한 뒤의 후속 검증 계획](PORTABLE48_FOLLOWUP.md)
- [추가 비용을 낮춘 후보 재확인](PORTABLE48_BUDGET.md)
- [같은 측정 비용에서 구간 폭 줄이기](PRECISION48_PLAN.md)
- [종료 대수와 온도 쌍에 따른 후속 비교](PRECISION48_FOLLOWUP.md)
- [기존 측정비에서 연도 전이와 종료 대수별 검증](TRANSFER48_PLAN.md)
- [연속 부팅과 신뢰하기 어려운 온도 표기](TRANSFER48_FOLLOWUP.md)
- [연속 부팅과 온도 표기 없는 보드 표본](BALANCE48_PLAN.md)
- [연속 부팅 구간 중심의 편향](CENTER48_PLAN.md)
- [XMC 종료 대수와 큰 표본 변동에 따른 보정](TAIL48_PLAN.md)
- [포함률 하한을 두고 종료 후 편향과 RMSE 줄이기](MOMENT48_PLAN.md)
- [구간 폭을 고정한 XMC 연도·부팅 구간 제외 검증](STABLE48_PLAN.md)
- [두 오차가 함께 증가한 XMC 조건에서의 중심과 구간 폭](NARROW48_PLAN.md)
- [새로운 부팅 구간에서 XMC 추정 중심 검증](BRIDGE48_PLAN.md)
- [XMC 연도 제외와 구간 폭 보정](SCALE48_PLAN.md)
- [XMC 조건별 구간 폭과 연도 제외 편향 증가 세 조건](LOCAL48_PLAN.md)
- [XMC 중앙값 편차 제한과 절대 오차 예측](TRIM48_PLAN.md)
- [XMC 편향 가중치와 목표별 구간 보정](GUARD48_PLAN.md)
- [XMC 연도 간 전이와 편향 증가 일곱 조건](FOLD48_PLAN.md)
- [XMC 연도 제외 포함률 후속 검증](FOLD48_FOLLOWUP.md)
- [XMC 오차와 구간 폭 짝비교 검증](PAIRED48_PLAN.md)
- [XMC 연도 제외 오차와 폭의 후속 검증](PAIRED48_FOLLOWUP.md)
- [XMC 학습 구간 누락 검증](RESILIENT48_PLAN.md)
- [XMC 검증 추정식 자동 선택 계획](SWITCH48_PLAN.md)
- [XMC 추정식 선택 정확도 검증 계획](RANK48_PLAN.md)
- [XMC 잔차 보정과 독립 SRAM 검증 계획](RESIDUAL48_PLAN.md)
- [종료 대수별 포함률과 최대 RMSE 격차 계획](STRATA48_PLAN.md)
- [외부 종료 대수별 검증 계획](STRATA48_EXTERNAL.md)
- [XMC 종료별 포함률과 분산 제어](VARIANCE48_PLAN.md)
- [제조사 정보 없는 외부 구간 검증](VARIANCE48_EXTERNAL.md)
- [낮은 점수의 칩 비중에 대한 민감도](VARIANCE48_MIXTURE.md)
- [XMC 동시 악화 8개 재검증](SHIFT48_PLAN.md)
- [고정된 과거 비율 없이 칩 구성 변화 검증](SHIFT48_MIXTURE.md)
- [상단 점수 칩 제거 후 후속 검증](SHIFT48_FOLLOWUP.md)
- [관측 범위 제한 제거 실험](SHIFT48_ABLATION.md)
- [XMC의 마지막 보정 크기를 반영하는 검증](RESPONSE48_PLAN.md)
- [외부 동시 악화 19개에 대한 비교](RESPONSE48_EXTERNAL.md)
- [기존 칩 구성에서 얻은 개선을 유지하기 위한 검증](RESPONSE48_STABLE.md)
