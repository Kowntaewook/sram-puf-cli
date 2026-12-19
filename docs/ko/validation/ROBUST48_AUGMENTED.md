# 새로 구성한 학습 표본으로 보정식 고정

[English](../../en/validation/ROBUST48_AUGMENTED.md) · [검증 원본](../../../validation/ROBUST48_AUGMENTED.md) · [실험 결과](../robust48.md)

검증용 배정과 분리해 50가지 학습 구성을 만듭니다. 흔한 종료에는 계수를 공유하고 희소 종료에는 고정 이동량을 씁니다. 기울기 조합마다 분포 계수 44개를 다시 학습합니다. 같은 배정에서 natural, guard, 첫 후보와 비교합니다. 이전에 살펴본 칩 기록을 재사용합니다.
