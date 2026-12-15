# SRAM PUF 측정 설계와 비용 최적화 · CLI

공개 STM32와 XMC4500의 기록으로 한정된 판독 수와 원화 예산을 어떻게 배분할지 비교한다. 2026년 12월 16일 작성한 연구용 재분석이다. 개인 장비, 계정, 인터넷 연결 없이 Python 표준 라이브러리로 실행할 수 있다. 권장 Python은 3.11 이상이다.

## 바로 실행

저장소를 복제한 뒤 puf.py가 있는 폴더에서 실행한다.

```sh
python3 puf.py compare
python3 puf.py optimize --budget 1000000
python3 puf.py optimize --budget 1000000 --exact --top 1
python3 puf.py optimize --chip all --budget 1500000 --top 1
python3 puf.py optimize --help
```

기본값은 STM32와 분석 수 최대 144회다. 예산은 원 단위다. XMC2015와 XMC2016은 같은 기종의 두 수집 캠페인이다. 칩 이름은 대소문자를 구분하지 않는다.

```sh
python3 puf.py optimize --chip XMC2016 --budget 2000000 --owned 6 --reads 120
python3 puf.py optimize --budget 1000000 --design shared --setup-min 120
python3 puf.py optimize --budget 1000000 --board-price 29000 --hourly 22000 --staff-pct 10 --equipment-hour 2000
python3 puf.py optimize --budget 1500000 --format json > best.json
python3 puf.py optimize --budget 1000000 --top 0 --format csv > candidates.csv
python3 puf.py compare --all-windows --format csv > comparison.csv
```

- --reads는 2~144 사이의 분석 수 상한이다. --exact를 함께 주면 그 수를 모두 사용한다.
- --design은 all, shared, independent, balanced 중 하나다. 9회를 모두 쓰는 조합은 세 방식이 똑같아서 한 번만 표시한다.
- --config my.json으로 cost_inputs.json의 일부 값을 덮어쓴다. 예를 들어 `{"owned_boards":12,"setup_min":45,"fixed_overhead":50000}`을 쓸 수 있다. 개별 옵션이 설정 파일보다 우선한다.
- 표준 출력은 표·CSV·JSON을 지원한다. 종료 코드는 성공 0, 가능한 조합 없음 1, 잘못된 옵션 2다. all은 하나라도 가능하면 0이다. 결과는 미리 계산한 설계별 RMSE에 새 비용을 적용해 매번 다시 선택한다.

## 주요 결과

분석 기록을 정확히 144개로 맞추고 쌍 균형을 적용하면 STM32의 최적 배분은 72대 × 2회, XMC 두 캠페인의 주 구간에서는 48대 × 3회였다. 같은 배분인 72대 × 2회에서 회차별 작업량까지 맞춘 뒤 쌍 균형의 상대 오차 감소는 각각 4.4806%, 0.0227%, 0.1015%였다. STM32의 날짜와 XMC의 재부팅 순번은 다른 환경이다. 보드 상태나 인증 성공률을 판정하는 도구가 아니다.

[독창성 검토](docs/novelty.md) · [비용 출처와 가정](docs/cost.md) · [수식과 검증](METHODS.md)

## 전체 실험 재계산

일반 CLI에는 추가 설치가 없다. 집계표로부터 수식과 모의 표집을 다시 계산할 때는 NumPy, 그림 생성 시에는 Matplotlib이 필요하다. 실행 확인 환경은 Python 3.12.2, NumPy 1.26.4, Matplotlib 3.9.2이며 기본 CLI도 Python 3.15에서 확인했다.

```sh
python3 -S -m unittest discover -s tests -p test_cli.py -v
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python src/analyze.py
.venv/bin/python src/replicate.py
.venv/bin/python src/diagnostics.py
.venv/bin/python src/cost.py
.venv/bin/python src/plots.py
.venv/bin/python src/compare_plots.py
.venv/bin/python -m unittest discover -s tests -v
```

위 명령으로 results/와 figures/를 갱신한다. 문서와 집계 결과는 2026년 12월 16일 기준이다.

## 원자료부터 다시 만들기

아래 단계에만 네트워크와 curl, XMC 압축 조각을 이어 읽기 위한 cat이 필요하다. 약 4.8GB의 원자료를 내려받으므로 집계표로 재현할 때는 생략해도 된다. 실행 전 데이터 제공처 이용 조건을 확인한다.

```sh
python src/prepare.py --download
python src/check_raw.py
python src/reduce_xmc.py --year 2015 --download
python src/reduce_xmc.py --year 2016 --download
```

[STM32 원본](https://doi.org/10.5281/zenodo.7529513)은 공개 MD5와 대조했다. 메모리 주소별로 맞춘 두 날짜의 비트 불일치 합은 93,262,192개로, 비트 위치별 빈도를 이용한 재검산 결과와 보드 84대에서 일치했다. [TUM 원본](https://www.ce.cit.tum.de/en/eisec/mitarbeiter/florian-wilde/publication-downloads/)은 공개 조각별 SHA-256을 확인했다. src/reduce_xmc.py --raw 옵션으로 기존 .bin 조각 폴더를 지정할 수 있다.

## 데이터와 산출물

- data/pair_counts.csv는 주소별 판독을 익명 보드별 날짜 쌍의 불일치 개수로 합친 표다. data/xmc/의 NPZ는 두 해의 13개 구간별 불일치 개수, 원본 길이를 유지한 주 구간 검산표, 101회 전체 집계다. 원본 패턴과 실제 보드 ID는 포함하지 않는다.
- results/replication.csv, replication_details.csv, replication_mc.csv는 29개 분석 조건 요약, 522개 세부 배분, 50개 모의 표집 검산이다. pair_effect.csv와 equal_N.csv는 효과 분해 및 전체 보드 수 일치 비교다.
- results/cost_candidates.csv가 오프라인 CLI의 입력이다. cost_winners.csv에는 기본 예산별 해, cost_cases.csv에는 민감도, cost_frontier.csv에는 비용 상한별 개선 지점이 있다. base_blocks.csv는 균형표 구성에 쓴 최소 예시다.
- docs/crossref_queries.csv와 crossref_screen.csv는 검색식, 제목 및 DOI 중복 제거 기록이다. 검색을 갱신하는 src/literature.py는 네트워크가 필요하고 두 파일을 바꾼다.
- pp는 퍼센트포인트, pp2는 그 제곱, pct는 백분율이다. 1위는 현재 자료의 후보들 안에서만 성립한다.

## 인용과 한계

S. Vinagrero 외, [Scientific Data 10, 333 (2023)](https://doi.org/10.1038/s41597-023-02225-9), Zenodo v1.0.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). F. Wilde, [CS2 2017](https://doi.org/10.1145/3031836.3031839), TUM PQAS 2015/2016. 변환 내역은 METHODS.md에 기재했다. 자료 제공자는 본 해석을 검토하지 않았다. 이번 공개 자료 재분석은 후속 실측의 표본 설계 예시다.
