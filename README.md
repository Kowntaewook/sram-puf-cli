# SRAM PUF 측정 설계와 비용 최적화 · CLI

이 CLI로 주어진 판독 횟수와 예산 안에서 보드 수와 보드당 측정 횟수의 조합을 비교할 수 있습니다. 2026년 12월 16일에 STM32와 XMC4500의 공개 측정 기록을 재분석한 결과를 바탕으로 합니다.

저장소를 복제한 후에는 별도 측정 장비나 계정, 인터넷 연결 없이 Python 표준 라이브러리만으로 실행할 수 있습니다. Python 3.11 이상을 권장합니다.

## 바로 실행

저장소를 복제한 뒤 `puf.py`가 있는 폴더에서 다음 명령어를 실행하세요.

```sh
python3 puf.py compare
python3 puf.py optimize --budget 1000000
python3 puf.py optimize --budget 1000000 --exact --top 1
python3 puf.py optimize --chip all --budget 1500000 --top 1
python3 puf.py optimize --help
```

기본 설정에서는 STM32의 판독 기록을 최대 144개까지 분석합니다. 예산은 원 단위로 입력하세요. `XMC2015`와 `XMC2016`은 같은 기종에서 서로 다른 해에 수집한 자료입니다. 칩 이름은 대소문자를 구분하지 않습니다.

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

## 주요 결과

판독 기록을 총 144개로 맞추고 회차 쌍을 균등하게 배정했습니다. STM32에서는 **72대 × 2회**일 때 추정 오차가 가장 작았습니다. XMC의 경우 두 해 모두 주 분석 구간에서 **48대 × 3회**일 때 추정 오차가 가장 작았습니다.

72대 × 2회 조건에서 회차별 작업량을 맞춘 대조군과 비교했을 때, 회차 쌍을 균등하게 배정하면 RMSE가 STM32에서 4.4806%, XMC 2015년 자료에서 0.0227%, 2016년 자료에서 0.1015% 감소했습니다.

STM32에서는 측정 날짜를, XMC에서는 재부팅 순번을 기준으로 회차를 구분했습니다. 결과를 해석할 때 이 차이를 고려해 주세요. 이 도구는 측정 설계의 추정 오차를 비교하며, 개별 보드의 상태나 인증 성공률을 판정하지 않습니다.

[독창성 검토](docs/novelty.md) · [비용 출처와 가정](docs/cost.md) · [수식과 검증](METHODS.md)

## 전체 실험 재계산

기본 CLI는 추가 패키지 없이 실행할 수 있습니다. 집계표에서 이론값을 다시 계산하고 모의 표집을 수행하려면 NumPy가 필요하며, 그래프를 생성하려면 Matplotlib이 필요합니다. 전체 실험은 Python 3.12.2, NumPy 1.26.4, Matplotlib 3.9.2 환경에서 확인했습니다. 기본 CLI는 Python 3.15에서도 확인했습니다.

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

위 명령어를 실행하면 `results/`와 `figures/`의 파일이 갱신됩니다. 문서와 집계 결과는 2026년 12월 16일 기준입니다.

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

자료 변환 과정은 `METHODS.md`에 정리했습니다. 자료 제공자는 이번 분석 결과에 대한 해석을 검토하지 않았습니다. 이 연구는 공개 자료를 재분석해 후속 실측의 표본을 설계하는 방법을 보여 줍니다.
