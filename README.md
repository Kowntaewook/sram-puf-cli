# SRAM PUF reliability under a measurement budget

[한국어](README.ko.md) · [Methods](METHODS.md) · [48-board experiment](docs/portable48.md) · [Results](results/portable48/)

How many boards and power cycles do we need to estimate how often SRAM bits change between starts? This command-line research project replays public measurements, compares sampling plans, and checks whether confidence intervals still cover the reference value after early stopping.

The target is the **mean bit mismatch rate across all boards and all 36 pairs of nine specified records**. The reference changes when the board list or the nine records change. The analysis measures repeatability. It cannot establish authentication success, key security, or performance on a future manufacturing lot.

## Run a comparison

Use Python 3.11 or newer from the repository root. The reporting commands and live calculators use the standard library and work offline with the included tables. No measurement equipment is required.

```sh
python3 puf.py compare
python3 puf.py optimize --chip XMC2016 --budget 2000000 --owned 6 --reads 120
python3 src/portable48.py --view diagnosis
python3 src/portable48.py --view check --policy primary --stop early
python3 src/portable48.py --view lean_cost --stop all --format csv
```

The new interval CLI and research guide are in English. Earlier CLI messages and detailed historical reports are in Korean. [The Korean guide](README.ko.md) retains the full experiment history and command examples.

## Key findings

**Calibration can fail across years.** With eight random board-pair draws from XMC2016, the interval calibrated on XMC2015 covered the reference in **81.32%** of 600,000 trials. In a diagnostic replay, replacing the width alone recovered 85.33%, while replacing the center alone recovered 93.95%. Most missed intervals sat below the reference. [Paired diagnostic](results/portable48/diagnosis.csv)

**The revised procedure needs no calibration table from the measured panel.** It keeps the original point estimate and stopping rule. A separate audit uses the frame size and the acquisition schedule to choose a measurement plan. The union of the two plans uses at most 48 distinct boards.

| Procedure on previously studied frames | Overall checks passed | Early-stop checks passed | Mean interval width, pp |
|---|---:|---:|---:|
| Earlier 46-board, seven-position audit | 28/28 | 23/28 | 0.290 |
| Revised primary procedure | 28/28 | 28/28 | 0.659 |
| First lower-cost procedure | 28/28 | 27/28 | 0.702 |

Each check requires the 95% Wilson interval for simulated coverage to fall entirely within **94.5–95.5%**. A pass can have coverage below 95%. The 28 cells combine seven frames with four stopping targets. Five frames share the same TalTech chips. The primary procedure passed 35 of 43 observed checks when split by exact stopping count. [Coverage and uncertainty](results/portable48/check.csv) · [Cost accounting](results/portable48/check_cost.csv)

**Lower cost came with wider intervals.** After the 30-board audit missed the strictest XMC target, we reserved 36 boards for that setting. A fresh XMC2016 replay passed all four overall and all four early-stop checks. Across targets, the modeled mean additional cost fell from ₩503,136 to ₩63,840 (87.31%), and total cost fell by 22.71%. Mean interval width grew from 0.91 to 2.70 percentage points. Only five of twelve exact-stop checks passed. [XMC results](results/portable48/lean.csv) · [XMC costs](results/portable48/lean_cost.csv)

**Transfer remains an open question.** The first locked test on two new Arduino UNO panels missed the criterion. After revision, the 8- and 10-board room-temperature panels passed, while the temperature sweep still failed. These panels are too small to test stopping after 24 or 36 boards. The revised results are replications on known hardware. [External test](results/portable48/external.csv) · [Follow-up](results/portable48/check_small.csv)

## Choose an analysis

| Research question | Command or reference |
|---|---|
| How should 144 reads be distributed? | `python3 puf.py compare --all-windows` and [exact MSE](METHODS.md) |
| What fits a given budget in KRW? | `python3 puf.py optimize --help` and [cost assumptions](cost_inputs.json) |
| How much does the first boot matter? | `python3 puf.py bias` |
| When does the sequential rule stop? | `python3 puf.py adaptive --chip XMC2016 --target-rmse 0.4` |
| How does point correction behave? | `python3 puf.py correct --scores examples/xmc2016_scores.json --reference 101` |
| What happens under shifts and held-out hardware? | [TalTech](docs/taltech.md), [rule ablation](docs/compact.md), [transfer](docs/residual.md) |
| How do stopping, uncertainty and cost interact? | [Efficiency](docs/efficiency.md), [original intervals](docs/intervals.md), [48-board comparison](docs/budget48.md), [same-panel calibration](docs/conditional48.md) |
| How do I plan a new audit or calculate an interval? | [English protocol and CLI reference](docs/portable48.md) |

The 144-read fixed-design study and the 48-board interval study use different constraints. Under 144 balanced reads, the best observed allocation was 72 boards × 2 dates for STM32 and 48 boards × 3 cycles in both primary XMC windows. The choice depends on the available frame and window.

## Reproduce the research

```sh
python3 -BS -m unittest discover -s tests -p test_portable48.py
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m unittest discover -s tests
```

The [audit report](docs/portable48.md#reproduction) lists the simulation commands, input hash and replay seeds. NumPy is required for simulations, a C++17 compiler for rare-event replay, and Matplotlib for the older figures. See [the original reconstruction guide](README.ko.md#원자료부터-다시-만들기) for optional raw-data preparation. Rebuilding results overwrites corresponding tables. The repository contains derived counts and study outputs. Raw memory dumps are excluded.

## Data and attribution

- [Vinagrero et al., Scientific Data (2023)](https://doi.org/10.1038/s41597-023-02225-9) · [STM32 dataset](https://doi.org/10.5281/zenodo.7529513) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- [Wilde, CS2 (2017)](https://doi.org/10.1145/3031836.3031839) · [TUM XMC4500 campaigns](https://www.ce.cit.tum.de/en/eisec/mitarbeiter/florian-wilde/publication-downloads/)
- [Ul Abideen et al.](https://doi.org/10.1109/MDAT.2023.3322621) · [TalTech SRAM PUF measurements](https://github.com/Centre-for-Hardware-Security/TALTECH-PUF/tree/73ad07da9b7459c562111cca17737d14a509f3ce)
- [Pratihar et al., The SRAM PUF Calibration Chronicles](https://github.com/SEAL-IIT-KGP/The-SRAM-PUF-Calibration-Chronicles) · Arduino UNO measurements

All cost estimates and interpretations are from this reanalysis. The data providers did not review these conclusions.
