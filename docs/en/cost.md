# Cost model in Korean won and sources for unit prices

[Experiment reports](README.md) · [Korean edition](../ko/cost.md)

We used public prices and labor benchmarks checked on 2026-12-16. We purchased no hardware and rented no equipment. The CLI runs on the stored data without a new device.

## Optimization objective

For each dataset, choose n boards, k records per board and an assignment method subject to 1 ≤ n, 2 ≤ k ≤ 9 and nk ≤ 144. We also compare designs that use exactly 144 records. Round each total up to a whole Korean won (KRW) before applying the budget cap. Minimize theoretical RMSE against the full panel mean. Break ties by total cost, board count and method name, in that order. Each device family has its own ranking.

    New boards = max(board count − boards already owned, 0)
    Total cost = new boards × quantity-based unit price
               + hourly wage × (run time × operator fraction + setup days × daily setup time)
               + hourly equipment fee × run time + fixed overhead

The designs use a shared random schedule, independent random schedules or exact pair balance. For k from 2 to 9, the minimum numbers of blocks for exact pair balance are 36, 12, 18, 18, 12, 36, 9 and 1. Each date must appear nk/9 times and each pair nk(k−1)/72 times, both integers. The [base schedules](../../results/base_blocks.csv) achieve these minima. Repeat a schedule to obtain n rows, then randomly permute the dates and board labels once each. We count k = 9 once. The search covers 521 candidates per dataset and excludes unequal reads per board and approximate pair balance.

## Inputs and assumptions

| Item | Default | Source and limitations |
|---|---:|---|
| NUCLEO-L152RE | 1–4 boards at KRW 31,372 each, 5 or more at KRW 30,745 each | [element14 Korea 2394227](https://kr.element14.com/stmicroelectronics/nucleo-l152re/nucleo-board-mcu/dp/2394227). Only newly purchased units count toward the price tier. |
| XMC4500 Relax Lite V1 | KRW 40,301 per board | [element14 Korea 2443552](https://kr.element14.com/infineon/kit-xmc45-relax-lite-v1/evaluation-board-cortex-m4-mcu/dp/2443552). The [dissertation, section 1.9.4](https://mediatum.ub.tum.de/doc/1612868/#page=56), identifies the board used in the study. |
| Research assistant | KRW 1,939,429 per month, 22 days, 50% allocation | [2026 academic research labor rates](https://mofe.go.kr/lw/denm/detailTbDenmView.do?searchBbsId1=MOSFBBS_000000000119&searchNttId1=MOSF_000000000076494) and [Korean procurement calculation guidelines](https://www.g2b.go.kr/pn/pnp/pnpe/UntyAtchFile/downloadFile.do?bidPbancNo=R26BK01618114&bidPbancOrd=000&fileSeq=2&fileType=&prcmBsneSeCd=03#page=20). Assuming 8 hours per day gives 1,939,429/(22 × 0.5 × 8) ≈ KRW 22,039 per hour. Actual wages may vary. |
| STM32 run time | 24/84 hours per read | The [data paper](https://www.nature.com/articles/s41597-023-02225-9) describes a rig that reads 84 boards in about 24 hours. We use the same mean throughput at other board counts. |
| XMC run time | 19.57 seconds per cycle | In 2016, across 143 boards, the median interval between the file modification times for boots 1 and 101 was 1,957 seconds. We divided by 100. All 14,300 consecutive intervals were positive. Repeated timestamps in 2015 led us to use the 2016 estimate for both years. This is a proxy for equipment timing. |
| Setup and operator time | 30 minutes per day and 5% of run time | An automated acquisition scenario without operator logs. Assumes existing equipment and KRW 0 for additional rental fees, tax, shipping and custom circuitry. The CLI allows changes. |

Replace the listed prices with actual checkout prices if stock, shipping or taxes change. The assumed 5% operator fraction means five minutes of active labor per 100 minutes of equipment operation.

## Run time and records analyzed

- **STM32.** Read only the records used in the analysis. Reserve k days for a shared schedule and 9 days for independent or balanced schedules, including any unused days on an independent schedule. At most 72 boards per day fit within 24 hours at the default throughput.
- **XMC.** Positions represent reboot numbers. This conservative reproduction collects 101 boots on each board and analyzes a subset. One rig operates 24 hours per day and finishes each board within a single day. The daily limit is floor(86,400/(101 × 19.57)) = 43 boards. A design with 48 boards × 3 records analyzes 144 records and performs 4,848 physical reads. Adjust hourly fees and working hours to represent power costs or operating constraints.
- The two examples assume different acquisition procedures. Accuracy on new chips is unknown. Analysis of the public data involves no cash expenditure.

## KRW 1 million budget and sensitivity

With up to 144 STM32 records, the default optimum assigns 4 records independently to each of 28 boards. Boards cost KRW 860,860. Operator time is 1.6 hours of the 32-hour run, about KRW 35,262. Setup over 9 days takes 4.5 hours, about KRW 99,175. Rounding the sum up gives KRW 995,298. Requiring exactly 144 records gives 24 boards × 6 records with balanced pairs for KRW 882,393. The next feasible integer allocation exceeds the budget.

| Change to one assumption | STM32 allocation, up to 144 records | Cost (KRW) | RMSE (pp) |
|---|---|---:|---:|
| Default | 28 × 4, independent | 995,298 | 0.27968 |
| 84 boards already owned | 72 × 2, balanced | 144,513 | 0.08983 |
| 120 minutes of setup per day | 22 × 6, shared | 982,417 | 0.35649 |
| Full-time operator | 20 × 2, independent | 965,950 | 0.36922 |
| KRW 10,000 per equipment hour | 24 × 2, independent | 989,311 | 0.32766 |

Totals use unrounded intermediate values. Report several scenarios if the equipment fee is unknown. The [cost table](../../results/cost_cases.csv) contains 486 rows covering 3 datasets × 9 budgets × 2 record constraints × 9 pricing assumptions.
