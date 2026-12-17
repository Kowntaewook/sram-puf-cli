# Prior work and the scope of the contribution

[Experiment reports](README.md) · [Korean edition](../ko/novelty.md)

Second exploratory literature review, 16 December 2026

## Conclusion

Among the works reviewed, we found no study combining all three elements across two SRAM PUF datasets. We held both the read budget and the workload per measurement occasion fixed, examined when balancing pairs of occasions adds little, and compared board purchases with equipment operating costs. The individual methods and questions have clear precedents. The contribution we can defend is empirical evidence on the size and conditions of scheduling effects in two public collections. We make no claim of priority, universal optimality or new statistical theory.

## Relevant precedents

| Prior work | Established results and overlap | What this comparison adds |
|---|---|---|
| [Fleiss, 1981](https://doi.org/10.1177/014662168100500115) | A close methodological precedent for inter-rater reliability with a limited number of raters per subject, assigned randomly or in balanced incomplete blocks. | Boards correspond to subjects and measurement occasions to raters. The response is the mismatch rate between two records from the same board. |
| [Lee, 1982](https://doi.org/10.1111/j.1467-842X.1982.tb00833.x) and [Kong and Zheng, 2021](https://doi.org/10.5705/ss.202019.0098) | Variance and design efficiency of incomplete U-statistics based on selected combinations. Pair selection as a way to control variance is established. | In a fixed panel of boards and occasions we also sample boards without replacement and isolate the effect of assigning a particular pair to a particular board. |
| [Zhang and Ahn, 2011](https://doi.org/10.1198/sbr.2010.10022) | Trade-offs between participant count and repeated measurements under a fixed budget. | Separate per-device, per-read and daily setup costs. Compare an exact read count with an upper limit. |
| [Gu et al., 2021](https://doi.org/10.1007/s13389-020-00244-5) | The relationship between evaluation accuracy and device count for FPGA PUFs, with quality metrics by design. | Isolate the effect of workload allocation across occasions as board count increases under the same budget. |
| [Wilde, 2017](https://doi.org/10.1145/3031836.3031839) and [dissertation, section 1.9.4](https://mediatum.ub.tum.de/doc/1612868/#page=56) | XMC4500 measurements separated by a long interval and differences at the first boot were already documented. | Replace only the first boot with the second and identify when the 48- and 72-board designs change rank across years. The first-boot observation belongs to earlier work. |
| [Vinagrero et al., 2023](https://doi.org/10.1038/s41597-023-02225-9) | Public STM32 repeated measurements, standard metrics and automated measurement hardware. | Score error against the full-record mean over every possible subset of the 9 occasions. |
| [Long-term SRAM observations](https://arxiv.org/abs/2007.15909) | Device-level changes and stability over an extended period. | Examine how to allocate measurements within the observed panel. We do not estimate an aging rate. |
| [Kim et al., 2025](https://www.kci.go.kr/kciportal/ci/sereArticleSearch/ciSereArtiView.kci?sereArticleSearchBean.artiId=ART003254498) and [SRAM PUF temperature sensitivity preprint](https://arxiv.org/abs/2603.15320) | Effects of operating conditions such as voltage ramp and temperature on device patterns. | Compare records indexed by date and by power-up order. Hardware and environmental effects cannot be isolated as sole causes. |

## Search record

1. We sent nine English queries to Crossref using `query.title`, with a publication cutoff of 2026-12-16 and the top 100 results by relevance for each query. See the [queries and URLs](../crossref_queries.csv).
2. Deduplication by lowercase DOI left 474 of 900 records. A PUF-related regular expression matched 250 titles. We reviewed the 59 candidate titles containing secondary terms for sampling, design, evaluation or variation, and checked additional titles containing “reliability” or “reliable” that the secondary filter missed. The `candidate` column in the [title, DOI and rank table](../crossref_screen.csv) indicates automatic selection. These counts describe title screening only.
3. We also checked publishers, TUM, IACR, arXiv, KCI and Korean academic search results. Additional terms included “SRAM PUF balanced incomplete block”, “PUF number of devices sample size reliability”, “PUF measurement schedule”, “SRAM PUF allocation budget”, “balanced assignment inter-rater reliability”, “minimum variance incomplete U-statistics” and a Korean query for SRAM PUF reliability, repeated measurements and sample size. The table lists closely related works. For some, we examined public abstracts, bibliographic records and measurement descriptions.
4. Run [the literature script](../../src/literature.py) to repeat the Crossref search. Use a copy of the repository to preserve the two CSV files as indexing and ranking change. We compared the results with the questions below.

## What the experiments tested

- We ranked six allocations under a common budget of 144 records for 84 STM32 boards and two XMC4500 campaigns.
- At 72 boards × 2 records with equal workload per occasion, the additional gain from pair balance was 4.4806% on STM32 and 0.0227% and 0.1015% on XMC. The two XMC campaigns share devices and do not count as independent replications.
- We derived the relationship between pair effects unexplained by individual occasions and board-specific interactions. Formulas and exhaustive enumeration resolved differences smaller than simulation noise. This explanation is retrospective and specific to the observed data.
- Cost rankings using observed prices depend on operating assumptions. They provide no demonstrated prediction of the optimum for unmeasured devices.

## Suggested wording for presentations

> The best allocation between devices and repeated measurements depended on how measurement occasions were defined and assigned. Once the workload was equal across nine occasions, the additional benefit of balancing pairs differed substantially between the public STM32 and XMC4500 datasets.

## Limitations

This exploratory search does not constitute a systematic review or patent search. Different title vocabulary, missing DOIs and incomplete indexing can hide relevant work. We could not impose identical environments and schedules across the two chip types. Subgroup analyses reuse data. A stronger test of generalization would record both common dates and reboot numbers on a new device family.
