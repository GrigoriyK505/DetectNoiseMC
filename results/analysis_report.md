# Звіт аналізу стабільності гомополімерів (ALT × KSE Hackathon)

## 1. Загальний обсяг даних
- **Кількість зразків:** 29 blood, 38 tumor (аналіз виконано **окремо**, без парування)
- **Унікальних гомополімерів:** 430
- **Усього спостережень (sample × HP):** 28,604 (з них з `depth ≥ 50`: 25,972)

## 2. Розподіл гомополімерів панелі за стабільністю
- **CRITICAL_UNSTABLE (error ≥ 30%):** 5
- **MODERATE_NOISE (10% ≤ error < 30%):** 30
- **STABLE_RELIABLE (error < 10%):** 360
- **LOW_COVERAGE (mean depth < 50):** 35

## 3. Класифікація варіантів (sample × HP)
| classification                  |   blood |   tumor |
|:--------------------------------|--------:|--------:|
| Germline_Heterozygous_Candidate |      10 |       3 |
| High_Noise_Artifact             |     133 |     181 |
| Low_Depth                       |    1598 |    1034 |
| Noise                           |   10620 |   14956 |
| Potential_Somatic_Mutation      |       0 |      69 |

## 4. Топ-10 найменш стабільних ділянок (mean depth ≥ 50)
| hp_id   | chrom   |     start | nucleotide   |   ref_length |   mean_depth |   mean_error |   mean_del |   mean_ins | stability_tier    |
|:--------|:--------|----------:|:-------------|-------------:|-------------:|-------------:|-----------:|-----------:|:------------------|
| HP_17   | chr2    | 212578379 | A            |           14 |      364.104 |     0.827598 |   0.402184 | 0.425413   | CRITICAL_UNSTABLE |
| HP_278  | chr11   | 108204733 | T            |            8 |      253.358 |     0.499206 |   0.384057 | 0.11515    | CRITICAL_UNSTABLE |
| HP_277  | chr11   | 108204717 | T            |            8 |      298.657 |     0.394696 |   0.315312 | 0.0793839  | CRITICAL_UNSTABLE |
| HP_76   | chr4    |  55144123 | G            |            4 |     1833.46  |     0.353118 |   0.34999  | 0.0031283  | CRITICAL_UNSTABLE |
| HP_286  | chr11   | 108225628 | T            |            4 |      139.403 |     0.348528 |   0.21447  | 0.134058   | CRITICAL_UNSTABLE |
| HP_238  | chr10   |  89711833 | T            |            8 |      444.522 |     0.279209 |   0.208952 | 0.0702569  | MODERATE_NOISE    |
| HP_239  | chr10   |  89711855 | T            |            8 |      825.612 |     0.261565 |   0.127842 | 0.133724   | MODERATE_NOISE    |
| HP_222  | chr10   |  43613771 | G            |            4 |      113.851 |     0.239546 |   0.23361  | 0.00593578 | MODERATE_NOISE    |
| HP_361  | chr17   |   7579432 | G            |            4 |     1031.61  |     0.225442 |   0.220997 | 0.00444449 | MODERATE_NOISE    |
| HP_266  | chr11   | 108123615 | T            |            6 |     1973.6   |     0.218421 |   0.176618 | 0.0418034  | MODERATE_NOISE    |

## 5. Згенеровані файли
- `results/cohort_stability_ranked.csv` — повний рейтинг нестабільності окремо для `blood` і `tumor`
- `results/interesting_candidates.csv` — відсортовані за `z_score` кандидати (`Potential_Somatic_Mutation`, `Germline_*`)
- `results/homopolymer_hotspots_final.bed` — фінальний `bedDetail` зі статистикою та рівнем стабільності
- 4 графіки (300 DPI): `plot_1_error_vs_length_distribution.png`, `plot_2_del_vs_ins_by_nucleotide.png`, `plot_3_top20_unstable_stacked.png`, `plot_4_depth_vs_error_classification.png`
