# Звіт аналізу стабільності гомополімерів (ALT × KSE Hackathon)

## 1. Метод класифікації
- **Базова форма розподілу:** Cosine Similarity + нормалізована ентропія Шеннона (`Homozygous_Reference`, `Homozygous_Variant`, `Heterozygous`, `Excluded_Chaotic`).
- **Виділення соматичних кандидатів (`Somatic_Candidate`):** для зразків `tumor` (окремо, без парування з кров'ю), де рівень змін (`error_rate`) статистично перевищує фон когорти (`z_score ≥ 2.0`) при достатній глибині (`depth ≥ 30`) і мінімум `10` змінених рідів.

## 2. Загальний обсяг даних
- **Кількість зразків:** 29 blood, 38 tumor (аналіз виконано **окремо**)
- **Унікальних гомополімерів:** 430
- **Усього спостережень (sample × HP):** 28,604 (з них з `depth ≥ 30`: 26,745)
- **Кількість рядків у `interesting_candidates.csv` та `homopolymer_hotspots_final.bed`:** 392

## 3. Розподіл класів по когортах
| classification       |   blood |   tumor |
|:---------------------|--------:|--------:|
| Excluded_Chaotic     |      20 |      69 |
| Heterozygous         |     111 |     123 |
| Homozygous_Reference |   11020 |   15244 |
| Homozygous_Variant   |       9 |       0 |
| Low_Depth            |    1201 |     658 |
| Somatic_Candidate    |       0 |     149 |

## 4. Топ-10 відсортованих кандидатів (від найбільш соматичного)
| sample_id   | sample_type   | hp_id   | chrom   |     start | nucleotide   |   ref_length |   depth |   error_rate |   z_score |   confidence | classification    |
|:------------|:--------------|:--------|:--------|----------:|:-------------|-------------:|--------:|-------------:|----------:|-------------:|:------------------|
| B340        | tumor         | HP_230  | chr10   |  89685262 | T            |            4 |      96 |     0.28125  |      5.96 |       0.9437 | Somatic_Candidate |
| B340        | tumor         | HP_290  | chr11   | 108236190 | A            |            5 |     528 |     0.238636 |      5.94 |       0.9824 | Somatic_Candidate |
| B340        | tumor         | HP_216  | chr9    | 139390815 | G            |            4 |     476 |     0.218487 |      5.93 |       0.9644 | Somatic_Candidate |
| B340        | tumor         | HP_416  | chr19   |  17954170 | C            |            4 |     415 |     0.228916 |      5.91 |       0.9595 | Somatic_Candidate |
| B340        | tumor         | HP_306  | chr13   |  28602294 | T            |            4 |     651 |     0.215054 |      5.87 |       0.9654 | Somatic_Candidate |
| B340        | tumor         | HP_240  | chr10   |  89717535 | A            |            4 |    1544 |     0.143782 |      5.86 |       0.9874 | Somatic_Candidate |
| B331        | tumor         | HP_249  | chr10   | 123274799 | G            |            4 |    1554 |     0.077864 |      5.8  |       0.9968 | Somatic_Candidate |
| B340        | tumor         | HP_246  | chr10   |  89720892 | T            |            4 |    1534 |     0.281617 |      5.73 |       0.9412 | Somatic_Candidate |
| B340        | tumor         | HP_267  | chr11   | 108155097 | T            |            4 |     835 |     0.249102 |      5.7  |       0.95   | Somatic_Candidate |
| B340        | tumor         | HP_232  | chr10   |  89685288 | A            |            5 |      91 |     0.10989  |      5.69 |       0.9949 | Somatic_Candidate |

## 5. Згенеровані файли
- `results/cohort_stability_ranked.csv` — повний рейтинг нестабільності окремо для `blood` і `tumor`
- `results/classified_variants.csv` — класифікація кожного `(sample, hp)` з `confidence`, `entropy` та `z_score`
- `results/interesting_candidates.csv` — відсортовані кандидати (`Somatic_Candidate` → `Homozygous_Variant` → `Heterozygous`)
- `results/homopolymer_hotspots_final.bed` — фінальний `bedDetail` **рівно з тих самих 392 варіантів** і в тому самому порядку
