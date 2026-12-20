from pathlib import Path

import numpy as np
import pandas as pd

# Шляхи проєкту
BASE_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

COUNTS_CSV = RESULTS_DIR / "homopolymer_counts.csv"
WARMUP_CSV = RESULTS_DIR / "warmup_homopolymers.csv"

OUT_COHORT_CSV = RESULTS_DIR / "cohort_stability_ranked.csv"
OUT_CLASSIFIED_CSV = RESULTS_DIR / "classified_variants.csv"
OUT_CANDIDATES_CSV = RESULTS_DIR / "interesting_candidates.csv"
OUT_BED = RESULTS_DIR / "homopolymer_hotspots_final.bed"
OUT_REPORT_MD = RESULTS_DIR / "analysis_report.md"

MIN_DEPTH = 30
MIN_ALT_READS = 10
# Рівномірний профіль (ідеальний хаос по 5 категоріях: del_2plus, del_1, ref, ins_1, ins_2plus)
UNIFORM_CHAOS = np.array([0.2, 0.2, 0.2, 0.2, 0.2])


def cosine_sim(a: np.ndarray, b: np.ndarray) -> float:
    denom = float(np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.dot(a, b) / denom) if denom > 0 else 0.0


def shannon_entropy(p: np.ndarray) -> float:
    """Нормалізована ентропія Шеннона від 0 (один пік) до 1 (повний хаос)."""
    p_nz = p[p > 0]
    if len(p_nz) <= 1:
        return 0.0
    return float(-np.sum(p_nz * np.log2(p_nz)) / np.log2(len(p)))


def classify_by_similarity(row) -> tuple[str, float, float, float, float]:
    """
    Базова data-driven класифікація через Cosine Similarity з 3 архетипами:
      - Homozygous_Reference / Homozygous_Variant: концентрація в одному піку
      - Heterozygous: ~50/50 у двох головних піках
      - Excluded_Chaotic: рівномірний хаотичний розподіл
    """
    depth = row["depth"]
    if depth < MIN_DEPTH:
        return "Low_Depth", 0.0, 1.0, 0.0, 0.0

    counts = np.array(
        [
            row["del_2plus"],
            row["del_1"],
            row["ref_count"],
            row["ins_1"],
            row["ins_2plus"],
        ],
        dtype=float,
    )
    p = counts / depth
    entropy = shannon_entropy(p)

    top_idx = np.argsort(p)[::-1]
    i1, i2 = int(top_idx[0]), int(top_idx[1])

    homo_template = np.zeros(5)
    homo_template[i1] = 1.0

    het_template = np.zeros(5)
    het_template[i1] = 0.5
    het_template[i2] = 0.5

    sim_homo = cosine_sim(p, homo_template)
    sim_het = cosine_sim(p, het_template)
    sim_chaos = cosine_sim(p, UNIFORM_CHAOS)

    homo_label = "Homozygous_Reference" if i1 == 2 else "Homozygous_Variant"
    scores = {
        homo_label: sim_homo,
        "Heterozygous": sim_het,
        "Excluded_Chaotic": sim_chaos,
    }

    best_class = max(scores, key=scores.get)
    best_score = scores[best_class]
    return (
        best_class,
        round(best_score, 4),
        round(entropy, 4),
        round(float(p[i1]), 4),
        round(float(p[i2]), 4),
    )


def refine_somatic_class(row) -> str:
    """
    Виділяє Somatic_Candidate для зразків tumor (окремо, без парування з blood):
    якщо рівень змін статистично відхиляється від фонового шуму цього
    гомополімера в когорті (z_score >= 2.0) і є достатньо змінених рідів.
    """
    base_cls = row["classification"]
    if row["sample_type"] != "tumor":
        return base_cls
    if row["depth"] < MIN_DEPTH or base_cls in ("Low_Depth", "Excluded_Chaotic"):
        return base_cls

    alt_reads = row["depth"] - row["ref_count"]
    noise_floor = row["cohort_mean_error"] + 2.0 * row["cohort_std_error"]

    if (
        base_cls == "Homozygous_Reference"
        and alt_reads >= MIN_ALT_READS
        and row["error_rate"] > max(0.05, noise_floor)
        and row["z_score"] >= 2.0
    ):
        return "Somatic_Candidate"

    if (
        base_cls in ("Heterozygous", "Homozygous_Variant")
        and alt_reads >= MIN_ALT_READS
        and row["z_score"] >= 2.0
    ):
        return "Somatic_Candidate"

    return base_cls


def get_dominant_alt_obs(row, hp_seq: str) -> str:
    """Повертає домінантну змінену послідовність OBS для конкретного рядка."""
    nuc = str(row["nucleotide"]).upper()
    alt_counts = {
        "del_1": row["del_1"],
        "del_2plus": row["del_2plus"],
        "ins_1": row["ins_1"],
        "ins_2plus": row["ins_2plus"],
    }
    dom = max(alt_counts, key=alt_counts.get)
    if dom == "del_1":
        return hp_seq[:-1] if len(hp_seq) > 1 else hp_seq
    if dom == "del_2plus":
        return hp_seq[:-2] if len(hp_seq) > 2 else ""
    if dom == "ins_1":
        return hp_seq + nuc
    return hp_seq + nuc * 2


def get_dominant_error(row) -> str:
    if row["mean_del_rate"] > row["mean_ins_rate"] * 1.2:
        return "Deletion-biased"
    if row["mean_ins_rate"] > row["mean_del_rate"] * 1.2:
        return "Insertion-biased"
    return "Balanced"


def main():
    if not COUNTS_CSV.exists():
        raise FileNotFoundError(
            f"Не знайдено {COUNTS_CSV}. Спочатку запусти src/02_parse_fastq.py!"
        )

    print("1. Завантаження даних...")
    df = pd.read_csv(COUNTS_CSV)
    warmup_map = {}
    if WARMUP_CSV.exists():
        w_df = pd.read_csv(WARMUP_CSV)
        for _, wr in w_df.iterrows():
            warmup_map[wr["hp_id"]] = (str(wr["sequence"]), str(wr["anchor"]))

    total_rows = len(df)
    n_blood = df[df["sample_type"] == "blood"]["sample_id"].nunique()
    n_tumor = df[df["sample_type"] == "tumor"]["sample_id"].nunique()
    n_hps = df["hp_id"].nunique()
    print(f"   Усього записів (sample × HP): {total_rows:,}")
    print(f"   Зразків blood: {n_blood} | Зразків tumor: {n_tumor} | Унікальних HP: {n_hps}")

    # 2. Базова класифікація (Cosine Similarity + Ентропія)
    print("2. Класифікація профілів довжин (Cosine Similarity + Shannon Entropy)...")
    res = df.apply(classify_by_similarity, axis=1, result_type="expand")
    res.columns = ["classification", "confidence", "entropy", "top1_share", "top2_share"]
    merged = pd.concat([df, res], axis=1)

    # 3. Когортна статистика ОКРЕМО для blood та tumor
    print("3. Розрахунок та ранжування когортної статистики (окремо blood і tumor)...")
    cohort = (
        merged.groupby(
            ["sample_type", "hp_id", "chrom", "start", "end", "nucleotide", "ref_length", "amplicon_id"]
        )
        .agg(
            n_samples=("sample_id", "nunique"),
            mean_depth=("depth", "mean"),
            median_depth=("depth", "median"),
            cohort_mean_error=("error_rate", "mean"),
            cohort_median_error=("error_rate", "median"),
            cohort_std_error=("error_rate", "std"),
            cohort_mean_entropy=("entropy", "mean"),
            mean_del_rate=("del_rate", "mean"),
            mean_ins_rate=("ins_rate", "mean"),
        )
        .reset_index()
    )
    cohort["cohort_std_error"] = cohort["cohort_std_error"].fillna(0.0)
    cohort["dominant_error_type"] = cohort.apply(get_dominant_error, axis=1)

    cohort = cohort.sort_values(
        by=["sample_type", "cohort_mean_entropy", "cohort_mean_error"],
        ascending=[True, False, False],
    ).reset_index(drop=True)
    cohort["rank_in_cohort"] = cohort.groupby("sample_type").cumcount() + 1
    cohort.to_csv(OUT_COHORT_CSV, index=False)

    # 4. Додаємо когортний контекст, z_score та виділяємо Somatic_Candidate
    merged = merged.merge(
        cohort[["sample_type", "hp_id", "cohort_mean_error", "cohort_std_error", "cohort_mean_entropy"]],
        on=["sample_type", "hp_id"],
        how="left",
    )
    merged["alt_reads"] = merged["depth"] - merged["ref_count"]
    merged["z_score"] = np.where(
        merged["cohort_std_error"] > 0.001,
        (merged["error_rate"] - merged["cohort_mean_error"]) / merged["cohort_std_error"],
        0.0,
    ).round(2)

    merged["classification"] = merged.apply(refine_somatic_class, axis=1)
    merged = merged.sort_values(
        by=["classification", "z_score", "confidence", "entropy"],
        ascending=[True, False, False, True],
    )
    merged.to_csv(OUT_CLASSIFIED_CSV, index=False)

    # 5. Таблиця interesting_candidates.csv:
    #    спочатку від найбільш соматичної до найменшої, далі всі інші (Homozygous_Variant, Heterozygous)
    candidate_order = {
        "Somatic_Candidate": 0,
        "Homozygous_Variant": 1,
        "Heterozygous": 2,
    }
    candidates = merged[merged["classification"].isin(candidate_order.keys())].copy()
    candidates["_sort_rank"] = candidates["classification"].map(candidate_order)
    candidates = (
        candidates.sort_values(
            by=["_sort_rank", "z_score", "error_rate", "confidence", "depth"],
            ascending=[True, False, False, False, False],
        )
        .drop(columns=["_sort_rank"])
        .reset_index(drop=True)
    )
    candidates.to_csv(OUT_CANDIDATES_CSV, index=False)
    print(f"   Збережено кандидатів ({len(candidates):,}): {OUT_CANDIDATES_CSV}")

    # 6. Фінальний BED-файл: ТІЛЬКИ варіанти з interesting_candidates.csv (рівно стільки ж рядків!)
    print("4. Генерація фінального BED-файлу (ТІЛЬКИ варіанти з interesting_candidates.csv)...")
    bed_lines = [
        'track name="Homopolymer_HotSpots" description="ALT_Hackathon_Interesting_Candidates" type=bedDetail'
    ]
    for _, r in candidates.iterrows():
        hp_seq, anchor = warmup_map.get(
            r["hp_id"], (str(r["nucleotide"]).upper() * int(r["ref_length"]), "N")
        )
        obs_seq = get_dominant_alt_obs(r, hp_seq)

        stats_str = (
            f"REF={hp_seq};OBS={obs_seq};ANCHOR={anchor};"
            f"CLASS={r['classification']};SAMPLE={r['sample_id']};TYPE={r['sample_type']};"
            f"Z={r['z_score']:.2f};CONF={r['confidence']:.4f};ENTROPY={r['entropy']:.4f};"
            f"ERR={r['error_rate']:.4f};DEPTH={int(r['depth'])};ALT={int(r['alt_reads'])}"
        )
        bed_lines.append(
            f"{r['chrom']}\t{int(r['start'])}\t{int(r['end'])}\t{r['hp_id']}\t{stats_str}\t{r['amplicon_id']}"
        )

    OUT_BED.write_text("\n".join(bed_lines) + "\n")
    print(f"   Збережено BED ({len(candidates):,} рядків варіантів + 1 заголовок): {OUT_BED}")

    # 7. Текстовий аналітичний звіт
    valid = merged[merged["depth"] >= MIN_DEPTH]
    cls_table = pd.crosstab(merged["classification"], merged["sample_type"]).to_markdown()
    top10_cand_md = (
        candidates.head(10)[
            ["sample_id", "sample_type", "hp_id", "chrom", "start", "nucleotide", "ref_length", "depth", "error_rate", "z_score", "confidence", "classification"]
        ].to_markdown(index=False)
    )

    report = f"""# Звіт аналізу стабільності гомополімерів (ALT × KSE Hackathon)

## 1. Метод класифікації
- **Базова форма розподілу:** Cosine Similarity + нормалізована ентропія Шеннона (`Homozygous_Reference`, `Homozygous_Variant`, `Heterozygous`, `Excluded_Chaotic`).
- **Виділення соматичних кандидатів (`Somatic_Candidate`):** для зразків `tumor` (окремо, без парування з кров'ю), де рівень змін (`error_rate`) статистично перевищує фон когорти (`z_score ≥ 2.0`) при достатній глибині (`depth ≥ {MIN_DEPTH}`) і мінімум `{MIN_ALT_READS}` змінених рідів.

## 2. Загальний обсяг даних
- **Кількість зразків:** {n_blood} blood, {n_tumor} tumor (аналіз виконано **окремо**)
- **Унікальних гомополімерів:** {n_hps}
- **Усього спостережень (sample × HP):** {total_rows:,} (з них з `depth ≥ {MIN_DEPTH}`: {len(valid):,})
- **Кількість рядків у `interesting_candidates.csv` та `homopolymer_hotspots_final.bed`:** {len(candidates):,}

## 3. Розподіл класів по когортах
{cls_table}

## 4. Топ-10 відсортованих кандидатів (від найбільш соматичного)
{top10_cand_md}

## 5. Згенеровані файли
- `results/cohort_stability_ranked.csv` — повний рейтинг нестабільності окремо для `blood` і `tumor`
- `results/classified_variants.csv` — класифікація кожного `(sample, hp)` з `confidence`, `entropy` та `z_score`
- `results/interesting_candidates.csv` — відсортовані кандидати (`Somatic_Candidate` → `Homozygous_Variant` → `Heterozygous`)
- `results/homopolymer_hotspots_final.bed` — фінальний `bedDetail` **рівно з тих самих {len(candidates):,} варіантів** і в тому самому порядку
"""
    OUT_REPORT_MD.write_text(report, encoding="utf-8")
    print(f"\nГотово! Усі файли збережено в {RESULTS_DIR}:")
    print(f" - {OUT_COHORT_CSV.name}")
    print(f" - {OUT_CLASSIFIED_CSV.name}")
    print(f" - {OUT_CANDIDATES_CSV.name}")
    print(f" - {OUT_BED.name}")
    print(f" - {OUT_REPORT_MD.name}")


if __name__ == "__main__":
    main()