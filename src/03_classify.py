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
    Класифікує розподіл довжин без жорстких порогів через Cosine Similarity з 3 архетипами:
      - Homozygous_Reference / Homozygous_Variant: 100% в одному піку
      - Heterozygous: 50% / 50% у двох головних піках
      - Excluded_Chaotic: рівномірний (хаотичний) розподіл по всіх 5 категоріях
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

    # Сортуємо індекси від найбільшого піку до найменшого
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
    warmup_df = (
        pd.read_csv(WARMUP_CSV)[["hp_id", "sequence", "anchor"]]
        if WARMUP_CSV.exists()
        else None
    )

    total_rows = len(df)
    n_blood = df[df["sample_type"] == "blood"]["sample_id"].nunique()
    n_tumor = df[df["sample_type"] == "tumor"]["sample_id"].nunique()
    n_hps = df["hp_id"].nunique()
    print(f"   Усього записів (sample × HP): {total_rows:,}")
    print(f"   Зразків blood: {n_blood} | Зразків tumor: {n_tumor} | Унікальних HP: {n_hps}")

    # 2. Класифікація кожного (sample, hp) через Cosine Similarity + Ентропію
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

    # Сортуємо від найбільш хаотичних / нестабільних до найстабільніших
    cohort = cohort.sort_values(
        by=["sample_type", "cohort_mean_entropy", "cohort_mean_error"],
        ascending=[True, False, False],
    ).reset_index(drop=True)
    cohort["rank_in_cohort"] = cohort.groupby("sample_type").cumcount() + 1
    cohort.to_csv(OUT_COHORT_CSV, index=False)

    # Додаємо когортний контекст у повну таблицю
    merged = merged.merge(
        cohort[["sample_type", "hp_id", "cohort_mean_error", "cohort_std_error", "cohort_mean_entropy"]],
        on=["sample_type", "hp_id"],
        how="left",
    )
    merged["alt_reads"] = merged["depth"] - merged["ref_count"]
    merged = merged.sort_values(
        by=["classification", "confidence", "entropy"],
        ascending=[True, False, True],
    )
    merged.to_csv(OUT_CLASSIFIED_CSV, index=False)

    # Окрема таблиця не-референсних біологічних кандидатів
    candidate_classes = ["Homozygous_Variant", "Heterozygous"]
    candidates = merged[merged["classification"].isin(candidate_classes)].sort_values(
        by=["confidence", "depth"], ascending=[False, False]
    )
    candidates.to_csv(OUT_CANDIDATES_CSV, index=False)
    print(f"   Збережено кандидатів ({len(candidates):,}): {OUT_CANDIDATES_CSV}")

    # 4. Фінальний BED-файл (bedDetail)
    overall = (
        merged.groupby(["hp_id", "chrom", "start", "end", "nucleotide", "ref_length", "amplicon_id"])
        .agg(
            n_samples=("sample_id", "nunique"),
            mean_depth=("depth", "mean"),
            mean_error=("error_rate", "mean"),
            mean_entropy=("entropy", "mean"),
            mean_del=("del_rate", "mean"),
            mean_ins=("ins_rate", "mean"),
        )
        .reset_index()
        .sort_values(by=["mean_entropy", "mean_error"], ascending=[False, False])
    )
    if warmup_df is not None:
        overall = overall.merge(warmup_df, on="hp_id", how="left")

    bed_lines = [
        'track name="Homopolymer_HotSpots_Stats" description="ALT_Hackathon_Similarity_Entropy" type=bedDetail'
    ]
    for _, r in overall.iterrows():
        hp_seq = r.get("sequence", r["nucleotide"] * int(r["ref_length"]))
        anchor = r.get("anchor", "N")
        del_obs = hp_seq[:-1]
        ins_obs = hp_seq + r["nucleotide"]
        stats_str = (
            f"REF={hp_seq};OBS={del_obs}/{ins_obs};ANCHOR={anchor};"
            f"ENTROPY={r['mean_entropy']:.4f};ERR={r['mean_error']:.4f};"
            f"DEL={r['mean_del']:.4f};INS={r['mean_ins']:.4f};"
            f"DEPTH={r['mean_depth']:.1f};N={int(r['n_samples'])}"
        )
        bed_lines.append(
            f"{r['chrom']}\t{int(r['start'])}\t{int(r['end'])}\t{r['hp_id']}\t{stats_str}\t{r['amplicon_id']}"
        )
    OUT_BED.write_text("\n".join(bed_lines) + "\n")

    # 5. Текстовий аналітичний звіт
    valid = merged[merged["depth"] >= MIN_DEPTH]
    cls_table = pd.crosstab(merged["classification"], merged["sample_type"]).to_markdown()
    top10_md = (
        overall[overall["mean_depth"] >= MIN_DEPTH]
        .head(10)[["hp_id", "chrom", "start", "nucleotide", "ref_length", "mean_depth", "mean_error", "mean_entropy", "mean_del", "mean_ins"]]
        .to_markdown(index=False)
    )

    report = f"""# Звіт аналізу стабільності гомополімерів (ALT × KSE Hackathon)

## 1. Метод класифікації
Використано **data-driven підхід без жорстких числових порогів**: для кожного `(sample_id, hp_id)` вектор частот довжин `[del_2plus, del_1, ref, ins_1, ins_2plus]` порівнюється за **косинусною схожістю (Cosine Similarity)** з трьома еталонними профілями:
- `Homozygous_Reference` / `Homozygous_Variant` — концентрація в одному піку;
- `Heterozygous` — розподіл ~50/50 між двома головними довжинами;
- `Excluded_Chaotic` — рівномірний, хаотичний розподіл.

Додатково для кожного гомополімера пораховано нормалізовану **ентропію Шеннона (`entropy` від 0 до 1)**.

## 2. Загальний обсяг даних
- **Кількість зразків:** {n_blood} blood, {n_tumor} tumor (аналіз виконано **окремо**)
- **Унікальних гомополімерів:** {n_hps}
- **Усього спостережень (sample × HP):** {total_rows:,} (з них з `depth ≥ {MIN_DEPTH}`: {len(valid):,})

## 3. Розподіл класів по когортах
{cls_table}

## 4. Топ-10 найхаотичніших ділянок (за середньою ентропією, depth ≥ {MIN_DEPTH})
{top10_md}

## 5. Згенеровані файли
- `results/cohort_stability_ranked.csv` — повний рейтинг нестабільності окремо для `blood` і `tumor`
- `results/classified_variants.csv` — класифікація кожного `(sample, hp)` з `confidence` та `entropy`
- `results/interesting_candidates.csv` — кандидати (`Heterozygous`, `Homozygous_Variant`), відсортовані за `confidence`
- `results/homopolymer_hotspots_final.bed` — фінальний `bedDetail` зі статистикою та ентропією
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