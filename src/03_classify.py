from pathlib import Path

import matplotlib.pyplot as plt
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

MIN_DEPTH = 50
MIN_ALT_READS = 10


def get_stability_tier(mean_err: float, mean_depth: float) -> str:
    if mean_depth < MIN_DEPTH:
        return "LOW_COVERAGE"
    if mean_err >= 0.30:
        return "CRITICAL_UNSTABLE"
    if mean_err >= 0.10:
        return "MODERATE_NOISE"
    return "STABLE_RELIABLE"


def get_dominant_error(row) -> str:
    if row["mean_del_rate"] > row["mean_ins_rate"] * 1.2:
        return "Deletion-biased"
    if row["mean_ins_rate"] > row["mean_del_rate"] * 1.2:
        return "Insertion-biased"
    return "Balanced"


def classify_row(row) -> str:
    depth = row["depth"]
    err = row["error_rate"]
    sample_type = row["sample_type"]
    mean_err = row["cohort_mean_error"]
    std_err = row["cohort_std_error"]
    non_ref_reads = depth - row["ref_count"]

    if depth < MIN_DEPTH:
        return "Low_Depth"

    # Системний артефакт приладу (стабільно висока помилка в усій когорті)
    if mean_err >= 0.35 and abs(err - mean_err) <= max(0.20, 2 * std_err):
        return "High_Noise_Artifact"

    noise_threshold = max(0.10, mean_err + 2 * std_err)
    if err < 0.10 or (err <= noise_threshold and non_ref_reads < MIN_ALT_READS):
        return "Noise"

    if err >= 0.85:
        if mean_err >= 0.65:
            return "High_Noise_Artifact"
        return "Germline_Homozygous_Candidate"

    if 0.30 <= err <= 0.70 and err > mean_err + max(0.10, 2 * std_err):
        return "Germline_Heterozygous_Candidate"

    if sample_type == "tumor" and err > noise_threshold and non_ref_reads >= MIN_ALT_READS:
        return "Potential_Somatic_Mutation"

    return "Noise"


def main():
    if not COUNTS_CSV.exists():
        raise FileNotFoundError(f"Не знайдено {COUNTS_CSV}. Спочатку запусти src/02_parse_fastq.py!")

    print("1. Завантаження даних...")
    df = pd.read_csv(COUNTS_CSV)
    warmup_df = pd.read_csv(WARMUP_CSV)[["hp_id", "sequence", "anchor"]] if WARMUP_CSV.exists() else None

    total_rows = len(df)
    n_blood = df[df["sample_type"] == "blood"]["sample_id"].nunique()
    n_tumor = df[df["sample_type"] == "tumor"]["sample_id"].nunique()
    n_hps = df["hp_id"].nunique()
    print(f"   Усього записів (sample × HP): {total_rows:,}")
    print(f"   Зразків blood: {n_blood} | Зразків tumor: {n_tumor} | Унікальних HP: {n_hps}")

    # 2. Когортна статистика ОКРЕМО для blood та tumor (із ранжуванням!)
    print("2. Розрахунок та ранжування когортної статистики (окремо blood і tumor)...")
    cohort = (
        df.groupby(["sample_type", "hp_id", "chrom", "start", "end", "nucleotide", "ref_length", "amplicon_id"])
        .agg(
            n_samples=("sample_id", "nunique"),
            mean_depth=("depth", "mean"),
            median_depth=("depth", "median"),
            cohort_mean_error=("error_rate", "mean"),
            cohort_median_error=("error_rate", "median"),
            cohort_std_error=("error_rate", "std"),
            cohort_max_error=("error_rate", "max"),
            mean_del_rate=("del_rate", "mean"),
            mean_ins_rate=("ins_rate", "mean"),
            mean_del1=("del_1", "mean"),
            mean_del2plus=("del_2plus", "mean"),
            mean_ins1=("ins_1", "mean"),
            mean_ins2plus=("ins_2plus", "mean"),
        )
        .reset_index()
    )
    cohort["cohort_std_error"] = cohort["cohort_std_error"].fillna(0.0)
    cohort["stability_tier"] = cohort.apply(
        lambda r: get_stability_tier(r["cohort_mean_error"], r["mean_depth"]), axis=1
    )
    cohort["dominant_error_type"] = cohort.apply(get_dominant_error, axis=1)

    # Сортування: спочатку тип зразка, потім від найнестабільніших до найстабільніших
    cohort = cohort.sort_values(
        by=["sample_type", "cohort_mean_error", "mean_depth"],
        ascending=[True, False, False],
    ).reset_index(drop=True)
    cohort["rank_in_cohort"] = cohort.groupby("sample_type").cumcount() + 1
    cohort.to_csv(OUT_COHORT_CSV, index=False)
    print(f"   Збережено відсортовану статистику: {OUT_COHORT_CSV}")

    # 3. Класифікація кожного (sample, hp) + z-score для сортування кандидатів
    print("3. Класифікація варіантів та розрахунок z-score...")
    merged = df.merge(
        cohort[["sample_type", "hp_id", "cohort_mean_error", "cohort_std_error", "stability_tier"]],
        on=["sample_type", "hp_id"],
        how="left",
    )
    merged["z_score"] = np.where(
        merged["cohort_std_error"] > 0.001,
        (merged["error_rate"] - merged["cohort_mean_error"]) / merged["cohort_std_error"],
        0.0,
    ).round(2)
    merged["alt_reads"] = merged["depth"] - merged["ref_count"]
    merged["classification"] = merged.apply(classify_row, axis=1)
    merged = merged.sort_values(by=["classification", "z_score", "error_rate"], ascending=[True, False, False])
    merged.to_csv(OUT_CLASSIFIED_CSV, index=False)

    # Окрема таблиця ТІЛЬКИ цікавих кандидатів (відсортована за z-score)
    candidate_classes = [
        "Potential_Somatic_Mutation",
        "Germline_Heterozygous_Candidate",
        "Germline_Homozygous_Candidate",
    ]
    candidates = merged[merged["classification"].isin(candidate_classes)].sort_values(
        by=["z_score", "error_rate"], ascending=[False, False]
    )
    candidates.to_csv(OUT_CANDIDATES_CSV, index=False)
    print(f"   Збережено кандидатів: {len(candidates):,} -> {OUT_CANDIDATES_CSV}")

    # 4. Фінальний BED-файл (bedDetail)
    overall = (
        df.groupby(["hp_id", "chrom", "start", "end", "nucleotide", "ref_length", "amplicon_id"])
        .agg(
            n_samples=("sample_id", "nunique"),
            mean_depth=("depth", "mean"),
            mean_error=("error_rate", "mean"),
            mean_del=("del_rate", "mean"),
            mean_ins=("ins_rate", "mean"),
        )
        .reset_index()
        .sort_values(by="mean_error", ascending=False)
    )
    overall["stability_tier"] = overall.apply(lambda r: get_stability_tier(r["mean_error"], r["mean_depth"]), axis=1)
    if warmup_df is not None:
        overall = overall.merge(warmup_df, on="hp_id", how="left")

    bed_lines = [
        'track name="Homopolymer_HotSpots_Stats" description="ALT_Hackathon_Ranked_Stability" type=bedDetail'
    ]
    for _, r in overall.iterrows():
        hp_seq = r.get("sequence", r["nucleotide"] * int(r["ref_length"]))
        anchor = r.get("anchor", "N")
        del_obs = hp_seq[:-1]
        ins_obs = hp_seq + r["nucleotide"]
        stats_str = (
            f"REF={hp_seq};OBS={del_obs}/{ins_obs};ANCHOR={anchor};"
            f"TIER={r['stability_tier']};ERR={r['mean_error']:.4f};"
            f"DEL={r['mean_del']:.4f};INS={r['mean_ins']:.4f};"
            f"DEPTH={r['mean_depth']:.1f};N={int(r['n_samples'])}"
        )
        bed_lines.append(
            f"{r['chrom']}\t{int(r['start'])}\t{int(r['end'])}\t{r['hp_id']}\t{stats_str}\t{r['amplicon_id']}"
        )
    OUT_BED.write_text("\n".join(bed_lines) + "\n")

    # 5. ДЕТАЛЬНІ ГРАФІКИ (300 DPI)
    print("4. Побудова 4 детальних графіків (300 DPI)...")
    valid = merged[merged["depth"] >= MIN_DEPTH].copy()

    # Графік 1: Boxplot + індивідуальні точки (Error rate vs Length)
    lengths = sorted(valid["ref_length"].unique())
    fig, ax = plt.subplots(figsize=(11, 6))
    width = 0.35
    positions_b = [i - width / 2 for i in range(len(lengths))]
    positions_t = [i + width / 2 for i in range(len(lengths))]

    data_b = [valid[(valid["sample_type"] == "blood") & (valid["ref_length"] == L)]["error_rate"] * 100 for L in lengths]
    data_t = [valid[(valid["sample_type"] == "tumor") & (valid["ref_length"] == L)]["error_rate"] * 100 for L in lengths]

    bp_b = ax.boxplot(data_b, positions=positions_b, widths=width * 0.85, patch_artist=True,
                      showfliers=True, flierprops=dict(marker=".", markersize=2.5, alpha=0.3, color="#1f77b4"))
    bp_t = ax.boxplot(data_t, positions=positions_t, widths=width * 0.85, patch_artist=True,
                      showfliers=True, flierprops=dict(marker=".", markersize=2.5, alpha=0.3, color="#d62728"))

    for patch in bp_b["boxes"]:
        patch.set_facecolor("#1f77b4")
        patch.set_alpha(0.65)
    for patch in bp_t["boxes"]:
        patch.set_facecolor("#d62728")
        patch.set_alpha(0.65)

    for i, L in enumerate(lengths):
        n_obs = len(data_b[i]) + len(data_t[i])
        ax.text(i, 102, f"n={n_obs}", ha="center", va="bottom", fontsize=7.5, color="#333333", rotation=45)

    ax.set_xticks(range(len(lengths)))
    ax.set_xticklabels([str(L) for L in lengths])
    ax.set_ylim(-2, 112)
    ax.set_xlabel("Reference Homopolymer Length (bp)", fontsize=11)
    ax.set_ylabel("Error Rate (% of reads)", fontsize=11)
    ax.set_title(
        f"Homopolymer Error Rate Distribution by Repeat Length\n(depth ≥ {MIN_DEPTH}, total observations N={len(valid):,})",
        fontsize=12, fontweight="bold",
    )
    ax.legend([bp_b["boxes"][0], bp_t["boxes"][0]], [f"Blood ({n_blood} samples)", f"Tumor ({n_tumor} samples)"], loc="upper left")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "plot_1_error_vs_length_distribution.png", dpi=300)
    plt.close()

    # Графік 2: Deletion vs Insertion по нуклеотидах (A, T, G, C)
    nuc_stats = (
        valid.groupby(["nucleotide", "sample_type"])[["del_rate", "ins_rate"]]
        .mean()
        .reset_index()
    )
    nucs = ["A", "T", "G", "C"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
    for ax, stype, title in zip(axes, ["blood", "tumor"], [f"Blood ({n_blood} samples)", f"Tumor ({n_tumor} samples)"]):
        sub = nuc_stats[nuc_stats["sample_type"] == stype].set_index("nucleotide").reindex(nucs).fillna(0)
        x = np.arange(len(nucs))
        w = 0.35
        ax.bar(x - w / 2, sub["del_rate"] * 100, w, label="Deletions (-1, -2+)", color="#e74c3c", alpha=0.85)
        ax.bar(x + w / 2, sub["ins_rate"] * 100, w, label="Insertions (+1, +2+)", color="#3498db", alpha=0.85)
        ax.set_xticks(x)
        ax.set_xticklabels(nucs, fontsize=11)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xlabel("Homopolymer Base")
        ax.grid(axis="y", linestyle="--", alpha=0.4)
        ax.legend()
    axes[0].set_ylabel("Mean Error Rate (%)")
    fig.suptitle("Deletion vs. Insertion Error Bias by Nucleotide (depth ≥ 50)", fontsize=12, fontweight="bold")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "plot_2_del_vs_ins_by_nucleotide.png", dpi=300)
    plt.close()

    # Графік 3: Топ-20 найнестабільніших гомополімерів (Stacked: del_1, del_2+, ins_1, ins_2+)
    top20 = (
        valid.groupby(["hp_id", "nucleotide", "ref_length", "amplicon_id"])
        .agg(
            n_obs=("sample_id", "count"),
            mean_depth=("depth", "mean"),
            del1=("del_1", lambda s: (s / valid.loc[s.index, "depth"]).mean()),
            del2=("del_2plus", lambda s: (s / valid.loc[s.index, "depth"]).mean()),
            ins1=("ins_1", lambda s: (s / valid.loc[s.index, "depth"]).mean()),
            ins2=("ins_2plus", lambda s: (s / valid.loc[s.index, "depth"]).mean()),
            total_err=("error_rate", "mean"),
        )
        .reset_index()
        .sort_values("total_err", ascending=False)
        .head(20)
    )
    if not top20.empty:
        top20 = top20.iloc[::-1]
        labels = [
            f"{r.hp_id} | {r.nucleotide}×{r.ref_length} (d={r.mean_depth:.0f}, n={r.n_obs})"
            for r in top20.itertuples()
        ]
        fig, ax = plt.subplots(figsize=(11, 8))
        y = np.arange(len(top20))
        ax.barh(y, top20["del1"] * 100, label="Deletion -1 bp", color="#e74c3c")
        left = top20["del1"] * 100
        ax.barh(y, top20["del2"] * 100, left=left, label="Deletion ≤ -2 bp", color="#922b21")
        left += top20["del2"] * 100
        ax.barh(y, top20["ins1"] * 100, left=left, label="Insertion +1 bp", color="#3498db")
        left += top20["ins1"] * 100
        ax.barh(y, top20["ins2"] * 100, left=left, label="Insertion ≥ +2 bp", color="#1b4f72")
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontsize=8.5)
        ax.set_xlabel("Mean Error Rate (% of reads)")
        ax.set_title("Top 20 Least Stable Homopolymers — Error Breakdown (depth ≥ 50)", fontsize=12, fontweight="bold")
        ax.legend(loc="lower right")
        ax.grid(axis="x", linestyle="--", alpha=0.4)
        plt.tight_layout()
        plt.savefig(RESULTS_DIR / "plot_3_top20_unstable_stacked.png", dpi=300)
        plt.close()

    # Графік 4: Scatter Depth vs Error Rate по всіх спостереженнях
    fig, ax = plt.subplots(figsize=(10, 6))
    color_map = {
        "Noise": "#95a5a6",
        "High_Noise_Artifact": "#e67e22",
        "Germline_Heterozygous_Candidate": "#2ecc71",
        "Germline_Homozygous_Candidate": "#27ae60",
        "Potential_Somatic_Mutation": "#e74c3c",
    }
    for cls in ["Noise", "High_Noise_Artifact", "Germline_Heterozygous_Candidate", "Germline_Homozygous_Candidate", "Potential_Somatic_Mutation"]:
        sub = valid[valid["classification"] == cls]
        if not sub.empty:
            ax.scatter(
                sub["depth"], sub["error_rate"] * 100,
                s=12 if cls == "Noise" else 22,
                alpha=0.25 if cls == "Noise" else 0.75,
                color=color_map[cls],
                label=f"{cls} (n={len(sub):,})",
            )
    ax.set_xscale("log")
    ax.axhline(50, color="#2ecc71", linestyle="--", alpha=0.6, linewidth=1)
    ax.axhline(10, color="#7f8c8d", linestyle=":", alpha=0.6, linewidth=1)
    ax.set_xlabel("Sequencing Depth (log scale)")
    ax.set_ylabel("Error / Variant Rate (%)")
    ax.set_title(f"Variant Classification Across All Sample × Homopolymer Observations (N={len(valid):,})", fontsize=12, fontweight="bold")
    ax.legend(fontsize=8.5, loc="upper right")
    ax.grid(True, linestyle="--", alpha=0.35)
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "plot_4_depth_vs_error_classification.png", dpi=300)
    plt.close()

    # 6. Текстовий аналітичний звіт (analysis_report.md)
    tier_counts = overall["stability_tier"].value_counts().to_dict()
    cls_table = pd.crosstab(merged["classification"], merged["sample_type"]).to_markdown()
    top10_md = (
        overall[overall["mean_depth"] >= MIN_DEPTH]
        .head(10)[["hp_id", "chrom", "start", "nucleotide", "ref_length", "mean_depth", "mean_error", "mean_del", "mean_ins", "stability_tier"]]
        .to_markdown(index=False)
    )

    report = f"""# Звіт аналізу стабільності гомополімерів (ALT × KSE Hackathon)

## 1. Загальний обсяг даних
- **Кількість зразків:** {n_blood} blood, {n_tumor} tumor (аналіз виконано **окремо**, без парування)
- **Унікальних гомополімерів:** {n_hps}
- **Усього спостережень (sample × HP):** {total_rows:,} (з них з `depth ≥ {MIN_DEPTH}`: {len(valid):,})

## 2. Розподіл гомополімерів панелі за стабільністю
- **CRITICAL_UNSTABLE (error ≥ 30%):** {tier_counts.get('CRITICAL_UNSTABLE', 0)}
- **MODERATE_NOISE (10% ≤ error < 30%):** {tier_counts.get('MODERATE_NOISE', 0)}
- **STABLE_RELIABLE (error < 10%):** {tier_counts.get('STABLE_RELIABLE', 0)}
- **LOW_COVERAGE (mean depth < {MIN_DEPTH}):** {tier_counts.get('LOW_COVERAGE', 0)}

## 3. Класифікація варіантів (sample × HP)
{cls_table}

## 4. Топ-10 найменш стабільних ділянок (mean depth ≥ {MIN_DEPTH})
{top10_md}

## 5. Згенеровані файли
- `results/cohort_stability_ranked.csv` — повний рейтинг нестабільності окремо для `blood` і `tumor`
- `results/interesting_candidates.csv` — відсортовані за `z_score` кандидати (`Potential_Somatic_Mutation`, `Germline_*`)
- `results/homopolymer_hotspots_final.bed` — фінальний `bedDetail` зі статистикою та рівнем стабільності
- 4 графіки (300 DPI): `plot_1_error_vs_length_distribution.png`, `plot_2_del_vs_ins_by_nucleotide.png`, `plot_3_top20_unstable_stacked.png`, `plot_4_depth_vs_error_classification.png`
"""
    OUT_REPORT_MD.write_text(report, encoding="utf-8")
    print(f"\nГотово! Усе збережено в папці results/, включно зі звітом: {OUT_REPORT_MD}")


if __name__ == "__main__":
    main()