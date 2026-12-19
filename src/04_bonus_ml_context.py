import math
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from sklearn.cluster import KMeans
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

# Шляхи проєкту
BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw"
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

COUNTS_CSV = RESULTS_DIR / "homopolymer_counts.csv"
FASTA_PATH = RAW_DIR / "hg19.fasta"

# Вихідні файли (тільки таблиці та текст, без PNG)
OUT_CONTEXT_CSV = RESULTS_DIR / "bonus_sequence_contexts.csv"
OUT_CLUSTERS_CSV = RESULTS_DIR / "bonus_cluster_profiles.csv"
OUT_PATTERNS_CSV = RESULTS_DIR / "bonus_high_noise_patterns.csv"
OUT_NEW_PANEL_CSV = RESULTS_DIR / "bonus_new_panel_risk_assessment.csv"
OUT_REPORT_TXT = RESULTS_DIR / "bonus_report.txt"

MIN_DEPTH = 50
N_CLUSTERS = 4  # Кількість природних контекстних груп послідовностей


def shannon_entropy(seq: str) -> float:
    """Ентропія Шеннона: 0 = одноманітний повтор, 2 = максимальна різноманітність літер."""
    if not seq:
        return 0.0
    length = len(seq)
    counts = {b: seq.count(b) for b in "ACGT" if seq.count(b) > 0}
    return -sum((c / length) * math.log2(c / length) for c in counts.values())


def load_amplicon_coords() -> dict:
    """Читає координати ампліконів із BED-файлу панелі."""
    candidates = list(RAW_DIR.glob("OncoPanel_Hotspot_210_*.bed"))
    if not candidates:
        return {}
    amplicons = {}
    with open(candidates[0], "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) >= 4:
                amplicons[parts[3]] = (int(parts[1]), int(parts[2]))
    return amplicons


def extract_sequence_features(hp_df: pd.DataFrame, ref_genome: dict, amplicons: dict) -> pd.DataFrame:
    """Витягує суто фізико-структурні ознаки послідовності з референсу hg19."""
    hp_sorted = hp_df.sort_values(["chrom", "start"]).reset_index(drop=True)
    nearest_dists = {}
    hp_within_20 = {}

    for _, grp in hp_sorted.groupby("chrom"):
        starts = grp["start"].values
        ends = grp["end"].values
        ids = grp["hp_id"].values
        for i in range(len(grp)):
            dists = []
            for j in range(len(grp)):
                if i == j:
                    continue
                if j < i:
                    dists.append(max(0, starts[i] - ends[j]))
                else:
                    dists.append(max(0, starts[j] - ends[i]))
            nearest_dists[ids[i]] = int(min(dists)) if dists else 999
            hp_within_20[ids[i]] = sum(1 for d in dists if d <= 20)

    purines = {"A", "G"}
    rows = []

    for _, row in hp_df.iterrows():
        chrom = str(row["chrom"])
        if chrom not in ref_genome:
            alt_chrom = chrom.replace("chr", "") if chrom.startswith("chr") else f"chr{chrom}"
            chrom = alt_chrom if alt_chrom in ref_genome else chrom
        if chrom not in ref_genome:
            continue

        seq = ref_genome[chrom].seq
        start = int(row["start"])
        end = int(row["end"])
        seq_len = len(seq)

        left_10 = str(seq[max(0, start - 10) : start]).upper()
        right_10 = str(seq[end : min(seq_len, end + 10)]).upper()
        win_10 = left_10 + right_10

        left_25 = str(seq[max(0, start - 25) : start]).upper()
        right_25 = str(seq[end : min(seq_len, end + 25)]).upper()
        win_25 = left_25 + right_25

        gc_10 = (win_10.count("G") + win_10.count("C")) / len(win_10) if win_10 else 0.0
        gc_25 = (win_25.count("G") + win_25.count("C")) / len(win_25) if win_25 else 0.0

        prev_b = left_10[-1] if left_10 else "N"
        next_b = right_10[0] if right_10 else "N"
        nuc = str(row["nucleotide"]).upper()

        amp_id = str(row["amplicon_id"])
        if amp_id in amplicons:
            amp_start, amp_end = amplicons[amp_id]
            amp_len = max(1, amp_end - amp_start)
            rel_pos = float(np.clip(((start + end) / 2.0 - amp_start) / amp_len, 0.0, 1.0))
            dist_edge = int(min(start - amp_start, amp_end - end))
        else:
            rel_pos = np.nan
            dist_edge = np.nan

        rows.append(
            {
                "hp_id": row["hp_id"],
                "amplicon_id": amp_id,
                "chrom": chrom,
                "start": start,
                "end": end,
                "nucleotide": nuc,
                "is_at_rich": int(nuc in ("A", "T")),
                "hp_length": int(row["ref_length"]),
                "prev_base": prev_b,
                "next_base": next_b,
                "left_same_class": int((prev_b in purines) == (nuc in purines)),
                "right_same_class": int((next_b in purines) == (nuc in purines)),
                "flank_gc_10": round(gc_10, 4),
                "flank_gc_25": round(gc_25, 4),
                "flank_entropy_10": round(shannon_entropy(win_10), 4),
                "flank_entropy_25": round(shannon_entropy(win_25), 4),
                "rel_pos_in_amplicon": round(rel_pos, 4) if not np.isnan(rel_pos) else np.nan,
                "dist_to_amplicon_edge": max(0, dist_edge) if not np.isnan(dist_edge) else np.nan,
                "nearest_hp_dist": nearest_dists.get(row["hp_id"], 999),
                "neighbor_hp_count_20bp": hp_within_20.get(row["hp_id"], 0),
            }
        )

    return pd.DataFrame(rows)


def cluster_recommendation(mean_err: float) -> str:
    if mean_err >= 0.25:
        return "HIGH_RISK_CONTEXT: уникати при дизайні панелі або закладати ортогональну перевірку"
    if mean_err >= 0.10:
        return "MEDIUM_RISK_CONTEXT: збільшити глибину покриття та обережно інтерпретувати індели"
    return "LOW_RISK_CONTEXT: стабільний контекст послідовності"


def main():
    if not COUNTS_CSV.exists():
        raise FileNotFoundError(f"Не знайдено {COUNTS_CSV}. Спочатку запусти src/02_parse_fastq.py!")

    print("1. Завантаження сирих вимірів приладу (БЕЗ classified_variants.csv і БЕЗ міток хвороб)...")
    counts_df = pd.read_csv(COUNTS_CSV)
    counts_df = counts_df[counts_df["depth"] >= MIN_DEPTH].copy()

    # Один рядок = один унікальний гомополімер (його чиста фізика помилки приладу)
    hp_stats = (
        counts_df.groupby(["hp_id", "chrom", "start", "end", "nucleotide", "ref_length", "amplicon_id"])
        .agg(
            n_samples=("sample_id", "nunique"),
            mean_depth=("depth", "mean"),
            obs_mean_error=("error_rate", "mean"),
            obs_del_rate=("del_rate", "mean"),
            obs_ins_rate=("ins_rate", "mean"),
        )
        .reset_index()
    )

    print(f"2. Витягування контексту послідовності для {len(hp_stats)} унікальних гомополімерів...")
    ref_genome = SeqIO.to_dict(SeqIO.parse(FASTA_PATH, "fasta"))
    amplicons = load_amplicon_coords()
    ctx_df = extract_sequence_features(hp_stats, ref_genome, amplicons)

    dataset = ctx_df.merge(
        hp_stats[["hp_id", "n_samples", "mean_depth", "obs_mean_error", "obs_del_rate", "obs_ins_rate"]],
        on="hp_id",
        how="inner",
    )

    # Ознаки для Unsupervised кластеризації — ТІЛЬКИ структура послідовності (ніяких error_rate чи міток!)
    num_features = [
        "hp_length",
        "is_at_rich",
        "flank_gc_10",
        "flank_gc_25",
        "flank_entropy_10",
        "flank_entropy_25",
        "rel_pos_in_amplicon",
        "dist_to_amplicon_edge",
        "nearest_hp_dist",
        "neighbor_hp_count_20bp",
    ]
    cat_features = ["nucleotide"]
    cluster_features = num_features + cat_features

    preprocessor = ColumnTransformer(
        transformers=[
            ("num", Pipeline([("imputer", SimpleImputer(strategy="median")), ("scaler", StandardScaler())]), num_features),
            ("cat", Pipeline([("imputer", SimpleImputer(strategy="most_frequent")), ("ohe", OneHotEncoder(handle_unknown="ignore"))]), cat_features),
        ]
    )

    print(f"3. Unsupervised кластеризація (KMeans, {N_CLUSTERS} контекстні групи послідовностей)...")
    cluster_pipe = Pipeline(
        [
            ("prep", preprocessor),
            ("kmeans", KMeans(n_clusters=N_CLUSTERS, random_state=42, n_init=20)),
        ]
    )
    dataset["context_cluster"] = cluster_pipe.fit_predict(dataset[cluster_features])
    dataset.to_csv(OUT_CONTEXT_CSV, index=False)

    # Профілюємо кожен знайдений кластер: що це за тип послідовності і як часто в ньому помиляється прилад
    cluster_profiles = (
        dataset.groupby("context_cluster")
        .agg(
            n_homopolymers=("hp_id", "count"),
            avg_hp_length=("hp_length", "mean"),
            pct_at_rich=("is_at_rich", lambda s: round(s.mean() * 100, 1)),
            avg_flank_gc_10=("flank_gc_10", "mean"),
            avg_entropy_10=("flank_entropy_10", "mean"),
            avg_nearest_hp_dist=("nearest_hp_dist", "mean"),
            obs_mean_error=("obs_mean_error", "mean"),
            obs_del_rate=("obs_del_rate", "mean"),
            obs_ins_rate=("obs_ins_rate", "mean"),
        )
        .reset_index()
        .sort_values("obs_mean_error", ascending=False)
        .reset_index(drop=True)
    )
    cluster_profiles["recommendation"] = cluster_profiles["obs_mean_error"].apply(cluster_recommendation)
    cluster_profiles.to_csv(OUT_CLUSTERS_CSV, index=False)

    # Окремий зріз патернів: довжина x тип нуклеотиду (проста прозора статистика для дизайну панелей)
    dataset["length_bin"] = pd.cut(
        dataset["hp_length"],
        bins=[0, 5, 7, 9, 100],
        labels=["4-5 bp", "6-7 bp", "8-9 bp", "10+ bp"],
    )
    dataset["base_group"] = dataset["is_at_rich"].map({1: "A/T", 0: "G/C"})
    patterns_df = (
        dataset.groupby(["base_group", "length_bin"], observed=False)
        .agg(
            n_hp=("hp_id", "count"),
            mean_error=("obs_mean_error", "mean"),
            max_error=("obs_mean_error", "max"),
            mean_del=("obs_del_rate", "mean"),
            mean_ins=("obs_ins_rate", "mean"),
        )
        .reset_index()
        .sort_values("mean_error", ascending=False)
    )
    patterns_df.to_csv(OUT_PATTERNS_CSV, index=False)

    # Демонстрація для нових панелей: визначаємо, до якого КОНТЕКСТНОГО КЛАСТЕРУ належить нова ділянка
    demo_new = pd.DataFrame(
        [
            {
                "candidate_id": "NEW_CAND_1_long_polyT",
                "nucleotide": "T",
                "is_at_rich": 1,
                "hp_length": 11,
                "flank_gc_10": 0.25,
                "flank_gc_25": 0.30,
                "flank_entropy_10": 1.35,
                "flank_entropy_25": 1.55,
                "rel_pos_in_amplicon": 0.50,
                "dist_to_amplicon_edge": 55,
                "nearest_hp_dist": 10,
                "neighbor_hp_count_20bp": 1,
            },
            {
                "candidate_id": "NEW_CAND_2_mid_polyA",
                "nucleotide": "A",
                "is_at_rich": 1,
                "hp_length": 7,
                "flank_gc_10": 0.55,
                "flank_gc_25": 0.52,
                "flank_entropy_10": 1.85,
                "flank_entropy_25": 1.90,
                "rel_pos_in_amplicon": 0.12,
                "dist_to_amplicon_edge": 14,
                "nearest_hp_dist": 45,
                "neighbor_hp_count_20bp": 0,
            },
            {
                "candidate_id": "NEW_CAND_3_short_polyC",
                "nucleotide": "C",
                "is_at_rich": 0,
                "hp_length": 4,
                "flank_gc_10": 0.60,
                "flank_gc_25": 0.58,
                "flank_entropy_10": 1.95,
                "flank_entropy_25": 1.96,
                "rel_pos_in_amplicon": 0.45,
                "dist_to_amplicon_edge": 60,
                "nearest_hp_dist": 180,
                "neighbor_hp_count_20bp": 0,
            },
        ]
    )

    demo_new["assigned_cluster"] = cluster_pipe.predict(demo_new[cluster_features])
    demo_new = demo_new.merge(
        cluster_profiles[["context_cluster", "obs_mean_error", "recommendation"]].rename(
            columns={"context_cluster": "assigned_cluster", "obs_mean_error": "cluster_historical_error"}
        ),
        on="assigned_cluster",
        how="left",
    )
    demo_new.to_csv(OUT_NEW_PANEL_CSV, index=False)

    # Текстовий звіт (замість PNG)
    report_lines = [
        "=== BONUS UNSUPERVISED ML: SEQUENCE CONTEXT CLUSTERING ===",
        "Принцип: модель НЕ вчиться на мітках хвороб чи результатах класифікації (03_classify.py).",
        "Вона групує гомополімери виключно за структурою послідовності ДНК для дизайну нових панелей.\n",
        "--- 1. ПРОФІЛІ КЛАСТЕРІВ ПОСЛІДОВНОСТЕЙ ---",
        cluster_profiles.round(4).to_string(index=False),
        "\n--- 2. ЧАСТОТА ПОМИЛОК ЗА ДОВЖИНОЮ ТА ТИПОМ НУКЛЕОТИДУ ---",
        patterns_df.round(4).to_string(index=False),
        "\n--- 3. ПРИКЛАД ОЦІНКИ НОВИХ КАНДИДАТНИХ ДІЛЯНОК ---",
        demo_new[
            ["candidate_id", "nucleotide", "hp_length", "assigned_cluster", "cluster_historical_error", "recommendation"]
        ].round(4).to_string(index=False),
    ]
    OUT_REPORT_TXT.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print("\n" + "\n".join(report_lines))
    print(f"\nГотово! Збережено файли (без PNG) у {RESULTS_DIR}:")
    for p in [OUT_CONTEXT_CSV, OUT_CLUSTERS_CSV, OUT_PATTERNS_CSV, OUT_NEW_PANEL_CSV, OUT_REPORT_TXT]:
        print(f" - {p.name}")


if __name__ == "__main__":
    main()