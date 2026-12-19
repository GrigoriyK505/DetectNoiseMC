from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    classification_report,
    mean_absolute_error,
    r2_score,
    roc_auc_score,
)
from sklearn.model_selection import KFold, StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

# Шляхи проєкту
BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw"
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

CLASSIFIED_CSV = RESULTS_DIR / "classified_variants.csv"
FASTA_PATH = RAW_DIR / "hg19.fasta"

# Вихідні файли бонусного модуля
OUT_FEATURES_CSV = RESULTS_DIR / "bonus_feature_table.csv"
OUT_IMPORTANCE_CSV = RESULTS_DIR / "bonus_feature_importance.csv"
OUT_METRICS_TXT = RESULTS_DIR / "bonus_model_metrics.txt"
OUT_SCORED_NEW_CSV = RESULTS_DIR / "bonus_new_panel_demo.csv"


def load_amplicon_coords() -> dict:
    """Читає координати 210 ампліконів із BED-файлу панелі."""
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


def extract_context_features(hp_df: pd.DataFrame, ref_genome: dict, amplicons: dict) -> pd.DataFrame:
    """Витягує контекстні ознаки послідовності навколо кожного унікального гомополімера."""
    rows = []

    # Попередньо рахуємо відстань до найближчого сусіднього гомополімера в тій самій хромосомі
    hp_sorted = hp_df.sort_values(["chrom", "start"]).reset_index(drop=True)
    nearest_dists = {}
    for chrom, grp in hp_sorted.groupby("chrom"):
        starts = grp["start"].values
        ends = grp["end"].values
        ids = grp["hp_id"].values
        for i in range(len(grp)):
            d_left = starts[i] - ends[i - 1] if i > 0 else 999
            d_right = starts[i + 1] - ends[i] if i < len(grp) - 1 else 999
            nearest_dists[ids[i]] = max(0, int(min(d_left, d_right, 999)))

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

        # Позиція всередині амплікона (з підказки у презентації ALT)
        amp_id = str(row["amplicon_id"])
        if amp_id in amplicons:
            amp_start, amp_end = amplicons[amp_id]
            amp_len = max(1, amp_end - amp_start)
            hp_mid = (start + end) / 2.0
            rel_pos = float(np.clip((hp_mid - amp_start) / amp_len, 0.0, 1.0))
            dist_to_edge = int(min(start - amp_start, amp_end - end))
        else:
            rel_pos = np.nan
            dist_to_edge = np.nan

        nuc = str(row["nucleotide"]).upper()
        rows.append(
            {
                "hp_id": row["hp_id"],
                "chrom": chrom,
                "start": start,
                "end": end,
                "amplicon_id": amp_id,
                "nucleotide": nuc,
                "is_at_rich": int(nuc in ("A", "T")),
                "hp_length": int(row["ref_length"]),
                "prev_base": left_10[-1] if left_10 else "N",
                "next_base": right_10[0] if right_10 else "N",
                "left_2mer": left_10[-2:] if len(left_10) >= 2 else left_10,
                "right_2mer": right_10[:2] if len(right_10) >= 2 else right_10,
                "flank_gc_10": round(gc_10, 4),
                "flank_gc_25": round(gc_25, 4),
                "rel_pos_in_amplicon": round(rel_pos, 4) if not np.isnan(rel_pos) else np.nan,
                "dist_to_amplicon_edge": max(0, dist_to_edge) if not np.isnan(dist_to_edge) else np.nan,
                "nearest_hp_dist": nearest_dists.get(row["hp_id"], 999),
            }
        )

    return pd.DataFrame(rows)


def build_preprocessor(num_features: list, cat_features: list, scale_numeric: bool = False) -> ColumnTransformer:
    num_steps = [("imputer", SimpleImputer(strategy="median"))]
    if scale_numeric:
        num_steps.append(("scaler", StandardScaler()))
    return ColumnTransformer(
        transformers=[
            ("num", Pipeline(num_steps), num_features),
            (
                "cat",
                Pipeline(
                    [
                        ("imputer", SimpleImputer(strategy="most_frequent")),
                        ("ohe", OneHotEncoder(handle_unknown="ignore")),
                    ]
                ),
                cat_features,
            ),
        ]
    )


def risk_recommendation(score: float) -> str:
    if score >= 0.30:
        return "HIGH_RISK: перенести межу амплікона / виключити або обов'язково підтверджувати ортогональним методом"
    if score >= 0.12:
        return "MEDIUM_RISK: збільшити глибину покриття та фільтрувати за когортним фоном"
    return "LOW_RISK: стандартна фільтрація"


def main():
    if not CLASSIFIED_CSV.exists():
        raise FileNotFoundError(
            f"Не знайдено {CLASSIFIED_CSV}. Спочатку запусти src/03_classify.py!"
        )

    print("1. Завантаження classified_variants.csv та hg19.fasta...")
    df = pd.read_csv(CLASSIFIED_CSV)
    ref_genome = SeqIO.to_dict(SeqIO.parse(FASTA_PATH, "fasta"))
    amplicons = load_amplicon_coords()

    # Унікальні гомополімери для витягування контекстних ознак
    unique_hp = df[
        ["hp_id", "chrom", "start", "end", "nucleotide", "ref_length", "amplicon_id"]
    ].drop_duplicates(subset=["hp_id"])

    print(f"2. Витягування контекстних ознак для {len(unique_hp)} унікальних гомополімерів...")
    ctx_df = extract_context_features(unique_hp, ref_genome, amplicons)

    # Прибираємо Low_Depth, щоб не вчитися на ненадійних вимірах
    valid_df = df[df["classification"] != "Low_Depth"].copy()
    valid_df["is_noise"] = valid_df["classification"].isin(
        ["Noise", "High_Noise_Artifact"]
    ).astype(int)

    # Об'єднуємо ознаки послідовності з розміткою (БЕЗ error_rate/depth у X!)
    feat_df = valid_df[["sample_id", "sample_type", "hp_id", "classification", "is_noise", "error_rate"]].merge(
        ctx_df, on="hp_id", how="inner"
    )
    feat_df.to_csv(OUT_FEATURES_CSV, index=False)
    print(f"   Збережено таблицю ознак ({len(feat_df):,} рядків): {OUT_FEATURES_CSV}")

    num_features = [
        "hp_length",
        "is_at_rich",
        "flank_gc_10",
        "flank_gc_25",
        "rel_pos_in_amplicon",
        "dist_to_amplicon_edge",
        "nearest_hp_dist",
    ]
    cat_features = ["nucleotide", "prev_base", "next_base", "left_2mer", "right_2mer"]
    all_features = num_features + cat_features

    metrics_lines = ["=== BONUS ML RESULTS (Sequence Context Noise Prediction) ===\n"]

    # ---------------------------------------------------------
    # ЗАДАЧА А: Бінарна класифікація шуму (StratifiedGroupKFold)
    # ---------------------------------------------------------
    print("3. Навчання класифікатора (Noise vs Biological Signal) із StratifiedGroupKFold по hp_id...")
    X_cls = feat_df[all_features]
    y_cls = feat_df["is_noise"]
    groups = feat_df["hp_id"]

    class_counts = y_cls.value_counts().to_dict()
    metrics_lines.append(f"Розподіл класів (без Low_Depth): {class_counts} (1=Noise, 0=Signal)\n")

    if y_cls.nunique() >= 2 and min(class_counts.values()) >= 5:
        n_splits = min(5, groups.nunique(), min(class_counts.values()))
        cv = StratifiedGroupKFold(n_splits=n_splits)

        lr_pipe = Pipeline(
            [
                ("prep", build_preprocessor(num_features, cat_features, scale_numeric=True)),
                ("clf", LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42)),
            ]
        )
        rf_pipe = Pipeline(
            [
                ("prep", build_preprocessor(num_features, cat_features, scale_numeric=False)),
                (
                    "clf",
                    RandomForestClassifier(
                        n_estimators=300,
                        random_state=42,
                        class_weight="balanced",
                        n_jobs=-1,
                    ),
                ),
            ]
        )

        for name, pipe in [("LogisticRegression (baseline)", lr_pipe), ("RandomForestClassifier", rf_pipe)]:
            oof_probs = pd.Series(index=feat_df.index, dtype=float)
            for tr_idx, va_idx in cv.split(X_cls, y_cls, groups=groups):
                pipe.fit(X_cls.iloc[tr_idx], y_cls.iloc[tr_idx])
                oof_probs.iloc[va_idx] = pipe.predict_proba(X_cls.iloc[va_idx])[:, 1]
            oof_preds = (oof_probs >= 0.5).astype(int)
            roc = roc_auc_score(y_cls, oof_probs)
            pr = average_precision_score(y_cls, oof_probs)
            metrics_lines.append(f"\n--- Classification: {name} ---")
            metrics_lines.append(f"Out-of-fold ROC-AUC: {roc:.4f}")
            metrics_lines.append(f"Out-of-fold PR-AUC : {pr:.4f}")
            metrics_lines.append(classification_report(y_cls, oof_preds, digits=3, zero_division=0))
            print(f"   {name}: ROC-AUC={roc:.4f}, PR-AUC={pr:.4f}")
    else:
        metrics_lines.append(
            "Занадто мало прикладів одного з класів для стабільної StratifiedGroupKFold класифікації.\n"
        )

    # ---------------------------------------------------------
    # ЗАДАЧА Б: Регресія рівня шуму по унікальних гомополімерах
    # (прямий noise_risk_score для дизайну нових панелей)
    # ---------------------------------------------------------
    print("4. Навчання регресора noise_risk_score (1 рядок = 1 унікальний hp_id)...")
    hp_target = (
        feat_df.groupby("hp_id")["error_rate"]
        .mean()
        .reset_index()
        .rename(columns={"error_rate": "mean_error_rate"})
    )
    reg_df = ctx_df.merge(hp_target, on="hp_id", how="inner")
    X_reg = reg_df[all_features]
    y_reg = reg_df["mean_error_rate"]

    reg_pipe = Pipeline(
        [
            ("prep", build_preprocessor(num_features, cat_features, scale_numeric=False)),
            (
                "reg",
                RandomForestRegressor(
                    n_estimators=400,
                    random_state=42,
                    n_jobs=-1,
                ),
            ),
        ]
    )

    kf = KFold(n_splits=min(5, len(reg_df)), shuffle=True, random_state=42)
    oof_err = np.zeros(len(reg_df))
    for tr_idx, va_idx in kf.split(X_reg):
        reg_pipe.fit(X_reg.iloc[tr_idx], y_reg.iloc[tr_idx])
        oof_err[va_idx] = reg_pipe.predict(X_reg.iloc[va_idx])

    mae = mean_absolute_error(y_reg, oof_err)
    r2 = r2_score(y_reg, oof_err)
    metrics_lines.append("\n--- Regression: RandomForestRegressor (expected error rate per HP) ---")
    metrics_lines.append(f"Кількість унікальних HP: {len(reg_df)}")
    metrics_lines.append(f"5-fold CV MAE: {mae:.4f} ({mae * 100:.2f}%)")
    metrics_lines.append(f"5-fold CV R² : {r2:.4f}\n")
    print(f"   RandomForestRegressor: MAE={mae:.4f}, R²={r2:.4f}")

    # Фінальне навчання на всіх унікальних HP для інтерпретації та скорингу нових панелей
    reg_pipe.fit(X_reg, y_reg)

    # Permutation importance по оригінальних (не розбитих на OHE) ознаках
    perm = permutation_importance(
        reg_pipe, X_reg, y_reg, n_repeats=20, random_state=42, n_jobs=-1
    )
    imp_df = (
        pd.DataFrame(
            {
                "feature": all_features,
                "importance_mean": perm.importances_mean,
                "importance_std": perm.importances_std,
            }
        )
        .sort_values("importance_mean", ascending=False)
        .reset_index(drop=True)
    )
    imp_df.to_csv(OUT_IMPORTANCE_CSV, index=False)

    # ---------------------------------------------------------
    # ВІЗУАЛІЗАЦІЇ (300 DPI)
    # ---------------------------------------------------------
    print("5. Побудова графіків аналізу контексту...")
    # Графік 1: Важливість ознак
    plt.figure(figsize=(8.5, 5.5))
    plot_imp = imp_df.sort_values("importance_mean", ascending=True)
    plt.barh(
        plot_imp["feature"],
        plot_imp["importance_mean"],
        xerr=plot_imp["importance_std"],
        color="#2563eb",
        alpha=0.85,
        capsize=3,
    )
    plt.title("Permutation Feature Importance (Sequence Context -> Noise Risk)")
    plt.xlabel("Mean Decrease in R²")
    plt.grid(axis="x", linestyle="--", alpha=0.4)
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "bonus_plot_feature_importance.png", dpi=300)
    plt.close()

    # Графік 2: Фактичний vs прогнозований рівень шуму (out-of-fold) за довжиною і типом нуклеотиду
    reg_df["predicted_error_oof"] = oof_err
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))

    # Панель A: Observed vs Predicted
    colors = reg_df["is_at_rich"].map({1: "#dc2626", 0: "#0284c7"})
    axes[0].scatter(
        reg_df["mean_error_rate"] * 100,
        reg_df["predicted_error_oof"] * 100,
        c=colors,
        alpha=0.75,
        edgecolors="white",
        linewidth=0.5,
    )
    lim = max(reg_df["mean_error_rate"].max(), reg_df["predicted_error_oof"].max()) * 105
    axes[0].plot([0, lim], [0, lim], linestyle="--", color="gray", linewidth=1)
    axes[0].set_title(f"Observed vs OOF Predicted Noise (R²={r2:.2f})")
    axes[0].set_xlabel("Observed Mean Error Rate (%)")
    axes[0].set_ylabel("Predicted Noise Risk (%)")
    axes[0].grid(True, linestyle="--", alpha=0.4)

    # Легенда вручну
    from matplotlib.lines import Line2D
    legend_handles = [
        Line2D([0], [0], marker="o", color="w", label="A/T homopolymer", markerfacecolor="#dc2626", markersize=7),
        Line2D([0], [0], marker="o", color="w", label="G/C homopolymer", markerfacecolor="#0284c7", markersize=7),
    ]
    axes[0].legend(handles=legend_handles, loc="upper left")

    # Панель B: Ризик шуму за довжиною та GC-контентом фланка
    gc_bins = pd.cut(reg_df["flank_gc_10"], bins=[0, 0.35, 0.55, 1.0], labels=["Low GC (<=35%)", "Mid GC (35-55%)", "High GC (>55%)"])
    gc_summary = reg_df.groupby(gc_bins, observed=False)["mean_error_rate"].agg(["mean", "count"])
    bars = axes[1].bar(gc_summary.index.astype(str), gc_summary["mean"] * 100, color=["#f59e0b", "#10b981", "#6366f1"], alpha=0.85)
    axes[1].set_title("Mean Noise Rate by Flanking GC% (±10 bp)")
    axes[1].set_ylabel("Mean Error Rate (%)")
    axes[1].grid(axis="y", linestyle="--", alpha=0.4)
    for bar, cnt in zip(bars, gc_summary["count"]):
        axes[1].text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.5, f"n={cnt}", ha="center", va="bottom", fontsize=9)

    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "bonus_plot_context_risk.png", dpi=300)
    plt.close()

    # ---------------------------------------------------------
    # ДЕМОНСТРАЦІЯ ЗАСТОСУВАННЯ ДЛЯ НОВИХ ПАНЕЛЕЙ
    # ---------------------------------------------------------
    print("6. Демонстрація скорингу кандидатних регіонів нової панелі...")
    demo_candidates = pd.DataFrame(
        [
            {
                "candidate_id": "NEW_CAND_1_long_polyT",
                "nucleotide": "T",
                "is_at_rich": 1,
                "hp_length": 11,
                "prev_base": "A",
                "next_base": "G",
                "left_2mer": "CA",
                "right_2mer": "GT",
                "flank_gc_10": 0.30,
                "flank_gc_25": 0.36,
                "rel_pos_in_amplicon": 0.50,
                "dist_to_amplicon_edge": 55,
                "nearest_hp_dist": 12,
            },
            {
                "candidate_id": "NEW_CAND_2_mid_polyA",
                "nucleotide": "A",
                "is_at_rich": 1,
                "hp_length": 7,
                "prev_base": "C",
                "next_base": "G",
                "left_2mer": "GC",
                "right_2mer": "GC",
                "flank_gc_10": 0.55,
                "flank_gc_25": 0.52,
                "rel_pos_in_amplicon": 0.12,
                "dist_to_amplicon_edge": 14,
                "nearest_hp_dist": 45,
            },
            {
                "candidate_id": "NEW_CAND_3_short_polyC",
                "nucleotide": "C",
                "is_at_rich": 0,
                "hp_length": 4,
                "prev_base": "T",
                "next_base": "A",
                "left_2mer": "GT",
                "right_2mer": "AG",
                "flank_gc_10": 0.60,
                "flank_gc_25": 0.58,
                "rel_pos_in_amplicon": 0.45,
                "dist_to_amplicon_edge": 60,
                "nearest_hp_dist": 180,
            },
        ]
    )
    demo_candidates["noise_risk_score"] = np.clip(
        reg_pipe.predict(demo_candidates[all_features]), 0.0, 1.0
    ).round(4)
    demo_candidates["recommendation"] = demo_candidates["noise_risk_score"].apply(risk_recommendation)
    demo_candidates.to_csv(OUT_SCORED_NEW_CSV, index=False)

    OUT_METRICS_TXT.write_text("\n".join(metrics_lines) + "\n")
    print(f"\nГотово! Усі бонусні артефакти збережено у {RESULTS_DIR}:")
    print(f" - {OUT_FEATURES_CSV.name}")
    print(f" - {OUT_IMPORTANCE_CSV.name}")
    print(f" - {OUT_METRICS_TXT.name}")
    print(f" - {OUT_SCORED_NEW_CSV.name}")
    print(" - bonus_plot_feature_importance.png")
    print(" - bonus_plot_context_risk.png")
    print("\nПриклад скорингу для нової панелі:")
    print(demo_candidates[["candidate_id", "hp_length", "nucleotide", "noise_risk_score", "recommendation"]].to_string(index=False))


if __name__ == "__main__":
    main()