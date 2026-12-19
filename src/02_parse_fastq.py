import gzip
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

# Автоматичні шляхи відносно кореня проєкту
BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw"
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

WARMUP_CSV = RESULTS_DIR / "warmup_homopolymers.csv"
FASTA_PATH = RAW_DIR / "hg19.fasta"
BLOOD_DIR = RAW_DIR / "blood"
TUMOR_DIR = RAW_DIR / "tumor"
OUT_CSV = RESULTS_DIR / "homopolymer_counts.csv"

FLANK_SIZE = 12  # скільки нуклеотидів зліва і справа беремо як якір
MAX_HP_READ_LEN = 30  # захист від хибних збігів далеко в ріді

TRANS_TABLE = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(TRANS_TABLE)[::-1]


def open_fastq(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "r")


def iter_fastq_seqs(path: Path):
    """Швидкий генератор послідовностей із FASTQ (без зайвого оверхеду BioPython)."""
    with open_fastq(path) as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().strip().upper()
            f.readline()  # '+'
            f.readline()  # quality
            if seq:
                yield seq


def parse_sample_id(filename: str) -> str:
    # Наприклад: IonXpress_001-B301.fastq -> B301
    stem = filename.replace(".fastq.gz", "").replace(".fastq", "")
    if "-" in stem:
        return stem.split("-", 1)[1]
    return stem


def main():
    if not WARMUP_CSV.exists():
        raise FileNotFoundError(
            f"Не знайдено {WARMUP_CSV}. Спочатку запусти src/01_warmup_bed.py!"
        )

    print("1. Завантаження списку гомополімерів із warmup_homopolymers.csv...")
    hp_df = pd.read_csv(WARMUP_CSV)

    print("2. Завантаження референсного геному hg19.fasta...")
    ref_genome = SeqIO.to_dict(SeqIO.parse(FASTA_PATH, "fasta"))

    # Готуємо якорі (фланки) для кожного гомополімера
    targets = []
    # Індекс за першим 8-мером лівого фланка для надшвидкого пошуку в рідах
    kmer_len = 8
    left_index = defaultdict(list)

    for _, row in hp_df.iterrows():
        chrom = str(row["chrom"])
        if chrom not in ref_genome:
            alt_chrom = chrom.replace("chr", "") if chrom.startswith("chr") else f"chr{chrom}"
            if alt_chrom in ref_genome:
                chrom = alt_chrom
            else:
                continue

        chrom_seq = ref_genome[chrom].seq
        start = int(row["start"])
        end = int(row["end"])
        hp_len = int(row["length"])
        hp_nuc = str(row["nucleotide"]).upper()

        if start < FLANK_SIZE or end + FLANK_SIZE > len(chrom_seq):
            continue

        left_flank = str(chrom_seq[start - FLANK_SIZE : start]).upper()
        right_flank = str(chrom_seq[end : end + FLANK_SIZE]).upper()

        if "N" in left_flank or "N" in right_flank:
            continue

        # Зворотньо-комплементарні фланки для рідів зі зворотного ланцюга (-)
        rc_left = revcomp(right_flank)
        rc_right = revcomp(left_flank)

        idx = len(targets)
        targets.append(
            {
                "hp_id": row["hp_id"],
                "chrom": row["chrom"],
                "start": start,
                "end": end,
                "nucleotide": hp_nuc,
                "ref_length": hp_len,
                "amplicon_id": row["amplicon_id"],
                "left_flank": left_flank,
                "right_flank": right_flank,
                "rc_left": rc_left,
                "rc_right": rc_right,
            }
        )
        left_index[left_flank[:kmer_len]].append((idx, False))
        left_index[rc_left[:kmer_len]].append((idx, True))

    print(f"   Підготовлено {len(targets)} гомополімерів із чистими фланками ({FLANK_SIZE} bp).")

    # Збираємо всі FASTQ-файли
    sample_files = []
    if BLOOD_DIR.exists():
        for p in sorted(BLOOD_DIR.glob("*.fastq*")):
            sample_files.append(("blood", p))
    if TUMOR_DIR.exists():
        for p in sorted(TUMOR_DIR.glob("*.fastq*")):
            sample_files.append(("tumor", p))

    print(f"3. Знайдено файлів: {len(sample_files)} (blood + tumor).")
    if not sample_files:
        raise FileNotFoundError("Не знайдено FASTQ-файлів у data/raw/blood/ або data/raw/tumor/!")

    all_rows = []

    for i, (sample_type, fq_path) in enumerate(sample_files, start=1):
        sample_id = parse_sample_id(fq_path.name)
        print(f"   [{i}/{len(sample_files)}] Парсинг {sample_type}/{fq_path.name} ...", end=" ", flush=True)

        # Лічильники для кожного гомополімера у поточному зразку
        # [ref_count, del_1, del_2plus, ins_1, ins_2plus]
        counts = [[0, 0, 0, 0, 0] for _ in range(len(targets))]
        read_num = 0

        for seq in iter_fastq_seqs(fq_path):
            read_num += 1
            seq_len = len(seq)
            if seq_len < FLANK_SIZE * 2 + 1:
                continue

            # Перевіряємо k-мери у ріді, щоб не шукати всі сотні фланків підряд
            seen_targets = set()
            for pos in range(seq_len - FLANK_SIZE * 2):
                kmer = seq[pos : pos + kmer_len]
                candidates = left_index.get(kmer)
                if not candidates:
                    continue

                for idx, is_rc in candidates:
                    if idx in seen_targets:
                        continue
                    t = targets[idx]
                    l_flank = t["rc_left"] if is_rc else t["left_flank"]
                    r_flank = t["rc_right"] if is_rc else t["right_flank"]

                    if seq.startswith(l_flank, pos):
                        hp_start_in_read = pos + FLANK_SIZE
                        # Шукаємо правий фланг у межах розумної довжини гомополімера
                        search_end = min(seq_len, hp_start_in_read + MAX_HP_READ_LEN + FLANK_SIZE)
                        r_pos = seq.find(r_flank, hp_start_in_read, search_end)
                        if r_pos != -1:
                            obs_len = r_pos - hp_start_in_read
                            diff = obs_len - t["ref_length"]
                            c = counts[idx]
                            if diff == 0:
                                c[0] += 1
                            elif diff == -1:
                                c[1] += 1
                            elif diff <= -2:
                                c[2] += 1
                            elif diff == 1:
                                c[3] += 1
                            else:  # diff >= 2
                                c[4] += 1
                            seen_targets.add(idx)

        matched_hp = 0
        for idx, c in enumerate(counts):
            depth = c[0] + c[1] + c[2] + c[3] + c[4]
            if depth == 0:
                continue
            matched_hp += 1
            t = targets[idx]
            non_ref = depth - c[0]
            all_rows.append(
                {
                    "sample_id": sample_id,
                    "sample_type": sample_type,
                    "filename": fq_path.name,
                    "hp_id": t["hp_id"],
                    "chrom": t["chrom"],
                    "start": t["start"],
                    "end": t["end"],
                    "nucleotide": t["nucleotide"],
                    "ref_length": t["ref_length"],
                    "amplicon_id": t["amplicon_id"],
                    "depth": depth,
                    "ref_count": c[0],
                    "del_1": c[1],
                    "del_2plus": c[2],
                    "ins_1": c[3],
                    "ins_2plus": c[4],
                    "error_rate": round(non_ref / depth, 6),
                    "del_rate": round((c[1] + c[2]) / depth, 6),
                    "ins_rate": round((c[3] + c[4]) / depth, 6),
                }
            )

        print(f"{read_num:,} рідів -> покрито {matched_hp} HP")

    out_df = pd.DataFrame(all_rows)
    out_df.to_csv(OUT_CSV, index=False)
    print(f"\nГотово! Збережено {len(out_df):,} рядків у: {OUT_CSV}")


if __name__ == "__main__":
    main()