import re
from pathlib import Path
import pandas as pd
from Bio import SeqIO

# Автоматичні шляхи відносно кореня проєкту
BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw"
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# 1. Знаходимо файли у data/raw/
fasta_path = RAW_DIR / "hg19.fasta"
panel_bed_candidates = list(RAW_DIR.glob("OncoPanel_Hotspot_210_*.bed"))
if not panel_bed_candidates:
    raise FileNotFoundError("Не знайдено OncoPanel_Hotspot_210_*.bed у data/raw/")
panel_bed_path = panel_bed_candidates[0]

print(f"Читаємо FASTA: {fasta_path.name}")
print(f"Читаємо BED:   {panel_bed_path.name}")

# 2. Завантажуємо референсний геном hg19 у пам'ять
ref_genome = SeqIO.to_dict(SeqIO.parse(fasta_path, "fasta"))

# 3. Шукаємо гомополімери (4 і більше однакових літер підряд)
pattern = re.compile(r"(A{4,}|T{4,}|G{4,}|C{4,})")
csv_rows = []
bed_lines = [
    'track name="Homopolymer_HotSpots" description="ALT_Hackathon_Warmup" type=bedDetail'
]

hp_counter = 1

with open(panel_bed_path, "r") as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith(("#", "track", "browser")):
            continue

        parts = line.split("\t")
        chrom = parts[0]
        start = int(parts[1])
        end = int(parts[2])
        amplicon_id = parts[3] if len(parts) > 3 else f"{chrom}_{start}"

        # Узгоджуємо назву хромосоми (chr1 vs 1)
        if chrom not in ref_genome:
            alt_chrom = chrom.replace("chr", "") if chrom.startswith("chr") else f"chr{chrom}"
            if alt_chrom in ref_genome:
                chrom = alt_chrom
            else:
                continue

        # Витягуємо послідовність амплікона
        chrom_seq = ref_genome[chrom].seq
        amplicon_seq = str(chrom_seq[start:end]).upper()

        for match in pattern.finditer(amplicon_seq):
            hp_seq = match.group(0)
            nuc = hp_seq[0]
            hp_len = len(hp_seq)
            hp_start = start + match.start()
            hp_end = start + match.end()

            # Літера-якір (ANCHOR) — це 1 нуклеотид ПЕРЕД початком гомополімера
            anchor = str(chrom_seq[hp_start - 1]).upper() if hp_start > 0 else "N"

            # Рядок для зручної таблиці CSV
            csv_rows.append({
                "hp_id": f"HP_{hp_counter}",
                "chrom": chrom,
                "start": hp_start,
                "end": hp_end,
                "nucleotide": nuc,
                "length": hp_len,
                "sequence": hp_seq,
                "anchor": anchor,
                "amplicon_id": amplicon_id
            })

            # Рядки для файлу bedDetail (генеруємо делецію -1 та інсерцію +1)
            del_obs = hp_seq[:-1]
            ins_obs = hp_seq + nuc
            bed_lines.append(
                f"{chrom}\t{hp_start}\t{hp_end}\tHP_{hp_counter}\tREF={hp_seq};OBS={del_obs};ANCHOR={anchor}\t{amplicon_id}"
            )
            bed_lines.append(
                f"{chrom}\t{hp_start}\t{hp_end}\tHP_{hp_counter}\tREF={hp_seq};OBS={ins_obs};ANCHOR={anchor}\t{amplicon_id}"
            )

            hp_counter += 1

# 4. Сортуємо таблицю за довжиною (від найдовших) та зберігаємо
df = pd.DataFrame(csv_rows).sort_values(by="length", ascending=False).reset_index(drop=True)
csv_out = RESULTS_DIR / "warmup_homopolymers.csv"
bed_out = RESULTS_DIR / "warmup_homopolymers.bed"

df.to_csv(csv_out, index=False)
bed_out.write_text("\n".join(bed_lines) + "\n")

print(f"\nГотово! Знайдено {len(df)} гомополімерів довжиною > 3.")
print(f"CSV збережено у: {csv_out}")
print(f"BED збережено у: {bed_out}")
print("\nТоп-5 найдовших гомополімерів:")
print(df.head(5).to_string(index=False))