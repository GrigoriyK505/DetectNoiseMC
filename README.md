# Signal or Noise? Filtering Homopolymer Artifacts in Cancer Sequencing Panel

Пайплайн для пошуку гомополімерних ділянок у таргетній онкологічній панелі (210 ампліконів), оцінки їхньої стабільності в даних секвенування Ion Torrent (FASTQ), data-driven класифікації профілів довжин (Cosine Similarity + ентропія Шеннона) та Unsupervised ML-кластеризації контекстів послідовності для проєктування нових панелей.

Проєкт розроблено в межах **ALT × KSE Winter Omics Hackathon**.

## Структура проєкту

```text
alt_omics_hackathon/
├── data/
│   ├── raw/                             # Вхідні дані (ігнорується Git)
│   │   ├── blood/                       # 29 FASTQ-файлів крові (VP_*)
│   │   ├── tumor/                       # 38 FASTQ-файлів пухлини (B301–B403)
│   │   ├── hg19.fasta                   # Референсний геном hg19
│   │   ├── OncoPanel_Hotspot_210_*.bed  # Координати 210 ампліконів панелі
│   │   ├── hotspot_region_Ion_Amp*.bed  # Додаткові регіони Ion AmpliSeq
│   │   └── Homopolymer_Hotspots_*mple.bed # Приклад формату bedDetail
│   └── processed/                       # Проміжні таблиці (ігнорується Git)
├── src/
│   ├── 01_warmup_bed.py                 # Пошук гомополімерів (> 3 bp) у панелі
│   ├── 02_parse_fastq.py                # Парсинг FASTQ та підрахунок depth/error_rate
│   ├── 03_classify.py                   # Когортна статистика та класифікація (Cosine Similarity + Entropy + Somatic Refinement)
│   └── 04_bonus_ml_context.py           # Unsupervised ML-кластеризація контекстів послідовності
├── results/                             # Згенеровані таблиці, BED-файли та звіти (без PNG)
├── requirements.txt                     # Залежності Python
├── .gitignore
└── README.md
```

## Вимоги та встановлення

Рекомендована версія Python: 3.10+.

### 1. Клонування репозиторію

```bash
git clone <URL_РЕПОЗИТОРІЮ>
cd alt_omics_hackathon
```

### 2. Створення віртуального середовища та встановлення залежностей

**macOS / Linux:**

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

**Windows:**

```bash
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

Основні бібліотеки (`requirements.txt`): `pandas`, `numpy`, `matplotlib`, `biopython`, `scikit-learn`, `tabulate`.

### 3. Підготовка вхідних даних

Файли секвенування та референсного геному не зберігаються в репозиторії (виключені через `.gitignore`). Розпакуйте архів організаторів у папку `data/raw/` так, щоб усередині знаходилися:

- підпапки `blood/` та `tumor/` з файлами `.fastq` (або `.fastq.gz`);
- референсний геном `hg19.fasta`;
- файл координат панелі `OncoPanel_Hotspot_210_*.bed`.

## Запуск пайплайну

Усі скрипти запускаються послідовно з кореневої директорії проєкту за активованого віртуального середовища `.venv`. Жоден зі скриптів (`01`–`04`) не генерує проміжні `.png`-графіки — вони створюють виключно чисті таблиці (`.csv`), `.bed` і текстові звіти (`.md` / `.txt`), на основі яких візуалізацію можна будувати окремо.

### Крок 1. Пошук гомополімерів (Warm-up)

```bash
python src/01_warmup_bed.py
```

Зчитує координати 210 ампліконів із BED-файлу, витягує послідовності з `hg19.fasta` та знаходить усі гомополімери довжиною 4 і більше однакових нуклеотидів підряд (`A{4,}|T{4,}|G{4,}|C{4,}`), визначаючи для кожного базовий якір (`ANCHOR` — 1 нуклеотид перед повтором).

**Вихідні файли:**

- `results/warmup_homopolymers.csv` — відсортований за довжиною список гомополімерів із координатами, якорем та ID амплікона.
- `results/warmup_homopolymers.bed` — файл у форматі `bedDetail` зі згенерованими делеціями (`-1`) та інсерціями (`+1`).

### Крок 2. Парсинг сирих рідів FASTQ

```bash
python src/02_parse_fastq.py
```

Вирізає з `hg19.fasta` фланкуючі якорі по 12 bp зліва і справа від кожного гомополімера (включно зі зворотньо-комплементарними послідовностями для зворотного ланцюга). Незалежно обробляє всі файли у `data/raw/blood/` та `data/raw/tumor/` без парування зразків.

**Вихідний файл:**

- `results/homopolymer_counts.csv` — для кожної пари `(sample_id, hp_id)` містить `depth`, `ref_count`, `del_1`, `del_2plus`, `ins_1`, `ins_2plus`, `error_rate`, `del_rate`, `ins_rate`.

### Крок 3. Когортна статистика та класифікація

```bash
python src/03_classify.py
```

Розраховує стабільність кожного гомополімера **окремо в когортах `blood` і `tumor`** (оскільки ідентифікатори зразків у папках не відповідають 1-в-1). Для класифікації використано **data-driven підхід без жорстких числових порогів**: вектор частот довжин `[del_2plus, del_1, ref, ins_1, ins_2plus]` для кожного `(sample_id, hp_id)` порівнюється за **косинусною схожістю (`Cosine Similarity`)** з еталонними архетипами, а також обчислюється нормалізована **ентропія Шеннона (`entropy` від 0 до 1)** та `z_score` відносно когортного фону.

**Класи (`results/classified_variants.csv`):**

- `Low_Depth` — недостатнє покриття (`depth < 30`).
- `Homozygous_Reference` — концентрація рідів в одному головному піку, який відповідає референсній довжині `hg19`.
- `Homozygous_Variant` — концентрація рідів в одному головному піку, що відрізняється від референсної довжини (`del_2plus`, `del_1`, `ins_1` або `ins_2plus`).
- `Heterozygous` — розподіл найближчий до профілю ~50/50 між двома домінантними довжинами.
- `Somatic_Candidate` — уточнений клас **лише для `tumor`** (без парування з кров'ю) за умов `depth >= 30`, `alt_reads >= 10` та `z_score >= 2.0` відносно фону когорти.
- `Excluded_Chaotic` — рівномірний, хаотичний розподіл по всіх 5 категоріях довжин (технічний шум/артефакт приладу).

**Вихідні файли:**

- `results/cohort_stability_ranked.csv` — рейтинг нестабільності окремо для `blood` і `tumor`, відсортований за `cohort_mean_entropy` та `cohort_mean_error`.
- `results/classified_variants.csv` — повна класифікація вимірів із метриками `confidence`, `entropy`, `z_score`, `top1_share`, `top2_share`.
- `results/interesting_candidates.csv` — відфільтровані не-референсні біологічні кандидати (`Somatic_Candidate`, `Heterozygous`, `Homozygous_Variant`), відсортовані за спаданням `z_score`, `confidence` і `depth`.
- `results/homopolymer_hotspots_final.bed` — фінальний файл `bedDetail` (пари записів `-1` та `+1`) із вбудованими метриками `CLASS`, `SOMATIC`, `MAX_Z`, `ERR`, `ENTROPY`, `DEL`, `INS`, `DEPTH`, `N`, відсортований за пріоритетністю від `Somatic_Candidate` до `Homozygous_Reference`, `Excluded_Chaotic` та `Low_Depth`.
- `results/analysis_report.md` — підсумковий звіт із ключовими метриками.

### Крок 4. Бонусний ML-модуль (Unsupervised кластеризація контекстів)

```bash
python src/04_bonus_ml_context.py
```

Модуль **не використовує** мітки хвороб чи результати класифікації з `results/classified_variants.csv`. Він працює напряму із сирими фізико-структурними вимірами з `results/homopolymer_counts.csv` (з фільтром `depth >= 50`) та ознаками послідовності з `hg19.fasta`:

- довжина гомополімера та тип основи (`A/T` vs `G/C`);
- GC-вміст та ентропія Шеннона у фланках ±10 bp і ±25 bp;
- відносна позиція всередині амплікона та відстань до його краю;
- відстань до найближчого сусіднього гомополімера та кількість сусідів у радіусі ±20 bp.

За допомогою **Unsupervised ML (`KMeans`, 4 кластери)** модель групує гомополімери виключно за структурою ДНК (без `error_rate` у вхідних ознаках), після чого профілює кожен кластер за фактичною частотою помилок приладу та формує рекомендації для дизайну нових панелей (`LOW_RISK_CONTEXT`, `MEDIUM_RISK_CONTEXT`, `HIGH_RISK_CONTEXT`).

**Вихідні файли:**

- `results/bonus_sequence_contexts.csv` — таблиця фізико-структурних ознак усіх унікальних гомополімерів із присвоєним `context_cluster`.
- `results/bonus_cluster_profiles.csv` — зведені профілі кластерів (середня довжина, `% A/T`, GC-вміст, ентропія, історична помилка приладу та рекомендація).
- `results/bonus_high_noise_patterns.csv` — зріз частоти помилок за комбінацією `(base_group, length_bin)`.
- `results/bonus_new_panel_risk_assessment.csv` — приклад оцінки нових кандидатних ділянок через приналежність до контекстного кластера.
- `results/bonus_report.txt` — текстовий звіт із профілями кластерів, патернами шуму та прикладом скорингу.

*(Перед повторним запуском після змін можна очистити старі бонусні файли: `rm -f results/bonus_*`)*

## Робота в команді (Git)

- Прямі коміти в `main` заблоковано правилом захисту гілки — для кожної задачі створюється окрема гілка (`git checkout -b feature/<назва>`), після чого відкривається Pull Request у `main`.
- Папки `data/raw/`, `data/processed/`, `.venv/`, `.vscode/` та файли `.fastq`, `.fasta`, `.zip` виключені з контролю версій у `.gitignore`.