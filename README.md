# Signal or Noise? Filtering Homopolymer Artifacts in Cancer Sequencing Panel

Пайплайн для пошуку гомополімерних ділянок у таргетній онкологічній панелі (210 ампліконів), оцінки їхньої стабільності в даних секвенування Ion Torrent (FASTQ), класифікації варіантів (шум / гермлайн / потенційна соматична мутація) та прогнозування ризику шуму на основі контексту послідовності (Machine Learning).

Проєкт розроблено в межах **ALT × KSE Winter Omics Hackathon**.

## Структура проєкту

```text
alt_omics_hackathon/
├── data/
│   ├── raw/                             # Вхідні дані (ігнорується Git)
│   │   ├── blood/                       # 31 FASTQ-файл крові (VP_*)
│   │   ├── tumor/                       # 38 FASTQ-файлів пухлини (B301–B403)
│   │   ├── hg19.fasta                   # Референсний геном hg19
│   │   ├── OncoPanel_Hotspot_210_*.bed  # Координати 210 ампліконів панелі
│   │   ├── hotspot_region_Ion_Amp*.bed  # Додаткові регіони Ion AmpliSeq
│   │   └── Homopolymer_Hotspots_*mple.bed # Приклад формату bedDetail
│   └── processed/                       # Проміжні таблиці (ігнорується Git)
├── src/
│   ├── 01_warmup_bed.py                 # Пошук гомополімерів (> 3 bp) у панелі
│   ├── 02_parse_fastq.py                # Парсинг FASTQ та підрахунок depth/error_rate
│   ├── 03_classify.py                   # Когортна статистика, класифікація та графіки
│   └── 04_bonus_ml_context.py           # ML-модель прогнозування ризику шуму
├── results/                             # Згенеровані таблиці, BED-файли та графіки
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

Усі скрипти запускаються послідовно з кореневої директорії проєкту за активованого віртуального середовища `.venv`.

### Крок 1. Пошук гомополімерів (Warm-up)

```bash
python src/01_warmup_bed.py
```

Зчитує координати 210 ампліконів із BED-файлу, витягує послідовності з `hg19.fasta` та знаходить усі гомополімери довжиною 4 і більше однакових нуклеотидів підряд (`A{4,}|T{4,}|G{4,}|C{4,}`), визначаючи для кожного базовий якір (`ANCHOR`).

**Вихідні файли:**
- `results/warmup_homopolymers.csv` — відсортований за довжиною список гомополімерів із координатами та ID амплікона.
- `results/warmup_homopolymers.bed` — файл у форматі `bedDetail` зі згенерованими делеціями (`-1`) та інсерціями (`+1`).

### Крок 2. Парсинг сирих рідів FASTQ

```bash
python src/02_parse_fastq.py
```

Вирізає з `hg19.fasta` фланкуючі якорі по 12 bp зліва і справа від кожного гомополімера (включно зі зворотньо-комплементарними послідовностями для зворотного ланцюга). Незалежно обробляє всі файли у `data/raw/blood/` та `data/raw/tumor/` без парування зразків.

**Вихідний файл:**
- `results/homopolymer_counts.csv` — для кожної пари `(sample, hp_id)` містить `depth`, `ref_count`, `del_1`, `del_2plus`, `ins_1`, `ins_2plus`, `error_rate`, `del_rate`, `ins_rate`.

### Крок 3. Когортна статистика та класифікація

```bash
python src/03_classify.py
```

Розраховує стабільність кожного гомополімера окремо в когортах `blood` і `tumor`, оскільки ідентифікатори зразків у папках (`VP_*` та `B301–B403`) не відповідають 1-в-1.

**Логіка класифікації (`results/classified_variants.csv`):**
- `Low_Depth` — глибина прочитання `< 50`.
- `High_Noise_Artifact` — системний артефакт приладу (стабільно високий `error_rate` по всій когорті).
- `Noise` — технічний шум на рівні фону когорти або низька частота відхилень.
- `Germline_Heterozygous_Candidate` — VAF у межах `30%–70%`, суттєво вище за фон когорти.
- `Germline_Homozygous_Candidate` — VAF `>= 85%` (за винятком системних артефактів).
- `Potential_Somatic_Mutation` — кандидат у мутацію у зразках `tumor` (перевищення фонового шуму когорти та щонайменше 10 змінених рідів).

**Вихідні файли:**
- `results/cohort_stability_summary.csv` / `results/cohort_stability_ranked.csv` — статистика по когортах та рейтинг нестабільності регіонів.
- `results/classified_variants.csv` — повна класифікація вимірів.
- `results/interesting_candidates.csv` — відфільтровані біологічні кандидати, відсортовані за `z_score`.
- `results/homopolymer_hotspots_final.bed` — фінальний файл `bedDetail` зі статистикою.
- `results/analysis_report.md` — підсумковий звіт із ключовими метриками.
- Графіки (300 DPI):
  - `results/plot_1_error_vs_length_distribution.png` — розподіл помилок залежно від довжини повтору.
  - `results/plot_2_del_vs_ins_by_nucleotide.png` — асиметрія делецій та інсерцій за нуклеотидами.
  - `results/plot_3_top20_unstable_stacked.png` — топ-20 найменш стабільних гомополімерів.
  - `results/plot_4_depth_vs_error_classification.png` — співвідношення глибини та `error_rate` за класами.

### Крок 4. Бонусний ML-модуль (прогноз ризику шуму)

```bash
python src/04_bonus_ml_context.py
```

Будує регресійну модель для прогнозування об'єктивного показника `mean_error_rate` виключно за контекстом послідовності з `hg19.fasta` (без витоку даних із правил класифікації):
- довжина гомополімера та тип основи (`A/T` vs `G/C`);
- фланкуючі нуклеотиди та клас переходу (пурин/піримідин);
- GC-вміст та ентропія Шеннона у вікнах 10 bp і 25 bp;
- відносна позиція всередині амплікона та відстань до його краю;
- відстань до найближчого сусіднього гомополімера та їх кількість у радіусі ±20 bp.

Валідація виконується через `GroupKFold` (5 фолдів) із групуванням за `amplicon_id`. Порівнюються `DummyRegressor`, `RidgeRegression`, `RandomForestRegressor` та `HistGradientBoostingRegressor`.

**Вихідні файли:**
- `results/bonus_feature_table.csv` — таблиця контекстних ознак і цільових метрик.
- `results/bonus_model_benchmark.csv` — метрики (`MAE`, `RMSE`, `R²`) усіх 4 моделей.
- `results/bonus_feature_importance.csv` — permutation importance ознак.
- `results/bonus_new_panel_scored.csv` — приклад оцінки ризику (`risk_mean`, інтервал `P10–P90`) та рекомендацій для нових панелей (`LOW_RISK`, `MEDIUM_RISK`, `HIGH_RISK`).
- `results/bonus_model_metrics.txt` — зведений текстовий звіт.
- `results/bonus_plot_benchmark_and_fit.png` та `results/bonus_plot_feature_importance.png` — візуалізація результатів.

## Робота в команді (Git)

- Прямі коміти в `main` не використовуються — для кожної задачі створюється окрема гілка (`git checkout -b feature/<назва>`).
- Папки `data/raw/`, `data/processed/`, `.venv/`, `.vscode/` та файли `.fastq`, `.fasta`, `.zip` виключені з контролю версій у `.gitignore`.