# Genetic Variation, Gene Expression, and Polygenic Scores

DSC 180A capstone, Quarter 1 project. We study how common genetic variants relate to gene expression and to
disease-associated traits, using public 1000 Genomes genotypes, GEUVADIS lymphoblastoid (LCL) expression,
published GWAS summary statistics and ENCODE chromatin accessibility.

**Quick check (no downloads, under a minute):**

```bash
conda env create -f environment.yml && conda activate capstone
python run.py test
```

## Research questions

1. **cis-eQTLs (Part 1).** Which common SNPs within ±500 kb of a protein-coding gene are associated with that
   gene's expression, genome-wide, and how many survive multiple-testing correction?
2. **Expression prediction.** How well can a training-only genotype score (LD clumping and a p-value threshold, P+T)
   predict expression in held-out people? We test this in a single-gene example and a 150-gene stratified pilot.
3. **Disease PRS (Part 2).** What do polygenic scores for rheumatoid arthritis, type 2 diabetes and schizophrenia look
   like in a European reference panel? Are they correlated with each other and with population-structure PCs? Where
   does one individual fall within the reference distribution?
4. **Chromatin accessibility (Week 7).** Do cis-eQTL SNPs overlap B-cell ATAC-seq peaks more often than tested
   SNPs in general?

## Headline results

These come from the committed tables under `results/`:

| Analysis | Result | Source |
|---|---|---|
| cis-eQTL tests | 6,597,508 SNP–gene tests in 14,661 protein-coding genes, 344 people | `results/part1/` |
| Significant pairs (BH / Bonferroni < 0.05) | 101,916 / 20,172 pairs, in 6,258 / 1,292 genes | `results/part1/correction_summary.tsv` |
| Strongest gene | RPS26 (chr12), p = 4.9 × 10⁻¹³⁷ | `results/part1/table_B_gene_summary.tsv` |
| Expression-prediction pilot | 150 genes; median test predictive R² = −0.03; 43% positive; 29 genes > 0.1 | `results/expression_prediction/pilot150_v2/` |
| Disease PRS (489 EUR people) | 229 (RA), 250 (T2D), 3,556 (SCZ) scoring SNPs at p ≤ 0.001 | `results/part2/prs_summary.tsv` |
| ATAC-seq overlap (unique SNPs) | 1.61% of all tested, 3.74% of BH-significant, 4.79% of Bonferroni-significant | `results/week7/snp_overlap_summary.tsv` |

The manuscript's numbers come from these tables and from the methods/results notes generated from them (`docs/` and
`results/paper_figures_public/*.md`). `python run.py figures` regenerates the notes from the saved tables.

## Repository structure

```text
├── run.py                      Build targets: python run.py help
├── config/analysis.json        Analysis parameters (thresholds, windows, QC, seeds) used by src/ and scripts/
├── environment.yml             Primary Conda environment (Python + PLINK2, liftOver, BCFtools, bedtools)
├── requirements.txt            Same Python pins for pip users (no command-line genomics tools)
├── Dockerfile, .dockerignore   Linux image with the demo and tests (code and demo data only)
├── src/                        Reusable, tested analysis code
│   ├── config.py               Loads config/analysis.json; reference-panel paths
│   ├── eqtl.py                 cis-eQTL regressions, BH/Bonferroni, gene summaries
│   ├── prediction.py           Training-only P+T expression prediction, metrics, seeded gene sampling
│   ├── prs.py                  GWAS QC, allele harmonization, clumping, scoring, z-scores, PC adjustment
│   ├── annotation.py           BED/GENCODE readers and SNP/gene–peak overlap (half-open intervals)
│   ├── locuszoom.py            Self-contained LocusZoom.js page for one locus
│   ├── plotting.py             Saves each figure as 320 dpi PNG + PDF
│   └── utils.py                Finds and runs PLINK2
├── scripts/                    Command-line steps, called by run.py (see "Pipeline")
├── notebooks/                  Analysis reports (see "Notebooks")
├── tests/                      unittest suite (runs under pytest too)
├── data/demo/                  Small public demo dataset, committed (see data/demo/README.md)
├── data/                       Everything else here is local and ignored by Git
├── results/                    Summary tables (committed); figures and large intermediates (ignored)
└── docs/                       Methods/results notes, GWAS inventory, release checklist, LaTeX figure snippets
```

`scripts/` also holds maintainer tools for the paper folders and demo (`export_paper_figures.py`,
`private_part2_report.py`, `render_locuszoom.py`, `build_demo_data.py`, `inspect_sumstats.py`). You do not need them to
reproduce the results.

## Environment setup

```bash
conda env create -f environment.yml
conda activate capstone
```

This installs Python 3.12, NumPy 2.2, pandas 2.2, SciPy 1.16, Matplotlib 3.10, the Jupyter execution libraries,
and PLINK2, UCSC liftOver, BCFtools and bedtools from conda-forge and Bioconda. SciPy ≥ 1.16 is required for the
vectorized `linregress(..., axis=1)` call. `requirements.txt` has the same Python pins for pip-only setups. With pip,
you must install PLINK2 (and liftOver, for Week 7) yourself.

**PLINK2** is located in this order: the `PLINK2_BIN` environment variable, `plink2` on `PATH`, then a local
`./plink2_binary`. Threads and memory per PLINK call are set in `config/analysis.json` (2 threads, 1 GB).

**Tested on:** macOS arm64 with a fresh environment built from `environment.yml`. On 2026-12-04 the 58 tests passed,
and the Part 2 and Week 7 stages reproduced every committed table byte for byte. The test suite also passes on Python
3.14 with pandas 3.0 and SciPy 1.18. There, some p-values differ from the committed tables in the 14th–15th significant
digit. Linux x86_64 is expected to work through Docker but was not re-tested in this revision. Windows is untested.

### Docker

```bash
docker build -t capstone-q1 .
docker run --rm capstone-q1                                          # public demo
docker run --rm capstone-q1 python -m unittest discover -s tests -v  # tests
```

The image copies only `environment.yml`, `run.py`, `config/`, `src/`, `scripts/`, `tests/` and `data/demo/`. Full
datasets, private files, notebooks and local binaries are never copied. The image was not rebuilt for this revision
because the Docker daemon was unavailable. On Apple Silicon, Docker builds for `linux/arm64` by default. If a
Bioconda package is missing for that platform, or to match x86 servers, build with `--platform linux/amd64`
(slower under emulation). To run a full-data
stage in the container, mount your local inputs at `/workspace/data` and an output folder at
`/workspace/results`. Never mount private genotype data into a public demonstration.

## Data

Only `data/demo/` is committed. Everything else is downloaded or supplied, stored at the paths below (relative to the
repository root), and ignored by Git.

| Data | Used by | Location | Access |
|---|---|---|---|
| 1000 Genomes EUR genotypes, GRCh37, 489 people | all stages | `data/LDREF/1000G.EUR.{1..22}.{bed,bim,fam}` | Public: [LDREF.tar.bz2](https://data.broadinstitute.org/alkesgroup/FUSION/LDREF.tar.bz2) |
| GEUVADIS LCL expression | Part 1, prediction | `data/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt` | Public study [E-GEUV-1](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-GEUV-1); our copy was supplied through the course. Decompress it if it ends in `.gz` |
| GENCODE v12 annotation (GRCh37) | Part 1, Week 7 | `data/quarter1_results/part1/gencode.v12.annotation.gtf.gz` | Public: [GENCODE 12](https://www.gencodegenes.org/human/release_12.html); the Part 1 notebook downloads it |
| RA, T2D and schizophrenia GWASs | Part 2 | `data/gwas_original/` | `python run.py data` (GWAS Catalog GCST005569 and GCST007517; author-hosted Pardiñas 2018 CLOZUK+PGC2) |
| ENCODE ATAC-seq ENCFF421XIL + hg38ToHg19 chain | Week 7 | `data/encode/` | `python run.py data` |
| Week 4 train/validation/test split | prediction | `data/week4_results/{train,validation,test}.keep` | Made in Week 4 (seed 42); local only |
| Height GWAS (simulated, PRS tutorial) and GRCh37 FASTA | Week 5 notebook | `data/Height.gwas.txt.gz`, `data/reference/` | [Course link](https://drive.google.com/file/d/1RWjk49QNZj9zvJHc9X_wyZ51fdy6xQjv/view); [1000 Genomes FASTA](https://1000genomes.s3.amazonaws.com/technical/reference/human_g1k_v37.fasta.gz) |
| Personal 23andMe genotypes | Week 5, target comparison | Local only | **Private. Never committed or redistributed.** |

```bash
mkdir -p data
curl -L -o data/LDREF.tar.bz2 https://data.broadinstitute.org/alkesgroup/FUSION/LDREF.tar.bz2
tar -xjf data/LDREF.tar.bz2 -C data
python run.py data        # fetches the GWASs and ENCODE files; existing files are kept
```

**Conventions:**
- All coordinates are GRCh37. ENCODE peaks are lifted from GRCh38 with liftOver at `-minMatch=0.95`.
- SNP positions are one-based. Peaks and gene intervals use half-open BED coordinates.
- Run every command from the repository root.

**Redistribution:** the schizophrenia GWAS is for noncommercial research. Its archive and all extracted GWAS weights
(`results/part2/*/weights.tsv`) stay local.

## Reproducing the analysis

`python run.py help` lists the targets. Each target runs the scripts shown, in order, and stops early if a required
input is missing.

| Target | Runs | Needs | Time / disk |
|---|---|---|---|
| `test` | `run_demo.py`, then the unit tests | nothing beyond the repo | ~10 s |
| `data` | `fetch_part2_week7.py` | internet | ~200 MB download |
| `eqtl` | Part 1 cells of `notebooks/quarter1_project.ipynb` (via `run_full_analysis.py`) | panel, expression | 3–5 min, ~1.3 GB |
| `prs` | `run_disease_prs.py --skip-private`, `run_pca.py`, `analyze_prs.py`, `expand_prs_exploration.py` | panel, GWASs | ~1 min |
| `atac` | `run_week7.py` | Part 1 Table A, GENCODE, ENCODE files, liftOver | ~15 s |
| `expression-prediction` | `verify_week4_prediction.py`, `run_expression_prediction.py --stage fit/evaluate`, `verify_prediction_experiment.py`, `analyze_expression_prediction.py` | panel, expression, Table A, Week 4 split | pilot fit ~1 min + ~450 MB genotype cache; reruns reuse saved models. A genome-wide run is projected at 14–56 min and ~0.9 GB |
| `figures` | `make_paper_support.py`, `write_prediction_notes.py`, `export_paper_figures.py` | saved results | seconds |
| `all` | `data`, then `eqtl` only if Table A is missing, then `prs`, `atac`, `expression-prediction`, `figures` | all of the above | |
| `clean` | deletes `results/demo/*` and Python caches only | | |

**Pipeline order.** `eqtl` produces Table A (`data/quarter1_results/part1/table_A_genome_wide_cis_eqtl.tsv.gz`,
6.6 M rows). `atac` and `expression-prediction` read it and never rerun the regressions. `prs` is independent of
Part 1, apart from the eQTL-overlap exploration, which reads Table A. `figures` only collects and summarizes saved
outputs.

**Notes on specific stages**
- **eqtl** executes the Part 1 cells of `notebooks/quarter1_project.ipynb` in place. Its saved outputs are
  refreshed, and the later report sections are left untouched.
- **prs** is public-only through `run.py`. Running `scripts/run_disease_prs.py` without `--skip-private` also
  compares a private target if its converted genotypes exist locally. Those outputs are written only to the ignored
  `data/private_part2/`.
- **expression-prediction** is a frozen, immutable experiment. `plan.json` records checksums of its inputs. If an
  input changes, for example after Table A is regenerated, the fit stage refuses to continue. Start a new experiment
  with `--run <new_name>` instead. A held-out test set is scored once; reruns reuse the saved metrics. A genome-wide
  run requires the explicit `--all-genes` flag and has **not** been launched.

### Three levels of reproduction

1. **Synthetic and demo testing (anyone, no downloads):** `python run.py test`. Runs the same functions on a small
   chr22 region of real public genotypes and expression, a **simulated** GWAS and synthetic ATAC peaks. It checks
   the computation, but its outputs are not the study's results.
2. **Public-data reproduction:** download the data above, then run `python run.py all`. This reproduces Part 1, the
   public PRS, PCA and correlation results, Week 7 and the prediction pilot. These are all committed tables except
   the private comparisons.
3. **Full reproduction including the individual comparison:** needs a 23andMe raw file. The original one is private
   and is never shared. Without one, the notebooks skip those steps with a message. Add your own `genome_*.txt` to
   `data/` to run them on your genotypes.

## Notebooks

| Notebook | Purpose |
|---|---|
| `notebooks/quarter1_project.ipynb` | Main report: Part 1 eQTL steps 1–5, expression prediction, Part 2 PRS/PCA/correlations, the individual 23andMe comparison, PRS exploration and Week 7, with figures. The Part 1 cells are what `run.py eqtl` executes. The later sections read saved results. |
| `notebooks/weekly_tasks.ipynb` | Weeks 1–7 course tasks with their original outputs. Weeks 3, 4 and 6 read small hand-prepared GENCODE extracts, so this notebook is not a one-command reproduction. |

**23andMe steps.** Week 5 and the Part 2 individual comparison need a personal 23andMe raw file. If no `genome_*.txt`
is in `data/`, those cells print `No 23andMe data found in data/ - skipping ...` and the rest of the notebook runs.
To include them, add your own 23andMe file to `data/`. Then run Week 5 of `weekly_tasks.ipynb` (converts it to
PLINK), `scripts/run_disease_prs.py` and `scripts/private_part2_report.py`. The original analyst's file is never
committed, and the saved outputs of these cells are cleared.

Notebooks open from the repository root or from `notebooks/`; their first cell switches to the root. Their figures
are saved in the notebook outputs, so no image files need to be committed.

## Figures

Generated images (`*.png`, `*.pdf`, `*.svg`, `*.jpg`) under `results/` and `paper/` are ignored by Git. To regenerate
them:

| Figures | Written to | Command |
|---|---|---|
| Part 1 (filtering, multiple testing, Manhattan, RPS26, LocusZoom) | `results/part1/figures/` | `python run.py eqtl`; the LocusZoom PNG additionally needs Playwright (`scripts/render_locuszoom.py`) |
| PRS distributions, correlations, SNP overlap | `results/part2/figures/` | `python run.py prs` |
| Reference PCA | `results/part2/pca/` | `python run.py prs` |
| Threshold stability, disease–eQTL overlap | `results/part2/exploration/figures/` | `python run.py prs` |
| ATAC-seq overlap, RPS26 accessibility, gene overlap | `results/week7/figures/` | `python run.py atac` |
| Prediction pilot | `results/expression_prediction/pilot150_v2/figures/` | `python run.py expression-prediction` |
| Demo plots | `results/demo/` | `python run.py demo` |
| Paper collection (reference-only) | `results/paper_figures_public/` | `python run.py figures` (copies the figures above) |

`results/figure_inventory.tsv` lists every figure with its source and caption. `docs/paper_figures.tex` has LaTeX
figure environments.

## Tests

```bash
python run.py test                          # demo + all tests
python -m unittest discover -s tests -v     # tests only (pytest tests/ also works)
```

- `test_scientific_units.py`: hand-verifiable synthetic checks. They cover:
  - regression slope, SE and p; untestable SNPs
  - cis-window bounds
  - allele swaps and strand flips; INFO/MAF filters
  - reduced-set target comparison
  - z-scores, percentiles and PC residuals
  - missing scoring variants; no held-out imputation
  - seeded sampling
  - BED/GTF coordinates and unique-SNP counting
- `test_workflow.py`: runs the demo twice and checks that the outputs are reproducible. Also checks PLINK scores
  against hand-decoded `.bed` dosages, sample alignment and GRCh37 positions.
- `test_expression_prediction.py`: predictive R² vs r², threshold selection, and that test data cannot affect
  fitting.
- `test_config.py`: pins `config/analysis.json` to the manuscript's parameters.
- `test_part2_results.py`: consistency of the committed Part 2 and Week 7 tables.
- `test_local_full_data.py`: reproduces Weeks 4–5 from full local data. Skipped when that data is absent.

## Limitations and privacy

- **Personal genotypes are excluded.** The Week 5 / Part 2 individual's 23andMe file, its converted files and every
  result derived from it stay on the analyst's computer. `.gitignore` blocks them repository-wide, and the notebooks
  skip those steps when the file is absent.
- **cis-eQTLs are associations.** A significant SNP may only tag the causal variant through LD. The model has no
  covariates for ancestry or technical factors.
- **PRS percentiles are ranks within 489 European-ancestry people.** They are not absolute disease risk and may not
  transfer to other ancestries. RA and T2D use targeted-array GWASs with limited, nonrandom genome coverage.
  PC adjustment is exploratory.
- **The prediction pilot is a stratified 150-gene sample,** not a genome-wide benchmark. Many genes have negative
  test R².
- **The GEUVADIS expression file** was supplied through the course; no direct download link has been confirmed.

## Troubleshooting

- **`PLINK2 was not found`:** activate the `capstone` environment or set `PLINK2_BIN=/path/to/plink2`.
- **`liftOver` aborts on macOS with `Library not loaded: /opt/homebrew/opt/libpng/...`:** Bioconda's arm64 build
  links Homebrew paths. `scripts/run_week7.py` sets `DYLD_FALLBACK_LIBRARY_PATH` to the Conda env's `lib/`
  automatically. If you call liftOver yourself, set it the same way, or `brew install libpng xz`.
- **`Target 'X' needs N missing input(s)`:** download the files in "Data", or use `python run.py test`.
- **`Run configuration/input changed. Use a new --run name`:** an input of the frozen prediction pilot changed (see
  "Notes on specific stages").
- **`ModuleNotFoundError: src`:** run commands from the repository root.

## References

- Course: [DSC 180A Quarter 1 Project](https://dsc-capstone.org/2026-27/assignments/projects/q1/),
  [genetic risk prediction capstone](https://tiffanyamariuta.github.io/capstone-genetic-risk-prediction/),
  [PRS tutorial (Choi et al.)](https://choishingwan.github.io/PRS-Tutorial/)
- Data: [1000 Genomes](https://www.internationalgenome.org/), [GEUVADIS E-GEUV-1](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-GEUV-1),
  [GENCODE 12](https://www.gencodegenes.org/human/release_12.html), [ENCODE](https://www.encodeproject.org/),
  [GWAS Catalog](https://www.ebi.ac.uk/gwas/)
- Software: [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/), [BCFtools/SAMtools](https://www.htslib.org/),
  [UCSC liftOver](https://genome.ucsc.edu/cgi-bin/hgLiftOver)
- Detailed methods: [Part 1 results](quarter1_part1_results.md), [weekly results](weekly_tasks_results.md),
  [Part 2 / Week 7 notes](docs/quarter1_part2_week7_methods_results.md),
  [expression prediction notes](docs/expanded_prediction_methods_results.md),
  [release checklist](docs/release_checklist.md)
