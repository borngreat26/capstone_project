# Privacy and Reproducibility Checklist

Run this before every push:

```bash
python run.py test                       # public demo + unit tests
git status --short
git diff --cached --name-only            # no data/, genotype, 23andMe or image files
```

Generated figures (`*.png`, `*.pdf`, `*.svg`, `*.jpg` under `results/` and `paper/`) are ignored and
are regenerated with the `run.py` targets listed in README.md ("Figures").

## Privacy

- [x] Git history reviewed: the only earlier commit contains `.gitignore` and `README.md`.
- [x] `.gitignore` excludes personal genotype files everywhere in the repository, not only in `data/`.
- [x] The original local weekly notebook is ignored. `notebooks/weekly_tasks.ipynb` is the version to publish.
- [x] Notebooks: every 23andMe step is wrapped in `if not HAS_23ANDME` (skips with a message when no `data/genome_*.txt`
  exists) and those cells' outputs are cleared before committing. Check with
  `git grep -il tiffany -- '*.ipynb'` that no personal values appear in outputs.
- [x] Demo genotypes contain only people from the public 1000 Genomes panel.
- [x] Owner reviewed the items below that needed a decision.

## Must Stay Local

- The raw 23andMe file and anything in `data/week5_results/`, including converted VCF, BCF, and PLINK files, call tables,
  scores, summaries, logs, and figures.
- `quater1_weekly_tasks.ipynb`, whose Week 5 outputs contain personal results, and its backups in `data/notebook_backups/`.

## Excluded Because of Size or Redistribution

- `data/LDREF/`, the full expression file, `data/reference/`, `data/sumstats/`, `data/Height.gwas.txt.gz`, and other `data/` folders.
- `plink2_binary` and `plink2/`: install PLINK2 as the README describes.

## Owner Decisions

Decided by the repository owner on 2026-11-06:

- **Demo expression values:** publishing the 12 genes of real GEUVADIS data in `data/demo/` is accepted.
- **The name "Tiffany" in the public notebook:** stays in the Week 5 text only. It contains no genotypes or results.
- **No `LICENSE` file:** none will be added. Without one, others have no formal permission to reuse the code.

## Reproducibility

- [x] `environment.yml` lists the versions from the working environment, and a fresh environment was built from it.
- [x] PLINK2 is configurable, with no personal absolute paths.
- [x] From a copy of only the publishable files, in a fresh environment: the demo ran, the tests passed, and Part 1
  reproduced its tables byte for byte.
- [x] Moving code into `src/` left all Part 1 result tables byte-identical.
- [x] Random seeds are fixed, and the demo's outputs are identical across runs.
- [ ] Linux and Windows are untested.
- [ ] The expression file has no confirmed direct download link; it was supplied through the course.

## Part 2 and Week 7 release review

- `notebooks/quarter1_project.ipynb` is the single project notebook. Its 23andMe comparison cells skip without a
  23andMe file; clear their outputs before committing if you ran them with personal data.
- `results/paper_figures/` and `paper/figures/` are ignored local paper collections that include
  personal figures. Only `results/paper_figures_public/` is public.
- Keep `data/private_part2/`, `data/week5_results/`, all original GWAS archives and selected
  GWAS weight files local. Source redistribution conditions also apply to original effects.
- Detailed Week 7 associations, lifted peaks and SNP/peak links can be regenerated and are
  ignored; public summary tables, case studies and plots are the release artifacts.
- The superseded `pilot150` run and frozen-protocol bookkeeping JSON files stay local.
- The Docker build uses an explicit code/demo allowlist; no private data, credentials, full
  datasets, notebook outputs or local binaries enter its context.

Before committing, list what Git would add and review it:

```bash
git status --short --untracked-files=all
git add -A && git diff --cached --stat
```

Review the staged diff before any commit or push. Image provenance and selected plots were
visually reviewed; a file list alone cannot prove every embedded image is safe.
