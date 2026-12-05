"""Build interface for the Quarter 1 project: `python run.py <target> [<target> ...]`.

Each target runs existing scripts in order from the repository root. Run `python run.py help` for the list.
Targets that need the full (non-committed) data stop with a clear message when an input is missing.
"""
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable

# Inputs that must be downloaded by hand (see README.md, "Data"). The fetch step gets the rest.
PANEL = [f'data/LDREF/1000G.EUR.{c}.{ext}' for c in range(1, 23) for ext in ('bed', 'bim', 'fam')]
EXPRESSION = 'data/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt'
TABLE_A = 'data/quarter1_results/part1/table_A_genome_wide_cis_eqtl.tsv.gz'
GENCODE = 'data/quarter1_results/part1/gencode.v12.annotation.gtf.gz'
WEEK4_SPLIT = [f'data/week4_results/{name}.keep' for name in ('train', 'validation', 'test')]

TARGETS = {
    'test': ('Run the public demo on data/demo and the unit tests (seconds; no downloads).', None),
    'demo': ('Run only the public demo; writes results/demo/.', [[PY, 'scripts/run_demo.py']]),
    'data': ('Check the manual inputs and fetch the selected GWASs and ENCODE files (~200 MB).',
             [[PY, 'scripts/fetch_part2_week7.py']]),
    'eqtl': ('Part 1 genome-wide cis-eQTL mapping (3-5 min, ~1.3 GB of working files). Re-executes '
             'Part 1 of notebooks/quarter1_project.ipynb and copies tables to results/part1/.',
             [[PY, 'scripts/run_full_analysis.py']]),
    'prs': ('Part 2 disease PRS on the public reference panel, PCA, score correlations and the '
            'threshold/eQTL-overlap exploration (~1 min). Public-only: never reads private genotypes.',
            [[PY, 'scripts/run_disease_prs.py', '--skip-private'], [PY, 'scripts/run_pca.py'],
             [PY, 'scripts/analyze_prs.py'], [PY, 'scripts/expand_prs_exploration.py']]),
    'atac': ('Week 7 ENCODE ATAC-seq annotation of the saved Part 1 associations (~15 s; needs liftOver).',
             [[PY, 'scripts/run_week7.py']]),
    'expression-prediction': ('Frozen 150-gene expression-prediction pilot: audit Week 4, fit, evaluate '
                              'once, verify and summarize. Reuses saved models and metrics when present.',
                              [[PY, 'scripts/verify_week4_prediction.py'],
                               [PY, 'scripts/run_expression_prediction.py', '--stage', 'fit'],
                               [PY, 'scripts/run_expression_prediction.py', '--stage', 'evaluate'],
                               [PY, 'scripts/verify_prediction_experiment.py'],
                               [PY, 'scripts/analyze_expression_prediction.py']]),
    'notes': ('Rebuild the methods/results notes in docs/ from the saved result tables (seconds). Plots are '
              'drawn by the eqtl/prs/atac/expression-prediction stages.',
              [[PY, 'scripts/write_part2_week7_notes.py'], [PY, 'scripts/write_prediction_notes.py']]),
    'all': ('data, eqtl (only if Table A is missing), prs, atac, expression-prediction, notes.', None),
    'clean': ('Delete demo outputs and Python caches only. Never touches data/, results tables or notebooks.', None),
    'help': ('Show this list.', None),
}

REQUIREMENTS = {
    'eqtl': [EXPRESSION, *PANEL],
    'prs': PANEL,
    'atac': [TABLE_A, GENCODE, 'data/encode/ENCFF421XIL.bed'],
    'expression-prediction': [EXPRESSION, TABLE_A, *PANEL, *WEEK4_SPLIT],
}


def run(command):
    print('$', ' '.join('python' if part == PY else str(part) for part in command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def check_environment():
    """Stop early with a clear message when run outside the project environment."""
    import importlib.util
    missing = [name for name in ('numpy', 'pandas', 'scipy', 'matplotlib') if importlib.util.find_spec(name) is None]
    if missing:
        sys.exit(f"This Python ({PY}) is missing {', '.join(missing)}. Activate the project environment first: "
                 '`conda activate capstone` (create it with `conda env create -f environment.yml`).')


def require(target):
    missing = [path for path in REQUIREMENTS.get(target, []) if not (ROOT / path).exists()]
    if missing:
        sys.exit(f"Target '{target}' needs {len(missing)} missing input(s), e.g. {missing[0]}. "
                 'See "Data" in README.md, or run `python run.py test` for the public demo.')


def clean():
    """Remove only files this repository regenerates cheaply."""
    removed = 0
    demo = ROOT / 'results/demo'
    for path in demo.iterdir() if demo.exists() else []:
        if path.name != '.gitkeep':
            shutil.rmtree(path) if path.is_dir() else path.unlink()
            removed += 1
    for pattern in ('src/__pycache__', 'scripts/__pycache__', 'tests/__pycache__', '.pytest_cache',
                    'data/demo/work_tmp'):
        if (ROOT / pattern).exists():
            shutil.rmtree(ROOT / pattern)
            removed += 1
    print(f'Removed {removed} generated item(s). Data, result tables, figures and notebooks were kept.')


def build(target):
    if target not in TARGETS:
        sys.exit(f"Unknown target '{target}'. Run `python run.py help`.")
    if target == 'help':
        width = max(map(len, TARGETS))
        print(__doc__.strip().splitlines()[0] + '\n')
        for name, (description, _) in TARGETS.items():
            print(f'  {name:<{width}}  {description}')
        return
    if target == 'clean':
        return clean()
    check_environment()
    if target == 'test':
        run([PY, 'scripts/run_demo.py'])
        return run([PY, '-m', 'unittest', 'discover', '-s', 'tests', '-v'])
    if target == 'all':
        build('data')
        if not (ROOT / TABLE_A).exists():
            build('eqtl')
        for stage in ('prs', 'atac', 'expression-prediction', 'notes'):
            build(stage)
        return
    if target == 'data':
        missing = [path for path in [EXPRESSION, *PANEL] if not (ROOT / path).exists()]
        if missing:
            print(f'Note: {len(missing)} manual input(s) are missing, e.g. {missing[0]} (see README.md, "Data").')
    require(target)
    for command in TARGETS[target][1]:
        run(command)


def main(targets):
    for target in targets or ['help']:
        build(target)


if __name__ == '__main__':
    main(sys.argv[1:])
