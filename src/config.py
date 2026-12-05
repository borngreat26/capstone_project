"""Load analysis parameters from config/analysis.json.

Scientific constants (thresholds, window sizes, QC filters) live in that file rather than
being repeated across scripts. Values are read lazily, so importing this module has no side effects.
"""
import json
from functools import lru_cache
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
CONFIG_PATH = REPO_ROOT / 'config/analysis.json'
AUTOSOMES = range(1, 23)


@lru_cache(maxsize=None)
def get_config(path=CONFIG_PATH):
    """Return the parsed configuration dictionary (cached per path)."""
    with Path(path).open() as handle:
        return json.load(handle)


def reference_bfile(chrom, config=None):
    """PLINK prefix of the 1000 Genomes EUR reference panel for one autosome, as an absolute Path."""
    template = (config or get_config())['reference_panel']
    return REPO_ROOT / template.format(chrom=int(chrom))
