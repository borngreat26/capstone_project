"""Shared figure output: every analysis figure is saved as a 320 dpi PNG plus a vector PDF."""
from pathlib import Path

import matplotlib.pyplot as plt


def save_figure(fig, path, dpi=320):
    """Lay out `fig`, write `<path>.png` and `<path>.pdf`, and close it. Any suffix on `path` is replaced."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path.with_suffix('.png'), dpi=dpi)
    fig.savefig(path.with_suffix('.pdf'))
    plt.close(fig)
