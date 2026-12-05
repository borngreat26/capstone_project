"""Pins config/analysis.json to the parameters reported in the Quarter 1 manuscript.

If one of these fails, a scientific parameter was changed. Update this test only on purpose, together with
the methods text and every affected result.
"""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.config import REPO_ROOT, get_config, reference_bfile
from src.prediction import THRESHOLDS


class ManuscriptParameterTests(unittest.TestCase):
    def test_published_parameters(self):
        config = get_config()
        self.assertEqual(config['genome_build'], 'GRCh37')
        self.assertEqual(config['cis_window_bp'], 500_000)
        self.assertEqual(config['significance_alpha'], 0.05)
        self.assertEqual(config['random_seed'], 42)
        self.assertEqual(config['prs'], {'p_threshold': 0.001, 'clump_r2': 0.1, 'clump_kb': 250,
                                         'min_info': 0.8, 'min_maf': 0.01})
        self.assertEqual(config['pca'], {'maf': 0.05, 'geno': 0.02, 'hwe': 1e-6,
                                         'indep_pairwise': [200, 50, 0.2], 'pcs_saved': 10})
        self.assertEqual(config['atac']['liftover_min_match'], 0.95)
        self.assertEqual(THRESHOLDS, (1.0, 0.05, 0.01, 0.001, 1e-5))
        self.assertEqual(config['expression_prediction']['primary_run'], 'pilot150_v2')

    def test_reference_panel_path(self):
        self.assertEqual(reference_bfile('7'), REPO_ROOT / 'data/LDREF/1000G.EUR.7')


if __name__ == '__main__':
    unittest.main()
