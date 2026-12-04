"""Small, hand-verifiable unit tests for the scientific helpers in src/.

Every input is synthetic and built inside the test, so these run without any downloaded or private data.
Run from the repository root:  python -m unittest tests.test_scientific_units -v
"""
import gzip
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.annotation import interval_counts, read_gencode_genes, read_peaks, snp_counts
from src.eqtl import add_multiple_testing_columns, fit_cis
from src.prediction import balanced_pick, gene_data, metrics, scores_from_frame
from src.prs import (gwas_qc, harmonize_to_reference, jaccard, read_bim, relative_position, residualize,
                     score_bfile, score_by_chromosome, standardize)
from src.utils import REPO_ROOT


def variant_table(genotypes, ids, snps=None, counted='A', alt='G', pos=None):
    """PLINK .traw-like frame: one row per SNP, one FID_IID column per person."""
    genotypes = np.atleast_2d(np.asarray(genotypes, dtype=float))
    snps = snps or [f's{i}' for i in range(len(genotypes))]
    return pd.DataFrame({'CHR': 1, 'SNP': snps, 'POS': pos or list(range(1, len(snps) + 1)),
                         'COUNTED': counted, 'ALT': alt,
                         **{f'{p}_{p}': genotypes[:, i] for i, p in enumerate(ids)}})


class CisRegressionTests(unittest.TestCase):
    ids = [f'p{i}' for i in range(6)]
    columns = {p: f'{p}_{p}' for p in ids}

    def test_hand_computed_regression(self):
        # g = 0,0,1,1,2,2 and y = 0,2,2,4,4,6: slope 8/4 = 2, residuals +/-1, SSE 6,
        # sigma^2 = 6/4, SE = sqrt(1.5/4), t = 2/SE on 4 degrees of freedom.
        y = pd.Series([0, 2, 2, 4, 4, 6], index=self.ids, dtype=float)
        result = fit_cis(variant_table([0, 0, 1, 1, 2, 2], self.ids), self.ids, y, self.columns).iloc[0]
        se = np.sqrt(1.5 / 4)
        self.assertAlmostEqual(result.BETA, 2.0)
        self.assertAlmostEqual(result.SE, se)
        self.assertAlmostEqual(result.P, 2 * stats.t.sf(2 / se, 4))
        self.assertEqual(result.N, 6)

    def test_untestable_snps_are_dropped(self):
        y = pd.Series([0, 2, 2, 4, 4, 6], index=self.ids, dtype=float)
        table = pd.concat([
            variant_table([0, 0, 1, 1, 2, 2], self.ids, ['ok']),
            variant_table([1, 1, 1, 1, 1, 1], self.ids, ['constant']),
            variant_table([0, 0, 1, 1, 2, 2], self.ids, ['indel'], counted='AT'),
            variant_table([0, 0, 1, 1, 2, 2], self.ids, ['same_alleles'], counted='G'),
            variant_table([0, np.nan, np.nan, np.nan, np.nan, 2], self.ids, ['too_few_calls']),
        ], ignore_index=True)
        self.assertEqual(fit_cis(table, self.ids, y, self.columns).SNP.tolist(), ['ok'])

    def test_missing_genotypes_and_expression_reduce_n(self):
        y = pd.Series([0, 2, 2, 4, 4, np.nan], index=self.ids, dtype=float)
        result = fit_cis(variant_table([0, np.nan, 1, 1, 2, 2], self.ids), self.ids, y, self.columns).iloc[0]
        self.assertEqual(result.N, 4)  # one missing call, one missing expression value
        self.assertAlmostEqual(result.BETA, np.polyfit([0, 1, 1, 2], [0, 2, 4, 4], 1)[0])

    def test_empty_input_keeps_columns(self):
        y = pd.Series(np.arange(6.0), index=self.ids)
        result = fit_cis(variant_table([1] * 6, self.ids), self.ids, y, self.columns)
        self.assertTrue(result.empty)
        self.assertTrue({'BETA', 'SE', 'P', 'N'} <= set(result.columns))

    def test_bh_is_monotone_and_never_below_raw_p(self):
        p = np.array([0.04, 0.001, 0.03, 0.5, 0.02])
        corrected = add_multiple_testing_columns(pd.DataFrame({'Gene_ID': 'g', 'SNP': list('abcde'), 'P': p}))
        self.assertTrue((corrected.P_BH >= corrected.P).all())
        ordered = corrected.sort_values('P')
        self.assertTrue(ordered.P_BH.is_monotonic_increasing)
        # Hand value: largest p (0.5, rank 5) keeps 0.5; 0.04 at rank 4 -> 0.05.
        self.assertAlmostEqual(corrected.set_index('SNP').loc['a', 'P_BH'], 0.05)


class CisWindowTests(unittest.TestCase):
    def test_window_is_inclusive_500kb_and_clipped_at_one(self):
        ids = ['p0', 'p1', 'p2']
        positions = [499_999, 500_000, 1_000_000, 1_500_000, 2_500_000, 2_500_001]
        variants = variant_table(np.zeros((len(positions), 3)), ids, pos=positions)
        gene = pd.Series({'Gene_Start': 1_000_000, 'Gene_End': 2_000_000})
        frame = gene_data(gene, variants[['CHR', 'SNP', 'POS', 'COUNTED', 'ALT']], np.zeros((len(positions), 3)),
                          [f'{p}_{p}' for p in ids])
        self.assertEqual(frame.POS.tolist(), [500_000, 1_000_000, 1_500_000, 2_500_000])
        near_start = pd.Series({'Gene_Start': 100, 'Gene_End': 200})
        frame = gene_data(near_start, variants[['CHR', 'SNP', 'POS', 'COUNTED', 'ALT']].assign(POS=[1, 2, 500_200, 500_201, 9, 10]),
                          np.zeros((len(positions), 3)), [f'{p}_{p}' for p in ids])
        self.assertEqual(sorted(frame.POS.tolist()), [1, 2, 9, 10, 500_200])

    def test_missing_dosages_become_nan(self):
        frame = gene_data(pd.Series({'Gene_Start': 10, 'Gene_End': 20}),
                          pd.DataFrame({'CHR': [1], 'SNP': ['s'], 'POS': [15], 'COUNTED': ['A'], 'ALT': ['G']}),
                          np.array([[2, -1]], dtype=np.int8), ['a_a', 'b_b'])
        self.assertEqual(frame.a_a.iloc[0], 2)
        self.assertTrue(np.isnan(frame.b_b.iloc[0]))


class HarmonizationAndQcTests(unittest.TestCase):
    panel = pd.DataFrame({'CHR': [1, 1], 'SNP': ['x', 'y'], 'CM': 0.0, 'BP': [10, 20], 'R1': ['A', 'C'], 'R2': ['G', 'T']})

    def test_swapped_and_complemented_alleles_keep_effect_direction(self):
        # x: GWAS reports C/T, the reverse-strand form of G/A, with effect on C (= G on the panel strand).
        # y: GWAS effect allele T is the panel's second allele; the beta must not be negated.
        gwas = pd.DataFrame({'CHR': [1, 1], 'BP': [10, 20], 'SNP': ['x', 'y'], 'A1': ['C', 'T'], 'A2': ['T', 'C'],
                             'BETA': [-0.3, 0.7], 'P': [1e-4, 1e-5]})
        harmonized, counts = harmonize_to_reference(gwas, self.panel)
        result = harmonized.set_index('SNP')
        self.assertEqual((result.loc['x', 'A1'], result.loc['x', 'A2'], result.loc['x', 'BETA']), ('G', 'A', -0.3))
        self.assertEqual((result.loc['y', 'A1'], result.loc['y', 'BETA']), ('T', 0.7))
        self.assertEqual(counts['Complemented to match the panel strand'], 1)

    def test_info_and_maf_filters_are_strict(self):
        gwas = pd.DataFrame({'SNP': list('abcd'), 'A1': 'A', 'A2': 'G', 'P': 0.1,
                             'INFO': [0.8, 0.81, 0.9, 0.9], 'MAF': [0.2, 0.2, 0.01, 0.011]})
        self.assertEqual(gwas_qc(gwas).SNP.tolist(), ['b', 'd'])

    def test_invalid_p_values_are_removed(self):
        gwas = pd.DataFrame({'SNP': list('abc'), 'A1': 'A', 'A2': 'G', 'P': [-0.1, 1.5, np.nan]})
        self.assertTrue(gwas_qc(gwas).empty)

    def test_reduced_set_uses_only_variants_present_in_target(self):
        """A target comparison must re-score the reference on the variants the target actually has."""
        weights = pd.DataFrame({'CHR': [1, 1], 'BP': [10, 20], 'SNP': ['x', 'y'], 'A1': ['G', 'T'], 'A2': ['A', 'C'],
                                'BETA': [0.2, -0.4], 'P': [1e-4, 1e-4]})
        target_panel = self.panel.loc[self.panel.SNP.eq('y')]
        common, counts = harmonize_to_reference(weights, target_panel)
        self.assertEqual(common.SNP.tolist(), ['y'])
        self.assertEqual(common.BETA.tolist(), [-0.4])
        self.assertEqual(counts['Not in reference panel'], 1)


class ScoreTests(unittest.TestCase):
    def test_standardize_uses_sample_sd(self):
        z = standardize(pd.Series([1.0, 2.0, 3.0, 4.0]))
        np.testing.assert_allclose(z, np.array([-1.5, -0.5, 0.5, 1.5]) / np.std([1, 2, 3, 4], ddof=1))
        self.assertAlmostEqual(z.std(ddof=1), 1.0)

    def test_percentile_gives_half_credit_to_ties(self):
        position = relative_position(pd.Series([1.0, 2.0, 2.0, 3.0]), 2.0)
        self.assertEqual(position['Target_Percentile'], 50.0)
        self.assertEqual(relative_position(pd.Series([1.0, 2.0]), 5.0)['Target_Percentile'], 100.0)

    def test_residuals_are_orthogonal_to_intercept_and_covariates(self):
        rng = np.random.default_rng(0)
        pcs = pd.DataFrame(rng.normal(size=(30, 2)), columns=['PC1', 'PC2'], index=[f'i{k}' for k in range(30)])
        values = pd.DataFrame({'linear': 3 + 2 * pcs.PC1 - pcs.PC2, 'noisy': rng.normal(size=30)}, index=pcs.index)
        residual = residualize(values, pcs.iloc[::-1])  # covariate rows in a different order
        np.testing.assert_allclose(residual['linear'], 0, atol=1e-12)
        design = np.column_stack([np.ones(30), pcs.to_numpy()])
        np.testing.assert_allclose(design.T @ residual.to_numpy(), 0, atol=1e-10)

    def test_jaccard(self):
        self.assertAlmostEqual(jaccard({'a', 'b'}, ['b', 'c']), 1 / 3)

    def test_chromosome_scores_sum_per_person_and_require_the_same_people(self):
        weights = pd.DataFrame({'CHR': [1, 2], 'SNP': ['a', 'b'], 'A1': 'A', 'BETA': [1.0, 1.0]})
        per_chrom = {1: pd.Series([1.0, 2.0], index=['p', 'q']), 2: pd.Series([20.0, 10.0], index=['q', 'p'])}
        fake = lambda bfile, group, prefix: per_chrom[int(group.CHR.iloc[0])]
        with patch('src.prs.score_bfile', side_effect=fake):
            total = score_by_chromosome(weights, '/unused', bfile='target')
        self.assertEqual(total.to_dict(), {'p': 11.0, 'q': 22.0})
        per_chrom[2] = pd.Series([1.0], index=['other'])
        with patch('src.prs.score_bfile', side_effect=fake), self.assertRaises(ValueError):
            score_by_chromosome(weights, '/unused', bfile='target')


class PlinkScoringTests(unittest.TestCase):
    """Uses PLINK2 and the committed demo genotypes, like the demo tests."""

    def test_variant_missing_from_genotypes_is_an_error_not_a_zero(self):
        bfile = REPO_ROOT / 'data/demo/demo_individual'
        present = read_bim(bfile).head(2)
        weights = pd.DataFrame({'SNP': [*present.SNP, 'rs_not_in_panel'], 'A1': [*present.R1, 'A'], 'BETA': [0.1, 0.2, 0.3]})
        with tempfile.TemporaryDirectory() as folder:
            self.assertEqual(len(score_bfile(bfile, weights.head(2), Path(folder) / 'ok')), 1)
            with self.assertRaises(ValueError):
                score_bfile(bfile, weights, Path(folder) / 'missing')


class ExpressionScoreTests(unittest.TestCase):
    ids = ['a', 'b']
    frame = variant_table([[0, 2], [1, 1]], ids, snps=['s1', 's2'])

    def test_score_is_beta_times_counted_allele_dosage(self):
        weights = pd.DataFrame({'SNP': ['s2', 's1'], 'A1': ['A', 'A'], 'BETA': [0.5, 2.0]})
        np.testing.assert_allclose(scores_from_frame(self.frame, weights, self.ids), [0.5, 4.5])

    def test_wrong_counted_allele_is_rejected(self):
        weights = pd.DataFrame({'SNP': ['s1'], 'A1': ['G'], 'BETA': [1.0]})
        with self.assertRaises(ValueError):
            scores_from_frame(self.frame, weights, self.ids)

    def test_missing_held_out_calls_are_not_imputed(self):
        frame = variant_table([[0, np.nan]], self.ids, snps=['s1'])
        with self.assertRaises(ValueError):
            scores_from_frame(frame, pd.DataFrame({'SNP': ['s1'], 'A1': ['A'], 'BETA': [1.0]}), self.ids)

    def test_constant_observed_values_have_undefined_r2(self):
        self.assertTrue(np.isnan(metrics([2, 2, 2], [1, 2, 3])['Predictive_R2']))
        with self.assertRaises(ValueError):
            metrics([1, 2, np.nan], [1, 2, 3])


class SamplingTests(unittest.TestCase):
    genes = pd.DataFrame({'Gene_Chr': np.repeat(['1', '2', '10'], 20), 'Length_Bin': np.tile([0, 1], 30),
                          'Density_Bin': 0, 'Variability_Bin': np.tile([0, 1, 2], 20)},
                         index=[f'g{i}' for i in range(60)])

    def test_same_seed_same_draw(self):
        first = balanced_pick(self.genes, 12, seed=7)
        self.assertEqual(first.index.tolist(), balanced_pick(self.genes, 12, seed=7).index.tolist())
        self.assertNotEqual(first.index.tolist(), balanced_pick(self.genes, 12, seed=8).index.tolist())

    def test_draw_is_unique_and_balanced_across_chromosomes(self):
        draw = balanced_pick(self.genes, 12, seed=7)
        self.assertEqual(len(set(draw.index)), 12)
        self.assertEqual(draw.Gene_Chr.value_counts().to_dict(), {'1': 4, '2': 4, '10': 4})
        self.assertEqual(len(balanced_pick(self.genes, 500, seed=1)), 60)


class PeakFileTests(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.path = Path(self.folder.name)

    def tearDown(self):
        self.folder.cleanup()

    def write(self, name, text):
        (self.path / name).write_text(text)
        return self.path / name

    def test_chr_prefix_is_removed_and_exact_duplicates_count_once(self):
        bed = self.write('peaks.bed', '#header\nchr1\t99\t100\tp1\t0\t.\nchr1\t99\t100\tp1\t0\t.\n1\t150\t160\tp2\t0\t.\n')
        peaks = read_peaks(bed)
        self.assertEqual(peaks.Chrom.tolist(), ['1', '1'])
        # One-based SNP 100 is BED [99, 100): it lies in p1 exactly once despite the duplicate line.
        np.testing.assert_array_equal(snp_counts(peaks, 'chr1', [99, 100, 101]), [0, 1, 0])
        np.testing.assert_array_equal(snp_counts(peaks, '1', [100]), snp_counts(peaks, 'chr1', [100]))

    def test_snp_in_two_peaks_is_one_overlapping_snp(self):
        peaks = pd.DataFrame({'Chrom': ['1', '1'], 'Start': [0, 5], 'End': [20, 15]})
        counts = snp_counts(peaks, '1', [10, 18, 30])
        np.testing.assert_array_equal(counts, [2, 1, 0])
        self.assertEqual(int((counts > 0).sum()), 2)  # unique overlapping SNPs, not peak-SNP links (3)

    def test_malformed_intervals_and_columns_are_rejected(self):
        with self.assertRaises(ValueError):
            read_peaks(self.write('bad.bed', '1\t10\t10\tp\t0\t.\n'))
        with self.assertRaises(ValueError):
            read_peaks(self.write('short.bed', '1\t10\t20\n'))
        with self.assertRaises(ValueError):
            snp_counts(pd.DataFrame({'Chrom': ['1'], 'Start': [0], 'End': [5]}), '1', [0])

    def test_gencode_genes_are_one_based_and_filtered(self):
        attributes = 'gene_id "{0}"; gene_type "{1}"; gene_name "{2}";'
        lines = ['##comment',
                 '\t'.join(['chr1', 'HAVANA', 'gene', '100', '200', '.', '+', '.', attributes.format('G1', 'protein_coding', 'ONE')]),
                 '\t'.join(['chr1', 'HAVANA', 'transcript', '100', '200', '.', '+', '.', attributes.format('G1', 'protein_coding', 'ONE')]),
                 '\t'.join(['chr1', 'HAVANA', 'gene', '300', '400', '.', '+', '.', attributes.format('G2', 'lincRNA', 'TWO')]),
                 '\t'.join(['chrX', 'HAVANA', 'gene', '100', '200', '.', '+', '.', attributes.format('G3', 'protein_coding', 'X')])]
        gtf = self.path / 'genes.gtf.gz'
        with gzip.open(gtf, 'wt') as handle:
            handle.write('\n'.join(lines) + '\n')
        genes = read_gencode_genes(gtf)
        self.assertEqual(genes.to_dict('records'),
                         [{'Gene_ID': 'G1', 'Gene_Symbol': 'ONE', 'Chrom': '1', 'Start_1based': 100, 'End_1based': 200}])
        # A peak [99, 100) covers base 100, the gene's first base; a peak ending at 99 does not.
        peaks = pd.DataFrame({'Chrom': ['1', '1', '1'], 'Start': [99, 90, 200], 'End': [100, 99, 210]})
        np.testing.assert_array_equal(interval_counts(peaks, '1', genes.Start_1based - 1, genes.End_1based), [1])


if __name__ == '__main__':
    unittest.main()
