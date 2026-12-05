"""Record that a regenerated Part 1 Table A is the same discovery table a frozen prediction run used.

Rerunning Part 1 rewrites table_A_genome_wide_cis_eqtl.tsv.gz, and older copies stored the write time in the gzip
header, so the file hash no longer matches the run's plan.json. This script accepts the new file only if every Part 1
summary table regenerated with it is byte-identical to the committed copy in results/part1/. Those tables are
computed from Table A, so a changed association would show up in them. It then writes
results/expression_prediction/<run>/discovery_table_rewrites.json (local, like plan.json).

Run from the repository root: python scripts/record_table_a_rewrite.py [--run pilot150_v2]
"""
import argparse
import datetime
import filecmp
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.prediction import PRIMARY_RUN, RESULTS, TABLE_A, TABLE_A_REWRITES, content_digest, digest
from src.utils import REPO_ROOT

SUMMARIES = ['correction_summary', 'excluded_genes', 'minor_allele_count_summary', 'table_B_gene_summary',
             'table_C_chromosome_summary', 'top_gene_robustness', 'verification_checks']


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--run', default=PRIMARY_RUN)
    out = RESULTS / parser.parse_args().run
    original = json.loads((out / 'plan.json').read_text())['Discovery_Table_A_SHA256']
    current = digest(TABLE_A)
    if current == original:
        sys.exit('Table A already matches plan.json; nothing to record.')
    changed = [name for name in SUMMARIES
               if not filecmp.cmp(TABLE_A.parent / f'{name}.tsv', REPO_ROOT / f'results/part1/{name}.tsv', shallow=False)]
    if changed:
        sys.exit(f'Not recorded: {", ".join(changed)} differ from results/part1/, so Table A content changed. '
                 'Start a new prediction run with --run <new_name>.')
    path = out / TABLE_A_REWRITES
    record = json.loads(path.read_text()) if path.exists() else {
        'Original_File_SHA256': original, 'Accepted_File_SHA256': [], 'Accepted_Content_SHA256': [], 'Rewrites': []}
    content = content_digest(TABLE_A)
    record['Accepted_File_SHA256'] = sorted(set(record['Accepted_File_SHA256']) | {current})
    record['Accepted_Content_SHA256'] = sorted(set(record['Accepted_Content_SHA256']) | {content})
    record['Rewrites'].append({
        'File_SHA256': current, 'Content_SHA256': content,
        'File_Modified': datetime.datetime.fromtimestamp(TABLE_A.stat().st_mtime).isoformat(timespec='seconds'),
        'Recorded': datetime.date.today().isoformat(),
        'Evidence': 'Part 1 summary tables regenerated with this file are byte-identical to results/part1/: '
                    + ', '.join(SUMMARIES)})
    path.write_text(json.dumps(record, indent=2) + '\n')
    print(f'Recorded the Table A rewrite in {path.relative_to(REPO_ROOT)}')


if __name__ == '__main__':
    main()
