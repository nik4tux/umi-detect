"""Verify that a variable sample index is excluded from header UMI candidates."""

from umi_test_helpers import load_report, require, test_paths


if __name__ == '__main__':
    _, results = test_paths()
    for mode in ('fast', 'full'):
        report = load_report(results, f'test01.{mode}')
        # Check that the index had enough unique labels to qualify without the explicit exclusion.
        mates = {header['mate'] for header in report['headers']
                 if header['field'] == 'sample_index_field' and header['unique'] >= 10}
        require(mates == {1, 2}, f'{mode}: expected a variable sample index on both mates')
        require(all(candidate['field'] != 'sample_index_field' for candidate in report['header_candidates']),
                f'{mode}: a sample index was reported as a UMI candidate')
