"""Verify the header UMI reported for both mates of the NASA RNA-seq fixture."""

from umi_test_helpers import load_report, require, test_paths


if __name__ == '__main__':
    _, results = test_paths()
    for mode in ('fast', 'full'):
        report = load_report(results, f'test03.{mode}')
        mates = {candidate['mate'] for candidate in report['header_candidates']
                 if candidate['field'] == 'underscore_suffix'}
        require(mates == {1, 2}, f'{mode}: expected a header UMI candidate on both mates')
        require(report['umi_tools_pattern'] is None, f'{mode}: unexpected sequence trimming pattern')
