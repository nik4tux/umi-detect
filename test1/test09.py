"""Verify the terminal discovery sample-size threshold on the Weng Lab fixture."""

from umi_test_helpers import load_report, require, run_detector, test_paths


if __name__ == '__main__':
    data, results = test_paths()
    inputs = [data / 'fq4' / f'umitools.test.RNA-seq.r{mate}.fq.gz' for mate in (1, 2)]
    run = run_detector(*inputs, results / 'test09', pairs=999)
    require(run.returncode == 0, f'Fast mode failed: {run.stderr}')
    report = load_report(results, 'test09')
    require(report['pairs'] == 999, 'Expected exactly 999 input pairs')
    require(not report['terminal_umi_candidates'], 'Terminal candidates were reported below the threshold')
    require(report['umi_tools_pattern'] is None, 'An extraction pattern was reported below the threshold')
