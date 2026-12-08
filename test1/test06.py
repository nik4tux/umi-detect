"""Verify extraction of the Weng Lab split UMI."""

import gzip
from pathlib import Path
from random import Random
import sys

from umi_test_helpers import load_report, require, run_detector, test_paths, verify_extraction

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from umi_library import load_umi_library


def weng_umi(r1, r2):
    """Return the paired five-base labels when both reads pass the published layout checks."""
    locators = {'ATC', 'GGG', 'TCA'}
    valid_bases = set('ACGT')
    for sequence in (r1, r2):
        if len(sequence) < 10 or sequence[5:8] not in locators:
            return None
        if set(sequence[:5] + sequence[8]) - valid_bases:
            return None
    return r1[:5] + r2[:5]


def verify_library_weng(root):
    """Check that fixed UMIs pass the Weng locator test and extract without losing pairs."""
    root.mkdir()
    labels = load_umi_library()[5]
    random = Random(42)
    inputs = [root / f'fixed_R{mate}.fastq.gz' for mate in (1, 2)]
    for path, mate in zip(inputs, (1, 2)):
        with gzip.open(path, 'wt') as stream:
            for index in range(1024):
                label = labels[(index // 32 if mate == 1 else index % 32)]
                sequence = label + 'ATCC' + ''.join(random.choices('ACGT', k=60))
                stream.write(f'@fixed{index}\n{sequence}\n+\n{"I" * len(sequence)}\n')
    analysis = root / 'analysis'
    run = run_detector(*inputs, analysis, 1024)
    require(run.returncode == 0, f'Fast mode failed: {run.stderr}')
    report = load_report(root, 'analysis')
    require(report['umi_layout']['scheme_id'] == '15-weng-split', 'Fixed Weng layout was not recognized')
    require(report['umi_tools_pattern']['evidence']['method'] == 'weng_locator_signature',
            'Expected recognition from the Weng locator positions')
    verify_extraction(inputs, report, root / 'extraction', weng_umi, ((9, 0), (9, 0)), expected_pairs=1024)


if __name__ == '__main__':
    data, results = test_paths()
    inputs = [data / 'fq4' / f'umitools.test.RNA-seq.r{mate}.fq.gz' for mate in (1, 2)]
    verify_extraction(inputs, load_report(results, 'test04.fast'), results / 'test06',
                      weng_umi, ((9, 0), (9, 0)), expected_pairs=9202)
    verify_library_weng(results / 'test06' / 'fixed_library')
