"""Verify detection and known-layout extraction on UMIc's 12-base R1 fixture."""

from umi_test_helpers import test_paths, verify_published_prefix_fixture


if __name__ == '__main__':
    data, results = test_paths()
    inputs = [data / 'fq6' / f'umic_case1_R{mate}.fastq.gz' for mate in (1, 2)]
    verify_published_prefix_fixture(inputs, results / 'test16', 100_000, (12, 0))
