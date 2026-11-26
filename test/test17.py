"""Verify detection and known-layout extraction on UMIc's 10+10-base fixture."""

from umi_test_helpers import test_paths, verify_published_prefix_fixture


if __name__ == '__main__':
    data, results = test_paths()
    inputs = [data / 'fq7' / f'umic_case2_R{mate}.fastq.gz' for mate in (1, 2)]
    verify_published_prefix_fixture(inputs, results / 'test17', 58_141, (10, 10))
