"""Verify extraction of the single UMI at the start of SRR38150736 R2."""

from umi_test_helpers import load_report, test_paths, verify_extraction


def r2_umi(_r1, r2):
    """Return the first eight bases of R2 as the expected molecular label."""
    return r2[:8]


if __name__ == '__main__':
    data, results = test_paths()
    inputs = [data / 'fq2' / f'SRR38150736_{mate}.fastq.gz' for mate in (1, 2)]
    verify_extraction(inputs, load_report(results, 'test02.full'), results / 'test05',
                      r2_umi, ((0, 0), (14, 0)), expected_pairs=100_000)
