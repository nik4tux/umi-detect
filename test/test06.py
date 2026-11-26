"""Verify extraction of the Weng Lab split UMI."""

from umi_test_helpers import load_report, test_paths, verify_extraction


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


if __name__ == '__main__':
    data, results = test_paths()
    inputs = [data / 'fq4' / f'umitools.test.RNA-seq.r{mate}.fq.gz' for mate in (1, 2)]
    verify_extraction(inputs, load_report(results, 'test04.fast'), results / 'test06',
                      weng_umi, ((9, 0), (9, 0)), expected_pairs=9202)
