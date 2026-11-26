"""Verify that fast mode rejects mates taken from unrelated fixture datasets."""

from umi_test_helpers import require, run_detector, test_paths


if __name__ == '__main__':
    data, results = test_paths()
    out = results / 'test10'
    run = run_detector(data / 'fq2/SRR38150736_1.fastq.gz',
                       data / 'fq4/umitools.test.RNA-seq.r2.fq.gz', out, pairs=1)
    require(run.returncode != 0, 'Fast mode accepted unrelated input mates')
    require('FASTQ files are not synchronized' in run.stderr, f'Unexpected error: {run.stderr}')
    require(not (out / 'report.json').exists(), 'A report was produced for the mismatched inputs')
