"""Exercise synthetic single-end FASTQs and input validation through the shared CLI."""

import gzip
from itertools import zip_longest
import os
from random import Random
import subprocess
import sys

from test19 import TEST_DIR, run_single
from umi_library import load_umi_library
from umi_test_helpers import fastq_records, require, test_paths


def make_fastq(path, layout):
    """Write 1024 reads with a fixed UMI pool and the requested placement."""
    random = Random(204)
    labels = load_umi_library()[8]
    with gzip.open(path, 'wt', encoding='ascii') as stream:
        for index in range(1024):
            label = labels[index % len(labels)]
            name = f'SIM:1:FC:1:1101:100:{index}'
            insert = ''.join(random.choices('ACGT', k=72))
            sequence, quality = insert, 'H' * len(insert)
            if layout == '5prime':
                sequence, quality = label + insert, 'I' * 8 + quality
            elif layout == '3prime':
                sequence, quality = insert + label, quality + 'I' * 8
            elif layout == 'internal':
                sequence, quality = insert[:20] + label + insert[20:], quality[:20] + 'I' * 8 + quality[20:]
            elif layout == 'dual_terminal':
                sequence, quality = label + insert + label, 'I' * 8 + quality + 'I' * 8
            elif layout == 'header':
                name += f'_{label}'
            elif layout == 'sample_index':
                name += f' 1:N:0:{label}'
            stream.write(f'@{name}\n{sequence}\n+\n{quality}\n')


def verify_terminal(fastq, root, side, report):
    """Check the reported terminal pattern and the exact UMI, insert and qualities after extraction."""
    layout = report['umi_layout']
    require(layout['status'] == 'inline' and layout['action'] == 'extract', f'{side}: UMI missed')
    pattern = report['umi_tools_pattern']
    require((pattern['end'], pattern['umi_length'], pattern['discard_length']) == (f'R1_{side}', 8, 0),
            f'{side}: incorrect extraction pattern')
    require(pattern['evidence']['method'] == 'umi_library_exact_match', f'{side}: library evidence missing')
    output = root / f'extracted_{side}.fastq.gz'
    subprocess.run([
        os.environ.get('UMI_TOOLS', 'umi_tools'), 'extract', *pattern['umi_tools_args'],
        '--stdin', str(fastq), '--stdout', str(output), '--log', str(root / f'extract_{side}.log'),
    ], check=True)
    umi_slice, insert_slice = ((slice(8), slice(8, None)) if side == '5prime'
                               else (slice(-8, None), slice(-8)))
    for original, extracted in zip_longest(fastq_records(fastq), fastq_records(output)):
        require(None not in (original, extracted), f'{side}: extraction changed the read count')
        name, sequence, quality = original
        require(extracted == (f'{name}_{sequence[umi_slice]}', sequence[insert_slice], quality[insert_slice]),
                f'{side}: incorrect sequence, name or qualities for {name}')


def verify_invalid_inputs(root, fastq):
    """Reject mixed input forms and incompatible sampling flags before creating a report."""
    for options in (
        ('--fastq', str(fastq), '--r1', str(fastq)),
        ('--fastq', str(fastq), '--r2', str(fastq)),
        ('--fastq', str(fastq), '--pairs', '1000'),
        ('--r1', str(fastq)),
        ('--r1', str(fastq), '--r2', str(fastq), '--reads', '1000'),
    ):
        output = root / 'invalid'
        run = subprocess.run([
            sys.executable, str(TEST_DIR.parent / 'detect_umi.py'), *options, '--out', str(output),
        ], capture_output=True, text=True)
        require(run.returncode == 2 and '-h' in run.stderr and not output.exists(),
                f'Expected a CLI error for {options}: {run.stderr}')


if __name__ == '__main__':
    _, results = test_paths()
    root = (results / 'test20').resolve()
    root.mkdir(parents=True)
    scenarios = {
        '5prime': 'inline', '3prime': 'inline', 'header': 'header',
        'sample_index': 'not_detected', 'internal': 'not_detected', 'dual_terminal': 'not_detected',
    }
    for case, expected in scenarios.items():
        fastq = root / f'{case}.fastq.gz'
        make_fastq(fastq, case)
        report = run_single(fastq, root / case, '--mode', 'fast')
        require(report['layout'] == 'single_end' and report['reads'] == 1024 and 'pairs' not in report,
                f'{case}: incorrect single-end sample')
        require(report['umi_layout']['status'] == expected, f'{case}: {report["umi_layout"]}')
        if expected == 'inline':
            verify_terminal(fastq, root, case, report)
        else:
            require(report['umi_tools_pattern'] is None, f'{case}: unexpected sequence trimming pattern')
            if expected == 'header':
                require(report['umi_layout']['scheme_id'] == '01-qname-suffix', 'Incorrect header format')

    fastq = root / '5prime.fastq.gz'
    report = run_single(fastq, root / 'below_threshold', '--reads', '999')
    require(report['reads'] == 999 and report['umi_tools_pattern'] is None, 'Expected no pattern at 999 reads')
    verify_invalid_inputs(root, fastq)
