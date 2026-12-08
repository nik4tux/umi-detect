"""Verify protocol fallback detection and UMI-tools extraction on single-end FASTQs."""

import gzip
from itertools import zip_longest
import os
from random import Random
import shlex
import subprocess

from test19 import run_single
from umi_library import load_umi_library
from umi_test_helpers import fastq_records, require, test_paths


def write_fixture(path, protocol, mismatches=0, *, header=False, long_insert=False, library_suffix=False):
    """Write a 1,024-read fixture and return the expected extracted FASTQ records."""
    rng = Random(2142)
    expected = []
    labels = load_umi_library()[8] if library_suffix else ()
    with gzip.open(path, 'wt', encoding='ascii') as stream:
        for index in range(1024):
            # Exercise a variable anchor offset and both supported insert length boundaries.
            insert_length = 72
            if protocol == 'qiaseq-mirna':
                insert_length = 56 if long_insert else 15 + index % 41
            insert = ''.join(rng.choices('ACGT', k=insert_length))
            if labels:
                insert += labels[index % len(labels)]
            quality = 'H' * len(insert)
            name = f'@SIM:1:FC:1:1101:100:{index}'
            if header:
                name += '_' + ''.join(rng.choices('ACGT', k=8))
            if protocol == 'quantseq-fwd':
                umi = ''.join(rng.choices('ACGT', k=6))
                spacer = 'CATA' if index < mismatches else 'TATA'
                sequence, sequence_quality = umi + spacer + insert, 'I' * 10 + quality
            else:
                umi = ''.join(rng.choices('ACGT', k=12))
                anchor = 'CACTGTAGGCACCATCAAT' if index < mismatches else 'AACTGTAGGCACCATCAAT'
                tail = 'AGATCGGA' if index % 2 else ''
                sequence = insert + anchor + umi + tail
                sequence_quality = quality + 'I' * (len(sequence) - insert_length)
            stream.write(f'{name}\n{sequence}\n+\n{sequence_quality}\n')
            if index >= mismatches and not long_insert:
                expected.append((f'{name}_{umi}', insert, quality))
    return expected


def verify_protocol(root, protocol):
    """Check protocol evidence, report arguments and each extracted FASTQ record."""
    fastq = root / f'{protocol}.fastq.gz'
    expected = write_fixture(fastq, protocol, mismatches=100)
    out = root / protocol
    report = run_single(fastq, out, '--mode', 'fast')
    layout = report['umi_layout']
    require(layout['scheme_id'] == protocol and layout['action'] == 'extract', f'{protocol}: wrong layout')
    pattern = report['umi_tools_pattern']
    evidence = pattern['evidence']
    require(evidence['matching_reads'] == len(expected) and evidence['sampled_reads'] == 1024,
            f'{protocol}: incorrect yield estimate')
    shell_args = pattern['umi_tools_shell_args']
    require(shlex.split(shell_args) == pattern['umi_tools_args'], f'{protocol}: inconsistent shell arguments')
    summary = (out / 'report.txt').read_text()
    require(shell_args in summary and '924/1024' in summary, f'{protocol}: incomplete text report')
    output = root / f'{protocol}.extracted.fastq.gz'
    subprocess.run([
        os.environ.get('UMI_TOOLS', 'umi_tools'), 'extract', *shlex.split(shell_args),
        '--stdin', str(fastq), '--stdout', str(output), '--log', str(root / f'{protocol}.extract.log'),
    ], check=True)
    for index, (observed, wanted) in enumerate(zip_longest(fastq_records(output), expected)):
        require(observed == wanted, f'{protocol}: incorrect extracted record {index}: {observed} != {wanted}')


if __name__ == '__main__':
    _, results = test_paths()
    root = (results / 'test21').resolve()
    root.mkdir(parents=True)
    for protocol in ('quantseq-fwd', 'qiaseq-mirna'):
        verify_protocol(root, protocol)
        report = run_single(root / f'{protocol}.fastq.gz', root / f'{protocol}-small', '--reads', '999')
        require(report['umi_tools_pattern'] is None, f'{protocol}: insufficient sample accepted')

    dilute = root / 'dilute.fastq.gz'
    write_fixture(dilute, 'quantseq-fwd', mismatches=103)
    report = run_single(dilute, root / 'dilute')
    require(report['umi_tools_pattern'] is None, 'QuantSeq motif below the threshold was accepted')

    long = root / 'long-insert.fastq.gz'
    write_fixture(long, 'qiaseq-mirna', long_insert=True)
    report = run_single(long, root / 'long-insert')
    require(report['umi_tools_pattern'] is None, 'QIAseq anchor outside the supported offset range was accepted')

    header = root / 'header.fastq.gz'
    write_fixture(header, 'quantseq-fwd', header=True)
    report = run_single(header, root / 'header')
    require(report['umi_layout']['status'] == 'header' and report['umi_tools_pattern'] is None,
            'Protocol fallback overrode a header UMI')

    library = root / 'library.fastq.gz'
    write_fixture(library, 'quantseq-fwd', library_suffix=True)
    report = run_single(library, root / 'library')
    pattern = report['umi_tools_pattern']
    require(pattern and pattern['evidence']['method'] == 'umi_library_exact_match',
            'Protocol fallback overrode a general inline extraction pattern')
