"""Verify the single-end CLI on Liu's FASTQ and on terminal UMIs aligned by STAR."""

from itertools import zip_longest
import json
import os
from pathlib import Path
from random import Random
import shlex
import subprocess
import sys

from umi_test_helpers import fastq_records, require, test_paths

TEST_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TEST_DIR.parent))
from detect_umi import config, executable, records


def run_single(fastq, output, *options):
    """Run the single-end CLI on fastq and return the parsed report from output."""
    run = subprocess.run([
        sys.executable, str(TEST_DIR.parent / 'detect_umi.py'),
        '--fastq', str(fastq), '--out', str(output), *options,
    ], capture_output=True, text=True)
    require(run.returncode == 0, f'{fastq.name}: {run.stderr}')
    return json.loads((output / 'report.json').read_text())


def make_fixture(root):
    """Generate a small STAR reference and FASTQs with known 5′ and 3′ single-end UMIs."""
    random = Random(314)
    complement = str.maketrans('ACGT', 'TGCA')
    loci = []
    with (root / '5prime.fastq').open('w') as five, (root / '3prime.fastq').open('w') as three:
        for group in range(256):
            # The invariant insert ends delimit the UMI in the sequence profiles.
            insert = 'CCAA' + ''.join(random.choices('ACGT', k=72)) + 'GGTT'
            loci.append('A' * 16 + insert + 'A' * 16 + ''.join(random.choices('ACGT', k=40)))
            if group % 2:
                insert = insert.translate(complement)[::-1]
            for copy in range(4):
                umi = ''.join(random.choices('ACGT', k=8))
                # The linker disagrees with the flanking reference on both strands.
                sequences = (umi + 'CCGG' + insert, insert + 'CCGG' + umi)
                for stream, sequence in zip((five, three), sequences):
                    quality = 'I' * 12 + 'H' * 80 if stream is five else 'H' * 80 + 'I' * 12
                    stream.write(f'@umi{group}_{copy}\n{sequence}\n+\n{quality}\n')
    reference = root / 'reference.fa'
    reference.write_text('>fixture\n' + ''.join(loci) + '\n')
    return reference


def verify_full(root, settings, side, mode='full'):
    """Verify detection, command arguments and extraction for one terminal UMI fixture."""
    fastq = root / f'{side}.fastq'
    out = root / f'analysis_{side}'
    report = run_single(fastq, out, '--mode', mode, '--env', str(settings))
    require(report['mode'] == 'full', f'{side}: STAR analysis was skipped')
    require('R1' in report['fastqc'] and (out / 'sample_R1_fastqc.zip').is_file(),
            f'{side}: full analysis did not preserve the FastQC report')
    require(not (out / 'fastqc.log').exists(), f'{side}: FastQC log was not cleaned')
    if mode == 'auto':
        require(report['requested_mode'] == 'auto' and report['fast_umi_layout']['status'] == 'unresolved',
                f'{side}: unexpected fast layout before fallback')
    # STAR can assign several alignments to reads whose UMI partially maps.
    require(report['reads'] == 1024 and report['eligible_reads'] >= 800,
            f"{side}: only {report['eligible_reads']} eligible alignments")
    require('pairs' not in report and 'eligible_pairs' not in report, f'{side}: reported paired counts')
    pattern = report['umi_tools_pattern']
    require(pattern is not None, f'{side}: no supported UMI pattern\n{(out / "report.txt").read_text()}')
    require((pattern['end'], pattern['umi_length'], pattern['discard_length']) == (f'R1_{side}', 8, 4),
            f'{side}: wrong UMI layout: {pattern}')
    require(len(pattern['umi_tools_args']) == 2 and pattern['umi_tools_args'][1].startswith('--bc-pattern='),
            f'{side}: expected one extraction pattern')

    output = root / f'extracted_{side}.fastq.gz'
    subprocess.run([
        os.environ.get('UMI_TOOLS', 'umi_tools'), 'extract', *pattern['umi_tools_args'],
        '--stdin', str(fastq), '--stdout', str(output), '--log', str(root / f'extract_{side}.log'),
    ], check=True)
    for original, extracted in zip_longest(records(fastq), fastq_records(output)):
        require(None not in (original, extracted), f'{side}: extraction changed the read count')
        header, sequence, _, quality = original
        if side == '5prime':
            umi, insert, insert_quality = sequence[:8], sequence[12:], quality[12:]
        else:
            umi, insert, insert_quality = sequence[-8:], sequence[:-12], quality[:-12]
        require(extracted == (f'{header}_{umi}', insert, insert_quality), f'{side}: wrong extraction for {header}')


if __name__ == '__main__':
    data, results = test_paths()
    root = (results / 'test19').resolve()
    root.mkdir(parents=True)

    # Run the actual entry point on a published single-end FASTQ with header UMIs.
    report = run_single(data / 'fq5' / 'liu_kv_100000.fastq.gz', root / 'liu',
                        '--mode', 'auto', '--reads', '5000')
    require(report['reads'] == 5000 and report['layout'] == 'single_end', 'Incorrect single-end sample')
    require({candidate['field'] for candidate in report['header_candidates']} == {'colon_extra'},
            'Liu QNAME UMI was not detected')
    require(report['umi_tools_pattern'] is None, 'A header UMI should not produce a sequence-trimming pattern')
    require(report['requested_mode'] == 'auto' and report['mode'] == 'fast' and 'eligible_reads' not in report,
            'Auto should stop at the supported Liu header layout without STAR')

    # Let auto build its first 150-base index from a small annotated reference.
    tools = config(TEST_DIR / 'common.env')
    star = executable(tools, 'STAR_PATH', 'STAR')
    reference = make_fixture(root)
    with reference.open('a') as handle:
        handle.write('>annotation\n' + 'ACGT' * 200 + '\n')
    annotation = root / 'annotation.gtf'
    annotation.write_text(''.join(
        f'annotation\tfixture\texon\t{start}\t{end}\t.\t+\t.\tgene_id "test"; transcript_id "test";\n'
        for start, end in ((101, 200), (301, 400))
    ))
    wrapper = root / 'STAR'
    wrapper.write_text(
        '#!/bin/bash\n'
        'if [[ "$1" == --runMode && "$2" == genomeGenerate ]]; then\n'
        '    set -- "$@" --genomeSAindexNbases 4 --genomeChrBinNbits 10\n'
        'fi\n'
        f'exec {shlex.quote(star)} "$@"\n'
    )
    wrapper.chmod(0o755)
    legacy_index = root / 'STAR_index_101'
    legacy_index.mkdir()
    settings = root / 'single.env'
    shared_settings = (
        f'STAR_PATH={shlex.quote(str(root))}\nref_STAR_index={shlex.quote(str(legacy_index))}\n'
        f'FASTQC_PATH={shlex.quote(tools["FASTQC_PATH"])}\nRunFastQC=no\n'
        'SampleReads=1024\nMaxEnd=30\nMinMAPQ=20\nMinGroupSize=2\nNThreads=1\n'
    )
    settings.write_text(
        shared_settings + f'ref_genome_fa={shlex.quote(str(reference))}\n'
        f'ref_genome_gtf={shlex.quote(str(annotation))}\n'
    )
    verify_full(root, settings, '5prime', mode='auto')
    index_parameters = root / 'STAR_index_150' / 'genomeParameters.txt'
    require(['sjdbOverhang', '149'] in [line.split() for line in index_parameters.read_text().splitlines()],
            'Auto built an index with the wrong sjdbOverhang')
    require(not any(legacy_index.iterdir()), 'Auto modified the legacy 101-base index directory')
    # An existing index must work even when the source annotation and FASTA are unavailable.
    settings.write_text(shared_settings + 'ref_genome_fa=\nref_genome_gtf=\n')
    before = index_parameters.stat().st_mtime_ns
    verify_full(root, settings, '3prime')
    require(index_parameters.stat().st_mtime_ns == before, 'Full mode rebuilt the existing 150-base index')
