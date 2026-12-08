"""Verify BAM-to-FASTQ simulation in both modes, including formats and family counts."""

from collections import Counter
from itertools import zip_longest
from pathlib import Path
import re
import subprocess
import sys

import pysam

from synthetic_umi_fixtures import write_alignment
from detect_umi import header_tokens, records
from umi_test_helpers import require, test_paths


SIMULATOR = Path(__file__).resolve().parents[1] / 'test2' / 'simulate_fastq.py'


def make_bam(path, originals):
    """Write variable-length mates on both strands, with mate records apart and an orphan."""
    with pysam.AlignmentFile(str(path), 'wb', header={'SQ': [{'SN': 'fixture', 'LN': 2000}]}) as bam:
        write_alignment(bam, 0, 0, 0, 'AAAA', '5555', 0, 0)
        for mate in (1, 0):
            for family, pair in enumerate(originals, start=1):
                sequence, quality = pair[mate]
                write_alignment(bam, family, family, mate, sequence, quality, 0, 0)


def verify_case(root, scheme, originals, positions, header_field=None):
    """Run the simulator and verify the specified UMI positions and exact original bases."""
    output = root / scheme
    run = subprocess.run([
        sys.executable, str(SIMULATOR), '--bam', str(root / 'source.bam'), '--scheme', scheme,
        '--duplicate-percent', '50', '--reads', '9', '--out', str(output),
    ], capture_output=True, text=True)
    require(run.returncode == 0, f'{scheme}: simulator failed: {run.stderr}')
    paths = [output / f'R{mate}.fastq.gz' for mate in (1, 2)]
    counts = Counter()
    names = set()
    family_labels = {}
    family_reads = {}
    expected_reads = set(originals)
    for pair in zip_longest(*(records(path) for path in paths)):
        require(None not in pair and pair[0][0] == pair[1][0], f'{scheme}: mismatched mates')
        header = pair[0][0]
        match = re.match(r'@SIM(?:_1_FC|:1:FC):1:1101:(\d+):(\d+)', header)
        require(match is not None and header not in names, f'{scheme}: invalid or repeated header {header}')
        names.add(header)
        family = int(match[1])
        counts[family] += 1
        fields = header_tokens(header)
        expected_fields = {header_field} if header_field else set()
        require(fields.keys() == expected_fields, f'{scheme}: wrong header annotations in {header}')
        labels = list(fields.values())
        inserts = []
        for read, (offset, umi_length, prefix) in zip(pair, positions):
            _, sequence, _, quality = read
            if offset < 0:
                offset = len(sequence) - len(prefix) - umi_length
            stop = offset + len(prefix) + umi_length
            require(sequence[offset:stop].startswith(prefix), f'{scheme}: wrong cell barcode')
            if umi_length:
                labels.append(sequence[stop - umi_length:stop])
            if stop > offset:
                require(quality[offset:stop] == 'I' * (stop - offset), f'{scheme}: wrong tag qualities')
            inserts.append((sequence[:offset] + sequence[stop:], quality[:offset] + quality[stop:]))
        inserts = tuple(inserts)
        require(family_reads.setdefault(family, inserts) == inserts, f'{scheme}: copies have different inserts')
        require(all(re.fullmatch('[ACGT]+', label) for label in labels), f'{scheme}: invalid UMI')
        require(family_labels.setdefault(family, labels) == labels, f'{scheme}: copies have different UMIs')
    require(set(counts) == {1, 2, 3, 4} and sum(counts.values()) == 9,
            f'{scheme}: expected four original and five duplicate pairs, observed {counts}')
    require(set(family_reads.values()) == expected_reads, f'{scheme}: original bases, lengths or qualities differ')


def verify_single_index(root, originals):
    """Check that single mode writes R1 and a synchronized index FASTQ."""
    output = root / 'single-index'
    run = subprocess.run([
        sys.executable, str(SIMULATOR), '--mode', 'single', '--scheme', '16', '--bam', str(root / 'source.bam'),
        '--duplicate-percent', '50', '--reads', '9', '--out', str(output),
    ], capture_output=True, text=True)
    require(run.returncode == 0, f'Single-end simulator failed: {run.stderr}')
    require({path.name for path in output.iterdir()} == {'R1.fastq.gz', 'I1.fastq.gz'}, 'Unexpected single files')
    observed = set()
    count = 0
    for read, index in zip_longest(records(output / 'R1.fastq.gz'), records(output / 'I1.fastq.gz')):
        require(read is not None and index is not None and read[0] == index[0], 'Index and R1 are out of sync')
        observed.add((read[1], read[3]))
        require(re.fullmatch('[ACGT]{8}', index[1]) and index[3] == 'I' * 8, 'Invalid index record')
        count += 1
    require(count == 9 and observed == {pair[0] for pair in originals}, 'Incorrect single reads or record count')


if __name__ == '__main__':
    _, results = test_paths()
    root = results / 'test18'
    root.mkdir(parents=True)
    # Each mate has known asymmetric qualities and a variable length.
    originals = [
        (('ACCG' * (family + 6), '5' * (4 * (family + 6) - 1) + 'I'),
         ('GCAT' * (8 - family), 'D' + '4' * (4 * (8 - family) - 1)))
        for family in range(4)
    ]
    make_bam(root / 'source.bam', originals)
    plain = (0, 0, '')
    verify_case(root, '0', originals, (plain, plain))
    verify_case(root, '03-qname-legacy', originals, (plain, plain), 'colon_extra')
    verify_case(root, '04', originals, (plain, plain), 'RX')
    verify_case(root, '13-split-3p-5p', originals, ((-1, 5, ''), (0, 5, '')))
    verify_case(root, '16-10x-like', originals, ((0, 12, 'ACGTACGTACGTACGT'), plain))
    verify_case(root, '17', originals, ((20, 8, ''), plain))
    verify_single_index(root, originals)
