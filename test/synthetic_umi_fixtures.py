"""Generate deterministic FASTQ and alignment fixtures without a biological reference."""

import gzip
from itertools import cycle, islice, product
from pathlib import Path
from random import Random
import sys
from types import SimpleNamespace

import pysam

from umi_test_helpers import require, verify_extraction

# The test directory is on sys.path when the runner launches a test script.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from detect_umi import analyze_bam, sample_fastqs, write_reports


DNA = 'ACGT'
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
GROUPS = 256
PAIRS_PER_GROUP = 4
PAIR_COUNT = GROUPS * PAIRS_PER_GROUP


def random_dna(random, length):
    """Draw length DNA bases from the fixture's seeded random generator."""
    return ''.join(random.choices(DNA, k=length))


def write_alignment(bam, pair_number, group, mate, sequence, quality, clip_5prime, clip_3prime):
    """Write a primary BAM mate with fixed coordinates and strand-correct soft clipping."""
    # Alternating strand between groups exercises both BAM orientations for each mate.
    reverse = (group + mate) % 2 == 1
    left, right = (clip_3prime, clip_5prime) if reverse else (clip_5prime, clip_3prime)
    aligned_length = len(sequence) - left - right
    alignment = pysam.AlignedSegment(bam.header)
    alignment.query_name = f'ud{pair_number}'
    mate_flag = 64 if mate == 0 else 128
    strand_flag = 16 if reverse else 32
    alignment.flag = 1 | 2 | mate_flag | strand_flag
    alignment.reference_id = alignment.next_reference_id = 0
    alignment.reference_start = group * 300 + mate * 100
    alignment.next_reference_start = group * 300 + (1 - mate) * 100
    alignment.mapping_quality = 60
    alignment.query_sequence = sequence.translate(COMPLEMENT)[::-1] if reverse else sequence
    alignment.query_qualities = pysam.qualitystring_to_array(quality[::-1] if reverse else quality)
    alignment.cigartuples = [(operation, length) for operation, length in
                            ((4, left), (0, aligned_length), (4, right)) if length]
    alignment.set_tag('NH', 1)
    bam.write(alignment)


def generate_aligned_pair(out, layout, *, copy_label=False, internal_umi=False):
    """Write paired FASTQs and a mock BAM for layout. Return both input paths and the BAM path.

    layout maps a read end to (UMI length, adjacent spacer). A zero-length UMI makes the
    spacer an adapter-only control. copy_label uses the same label on both configured ends.
    internal_umi adds a random label inside the R1 insert without introducing terminal clipping.
    """
    out.mkdir(parents=True)
    random = Random(241)
    inputs = [out / f'input_R{mate}.fastq.gz' for mate in (1, 2)]
    bam_path = out / 'fixture.bam'
    bam_header = {'SQ': [{'SN': 'synthetic', 'LN': GROUPS * 300}]}
    pair_number = 0
    with gzip.open(inputs[0], 'wt', encoding='ascii') as r1, \
         gzip.open(inputs[1], 'wt', encoding='ascii') as r2, \
         pysam.AlignmentFile(str(bam_path), 'wb', header=bam_header) as bam:
        for group in range(GROUPS):
            # Each coordinate group has a fixed insert. Low-entropy edges delimit a UMI
            # without a spacer and keep the other read ends out of the terminal search.
            inserts = [f'AC{random_dna(random, 60)}GT' for _ in (0, 1)]
            labels_by_end = []
            for length, _ in layout.values():
                if length:
                    # Force distinct labels within the group, even with short UMIs.
                    first, second = random.sample(DNA, 2)
                    labels_by_end.append((first + random_dna(random, length - 1),
                                          second + random_dna(random, length - 1)))
                else:
                    labels_by_end.append(('',))
            if copy_label:
                combinations = ((label, label) for label in labels_by_end[0])
            else:
                combinations = product(*labels_by_end)
            # Use four pairs per group, repeating labels if the layout has fewer combinations.
            for labels in islice(cycle(combinations), PAIRS_PER_GROUP):
                pair_number += 1
                technical = {end: (label, spacer)
                             for (end, (_, spacer)), label in zip(layout.items(), labels)}
                for mate, stream in enumerate((r1, r2)):
                    prefix, prefix_spacer = technical.get(f'R{mate + 1}_5prime', ('', ''))
                    suffix, suffix_spacer = technical.get(f'R{mate + 1}_3prime', ('', ''))
                    insert = inserts[mate]
                    if internal_umi and mate == 0:
                        insert = insert[:20] + random_dna(random, 8) + insert[28:]
                    sequence = prefix + prefix_spacer + insert + suffix_spacer + suffix
                    # Use varying quality values so incorrect trimming offsets are detectable.
                    quality = ''.join(chr(48 + (offset + pair_number + mate) % 24)
                                      for offset in range(len(sequence)))
                    stream.write(f'@fixture{pair_number}\n{sequence}\n+\n{quality}\n')
                    write_alignment(bam, pair_number, group, mate, sequence, quality,
                                    len(prefix + prefix_spacer), len(suffix + suffix_spacer))
    return inputs, bam_path


def analyze_fixture(out, inputs, bam_path):
    """Run the full-mode FASTQ and BAM analysis on a fixture and return its report."""
    analysis = out / 'analysis'
    analysis.mkdir()
    args = SimpleNamespace(r1=inputs[0], r2=inputs[1], mode='full')
    sampled_paths = [analysis / f'sample_R{mate}.fastq' for mate in (1, 2)]
    report, lengths, sampled = sample_fastqs(args, PAIR_COUNT, 30, analysis, sampled_paths)
    analyze_bam(bam_path, sampled, 30, 20, 2, analysis, report, pysam, lengths)
    write_reports(analysis, report)
    require(report['pairs'] == report['eligible_pairs'] == PAIR_COUNT, f'{out.name}: lost paired reads')
    require(report['duplicate_coordinate_groups'] == GROUPS, f'{out.name}: wrong number of groups')
    return report


def verify_terminal_fixture(out, layout):
    """Generate a positive fixture and verify the inferred pattern and extracted FASTQ records."""
    inputs, bam_path = generate_aligned_pair(out, layout)
    report = analyze_fixture(out, inputs, bam_path)
    pattern = report['umi_tools_pattern']
    require(pattern is not None, f'{out.name}: no UMI extraction pattern')
    expected_components = [
        (end, length, len(spacer)) for end, (length, spacer) in sorted(layout.items())
    ]
    observed = [(part['end'], part['umi_length'], part['discard_length'])
                for part in pattern.get('components', [pattern])]
    require(observed == expected_components, f'{out.name}: wrong UMI components: {observed}')
    if len(layout) == 2:
        require(pattern['layout'] == 'split', f'{out.name}: expected a split UMI')
        require(pattern['evidence']['method'] == 'paired_coordinate_groups',
                f'{out.name}: split must be inferred from coordinate groups')
    require(pattern['umi_length'] == sum(length for length, _ in layout.values()),
            f'{out.name}: wrong total UMI length')
    require(sum('(?P<discard_' in arg for arg in pattern['umi_tools_args'])
            == sum(bool(spacer) for _, spacer in layout.values()), f'{out.name}: unexpected discard group')

    def expected_umi(r1, r2):
        """Read the known fixture positions in R1 then R2 order."""
        reads = (r1, r2)
        return ''.join(
            reads[int(end[1]) - 1][:length] if end.endswith('5prime') else reads[int(end[1]) - 1][-length:]
            for end, (length, _) in sorted(layout.items())
        )

    # Derive trim coordinates from the test layout, independently of the generated regexes.
    clips = {end: length + len(spacer) for end, (length, spacer) in layout.items()}
    observed_clips = {(candidate['end'], candidate['length'], candidate['fraction'])
                      for candidate in report['clipping_candidates']}
    require(observed_clips == {(end, length, 1.0) for end, length in clips.items()},
            f'{out.name}: clipping is inconsistent across alignment strands: {observed_clips}')
    trims = [(clips.get(f'R{mate}_5prime', 0), clips.get(f'R{mate}_3prime', 0)) for mate in (1, 2)]
    verify_extraction(inputs, report, out / 'extracted', expected_umi, trims, PAIR_COUNT)
