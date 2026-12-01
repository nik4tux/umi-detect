#!/usr/bin/env python3
"""Screen paired FASTQ reads for UMIs and suggest UMI-tools extraction patterns."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import itertools
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys


BASES = 'ACGTN'
ENDS = ('R1_5prime', 'R1_3prime', 'R2_5prime', 'R2_3prime')
MIN_UMI_POSITION_ENTROPY = 1.90


def config(path):
    """Source the Bash configuration at path and return its exported environment."""
    # Bash resolves shell arithmetic and variables. NUL delimiters preserve newlines in values.
    process = subprocess.run(
        ['/bin/bash', '-c', 'set -ae; source "$1"; env -0', 'bash', str(path.resolve())],
        check=True,
        stdout=subprocess.PIPE,
    )
    return dict(
        entry.decode().split('=', 1)
        for entry in process.stdout.split(b'\0')
        if b'=' in entry
    )


def records(path):
    """Read a plain or gzipped FASTQ at path and yield header, sequence, separator and quality."""
    # The extension selects the reader. Both readers provide the same text interface.
    open_fastq = gzip.open if str(path).endswith('.gz') else open
    with open_fastq(path, 'rt', encoding='ascii') as stream:
        while True:
            # A missing header marks EOF. Missing lines after a header indicate a malformed record.
            header = stream.readline()
            if not header:
                return
            sequence, separator, quality = (stream.readline().rstrip('\r\n') for _ in range(3))
            header = header.rstrip('\r\n')
            if (not header.startswith('@') or not separator.startswith('+')
                    or not sequence or len(sequence) != len(quality)):
                raise ValueError(f'Malformed four-line FASTQ: {path}: {header}')
            yield header, sequence.upper(), separator, quality


def name(header):
    """Return the shared read ID from a FASTQ header, ignoring mate suffixes and annotations."""
    return re.sub(r'/[12]$', '', header.split()[0].lstrip('@'))


def header_tokens(header):
    """Return recognized DNA barcode fields from a FASTQ header as a name-to-sequence mapping."""
    # Split the primary ID from its annotations. Accumulate recognized barcodes by field name.
    parts = header[1:].split()
    read_id = re.sub(r'/[12]$', '', parts[0])
    colon_fields = read_id.split(':')
    barcodes = {}

    def add(field, value):
        """Store value under field if it is a DNA barcode. Return None."""
        if re.fullmatch(r'[ACGTN]+(?:[+-][ACGTN]+)*', value, re.I):
            barcodes[field] = value.upper()

    # Older Illumina IDs can place an appended UMI after the legacy y#sample field.
    legacy_illumina_umi = len(colon_fields) == 6 and re.fullmatch(r'\d+#\d+', colon_fields[-2])
    if len(colon_fields) >= 8 or legacy_illumina_umi:
        add('colon_extra', colon_fields[-1])
    if '_' in read_id:
        add('underscore_suffix', read_id.rsplit('_', 1)[-1])
    if len(parts) > 1 and re.match(r'^[12]:[YN]:[0-9]+:', parts[1]):
        add('sample_index_field', parts[1].split(':')[-1])
    for annotation in parts[1:]:
        if annotation.startswith(('RX:Z:', 'UR:Z:', 'UB:Z:')):
            add(annotation[:2], annotation[5:])
    return barcodes


def entropy(counts):
    """Return Shannon entropy in bits for a mapping of labels to counts, or zero if empty."""
    # This denominator normalizes each observed label count to a probability.
    total = sum(counts.values())
    if not total:
        return 0.0
    return -sum(count / total * math.log2(count / total) for count in counts.values() if count)


def tsv(path, header, rows):
    """Write a TSV at path from a header and an iterable of rows. Return None."""
    # The CSV writer handles TSV escaping and keeps line endings consistent across platforms.
    with path.open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def endseq(sequence, side, length):
    """Return length bases from the requested read end in original sequence order."""
    return sequence[:length] if side == '5prime' else sequence[-length:]


def executable(settings, directory_key, filename):
    """Return the executable filename in the settings directory named by directory_key."""
    # Expand the configured directory and verify that the file can be executed.
    path = Path(settings[directory_key]).expanduser() / filename
    if not path.is_file() or not os.access(path, os.X_OK):
        raise ValueError(f'Executable not found: {path}')
    return str(path)


def run_logged(command, log_path, environment):
    """Run command with environment, log the command and both output streams, and return None."""
    # Flush the command before the child process writes to the shared log.
    with log_path.open('w') as log:
        log.write(repr(command) + '\n')
        log.flush()
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT, env=environment)


def terminal_umi_candidates(profiles, read_lengths, pair_count):
    """Return terminal UMI candidates from position profiles, mate length counts and sample size."""
    if pair_count < 1000:
        return []

    # Keep only runs of high-entropy bases followed by a drop in entropy.
    candidates = []
    for end, profile in profiles.items():
        # Restrict the comparison to positions covered by all reads of this mate.
        shortest_read = min(read_lengths[int(end[1]) - 1])
        entropies = [position['entropy'] for position in profile[:shortest_read]]
        umi_length = next(
            (index for index, value in enumerate(entropies) if value < MIN_UMI_POSITION_ENTROPY),
            len(entropies),
        )
        after_umi = entropies[umi_length:umi_length + 2]
        if umi_length < 4 or len(after_umi) < 2 or max(after_umi) >= MIN_UMI_POSITION_ENTROPY:
            continue
        # Compare the terminal stretch with the next two positions toward the insert.
        umi_entropy = sum(entropies[:umi_length]) / umi_length
        adjacent_entropy = sum(after_umi) / len(after_umi)
        if umi_entropy - adjacent_entropy >= 0.12:
            candidates.append(dict(
                end=end, umi_length=umi_length,
                umi_entropy=round(umi_entropy, 4), adjacent_entropy=round(adjacent_entropy, 4),
            ))
    return candidates


def umi_tools_pattern(components, umi_base='.', spacer_pattern=None):
    """Return UMI-tools arguments for ordered layout components and optional sequence constraints.

    Each component gives the read end and lengths of the UMI and adjacent spacer. umi_base is
    the regex for one UMI base. spacer_pattern can constrain the spacer and require an insert.
    """
    # Keep mate order in the arguments and number the capture groups across both patterns.
    args = ['--extract-method=regex']
    shell_args = args.copy()
    for number, component in enumerate(components, start=1):
        mate, side = component['end'].split('_')
        umi_group = f"(?P<umi_{number}>{umi_base}{{{component['umi_length']}}})"
        discard_length = component['discard_length']
        spacer = spacer_pattern or f'.{{{discard_length}}}'
        discard_group = f'(?P<discard_{number}>{spacer})' if discard_length else ''
        insert = '.+' if spacer_pattern else '.*'
        pattern = f'^{umi_group}{discard_group}{insert}' if side == '5prime' else f'{insert}{discard_group}{umi_group}$'
        option = '--bc-pattern' if mate == 'R1' else '--bc-pattern2'
        args.append(f'{option}={pattern}')
        shell_args.append(f'{option}={shlex.quote(pattern)}')
    return dict(umi_tools_args=args, umi_tools_shell_args=' '.join(shell_args))


def weng_split_pattern(candidates, fastq_paths, pair_count, max_end):
    """Return the Weng split layout if sampled mate FASTQs and terminal candidates support it.

    pair_count is the denominator for pairs matching both locator-based regexes, and max_end
    bounds the inspected technical prefix. Return None when this published layout is unsupported.
    """
    # The published design uses a five-base UMI, a three-base locator and a padding base per mate.
    expected_ends = ('R1_5prime', 'R2_5prime')
    five_base_ends = {candidate['end'] for candidate in candidates if candidate['umi_length'] == 5}
    if max_end < 9 or not five_base_ends.issuperset(expected_ends):
        return None

    components = [dict(end=end, umi_length=5, discard_length=4) for end in expected_ends]
    arguments = umi_tools_pattern(components, umi_base='[ACGT]', spacer_pattern='(?:ATC|GGG|TCA)[ACGT]')
    # Evaluate the exact output regexes on paired records to estimate extraction yield.
    r1_pattern, r2_pattern = (re.compile(arg.split('=', 1)[1]) for arg in arguments['umi_tools_args'][1:])
    matching_pairs = sum(
        bool(r1_pattern.fullmatch(r1[1]) and r2_pattern.fullmatch(r2[1]))
        for r1, r2 in zip(records(fastq_paths[0]), records(fastq_paths[1]))
    )
    if matching_pairs / pair_count < 0.90:
        return None
    return dict(
        layout='split', umi_length=10, components=components,
        evidence=dict(method='weng_locator_signature', matching_pairs=matching_pairs, sampled_pairs=pair_count),
        **arguments,
    )


def terminal_windows(read, component):
    """Return the UMI and adjacent same-length insert window for one cached mate and component."""
    # The total technical length separates the terminal label from its same-length control.
    start, finish, _, _ = read
    umi_length = component['umi_length']
    technical_length = umi_length + component['discard_length']
    required_length = technical_length + umi_length
    if component['end'].endswith('5prime'):
        return start[:umi_length], start[technical_length:required_length]
    return finish[-umi_length:], finish[-required_length:-technical_length]


def split_group_evidence(groups, sampled, components, min_group_size):
    """Return evidence for ordered R1/R2 components in the same eligible coordinate groups.

    sampled supplies the cached mate ends for each group member. min_group_size applies after
    filtering to pairs where all four windows contain complete, unambiguous DNA labels.
    """
    valid_bases = set('ACGT')
    umi_lengths = tuple(component['umi_length'] for component in components)
    group_count = umi_variable = control_variable = 0
    r1_adds_diversity = r2_adds_diversity = 0
    for group in groups:
        # Track both mate labels and both controls on exactly the same read pairs.
        labels = []
        for read_id in group:
            r1, r2 = sampled[read_id]
            umi1, control1 = terminal_windows(r1, components[0])
            umi2, control2 = terminal_windows(r2, components[1])
            if ((len(control1), len(control2)) == umi_lengths
                    and set(umi1 + umi2 + control1 + control2) <= valid_bases):
                labels.append((umi1, umi2, control1, control2))
        if len(labels) < min_group_size:
            continue
        # Each half must contribute information beyond the label available from the other mate.
        umi_pairs = {(umi1, umi2) for umi1, umi2, _, _ in labels}
        controls = {(control1, control2) for _, _, control1, control2 in labels}
        group_count += 1
        umi_variable += len(umi_pairs) > 1
        control_variable += len(controls) > 1
        r1_adds_diversity += len(umi_pairs) > len({umi2 for _, umi2 in umi_pairs})
        r2_adds_diversity += len(umi_pairs) > len({umi1 for umi1, _ in umi_pairs})
    return dict(
        method='paired_coordinate_groups', groups=group_count,
        umi_variable_groups=umi_variable, control_variable_groups=control_variable,
        r1_adds_diversity=r1_adds_diversity, r2_adds_diversity=r2_adds_diversity,
    )


def terminal_group_evidence(groups, sampled, end, umi_length, technical_length, min_group_size):
    """Compare UMI and insert windows in coordinate groups and return comparable-group counts.

    groups contains lists of paired read IDs. sampled supplies the cached mate ends for each ID.
    end selects the mate and side. The two lengths delimit the windows. min_group_size is the
    minimum number of valid reads required in both windows.
    """
    # Compare equal-length windows at the terminal UMI and just past the technical sequence.
    mate_index = int(end[1]) - 1
    component = dict(end=end, umi_length=umi_length, discard_length=technical_length - umi_length)
    valid_bases = set('ACGT')
    group_count = umi_variable_groups = control_variable_groups = 0
    for group in groups:
        # Keep a label pair only if both windows can be evaluated on the same read.
        labels = []
        for read_id in group:
            umi, control = terminal_windows(sampled[read_id][mate_index], component)
            if len(control) == umi_length and set(umi + control) <= valid_bases:
                labels.append((umi, control))
        if len(labels) >= min_group_size:
            # Separate the two sets of labels to count within-group variation in each window.
            umis, controls = zip(*labels)
            group_count += 1
            umi_variable_groups += len(set(umis)) > 1
            control_variable_groups += len(set(controls)) > 1
    return dict(
        groups=group_count, umi_variable_groups=umi_variable_groups,
        control_variable_groups=control_variable_groups,
    )


class HelpArgumentParser(argparse.ArgumentParser):
    """Append a help hint to command-line usage errors."""

    def error(self, message):
        """Print the supplied usage error with a help hint, then exit with status 2."""
        super().error(f"{message}\nRun '{self.prog} -h' for help with command-line options.")


def parse_arguments():
    """Read and validate CLI options from sys.argv and return the parser and parsed arguments."""
    # The parser also reports semantic errors, such as an invalid input path.
    parser = HelpArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            'Examples:\n'
            '  python3 %(prog)s --r1 R1.fastq.gz --r2 R2.fastq.gz --out qc_fast\n'
            '  python3 %(prog)s --r1 R1.fastq.gz --r2 R2.fastq.gz --mode full \\\n'
            '      --pairs 100000 --out qc_full'
        ),
    )
    parser.add_argument(
        '--r1', type=Path, required=True, metavar='FASTQ',
        help='Required first mate in plain FASTQ or gzip-compressed FASTQ (.gz).',
    )
    parser.add_argument(
        '--r2', type=Path, required=True, metavar='FASTQ',
        help='Required second mate in plain or gzip-compressed FASTQ. Read names and order must match R1.',
    )
    parser.add_argument(
        '--out', type=Path, required=True, metavar='DIR',
        help='Required output directory for reports and diagnostic files. The directory must not exist.',
    )
    parser.add_argument(
        '--clean', choices=['yes', 'no'], default='yes',
        help='yes (default) keeps report.json, report.txt and generated FastQC HTML and ZIP reports '
             'after a successful run. no also keeps sampled FASTQs, diagnostic tables and tool logs.',
    )
    parser.add_argument(
        '--mode', choices=['fast', 'full'], default='fast',
        help='fast (default) screens FASTQ headers and read ends without alignment. '
             'full also analyzes alignments and can suggest arguments for umi_tools extract. '
             'Full mode runs STAR on the sampled FASTQ pairs and requires pysam.',
    )
    parser.add_argument(
        '--pairs', type=int, metavar='N',
        help='Analyze at most the first N synchronized pairs in file order. N must be a positive integer. '
             'One pair is one R1 read and its R2 mate. If fewer pairs are available, analyze all of them. '
             'By default, use SamplePairs from --env (100000 in the bundled configuration).',
    )
    parser.add_argument(
        '--env', type=Path, default=Path(__file__).with_name('umi-detect.env'), metavar='FILE',
        help='Path to the Bash configuration for sampling, filters and external tools. '
             'Default: umi-detect.env next to this script.',
    )
    # Retain the parsed options for the run. Include the option name in path errors.
    args = parser.parse_args()
    if args.pairs is not None and args.pairs < 1:
        parser.error('--pairs must be a positive integer')
    for option, path in (('--r1', args.r1), ('--r2', args.r2), ('--env', args.env)):
        if not path.exists() or path.is_dir():
            parser.error(f'{option} must point to an existing file: {path}')
    return parser, args


def sample_fastqs(args, pair_limit, max_end, out, fastq_paths):
    """Read up to pair_limit synchronized pairs and write sampled FASTQs and diagnostic tables.

    args supplies the input paths and mode. max_end limits diagnostic windows. out receives tables
    and fastq_paths holds the two sampled FASTQ paths. Return the initial report, mate length
    counts and the read metadata cached for BAM analysis in full mode.
    """
    # Position counts and quality totals are in terminal-to-insert order for both ends.
    position_counts = {end: [Counter() for _ in range(max_end)] for end in ENDS}
    quality_totals = {end: [0] * max_end for end in ENDS}
    # Keep separate read length counts for R1/R2 and barcode counts per mate and field.
    read_lengths = [Counter(), Counter()]
    header_counts = defaultdict(Counter)
    # Include the configured maximum, even if it is absent from the standard k-mer sizes.
    kmer_lengths = sorted({size for size in (3, 4, 6, 8, 10, 12, 16, 20, 24, 30, max_end)
                           if size <= max_end})
    kmers = {end: {size: Counter() for size in kmer_lengths} for end in ENDS}
    # Cache each mate's start, end, header barcodes and original length for BAM analysis.
    # Twice the maximum end length covers both a terminal window and its adjacent control.
    sampled = {}
    cache_length = 2 * max_end
    pair_count = 0
    # zip_longest exposes a missing mate within the requested range.
    pairs = itertools.islice(itertools.zip_longest(records(args.r1), records(args.r2)), pair_limit)
    with fastq_paths[0].open('w') as r1_out, fastq_paths[1].open('w') as r2_out:
        for pair in pairs:
            if None in pair or name(pair[0][0]) != name(pair[1][0]):
                raise ValueError('FASTQ files are not synchronized')
            # Use a unique ID shared by the pair for matching STAR output back to this sample.
            read_id = f'ud{pair_count + 1}'
            if args.mode == 'full':
                sampled[read_id] = tuple(
                    (sequence[:cache_length], sequence[-cache_length:], header_tokens(header), len(sequence))
                    for header, sequence, _, _ in pair
                )
            for mate_index, (read, stream) in enumerate(zip(pair, (r1_out, r2_out))):
                # The output stream belongs to this mate. Keep the input header for barcode counts.
                header, sequence, _, quality = read
                read_lengths[mate_index][len(sequence)] += 1
                stream.write(f'@{read_id}\n{sequence}\n+\n{quality}\n')
                for field, barcode in header_tokens(header).items():
                    header_counts[(mate_index + 1, field)][barcode] += 1
                for side in ('5prime', '3prime'):
                    # Orient position profiles from the terminal base inward. Keep k-mers in read order.
                    end = f'R{mate_index + 1}_{side}'
                    end_bases = endseq(sequence, side, max_end)
                    end_qualities = endseq(quality, side, max_end)
                    if side == '3prime':
                        end_bases, end_qualities = end_bases[::-1], end_qualities[::-1]
                    for offset, base in enumerate(end_bases):
                        position_counts[end][offset][base if base in BASES else 'N'] += 1
                        quality_totals[end][offset] += ord(end_qualities[offset]) - 33
                    for size, counts in kmers[end].items():
                        if len(sequence) >= size:
                            counts[endseq(sequence, side, size)] += 1
            pair_count += 1
    if not pair_count:
        raise ValueError('Empty input')

    # Initialize shared report fields before adding the optional alignment results.
    report = {
        'pairs': pair_count,
        'sampling': 'first N synchronized pairs (not random)',
        'mode': args.mode,
        'headers': [],
        'end_profiles': {},
        'warnings': [
            'High entropy or clipping alone does not establish UMI identity.',
            'Absent evidence does not exclude previously removed or index-read UMIs.',
            'Header sample index is not normally a UMI.',
        ],
    }
    write_fastq_tables(out, position_counts, quality_totals, read_lengths, kmers, header_counts, report)
    report['terminal_umi_candidates'] = terminal_umi_candidates(report['end_profiles'], read_lengths, pair_count)
    report['umi_tools_pattern'] = weng_split_pattern(
        report['terminal_umi_candidates'], fastq_paths, pair_count, max_end,
    )
    return report, read_lengths, sampled


def write_fastq_tables(out, position_counts, quality_totals, read_lengths, kmers, header_counts, report):
    """Write FASTQ diagnostics under out and add position and header summaries to report.

    The count arguments summarize per-position bases and quality, mate lengths, terminal k-mers
    and header barcodes. The tables are written to disk and the report is updated in place.
    Return None.
    """
    # Each table row includes base counts and quality. JSON retains the profile used for detection.
    position_rows = []
    for end, counts_by_position in position_counts.items():
        profile = []
        for offset, counts in enumerate(counts_by_position):
            # Entropy uses ACGT only. The denominator for quality and dominant-base fraction includes N.
            observations = sum(counts.values())
            position_entropy = round(entropy({base: counts[base] for base in 'ACGT'}), 4)
            major_base, major_count = counts.most_common(1)[0] if observations else ('', 0)
            major_fraction = round(major_count / observations, 4) if observations else 0
            mean_quality = round(quality_totals[end][offset] / observations, 3) if observations else ''
            position_rows.append([
                end, offset + 1, observations, *(counts[base] for base in BASES),
                position_entropy, mean_quality, major_base, major_fraction,
            ])
            profile.append(dict(
                position=offset + 1, entropy=position_entropy, major=major_base, major_fraction=major_fraction,
            ))
        report['end_profiles'][end] = profile
    tsv(
        out / 'positions.tsv',
        ['end', 'position_from_end', 'n', *BASES, 'entropy_ACGT', 'mean_phred33', 'major_base', 'major_fraction'],
        position_rows,
    )
    tsv(
        out / 'read_lengths.tsv', ['mate', 'length', 'count'],
        ((mate, length, count) for mate, lengths in enumerate(read_lengths, start=1)
         for length, count in sorted(lengths.items())),
    )
    tsv(
        out / 'end_kmers.tsv', ['end', 'length', 'n', 'unique', 'entropy', 'top_sequence', 'top_count'],
        ([end, length, sum(counts.values()), len(counts), round(entropy(counts), 4),
          *(counts.most_common(1)[0] if counts else ('', 0))]
         for end, counts_by_length in kmers.items() for length, counts in counts_by_length.items()),
    )
    for (mate, field), counts in sorted(header_counts.items()):
        # Count the observations of each barcode length, including repeated labels.
        barcode_lengths = {
            length: sum(count for sequence, count in counts.items() if len(sequence) == length)
            for length in set(map(len, counts))
        }
        report['headers'].append(dict(
            mate=mate, field=field, n=sum(counts.values()), unique=len(counts),
            entropy=entropy(counts), lengths=barcode_lengths, top=counts.most_common(10),
        ))
    tsv(
        out / 'headers.tsv', ['mate', 'field', 'n', 'unique', 'entropy', 'length_counts', 'top10'],
        ([header['mate'], header['field'], header['n'], header['unique'], round(header['entropy'], 4),
          json.dumps(header['lengths']), json.dumps(header['top'])] for header in report['headers']),
    )


def constant_motifs(profiles):
    """Return runs of two or more dominant bases from the supplied read-end profiles."""
    # Require adjacent positions where the same base dominates across reads at that position.
    motifs = []
    for end, profile in profiles.items():
        grouped_positions = itertools.groupby(
            enumerate(profile, start=1),
            key=lambda item: item[1]['major_fraction'] >= 0.9 and item[1]['major'] in 'ACGT',
        )
        for is_dominant, group in grouped_positions:
            # Keep position numbers relative to the read end but spell the motif in read order.
            positions = list(group)
            if is_dominant and len(positions) >= 2:
                motif = ''.join(position['major'] for _, position in positions)
                motifs.append(dict(
                    end=end, start_from_end=positions[0][0], end_from_end=positions[-1][0],
                    motif_in_read_order=motif if end.endswith('5prime') else motif[::-1],
                ))
    return motifs


def round_json_floats(value):
    """Return a JSON-ready copy with floating-point numbers rounded to six significant digits."""
    if isinstance(value, float):
        return float(format(value, '.6g'))
    if isinstance(value, dict):
        return {key: round_json_floats(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [round_json_floats(item) for item in value]
    return value


def write_reports(out, report):
    """Finalize report and write its JSON and text versions under out.

    report contains the FASTQ diagnostics and any BAM diagnostics from the run. Return None.
    """
    # Exclude the sample index from UMI hypotheses and record all reasons for review.
    report['header_candidates'] = [
        {'mate': header['mate'], 'field': header['field'], 'unique': header['unique'], 'lengths': header['lengths']}
        for header in report['headers'] if header['field'] != 'sample_index_field' and header['unique'] >= 10
    ]
    report['constant_motifs'] = constant_motifs(report['end_profiles'])
    candidate_fields = ('header_candidates', 'clipping_candidates', 'constant_motifs', 'terminal_umi_candidates')
    report['conclusion'] = 'REVIEW_REQUIRED' if any(report.get(field) for field in candidate_fields) else 'INCONCLUSIVE'
    # Preserve calculation precision in memory and normalize only the stored JSON.
    (out / 'report.json').write_text(json.dumps(round_json_floats(report), indent=2) + '\n')

    # Present the run summary, candidate evidence and extraction arguments in reading order.
    lines = [
        f"Pairs: {report['pairs']}", f"Mode: {report['mode']}",
        f"Conclusion: {report['conclusion']}", 'Header fields:',
    ]
    lines.extend(
        f"  R{header['mate']} {header['field']}: {header['unique']} distinct / {header['n']}"
        for header in report['headers']
    )
    sections = (
        ('Variable header candidates:', 'header_candidates'),
        ('Constant motifs (not necessarily technical):', 'constant_motifs'),
        ('Clipping hypotheses (not confirmed UMI):', 'clipping_candidates'),
        ('Terminal UMI hypotheses:', 'terminal_umi_candidates'),
    )
    for heading, field in sections:
        lines.append(heading)
        lines.extend(str(entry) for entry in report.get(field, []))
    pattern = report['umi_tools_pattern']
    if pattern:
        # Report the location and trim length separately for each component of a split UMI.
        layout_description = ' + '.join(
            f"{component['end']}, {component['umi_length']} terminal UMI bases, "
            f"{component['discard_length']} adjacent bases to discard"
            for component in pattern.get('components', [pattern])
        )
        lines.append(f"Inferred layout: {layout_description}.")
        if pattern.get('layout') == 'split':
            lines.append(f"Split UMI evidence: {pattern['evidence']}")
        lines.extend([
            'Suggested umi_tools extract arguments (review inferred layout before use):',
            pattern['umi_tools_shell_args'],
        ])
    lines.extend(['Warnings:', *report['warnings']])
    (out / 'report.txt').write_text('\n'.join(lines) + '\n')


def clean_intermediate_files(out, fastqc_reports=()):
    """Remove intermediate files under out, keeping final reports and the given FastQC filenames."""
    # Keep the report files and unlink other symlinks without following them.
    keep = {'report.json', 'report.txt', *fastqc_reports}
    for entry in out.iterdir():
        if entry.name in keep:
            continue
        if entry.is_dir() and not entry.is_symlink():
            shutil.rmtree(entry)
        else:
            entry.unlink()


def collect_alignments(path, sampled, min_mapq, pysam):
    """Read the BAM at path with pysam and return clip counts, pairs by coordinates and read count.

    sampled identifies the diagnostic reads and stores their original lengths. min_mapq is
    the minimum alignment quality. Only eligible primary alignments contribute to the results.
    """
    # Clips are counted per read end. Groups contain complete pairs in R1/R2 coordinate order.
    clips = {end: Counter() for end in ENDS}
    groups = defaultdict(list)
    # Mate records can be far apart in unsorted output. Store the first mate until the second arrives.
    pending_mates = {}
    seen_mates = set()
    with pysam.AlignmentFile(str(path), 'rb') as bam:
        for alignment in bam.fetch(until_eof=True):
            if (alignment.query_name not in sampled or alignment.is_unmapped or alignment.is_secondary
                    or alignment.is_supplementary or alignment.mapping_quality < min_mapq
                    or not alignment.cigartuples or not alignment.is_paired):
                continue
            if alignment.has_tag('NH') and alignment.get_tag('NH') != 1:
                continue
            # CIGAR code 5 is hard clipping, which omits bases from the BAM sequence.
            cigar = alignment.cigartuples
            if any(operation == 5 for operation, _ in cigar):
                continue
            # Use the sampled mate length to reject alignments with a different read sequence length.
            read_id = alignment.query_name
            mate_index = 1 if alignment.is_read2 else 0
            original_length = sampled[read_id][mate_index][3]
            if alignment.query_length != original_length:
                continue
            # CIGAR code 4 is soft clipping. Convert from reference order to original read ends.
            left_clip = cigar[0][1] if cigar[0][0] == 4 else 0
            right_clip = cigar[-1][1] if cigar[-1][0] == 4 else 0
            clip_5prime, clip_3prime = (right_clip, left_clip) if alignment.is_reverse else (left_clip, right_clip)
            # Count each mate only once if the BAM contains duplicate records.
            mate_id = (read_id, mate_index)
            if mate_id in seen_mates:
                continue
            seen_mates.add(mate_id)
            clips[f'R{mate_index + 1}_5prime'][clip_5prime] += 1
            clips[f'R{mate_index + 1}_3prime'][clip_3prime] += 1

            # Group by observed aligned boundaries and splice blocks, with both mate strands retained.
            coordinates = (
                alignment.reference_id, alignment.reference_start, alignment.reference_end,
                alignment.is_reverse, tuple(alignment.get_blocks()),
            )
            pending = pending_mates.pop(read_id, None)
            if pending is None:
                pending_mates[read_id] = (mate_index, coordinates)
            elif pending[0] != mate_index:
                pair_coordinates = (pending[1], coordinates) if mate_index == 1 else (coordinates, pending[1])
                groups[pair_coordinates].append(read_id)
    return clips, groups, len(seen_mates)


def group_label_counts(group_labels, min_group_size):
    """Return group, variation, repetition, read and diversity counts for an iterable of label lists.

    min_group_size is the minimum number of labels a coordinate group must contribute.
    """
    # Aggregate one set of label statistics across eligible coordinate groups.
    used = variable = repeated = read_count = distinct = 0
    for labels in group_labels:
        if len(labels) < min_group_size:
            continue
        # A repeated label can coexist with several distinct labels in the same group.
        frequencies = Counter(labels)
        used += 1
        variable += len(frequencies) > 1
        repeated += max(frequencies.values()) > 1
        read_count += len(labels)
        distinct += len(frequencies)
    return used, variable, repeated, read_count, distinct


def group_end_labels(group, sampled, mate_index, side, length, use_control):
    """Return valid DNA labels for a coordinate group using cached ends from the requested mate.

    side and length locate the terminal window. If use_control is true, use the adjacent window
    of the same length, toward the insert.
    """
    # Each read contributes one label if its selected window is complete and unambiguous.
    labels = []
    valid_bases = set('ACGT')
    for read_id in group:
        start, finish, _, _ = sampled[read_id][mate_index]
        sequence = start if side == '5prime' else finish
        if use_control:
            if len(sequence) < 2 * length:
                continue
            label = sequence[length:2 * length] if side == '5prime' else sequence[-2 * length:-length]
        else:
            label = endseq(sequence, side, length)
        if len(label) == length and set(label) <= valid_bases:
            labels.append(label)
    return labels


def analyze_bam(path, sampled, max_end, min_mapq, min_group_size, out, report, pysam, read_lengths):
    """Analyze the STAR BAM at path, write alignment TSVs under out and update report in place.

    sampled and read_lengths describe the FASTQ sample. max_end limits clipping hypotheses.
    min_mapq and min_group_size specify the alignment and group filters. pysam reads the BAM.
    Return None.
    """
    # Keep the most frequent qualifying nonzero clipping length per end as a hypothesis.
    clips, groups, matched_reads = collect_alignments(path, sampled, min_mapq, pysam)
    clip_rows = []
    candidates = []
    for end, counts in clips.items():
        total_reads = sum(counts.values())
        if not total_reads:
            continue
        clip_rows.extend((end, length, count, count / total_reads) for length, count in sorted(counts.items()))
        for length, count in counts.most_common():
            if 3 <= length <= max_end and count / total_reads >= 0.05:
                candidates.append(dict(end=end, length=length, fraction=round(count / total_reads, 5), n=total_reads))
                break
    tsv(out / 'softclip.tsv', ['end', 'length', 'count', 'fraction'], clip_rows)
    report['clipping_candidates'] = candidates
    report['matched_bam_primary_reads'] = matched_reads
    report['eligible_pairs'] = sum(map(len, groups.values()))
    if not matched_reads:
        report['warnings'].append('No STAR alignments passed the BAM read filters. Check the STAR log and MinMAPQ.')

    # Reuse eligible groups for both sequence-window and header-label comparisons.
    duplicate_groups = [group for group in groups.values() if len(group) >= min_group_size]
    terminal_candidates = {candidate['end']: candidate for candidate in report['terminal_umi_candidates']}
    supported_patterns = []
    rows = []
    for candidate in candidates:
        # The clipping peak supplies the total technical length. FASTQ entropy supplies the UMI length.
        end, clip_length = candidate['end'], candidate['length']
        mate, side = end.split('_')
        mate_index = int(mate[1]) - 1
        terminal = terminal_candidates.get(end)
        if terminal and candidate['fraction'] >= 0.20 and clip_length < min(read_lengths[mate_index]):
            umi_length = terminal['umi_length']
            spacer = report['end_profiles'][end][umi_length:clip_length]
            if umi_length <= clip_length and all(position['entropy'] < MIN_UMI_POSITION_ENTROPY for position in spacer):
                # Compare the inferred UMI to a same-length insert window on matched reads.
                evidence = terminal_group_evidence(duplicate_groups, sampled, end, umi_length, clip_length, min_group_size)
                terminal.update(technical_length=clip_length, **evidence)
                group_count = evidence['groups']
                extra_variable_groups = evidence['umi_variable_groups'] - evidence['control_variable_groups']
                if group_count >= 100 and extra_variable_groups / group_count >= 0.20:
                    supported_patterns.append(dict(
                        end=end, umi_length=umi_length, discard_length=clip_length - umi_length,
                    ))

        # The general clipping table still compares the full technical window with its neighbor.
        for use_control, label_type in ((False, 'candidate'), (True, 'adjacent_control')):
            label_sets = (
                group_end_labels(group, sampled, mate_index, side, clip_length, use_control)
                for group in duplicate_groups
            )
            rows.append([end, clip_length, label_type, *group_label_counts(label_sets, min_group_size)])

    for mate_index in range(2):
        # Include the sample index among header fields as a control.
        fields = sorted({field for mates in sampled.values() for field in mates[mate_index][2]})
        for field in fields:
            label_sets = (
                [sampled[read_id][mate_index][2][field] for read_id in group
                 if field in sampled[read_id][mate_index][2]]
                for group in duplicate_groups
            )
            rows.append([
                f'R{mate_index + 1}_header_{field}', '', 'header',
                *group_label_counts(label_sets, min_group_size),
            ])
    tsv(
        out / 'coordinate_groups.tsv',
        ['end_or_field', 'length', 'type', 'groups', 'groups_multiple_labels',
         'groups_repeated_label', 'reads', 'sum_distinct_labels'],
        rows,
    )
    if report['umi_tools_pattern'] is None:
        report['umi_tools_pattern'] = select_umi_tools_pattern(
            supported_patterns, duplicate_groups, sampled, min_group_size,
        )
    if report['umi_tools_pattern'] is None and len(supported_patterns) > 1:
        report['warnings'].append(
            'Multiple ends support a terminal UMI pattern. Review the candidates before choosing extraction arguments.'
        )
    report['duplicate_coordinate_groups'] = len(duplicate_groups)
    report['warnings'].append(
        'Coordinate grouping uses aligned boundaries and splice blocks; partial UMI alignment may split groups. '
        'Clipping threshold 5% is heuristic. Adjacent controls use up to twice MaxEnd bases.'
    )


def select_umi_tools_pattern(components, groups, sampled, min_group_size):
    """Return an extraction layout from alignment-supported components, or None if ambiguous.

    groups and sampled provide paired coordinate evidence for a possible split. min_group_size
    is the minimum number of valid read pairs per group.
    """
    if len(components) == 1:
        return dict(**components[0], **umi_tools_pattern(components))
    if len(components) != 2 or components[0]['end'][:2] == components[1]['end'][:2]:
        return None

    # A split must be supported on both mates in the same groups, with both halves informative.
    components = sorted(components, key=lambda component: component['end'])
    evidence = split_group_evidence(groups, sampled, components, min_group_size)
    group_count = evidence['groups']
    extra_variable = evidence['umi_variable_groups'] - evidence['control_variable_groups']
    least_diversity = min(evidence['r1_adds_diversity'], evidence['r2_adds_diversity'])
    if group_count < 100 or extra_variable / group_count < 0.20 or least_diversity / group_count < 0.05:
        return None
    return dict(
        layout='split', umi_length=sum(component['umi_length'] for component in components),
        components=components, evidence=evidence, **umi_tools_pattern(components),
    )


def main():
    """Run FASTQ and optional STAR diagnostics using sys.argv. Return None."""
    # Command-line sample size overrides the configured default.
    parser, args = parse_arguments()
    settings = config(args.env)
    pair_limit = args.pairs if args.pairs is not None else int(settings['SamplePairs'])
    max_end = int(settings['MaxEnd'])
    if pair_limit < 1 or not 1 <= max_end <= 100:
        raise ValueError('Invalid SamplePairs or MaxEnd')

    # Create a fresh run directory and give work files predictable names.
    out = args.out.resolve()
    try:
        out.mkdir(parents=True, exist_ok=False)
    except FileExistsError:
        parser.error(f'--out must point to a new directory: {out}')
    fastq_paths = (out / 'sample_R1.fastq', out / 'sample_R2.fastq')
    report, read_lengths, sampled = sample_fastqs(args, pair_limit, max_end, out, fastq_paths)

    # Track the FastQC reports to retain after a successful analysis.
    fastqc_reports = []
    if int(settings.get('RunFastQC', '0')):
        # FastQC uses the same sampled reads as the built-in diagnostics.
        fastqc_command = [
            executable(settings, 'FASTQC_PATH', 'fastqc'),
            '--threads', settings['NThreads'], '--outdir', str(out), *map(str, fastq_paths),
        ]
        run_logged(fastqc_command, out / 'fastqc.log', settings)
        fastqc_reports = [
            f'{path.stem}_fastqc.{extension}'
            for path in fastq_paths for extension in ('html', 'zip')
        ]
    if args.mode == 'full':
        # Import pysam only for alignment analysis. STAR's local alignment retains soft clipping.
        import pysam

        star_command = [
            executable(settings, 'STAR_PATH', 'STAR'),
            '--runThreadN', settings['NThreads'],
            '--genomeDir', settings['ref_STAR_index'],
            '--readFilesIn', *map(str, fastq_paths),
            '--alignEndsType', 'Local', '--outSAMtype', 'BAM', 'Unsorted',
            '--outFileNamePrefix', str(out / 'star_'),
        ]
        run_logged(star_command, out / 'star.log', settings)
        analyze_bam(
            out / 'star_Aligned.out.bam', sampled, max_end, int(settings['MinMAPQ']),
            int(settings['MinGroupSize']), out, report, pysam, read_lengths,
        )
    write_reports(out, report)
    if args.clean == 'yes':
        clean_intermediate_files(out, fastqc_reports)
    print(out / 'report.txt')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, ImportError, subprocess.CalledProcessError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        sys.exit(1)
