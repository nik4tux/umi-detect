#!/usr/bin/env python3
"""Screen FASTQ reads for UMIs and suggest UMI-tools extraction patterns.

Single-end (one FASTQ). Use --fastq FILE and optionally --reads N to
analyze the first N records.

Paired-end (two FASTQs). Use --r1 FILE --r2 FILE and optionally --pairs N
to analyze the first N synchronized pairs, up to N records from each file.
R1 and R2 must contain matching read names in the same order.

Both input layouts support --mode fast, full and auto.
"""

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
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
from zipfile import BadZipFile, ZipFile

from sequence_catalog import (
    FASTQC_ADAPTERS, QIASEQ_MIRNA, QIASEQ_MIRNA_INSERT_LENGTHS, QUANTSEQ_FWD,
    R1_PROTOCOL_LANDMARKS, WENG_RNA_SEQ,
)
from star_index import ensure_star_index
from umi_library import load_umi_library


BASES = 'ACGTN'
ENDS = ('R1_5prime', 'R1_3prime', 'R2_5prime', 'R2_3prime')
MIN_UMI_POSITION_ENTROPY = 1.90
AUTO_HEADER_MIN_FRACTION = 0.90
MIN_LIBRARY_MATCH_FRACTION = 0.95
MIN_LIBRARY_LABELS = 10
MIN_PROTOCOL_READS = 1000
MIN_PROTOCOL_MATCH_FRACTION = 0.90
MIN_PROTOCOL_LABELS = 10
HEADER_SCHEMES = {
    'underscore_suffix': '01-qname-suffix',
    'colon_extra': '02-qname-colon',
    'legacy_colon': '03-qname-legacy',
    'RX': '04-header-rx',
    'UR': '05-header-ur',
    'UB': '06-header-ub',
}
# Keys give the terminal ends in R1/R2 order. Lengths are checked separately.
TERMINAL_SCHEMES = {
    ('R1_5prime',): '07-r1-5p',
    ('R1_3prime',): '08-r1-3p',
    ('R2_5prime',): '09-r2-5p',
    ('R2_3prime',): '10-r2-3p',
    ('R1_5prime', 'R2_5prime'): '11-split-5p-5p',
    ('R1_5prime', 'R2_3prime'): '12-split-5p-3p',
    ('R1_3prime', 'R2_5prime'): '13-split-3p-5p',
    ('R1_3prime', 'R2_3prime'): '14-split-3p-3p',
}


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


def header_tokens(header, *, distinguish_legacy=False):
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
        field = 'legacy_colon' if legacy_illumina_umi and distinguish_legacy else 'colon_extra'
        add(field, colon_fields[-1])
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


def terminal_umi_candidates(profiles, read_lengths, sample_count):
    """Return terminal UMI candidates from position profiles, mate length counts and sample size."""
    if sample_count < 1000:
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


def weng_split_pattern(fastq_paths, pair_count, max_end):
    """Return the Weng split layout when both mate FASTQs support the known locators.

    pair_count is the denominator for pairs matching both locator-based regexes, and max_end
    bounds the inspected technical prefix. Return None when this published layout is unsupported.
    """
    # The published design uses a five-base UMI, a three-base locator and a padding base per mate.
    structure = WENG_RNA_SEQ
    discard_length = len(structure.motifs[0]) + structure.extra_bases
    if max_end < structure.umi_length + discard_length or pair_count < 1000:
        return None

    components = [dict(end=end, umi_length=structure.umi_length, discard_length=discard_length)
                  for end in ('R1_5prime', 'R2_5prime')]
    locator = '|'.join(structure.motifs)
    spacer = f'(?:{locator})' + '[ACGT]' * structure.extra_bases
    arguments = umi_tools_pattern(components, umi_base='[ACGT]', spacer_pattern=spacer)
    # Evaluate the exact output regexes on paired records to estimate extraction yield.
    r1_pattern, r2_pattern = (re.compile(arg.split('=', 1)[1]) for arg in arguments['umi_tools_args'][1:])
    labels = (set(), set())
    matching_pairs = 0
    for r1, r2 in zip(records(fastq_paths[0]), records(fastq_paths[1])):
        match_r1, match_r2 = r1_pattern.fullmatch(r1[1]), r2_pattern.fullmatch(r2[1])
        if match_r1 and match_r2:
            matching_pairs += 1
            labels[0].add(match_r1['umi_1'])
            labels[1].add(match_r2['umi_2'])
    if matching_pairs / pair_count < 0.90 or any(len(mate_labels) < 2 for mate_labels in labels):
        return None
    return dict(
        layout='split', umi_length=2 * structure.umi_length, components=components,
        evidence=dict(method='weng_locator_signature', matching_pairs=matching_pairs, sampled_pairs=pair_count),
        **arguments,
    )


def quantseq_fwd_pattern():
    """Return the QuantSeq FWD single-end pattern and metadata, without sample evidence."""
    motif = QUANTSEQ_FWD.motifs[0]
    component = dict(end='R1_5prime', umi_length=QUANTSEQ_FWD.umi_length, discard_length=len(motif))
    return dict(
        protocol='quantseq-fwd', motif=motif, motif_offset=QUANTSEQ_FWD.offset, **component,
        **umi_tools_pattern([component], umi_base='[ACGT]', spacer_pattern=motif),
    )


def qiaseq_mirna_pattern():
    """Return the QIAseq miRNA single-end pattern and metadata, without sample evidence."""
    # Discard the anchor and the trailing sequence while preserving the ungrouped insert.
    motif = QIASEQ_MIRNA.motifs[0]
    minimum, maximum = QIASEQ_MIRNA_INSERT_LENGTHS
    umi_length = QIASEQ_MIRNA.umi_length
    regex = (f'^.{{{minimum},{maximum}}}?(?P<discard_1>{motif})'
             f'(?P<umi_1>[ACGT]{{{umi_length}}})(?P<discard_2>.*)$')
    return dict(
        protocol='qiaseq-mirna', end='R1_3prime', umi_length=umi_length, discard_length=len(motif),
        umi_position='after_anchor', motif=motif, insert_lengths=[minimum, maximum], discard_trailing=True,
        umi_tools_args=['--extract-method=regex', f'--bc-pattern={regex}'],
        umi_tools_shell_args=f'--extract-method=regex --bc-pattern={shlex.quote(regex)}',
    )


def protocol_umi_pattern(fastq_path, sample_count):
    """Use sample_count reads from fastq_path to estimate support for the single-end protocols.

    Return the first passing extraction pattern in QuantSeq FWD and QIAseq miRNA order, or None.
    """
    if sample_count < MIN_PROTOCOL_READS:
        return None

    for build_pattern in (quantseq_fwd_pattern, qiaseq_mirna_pattern):
        pattern = build_pattern()
        # Measure yield with the exact expression that UMI-tools will use.
        regex = re.compile(pattern['umi_tools_args'][1].split('=', 1)[1])
        matching_reads = 0
        labels = set()
        for _, sequence, _, _ in records(fastq_path):
            match = regex.fullmatch(sequence)
            if match:
                matching_reads += 1
                labels.add(match['umi_1'])
        fraction = matching_reads / sample_count
        if fraction >= MIN_PROTOCOL_MATCH_FRACTION and len(labels) >= MIN_PROTOCOL_LABELS:
            pattern['evidence'] = dict(
                method='protocol_signature', matching_reads=matching_reads, sampled_reads=sample_count,
                matching_fraction=fraction, unique_umis=len(labels),
            )
            return pattern
    return None


def fastqc_findings(archive_path):
    """Read the Adapter Content and Overrepresented Sequences modules from a FastQC ZIP."""
    try:
        with ZipFile(archive_path) as archive:
            data = archive.read(f'{archive_path.stem}/fastqc_data.txt').decode('utf-8')
    except (BadZipFile, KeyError) as error:
        raise ValueError(f'Cannot read FastQC data from {archive_path}') from error
    findings = dict(module_status={}, adapter_content=[], known_overrepresented_sequences=[])
    adapter_peaks = {}
    adapter_names = []
    module = ''
    for line in data.splitlines():
        if line == '>>END_MODULE':
            module = ''
        elif line.startswith('>>'):
            module, _, status = line[2:].partition('\t')
            if module in ('Adapter Content', 'Overrepresented sequences'):
                findings['module_status'][module] = status
        elif module == 'Adapter Content':
            columns = line.split('\t')
            if line.startswith('#Position'):
                adapter_names = columns[1:]
            elif line and not line.startswith('#'):
                for name, value in zip(adapter_names, columns[1:]):
                    adapter_peaks[name] = max(adapter_peaks.get(name, 0), float(value))
        elif module == 'Overrepresented sequences' and line and not line.startswith('#'):
            sequence, count, percent, source = line.split('\t', 3)
            if source != 'No Hit':
                findings['known_overrepresented_sequences'].append(
                    dict(sequence=sequence, count=int(count), percent=float(percent), possible_source=source))
    motifs = dict(FASTQC_ADAPTERS)
    findings['adapter_content'] = [
        dict(name=name, sequence=motifs[name], max_percent=percent)
        for name, percent in adapter_peaks.items() if percent > 0
    ]
    findings['known_overrepresented_sequences'].sort(key=lambda entry: (-entry['count'], entry['sequence']))
    return findings


def count_protocol_motifs(path):
    """Count exact SMART-seq3 and QIAseq landmarks with room for their UMI in sampled R1."""
    counts = Counter()
    for _, sequence, _, _ in records(path):
        for name, structure in R1_PROTOCOL_LANDMARKS:
            motif = structure.motifs[0]
            offset = sequence.find(motif) if structure.offset is None else structure.offset
            start = offset + len(motif)
            stop = start + structure.umi_length
            if (offset >= 0 and sequence.startswith(motif, offset)
                    and stop + structure.extra_bases <= len(sequence)
                    and not set(sequence[start:stop]) - set('ACGT')):
                counts[name] += 1
    return dict(counts)


def run_fastqc(settings, out, fastq_paths, report):
    """Screen sampled FASTQs and return the FastQC filenames to retain after cleanup."""
    adapter_file = out / 'fastqc_adapters.tsv'
    adapter_file.write_text(''.join(f'{name}\t{sequence}\n' for name, sequence in FASTQC_ADAPTERS))
    directory = settings.get('FASTQC_PATH')
    fastqc = executable(settings, 'FASTQC_PATH', 'fastqc') if directory else shutil.which(
        'fastqc', path=settings.get('PATH'))
    if not fastqc:
        raise ValueError('FastQC executable not found. Set FASTQC_PATH or add fastqc to PATH.')
    command = [fastqc, '--threads', settings['NThreads'], '--outdir', str(out),
               '--adapters', str(adapter_file), *map(str, fastq_paths)]
    log = out / 'fastqc.log'
    try:
        run_logged(command, log, settings)
    except subprocess.CalledProcessError as error:
        raise ValueError(f'FastQC failed with exit code {error.returncode}. See {log}.') from error
    reports = []
    report['fastqc'] = {}
    for path in fastq_paths:
        prefix = f'{path.stem}_fastqc'
        html, archive = f'{prefix}.html', f'{prefix}.zip'
        if not (out / html).is_file() or not (out / archive).is_file():
            raise ValueError(f'FastQC did not produce both reports for {path.name}. See {out / "fastqc.log"}.')
        mate = path.stem.removeprefix('sample_')
        report['fastqc'][mate] = fastqc_findings(out / archive)
        reports.extend((html, archive))
    report['fastqc']['R1']['protocol_motif_counts'] = count_protocol_motifs(fastq_paths[0])
    return reports


def library_umi_pattern(kmers, read_lengths, fastq_paths, sample_count, library):
    """Return an unambiguous terminal layout with high exact UMI-library coverage."""
    if sample_count < 1000:
        return None
    components = []
    matches_by_end = {}
    for end, counts_by_length in kmers.items():
        shortest_read = min(read_lengths[int(end[1]) - 1])
        # The published 8-base code can be nested in a longer simulated code at the same end.
        for length, pool in sorted(library.items(), reverse=True):
            if length not in counts_by_length or length >= shortest_read:
                continue
            counts = counts_by_length[length]
            observed = {label: counts[label] for label in pool if counts[label]}
            if (len(observed) >= MIN_LIBRARY_LABELS
                    and sum(observed.values()) / sample_count >= MIN_LIBRARY_MATCH_FRACTION):
                components.append(dict(end=end, umi_length=length, discard_length=0))
                matches_by_end[end] = observed
                break
    if not components or len({part['end'][:2] for part in components}) != len(components):
        return None

    if len(components) == 2:
        # Both mate labels must match on the same pairs and contribute separate information.
        mate_sides = [part['end'].split('_')[1] for part in components]
        mate_lengths = [part['umi_length'] for part in components]
        left, right = (matches_by_end[part['end']] for part in components)
        label_pairs = Counter()
        for r1, r2 in zip(records(fastq_paths[0]), records(fastq_paths[1])):
            first = endseq(r1[1], mate_sides[0], mate_lengths[0])
            second = endseq(r2[1], mate_sides[1], mate_lengths[1])
            if first in left and second in right:
                label_pairs[first, second] += 1
        matched = sum(label_pairs.values())
        distinct_left = len({first for first, _ in label_pairs})
        distinct_right = len({second for _, second in label_pairs})
        if (matched / sample_count < MIN_LIBRARY_MATCH_FRACTION
                or min(distinct_left, distinct_right) < MIN_LIBRARY_LABELS
                or len(label_pairs) <= max(distinct_left, distinct_right)):
            return None
    else:
        matched = sum(matches_by_end[components[0]['end']].values())

    evidence = dict(method='umi_library_exact_match', matching_records=matched, sampled_records=sample_count)
    arguments = umi_tools_pattern(components)
    if len(components) == 1:
        return dict(**components[0], evidence=evidence, **arguments)
    return dict(layout='split', umi_length=sum(part['umi_length'] for part in components),
                components=components, evidence=evidence, **arguments)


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

    groups contains lists of sample IDs. sampled supplies the cached read ends for each ID.
    end selects the read and side. The two lengths delimit the windows. min_group_size is the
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
    parser = HelpArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            'Single-end example\n'
            '  python3 %(prog)s --fastq reads.fastq.gz --reads 100000 --out qc_single\n\n'
            'Paired-end example\n'
            '  python3 %(prog)s --r1 R1.fastq.gz --r2 R2.fastq.gz --pairs 100000 \\\n'
            '      --env umi-detect-fast.env --out qc_paired'
        ),
    )
    # The input flags select single-end or paired-end processing. --mode selects the analysis strategy.
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument(
        '--fastq', type=Path, metavar='FASTQ',
        help='One single-end FASTQ (plain or .gz). Use --reads to limit sampling.',
    )
    inputs.add_argument(
        '--r1', type=Path, metavar='FASTQ',
        help='Paired-end R1 FASTQ (plain or .gz). Supply --r2 and use --pairs to limit sampling.',
    )
    parser.add_argument(
        '--r2', type=Path, metavar='FASTQ',
        help='Paired-end R2 FASTQ (plain or .gz). Read names and order must match R1.',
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
        '--mode', choices=['fast', 'full', 'auto'], default='fast',
        help='fast (default) screens FASTQ headers and read ends without alignment, including known UMI sequences. '
             'full also analyzes alignments and can suggest arguments for umi_tools extract. '
             'auto starts with fast and runs full if no reliable UMI layout is found. '
             'For single-end input, each mode checks QuantSeq FWD and QIAseq miRNA signatures '
             'after its general analysis leaves the UMI layout unresolved. '
             'Full mode runs FastQC before STAR on the FASTQ sample and requires pysam.',
    )
    parser.add_argument(
        '--reads', type=int, metavar='N',
        help='With --fastq, analyze at most the first N reads. Defaults to SampleReads, then SamplePairs or 100000.',
    )
    parser.add_argument(
        '--pairs', type=int, metavar='N',
        help='With --r1 and --r2, analyze at most the first N synchronized pairs '
             '(up to N records per file). Defaults to SamplePairs.',
    )
    parser.add_argument(
        '--env', type=Path, metavar='FILE',
        help='Path to the Bash configuration for sampling, filters and external tools. '
             'Single-end fast and auto default to umi-detect-fast.env. Single-end full requires --env. '
             'Paired fast and full default to umi-detect.env. For an auto fallback, configure STAR and the reference.',
    )
    # Retain the parsed options for the run. Include the option name in path errors.
    args = parser.parse_args()
    single_end = args.fastq is not None
    if single_end and args.r2 is not None:
        parser.error('--r2 requires --r1 and cannot be used with --fastq')
    if not single_end and args.r2 is None:
        parser.error('--r2 is required with --r1')
    if single_end and args.pairs is not None:
        parser.error('--pairs requires --r1 and --r2. Use --reads with --fastq.')
    if not single_end and args.reads is not None:
        parser.error('--reads requires --fastq. Use --pairs with --r1 and --r2.')
    limit_option = '--reads' if single_end else '--pairs'
    limit = args.reads if single_end else args.pairs
    if limit is not None and limit < 1:
        parser.error(f'{limit_option} must be a positive integer')
    if args.env is None:
        if single_end and args.mode == 'full':
            parser.error('--env is required in full mode to configure STAR and the reference index')
        default_env = 'umi-detect-fast.env' if single_end or args.mode == 'auto' else 'umi-detect.env'
        args.env = Path(__file__).with_name(default_env)
    inputs = (('--fastq', args.fastq),) if single_end else (('--r1', args.r1), ('--r2', args.r2))
    for option, path in (*inputs, ('--env', args.env)):
        if not path.exists() or path.is_dir():
            parser.error(f'{option} must point to an existing file: {path}')
    return parser, args


def sample_fastqs(args, sample_limit, max_end, out, fastq_paths, *, single_end=False):
    """Sample reads or synchronized pairs and write sampled FASTQs and diagnostic tables.

    args supplies the input paths and mode. sample_limit caps the number of reads or pairs.
    max_end limits diagnostic windows. out receives tables
    and fastq_paths holds the sampled FASTQ paths. Return the initial report, per-file length
    counts and the read metadata cached for BAM analysis in full mode.
    """
    # Position counts and quality totals are in terminal-to-insert order for both ends.
    ends = ENDS[:2] if single_end else ENDS
    position_counts = {end: [Counter() for _ in range(max_end)] for end in ends}
    quality_totals = {end: [0] * max_end for end in ends}
    # Keep separate length counts for each input and barcode counts per mate and field.
    read_lengths = [Counter() for _ in fastq_paths]
    header_counts = defaultdict(Counter)
    legacy_colon_counts = Counter()
    # Include the configured maximum, even if it is absent from the standard k-mer sizes.
    library = load_umi_library()
    kmer_lengths = sorted({size for size in (3, 4, 6, 8, 10, 12, 16, 20, 24, 30, max_end, *library)
                           if size <= max_end})
    kmers = {end: {size: Counter() for size in kmer_lengths} for end in ends}
    # Cache each mate's end windows in full and auto so STAR can use the same sample.
    # Twice the maximum end length covers both a terminal window and its adjacent control.
    sampled = {}
    cache_alignments = args.mode != 'fast'
    cache_length = 2 * max_end
    sample_count = 0
    # zip_longest exposes a missing mate within the requested range.
    inputs = ((read,) for read in records(args.fastq)) if single_end else itertools.zip_longest(
        records(args.r1), records(args.r2),
    )
    with ExitStack() as stack:
        streams = [stack.enter_context(path.open('w')) for path in fastq_paths]
        for pair in itertools.islice(inputs, sample_limit):
            if not single_end and (None in pair or name(pair[0][0]) != name(pair[1][0])):
                raise ValueError('FASTQ files are not synchronized')
            # Use a sample ID for STAR and share it across mates in paired mode.
            read_id = f'ud{sample_count + 1}'
            views = []
            for mate_index, (read, stream) in enumerate(zip(pair, streams)):
                # The output stream belongs to this mate. Keep the input header for barcode counts.
                header, sequence, _, quality = read
                read_lengths[mate_index][len(sequence)] += 1
                stream.write(f'@{read_id}\n{sequence}\n+\n{quality}\n')
                barcodes = header_tokens(header, distinguish_legacy=True)
                if 'legacy_colon' in barcodes:
                    legacy_colon_counts[mate_index + 1] += 1
                    # Keep the existing aggregate field for diagnostics and coordinate grouping.
                    barcodes['colon_extra'] = barcodes.pop('legacy_colon')
                if cache_alignments:
                    views.append((sequence[:cache_length], sequence[-cache_length:], barcodes, len(sequence)))
                for field, barcode in barcodes.items():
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
            if cache_alignments:
                sampled[read_id] = tuple(views)
            sample_count += 1
    if not sample_count:
        raise ValueError('Empty input')

    # Initialize shared report fields before adding the optional alignment results.
    report = {
        ('reads' if single_end else 'pairs'): sample_count,
        'sampling': 'first N reads (not random)' if single_end else 'first N synchronized pairs (not random)',
        'mode': 'fast' if args.mode == 'auto' else args.mode,
        'headers': [],
        'end_profiles': {},
        'warnings': [
            'High entropy or clipping alone does not establish UMI identity.',
            'Absent evidence does not exclude previously removed or index-read UMIs.',
            'Header sample index is not normally a UMI.',
        ],
    }
    if single_end:
        report['layout'] = 'single_end'
    write_fastq_tables(out, position_counts, quality_totals, read_lengths, kmers, header_counts, report)
    for field in report['headers']:
        if field['field'] == 'colon_extra' and field['mate'] in legacy_colon_counts:
            field['legacy_n'] = legacy_colon_counts[field['mate']]
    report['terminal_umi_candidates'] = terminal_umi_candidates(report['end_profiles'], read_lengths, sample_count)
    report['umi_tools_pattern'] = None if single_end else weng_split_pattern(fastq_paths, sample_count, max_end)
    if report['umi_tools_pattern'] is None:
        report['umi_tools_pattern'] = library_umi_pattern(kmers, read_lengths, fastq_paths, sample_count, library)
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


def find_header_candidates(headers):
    """Return variable header labels, excluding the sample index."""
    return [
        {'mate': header['mate'], 'field': header['field'], 'unique': header['unique'], 'lengths': header['lengths']}
        for header in headers if header['field'] != 'sample_index_field' and header['unique'] >= 10
    ]


def summarize_umi_layout(report, header_candidates):
    """Return the inferred catalog layout and safe FASTQ preparation action."""
    if header_candidates:
        # Preserve all header evidence, including competing formats in a mixed file.
        candidates = {(entry['mate'], entry['field']) for entry in header_candidates}
        fields = []
        for entry in report['headers']:
            mate, field = entry['mate'], entry['field']
            if (mate, field) not in candidates:
                continue
            header_format = field
            if field == 'colon_extra' and entry.get('legacy_n'):
                header_format = 'legacy_colon' if entry['legacy_n'] == entry['n'] else 'mixed_colon'
            fields.append(dict(mate=mate, field=field, format=header_format,
                               scheme_id=HEADER_SCHEMES.get(header_format), lengths=entry['lengths']))
        schemes = {entry['scheme_id'] for entry in fields}
        return dict(status='header', scheme_id=next(iter(schemes)) if len(schemes) == 1 else None,
                    action='copy', header_fields=fields)

    pattern = report['umi_tools_pattern']
    if pattern:
        if 'protocol' in pattern:
            keys = ('end', 'umi_length', 'discard_length', 'umi_position', 'discard_trailing')
            return dict(status='inline', scheme_id=pattern['protocol'], action='extract', components=[
                {key: pattern[key] for key in keys if key in pattern},
            ])
        components = pattern.get('components', [pattern])
        ends = tuple(part['end'] for part in components)
        # A catalog ID requires the same lengths and spacer geometry as the catalog entry.
        expected_length = 10 if len(components) == 1 else 5
        scheme = None
        if pattern.get('evidence', {}).get('method') == 'weng_locator_signature':
            scheme = '15-weng-split'
        elif all(part['umi_length'] == expected_length and part['discard_length'] == 0 for part in components):
            scheme = TERMINAL_SCHEMES.get(ends)
        return dict(status='inline', scheme_id=scheme, action='extract', components=[
            {key: part[key] for key in ('end', 'umi_length', 'discard_length')} for part in components
        ])

    status = 'unresolved' if report['terminal_umi_candidates'] or report.get('clipping_candidates') else 'not_detected'
    return dict(status=status, scheme_id=None, action='copy')


def fast_layout_is_reliable(layout, sample_count):
    """Return whether the fast layout can be used without alignment evidence."""
    if layout['action'] == 'extract':
        return True
    if layout['status'] != 'header' or layout['scheme_id'] is None:
        return False
    # A few variable labels are enough to report a candidate, but not to skip alignment.
    return all(len(field['lengths']) == 1
               and sum(field['lengths'].values()) / sample_count >= AUTO_HEADER_MIN_FRACTION
               for field in layout['header_fields'])


def write_reports(out, report):
    """Finalize report and write its JSON and text versions under out.

    report contains the FASTQ diagnostics and any BAM diagnostics from the run. Return None.
    """
    report['header_candidates'] = find_header_candidates(report['headers'])
    if 'reads' in report and report['header_candidates']:
        report['warnings'].append(
            'Candidate header UMIs are already in the read name or annotations. '
            'Review these fields before extracting bases from sequences.'
        )
    report['constant_motifs'] = constant_motifs(report['end_profiles'])
    candidate_fields = ('header_candidates', 'clipping_candidates', 'constant_motifs', 'terminal_umi_candidates')
    has_evidence = report['umi_tools_pattern'] or any(report.get(field) for field in candidate_fields)
    report['conclusion'] = 'REVIEW_REQUIRED' if has_evidence else 'INCONCLUSIVE'
    layout = summarize_umi_layout(report, report['header_candidates'])
    report['umi_layout'] = layout
    # Preserve calculation precision in memory and normalize only the stored JSON.
    (out / 'report.json').write_text(json.dumps(round_json_floats(report), indent=2) + '\n')

    # Present the run summary, candidate evidence and extraction arguments in reading order.
    count_field = 'reads' if 'reads' in report else 'pairs'
    lines = [
        f'{count_field.capitalize()}: {report[count_field]}',
    ]
    if 'requested_mode' in report:
        lines.append(f"Requested mode: {report['requested_mode']}")
    lines.extend([
        f"Mode: {report['mode']}",
        f"Conclusion: {report['conclusion']}",
        f"UMI layout: {layout['status']}",
        f"UMI scheme: {layout['scheme_id'] or 'undetermined'}",
        f"FASTQ action: {layout['action']}",
    ])
    for entry in layout.get('header_fields', []):
        lengths = ', '.join(map(str, sorted(entry['lengths'], key=int)))
        lines.append(f"Header UMI: R{entry['mate']} {entry['format']}, length(s) {lengths}")
    lines.append('Header fields:')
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
    if 'fastqc' in report:
        lines.append('FastQC technical-sequence diagnostics:')
        for mate, findings in report['fastqc'].items():
            lines.append(f'  {mate}: {findings["module_status"]}')
            for adapter in findings['adapter_content']:
                lines.append(f'    {adapter["name"]} ({adapter["sequence"]}): up to {adapter["max_percent"]:.6g}%')
            for entry in findings['known_overrepresented_sequences']:
                lines.append(f'    {entry["sequence"]}: {entry["percent"]:.6g}% ({entry["possible_source"]})')
            for name, count in findings.get('protocol_motif_counts', {}).items():
                lines.append(f'    {name} landmark in sampled FASTQ: {count} reads')
    pattern = report['umi_tools_pattern']
    if pattern and layout['action'] == 'extract':
        if pattern.get('protocol') == 'qiaseq-mirna':
            minimum, maximum = pattern['insert_lengths']
            layout_description = (f"R1 insert of {minimum}–{maximum} bases, anchor {pattern['motif']}, "
                                  f"{pattern['umi_length']} UMI bases, and optional trailing sequence")
        else:
            # Report the location and trim length separately for each component of a split UMI.
            layout_description = ' + '.join(
                f"{component['end']}, {component['umi_length']} terminal UMI bases, "
                f"{component['discard_length']} adjacent bases to discard"
                for component in pattern.get('components', [pattern])
            )
            if pattern.get('protocol') == 'quantseq-fwd':
                layout_description += f" ({pattern['motif']})"
        lines.append(f"Inferred layout: {layout_description}.")
        if 'protocol' in pattern:
            evidence = pattern['evidence']
            lines.append(f"Protocol signature: {evidence['matching_reads']}/{evidence['sampled_reads']} reads "
                         f"({evidence['matching_fraction']:.2%}), {evidence['unique_umis']} distinct UMIs.")
        elif pattern.get('layout') == 'split':
            lines.append(f"Split UMI evidence: {pattern['evidence']}")
        elif pattern.get('evidence', {}).get('method') == 'umi_library_exact_match':
            lines.append(f"UMI library evidence: {pattern['evidence']}")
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


def collect_alignments(path, sampled, min_mapq, pysam, *, single_end=False):
    """Read the BAM at path with pysam and return clip counts, coordinate groups and read count.

    sampled identifies the diagnostic reads and stores their original lengths. min_mapq is
    the minimum alignment quality. Only eligible primary alignments contribute to the results.
    """
    # Clips are counted per read end in the original orientation.
    ends = ENDS[:2] if single_end else ENDS
    clips = {end: Counter() for end in ends}
    groups = defaultdict(list)
    expected_paired = not single_end
    # Mate records can be far apart in unsorted output. Store the first mate until the second arrives.
    pending_mates = {}
    seen_mates = set()
    with pysam.AlignmentFile(str(path), 'rb') as bam:
        for alignment in bam.fetch(until_eof=True):
            if (alignment.query_name not in sampled or alignment.is_unmapped or alignment.is_secondary
                    or alignment.is_supplementary or alignment.mapping_quality < min_mapq
                    or not alignment.cigartuples or alignment.is_paired != expected_paired):
                continue
            if alignment.has_tag('NH') and alignment.get_tag('NH') != 1:
                continue
            # CIGAR code 5 is hard clipping, which omits bases from the BAM sequence.
            cigar = alignment.cigartuples
            if any(operation == 5 for operation, _ in cigar):
                continue
            # Use the sampled mate length to reject alignments with a different read sequence length.
            read_id = alignment.query_name
            mate_index = int(expected_paired and alignment.is_read2)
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

            # Group by aligned boundaries, strand and blocks. Paired runs also require the mate.
            coordinates = (
                alignment.reference_id, alignment.reference_start, alignment.reference_end,
                alignment.is_reverse, tuple(alignment.get_blocks()),
            )
            if single_end:
                groups[coordinates].append(read_id)
                continue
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


def analyze_bam(path, sampled, max_end, min_mapq, min_group_size, out, report, pysam, read_lengths,
                *, single_end=False):
    """Analyze the STAR BAM at path, write alignment TSVs under out and update report in place.

    sampled and read_lengths describe the FASTQ sample. max_end limits clipping hypotheses.
    min_mapq and min_group_size specify the alignment and group filters. pysam reads the BAM.
    Return None.
    """
    # Keep the most frequent qualifying nonzero clipping length per end as a hypothesis.
    clips, groups, matched_reads = collect_alignments(path, sampled, min_mapq, pysam, single_end=single_end)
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
    report['eligible_reads' if single_end else 'eligible_pairs'] = sum(map(len, groups.values()))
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

    for mate_index in range(len(read_lengths)):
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
    single_end = args.fastq is not None
    settings = config(args.env)
    run_fastqc_setting = settings.get('RunFastQC', 'no')
    if run_fastqc_setting not in ('yes', 'no'):
        raise ValueError('RunFastQC must be yes or no')
    if single_end:
        sample_setting = 'SampleReads'
        sample_limit = args.reads if args.reads is not None else int(
            settings.get('SampleReads', settings.get('SamplePairs', '100000')),
        )
    else:
        sample_setting = 'SamplePairs'
        sample_limit = args.pairs if args.pairs is not None else int(settings['SamplePairs'])
    max_end = int(settings['MaxEnd'])
    if sample_limit < 1 or not 1 <= max_end <= 100:
        raise ValueError(f'Invalid {sample_setting} or MaxEnd')

    # Create a fresh run directory and give work files predictable names.
    out = args.out.resolve()
    try:
        out.mkdir(parents=True, exist_ok=False)
    except FileExistsError:
        parser.error(f'--out must point to a new directory: {out}')
    fastq_paths = (out / 'sample_R1.fastq',) if single_end else (out / 'sample_R1.fastq', out / 'sample_R2.fastq')
    report, read_lengths, sampled = sample_fastqs(
        args, sample_limit, max_end, out, fastq_paths, single_end=single_end,
    )
    if args.mode == 'auto':
        fast_layout = summarize_umi_layout(report, find_header_candidates(report['headers']))
        report['requested_mode'] = 'auto'
        report['fast_umi_layout'] = fast_layout
        count_field = 'reads' if single_end else 'pairs'
        if not fast_layout_is_reliable(fast_layout, report[count_field]):
            if not settings.get('STAR_PATH') or not (settings.get('ref_STAR_index') or settings.get('ref_base_final')):
                raise ValueError('Auto mode needs full analysis. Set STAR_PATH and ref_STAR_index or ref_base_final in --env.')
            report['mode'] = 'full'
            print('Auto mode: fast did not find a reliable UMI layout. Running full analysis.', file=sys.stderr)

    # Track the FastQC reports to retain after a successful analysis.
    fastqc_reports = (run_fastqc(settings, out, fastq_paths, report)
                      if report['mode'] == 'full' or run_fastqc_setting == 'yes' else [])
    if report['mode'] == 'full':
        # Import pysam only for alignment analysis. STAR's local alignment retains soft clipping.
        import pysam

        star = executable(settings, 'STAR_PATH', 'STAR')
        index = ensure_star_index(settings, star, out / 'star_index.log')
        star_command = [
            star,
            '--runThreadN', settings['NThreads'],
            '--genomeDir', str(index),
            '--readFilesIn', *map(str, fastq_paths),
            '--alignEndsType', 'Local', '--outSAMtype', 'BAM', 'Unsorted',
            '--outFileNamePrefix', str(out / 'star_'),
        ]
        run_logged(star_command, out / 'star.log', settings)
        analyze_bam(
            out / 'star_Aligned.out.bam', sampled, max_end, int(settings['MinMAPQ']),
            int(settings['MinGroupSize']), out, report, pysam, read_lengths, single_end=single_end,
        )
    if single_end and report['umi_tools_pattern'] is None and not find_header_candidates(report['headers']):
        report['umi_tools_pattern'] = protocol_umi_pattern(fastq_paths[0], report['reads'])
    write_reports(out, report)
    if args.clean == 'yes':
        clean_intermediate_files(out, fastqc_reports)
    print(out / 'report.txt')


def run_cli():
    """Run the detector CLI and print a diagnostic if processing fails."""
    try:
        main()
    except (ValueError, OSError, KeyError, ImportError, subprocess.CalledProcessError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    run_cli()
