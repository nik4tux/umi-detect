#!/usr/bin/env python3
"""Simulate single-end or paired-end FASTQs with optional UMIs from a deduplicated paired BAM."""

import argparse
from contextlib import closing, contextmanager, ExitStack, suppress
from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_UP
import gzip
from itertools import groupby
from pathlib import Path
from random import Random
import sys
from tempfile import TemporaryDirectory

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sequence_catalog import QIASEQ_MIRNA, QIASEQ_MIRNA_INSERT_LENGTHS, QUANTSEQ_FWD, SMART_SEQ3, WENG_RNA_SEQ
from umi_library import load_umi_library


@dataclass(frozen=True)
class ReadLayout:
    """Describe the location and contents of one technical segment in a read."""

    umi_length: int = 0
    position: int = 0
    spacers: tuple = ('',)
    leader: str = ''

    @property
    def extra_bases(self):
        """Return the number of bases added by this layout's technical segment."""
        return len(self.leader) + self.umi_length + len(self.spacers[0])


@dataclass(frozen=True)
class Scheme:
    """Bind a catalog ID and description to the two read layouts and optional header UMI."""

    id: str
    description: str
    r1: ReadLayout = ReadLayout()
    r2: ReadLayout = ReadLayout()
    header: str = ''


@dataclass(frozen=True)
class SingleScheme:
    """Describe an R1 layout, optional index read and the expected detector decision."""

    id: str
    read: ReadLayout = ReadLayout()
    tail: ReadLayout = ReadLayout()
    header: str = ''
    index_length: int = 0
    expected: str = 'unsupported'
    protocol: str = ''
    insert_lengths: tuple = ()
    trailing_sequence: str = ''
    use_library: bool = False

    @property
    def min_insert_length(self):
        """Return the minimum source R1 length needed to render the layout."""
        minimum = self.insert_lengths[0] if self.insert_lengths else 1
        return max(self.read.position + 1, self.tail.position + 1, minimum)


# Reuse the common single and split components. Position -1 denotes the 3′ end.
START = ReadLayout(10)
END = ReadLayout(10, -1)
HALF_START = ReadLayout(5)
HALF_END = ReadLayout(5, -1)
WENG = ReadLayout(WENG_RNA_SEQ.umi_length,
                  spacers=tuple(locator + base for locator in WENG_RNA_SEQ.motifs for base in 'ACGT'))
SCHEMES = (
    Scheme('00-no-umi', 'No UMI. Coordinate-based MarkDuplicates after alignment.'),
    Scheme('01-qname-suffix', '10 nt at the end of the QNAME, after an underscore.', header='suffix'),
    Scheme('02-qname-colon', '10 nt in the final Illumina-style QNAME field.', header='colon'),
    Scheme('03-qname-legacy', '10 nt in a legacy Illumina-style #0:UMI suffix.', header='legacy'),
    Scheme('04-header-rx', '10 nt in the RX:Z: FASTQ header annotation.', header='RX'),
    Scheme('05-header-ur', '10 nt in the UR:Z: FASTQ header annotation.', header='UR'),
    Scheme('06-header-ub', '10 nt in the UB:Z: FASTQ header annotation.', header='UB'),
    Scheme('07-r1-5p', '10 nt at the start of R1.', r1=START),
    Scheme('08-r1-3p', '10 nt at the end of R1.', r1=END),
    Scheme('09-r2-5p', '10 nt at the start of R2.', r2=START),
    Scheme('10-r2-3p', '10 nt at the end of R2.', r2=END),
    Scheme('11-split-5p-5p', '5 nt at the start of each mate.', HALF_START, HALF_START),
    Scheme('12-split-5p-3p', '5 nt at the start of R1 and at the end of R2.', HALF_START, HALF_END),
    Scheme('13-split-3p-5p', '5 nt at the end of R1 and at the start of R2.', HALF_END, HALF_START),
    Scheme('14-split-3p-3p', '5 nt at the end of each mate.', HALF_END, HALF_END),
    Scheme('15-weng-split', '5 nt, a 3 nt locator and 1 extra base at the start of each mate.', WENG, WENG),
    Scheme('16-10x-like', '16 nt cell barcode and 12 nt UMI at the start of R1.',
           r1=ReadLayout(12, leader='ACGTACGTACGTACGT')),
    Scheme('17-r1-internal', '8 nt after position 20 of the R1 insert.', r1=ReadLayout(8, 20)),
)

SINGLE_SCHEMES = (
    SingleScheme('SE-00-no-umi', expected='not_detected'),
    *(SingleScheme(f'SE-{scheme.id}', header=scheme.header, expected='header', use_library=True)
      for scheme in SCHEMES[1:7]),
    SingleScheme('SE-07-5p', ReadLayout(8), expected='inline', use_library=True),
    SingleScheme('SE-08-3p', ReadLayout(8, -1), expected='inline', use_library=True),
    SingleScheme('SE-09-5p-spacer', ReadLayout(8, spacers=('CCGG',)), expected='unresolved'),
    SingleScheme('SE-10-3p-spacer', ReadLayout(8, -1, ('CCGG',)), expected='unresolved'),
    SingleScheme('SE-11-5p-anchor', ReadLayout(8, leader=SMART_SEQ3.motifs[0], spacers=('GGG',))),
    SingleScheme('SE-12-3p-anchor-readthrough', ReadLayout(12, -1, QIASEQ_MIRNA.motifs)),
    SingleScheme('SE-13-cell-barcode-umi', ReadLayout(12, leader='ACGTACGTACGTACGT')),
    SingleScheme('SE-14-internal', ReadLayout(8, 20)),
    SingleScheme('SE-15-dual-terminal', START, END),
    SingleScheme('SE-16-index-read', index_length=8, expected='not_detected', use_library=True),
    SingleScheme('SE-17-quantseq-fwd', ReadLayout(QUANTSEQ_FWD.umi_length, spacers=QUANTSEQ_FWD.motifs),
                 expected='inline', protocol='quantseq-fwd'),
    SingleScheme('SE-18-qiaseq-mirna', ReadLayout(QIASEQ_MIRNA.umi_length, -1, QIASEQ_MIRNA.motifs),
                 expected='inline', protocol='qiaseq-mirna', insert_lengths=QIASEQ_MIRNA_INSERT_LENGTHS,
                 trailing_sequence='AGATCGGAAGAG'),
)


def parse_args():
    """Return the CLI options, the scheme for the selected mode and the number of duplicates."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam', type=Path, help='Paired-end BAM with duplicates removed.')
    parser.add_argument('--mode', choices=('paired', 'single'), default='paired',
                        help='paired (default) writes both mates. single uses R1 from the source pairs.')
    parser.add_argument('--scheme', help='Catalog number or full ID for the selected mode. See --list-schemes.')
    parser.add_argument('--duplicate-percent', type=Decimal, help='Final percentage of duplicate pairs or reads (0 to <100).')
    parser.add_argument('--reads', type=int, help='Number of records in each output FASTQ.')
    parser.add_argument('--out', type=Path, help='New output directory for the generated FASTQs.')
    parser.add_argument('--seed', type=int, default=42,
                        help='Random seed for source pairs, UMIs and duplicate sampling (default 42).')
    parser.add_argument('--use-lib', type=str.upper, choices=('YES', 'NO'),
                        help='YES uses umi_library.txt when the length is available. NO uses random UMIs. '
                             'Default: YES in paired mode and the catalog setting in single mode.')
    parser.add_argument('--list-schemes', action='store_true', help='Print the scheme catalog for the selected mode and exit.')
    args = parser.parse_args()
    catalog = SINGLE_SCHEMES if args.mode == 'single' else SCHEMES
    if args.list_schemes:
        for scheme in catalog:
            print(scheme.id if args.mode == 'single' else f'{scheme.id}\t{scheme.description}')
        parser.exit()
    for option in ('bam', 'scheme', 'duplicate_percent', 'reads', 'out'):
        if getattr(args, option) is None:
            parser.error(f'--{option.replace("_", "-")} is required')
    scheme = next((item for item in catalog
                   if args.scheme == item.id or args.scheme.zfill(2) == item.id.removeprefix('SE-').split('-', 1)[0]),
                  None)
    if scheme is None:
        parser.error(f'unknown scheme {args.scheme!r}; see --list-schemes')
    if args.reads < 1:
        parser.error('--reads must be a positive integer')
    if not args.duplicate_percent.is_finite() or not 0 <= args.duplicate_percent < 100:
        parser.error('--duplicate-percent must be at least 0 and less than 100')
    # Each family contributes one original and zero or more copies.
    copies = duplicate_count(args.reads, args.duplicate_percent)
    if copies >= args.reads:
        parser.error('duplicate percentage rounds to all records; leave at least one original')
    return args, scheme, copies


def duplicate_count(total, percentage):
    """Return the number of copies needed for the requested final duplication percentage."""
    return int((total * percentage / 100).to_integral_value(rounding=ROUND_HALF_UP))


def family_order(count, copies, random):
    """Return a shuffled family index for every original and duplicate to be written."""
    order = list(range(count))
    order.extend(random.choices(range(count), k=copies))
    random.shuffle(order)
    return order


def source_pairs(path, min_lengths):
    """Yield both BAM records for each eligible pair in the name-sorted BAM at path."""
    with pysam.AlignmentFile(str(path), 'rb', threads=4) as bam:
        for qname, group in groupby(bam.fetch(until_eof=True), key=lambda read: read.query_name):
            if qname is None:
                continue
            primary = [read for read in group if not (read.is_secondary or read.is_supplementary)]
            if len(primary) != 2 or any(
                not read.is_paired or read.is_unmapped or read.is_duplicate or not read.query_sequence
                for read in primary
            ):
                continue
            mates = sorted(primary, key=lambda read: read.is_read2)
            if not (mates[0].is_read1 and not mates[0].is_read2
                    and mates[1].is_read2 and not mates[1].is_read1):
                continue
            if any(mate.query_length < minimum for mate, minimum in zip(mates, min_lengths)):
                continue
            yield mates


def fastq_read(record):
    """Return the BAM record's sequence and qualities in their original FASTQ orientation."""
    sequence = record.get_forward_sequence().upper()
    quality = record.get_forward_qualities()
    return sequence, pysam.array_to_qualitystring(quality) if quality is not None else '!' * len(sequence)


def read_originals(bam, count, seed, min_lengths=(1, 1)):
    """Sample complete pairs whose mates meet the minimum lengths for the chosen layouts."""
    random = Random(seed)
    originals = []
    with TemporaryDirectory(prefix='umi-detect-name-sort.') as temporary:
        sorted_bam = Path(temporary) / 'name_sorted.bam'
        pysam.sort('-n', '-@', '4', '-l', '1', '-T', str(sorted_bam.with_suffix('.tmp')),
                   '-o', str(sorted_bam), str(bam.resolve()))
        with closing(source_pairs(sorted_bam, min_lengths)) as pairs:
            # Reservoir sampling gives every eligible pair the same chance of inclusion.
            for index, mates in enumerate(pairs):
                slot = index if index < count else random.randrange(index + 1)
                if slot < len(originals):
                    originals[slot] = tuple(map(fastq_read, mates))
                elif slot < count:
                    originals.append(tuple(map(fastq_read, mates)))
    if len(originals) != count:
        raise ValueError(f'BAM has only {len(originals):,} eligible pairs; {count:,} original pairs are needed')
    random.shuffle(originals)
    return originals


def choose_umi(length, random, library):
    """Draw a UMI of the requested length from the library or from independent random bases."""
    if not length:
        return ''
    labels = library.get(length) if library else None
    return random.choice(labels) if labels else ''.join(random.choices('ACGT', k=length))


def render_read(read, layout, random, library):
    """Insert the technical segment while preserving the original sequence and qualities."""
    sequence, quality = read
    if layout.position >= len(sequence):
        raise ValueError(f'Read of length {len(sequence)} is too short for insertion at {layout.position}.')
    umi = choose_umi(layout.umi_length, random, library)
    spacer = random.choice(layout.spacers)
    if layout.position == -1:
        return sequence + spacer + umi, quality + 'I' * layout.extra_bases
    position = layout.position
    technical = layout.leader + umi + spacer
    return (sequence[:position] + technical + sequence[position:],
            quality[:position] + 'I' * layout.extra_bases + quality[position:])


def read_name(family, pair_number, style, umi):
    """Return the shared FASTQ header for both mates with the specified UMI encoding."""
    qname = f'SIM:1:FC:1:1101:{family}:{pair_number}'
    if style == 'legacy':
        return f'SIM_1_FC:1:1101:{family}:{pair_number}#0:{umi}'
    separator = {'suffix': '_', 'colon': ':'}.get(style)
    if separator:
        return qname + separator + umi
    return f'{qname} {style}:Z:{umi}' if style else qname


@contextmanager
def fastq_outputs(out, *names):
    """Open deterministic gzip streams in a new directory and clean up failed output."""
    out.mkdir(parents=True, exist_ok=False)
    paths = [out / f'{name}.fastq.gz' for name in names]
    try:
        with ExitStack() as stack:
            # A fixed gzip timestamp preserves reproducibility for the same input and seed.
            yield [stack.enter_context(gzip.GzipFile(path, 'wb', compresslevel=1, mtime=0)) for path in paths]
    except BaseException:
        for path in paths:
            with suppress(OSError):
                path.unlink(missing_ok=True)
        with suppress(OSError):
            out.rmdir()
        raise


def write_fastq_record(stream, header, sequence, quality):
    """Write one FASTQ record to the binary stream using the supplied name, bases and qualities."""
    stream.write(f'@{header}\n{sequence}\n+\n{quality}\n'.encode('ascii'))


def write_pairs(out, scheme, originals, copies, seed, library=None):
    """Write both gzipped FASTQs to a new directory and return the maximum emitted read length."""
    random = Random(seed)
    layouts = (scheme.r1, scheme.r2)
    length = max(len(seq) + layout.extra_bases
                 for pair in originals for (seq, _), layout in zip(pair, layouts))
    # Record original families once and sample the requested number of extra copies.
    order = family_order(len(originals), copies, random)
    families = [
        (choose_umi(10, random, library) if scheme.header else '',
         tuple(render_read(read, layout, random, library) for read, layout in zip(pair, layouts)))
        for pair in originals
    ]
    with fastq_outputs(out, 'R1', 'R2') as streams:
        for pair_number, family in enumerate(order, start=1):
            umi, pair = families[family]
            header = read_name(family + 1, pair_number, scheme.header, umi)
            for stream, (sequence, quality) in zip(streams, pair):
                write_fastq_record(stream, header, sequence, quality)
    return length


def write_single(out, scheme, originals, copies, seed, library=None):
    """Generate R1 and any separate I1 from source pairs and return the maximum R1 length."""
    random = Random(seed)
    order = family_order(len(originals), copies, random)
    families = []
    for family, (original, _) in enumerate(originals):
        if scheme.insert_lengths:
            # Vary the QIAseq anchor offset while retaining source bases and qualities.
            sequence, quality = original
            minimum, maximum = scheme.insert_lengths
            insert_length = random.randint(minimum, min(maximum, len(sequence)))
            original = sequence[:insert_length], quality[:insert_length]
        read = render_read(original, scheme.read, random, library)
        if scheme.tail.extra_bases:
            read = render_read(read, scheme.tail, random, library)
        if scheme.trailing_sequence and family % 2:
            # Include technical read-through in alternating families.
            sequence, quality = read
            read = sequence + scheme.trailing_sequence, quality + 'I' * len(scheme.trailing_sequence)
        header_umi = choose_umi(10, random, library) if scheme.header else ''
        index_umi = choose_umi(scheme.index_length, random, library)
        families.append((read, header_umi, index_umi))

    names = ('R1', 'I1') if scheme.index_length else ('R1',)
    with fastq_outputs(out, *names) as streams:
        reads = streams[0]
        for number, family in enumerate(order, 1):
            (sequence, quality), header_umi, index_umi = families[family]
            header = read_name(family + 1, number, scheme.header, header_umi)
            write_fastq_record(reads, header, sequence, quality)
            if scheme.index_length:
                write_fastq_record(streams[1], header, index_umi, 'I' * len(index_umi))
    return max(len(read[0]) for read, _, _ in families)


def main():
    """Generate FASTQs for the requested mode and print the achieved duplication rate."""
    args, scheme, copies = parse_args()
    single = args.mode == 'single'
    try:
        if args.out.exists() or args.out.is_symlink():
            raise FileExistsError(f'output directory already exists: {args.out}')
        use_library = args.use_lib == 'YES' if args.use_lib else not single or scheme.use_library
        library = load_umi_library() if use_library else None
        if single:
            min_lengths = (scheme.min_insert_length, 1)
            writer = write_single
        else:
            min_lengths = tuple(max(1, layout.position + 1) for layout in (scheme.r1, scheme.r2))
            writer = write_pairs
        originals = read_originals(args.bam, args.reads - copies, args.seed, min_lengths)
        length = writer(args.out, scheme, originals, copies, args.seed, library)
    except (OSError, ValueError, pysam.SamtoolsError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1
    unit = 'reads' if single else 'pairs'
    print(f'{scheme.id}: {args.reads:,} {unit} ({args.reads:,} reads in each FASTQ), '
          f'{len(originals):,} originals, {copies:,} duplicate {unit} '
          f'({100 * copies / args.reads:.6g}%), maximum read length {length} nt.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
