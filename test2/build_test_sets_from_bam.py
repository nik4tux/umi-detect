#!/usr/bin/env python3
"""Build the paired and single-end test sets from one deduplicated paired BAM."""

import argparse
from decimal import Decimal
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import pysam

from simulate_fastq import SCHEMES, SINGLE_SCHEMES, duplicate_count, read_originals, write_pairs, write_single
from test_catalog import fixture_lock
from umi_library import load_umi_library


ROOT = Path(__file__).resolve().parent
SEED = 42
OUTPUT_NAMES = ('data_paired', 'data_single')


def publish_sets(staging):
    """Replace the two output directories together and roll back a failed publication."""
    backups = {}
    published = []
    try:
        for name in OUTPUT_NAMES:
            destination = ROOT / name
            if destination.is_symlink() or (destination.exists() and not destination.is_dir()):
                raise ValueError(f'Expected a directory for generated fixtures: {destination}')
            if destination.exists():
                backups[destination] = destination.rename(staging / f'previous_{name}')
            (staging / name).rename(destination)
            published.append(destination)
    except BaseException:
        for destination in reversed(published):
            destination.rename(staging / destination.name)
        for destination, backup in backups.items():
            backup.rename(destination)
        raise


def main():
    """Sample source pairs once and build all layouts before replacing previous outputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam', required=True, type=Path, help='Deduplicated BAM with paired reads')
    parser.add_argument('--reads', required=True, type=int,
                        help='Number of records in each FASTQ file. In paired cases, this is the number of pairs.')
    parser.add_argument('--duplicate-percent', required=True, type=Decimal,
                        help='Final percentage of duplicate records, from 0 inclusive to 100 exclusive')
    args = parser.parse_args()
    if args.reads < 1:
        parser.error('--reads must be a positive integer')
    if not args.duplicate_percent.is_finite() or not 0 <= args.duplicate_percent < 100:
        parser.error('--duplicate-percent must be in the range [0, 100)')
    bam = args.bam.resolve()
    if not bam.is_file():
        parser.error(f'BAM does not exist: {bam}')
    if any((ROOT / name).resolve() in bam.parents for name in OUTPUT_NAMES):
        parser.error('The source BAM must be outside the output directories')
    copies = duplicate_count(args.reads, args.duplicate_percent)
    original_count = args.reads - copies
    if original_count < 1:
        parser.error('The requested duplicate percentage leaves no originals')

    try:
        library = load_umi_library()
        # Keep the same source pool for all cases, including internal placements.
        r1_min = max(max(scheme.r1.position + 1 for scheme in SCHEMES),
                     max(scheme.min_insert_length for scheme in SINGLE_SCHEMES))
        r2_min = max(scheme.r2.position + 1 for scheme in SCHEMES)
        originals = read_originals(bam, original_count, SEED, (r1_min, r2_min))
        # Stage on the output filesystem so neither previous set is lost on generation failure.
        with TemporaryDirectory(prefix='.build_test_sets.', dir=ROOT) as temporary:
            staging = Path(temporary)
            paired_dir = staging / 'data_paired'
            single_dir = staging / 'data_single'
            paired_dir.mkdir()
            single_dir.mkdir()
            for scheme in SCHEMES:
                write_pairs(paired_dir / scheme.id, scheme, originals, copies, SEED, library)
                print(f'paired  {scheme.id}: {args.reads:,} pairs', flush=True)
            for scheme in SINGLE_SCHEMES:
                write_single(single_dir / scheme.id, scheme, originals, copies, SEED,
                             library if scheme.use_library else None)
                print(f'single  {scheme.id}: {args.reads:,} reads', flush=True)
            with fixture_lock(ROOT):
                publish_sets(staging)
    except (OSError, ValueError, pysam.SamtoolsError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
