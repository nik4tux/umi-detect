#!/usr/bin/env python3
"""Generate the two paired FASTQ series from one random sample of the deduplicated BAM."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DEFAULT_BAM = HERE.parents[1] / 'test_data' / 'CT021793.presplit.dedup.bam'
sys.path.insert(0, str(HERE.parent))

from simulate_fastq import SCHEMES, read_originals, write_pairs
from umi_library import load_umi_library


def generate_case(scheme, out, originals, seed, library):
    """Write the random and library FASTQs for one scheme and return their read lengths."""
    case = scheme.id.split('-', 1)[0]
    large_length = write_pairs(out / 'random_1M' / case, scheme, originals, 400_000, seed)
    small_length = write_pairs(out / 'library_100k' / case, scheme, originals[:10_000], 40_000, seed, library)
    return scheme.id, large_length, small_length


def main():
    """Generate all 16 supported schemes and report the common mate length in each case."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam', type=Path, default=DEFAULT_BAM, help='Deduplicated paired BAM (default: %(default)s)')
    parser.add_argument('--out', type=Path, default=HERE / '3_fq_umi_library')
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    library = load_umi_library()
    print(f'Sampling 100,000 original pairs from {args.bam} with seed {args.seed}', flush=True)
    originals = read_originals(args.bam, 100_000, args.seed)
    print('Writing 16 schemes in each series', flush=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = [pool.submit(generate_case, scheme, args.out, originals, args.seed, library)
                   for scheme in SCHEMES[:16]]
        for result in results:
            scheme, large_length, small_length = result.result()
            print(f'{scheme}\t{large_length}\t{small_length}', flush=True)


if __name__ == '__main__':
    main()
