"""Verify the QNAME UMI on 100,000 single-end reads from Liu's Kivioja BAM."""

from collections import Counter
import json
from pathlib import Path
import re
import sys

from umi_test_helpers import fastq_records, require, test_paths

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from detect_umi import header_tokens


if __name__ == '__main__':
    data, results = test_paths()
    fixture = data / 'fq5' / 'liu_kv_100000.fastq.gz'
    # Obtain the expected label independently from the last field of the published QNAME format.
    labels = Counter()
    for name, _, _ in fastq_records(fixture):
        match = re.search(r'#0:([ACGTN]{10})$', name)
        require(match is not None, f'Unexpected Liu fixture QNAME: {name}')
        umi = match.group(1)
        require(header_tokens(name) == {'colon_extra': umi}, f'Incorrect UMI in {name}')
        labels[umi] += 1
    reads = sum(labels.values())
    require(
        reads == 100_000,
        f'{fixture}: expected 100,000 unfiltered single-end reads from kv_1000g.bam, found {reads:,}',
    )

    # Capture the fixture's known layout and observed counts in the reference report format.
    report = dict(reads=reads, layout='single-end', field='colon_extra', umi_length=10, unique=len(labels))
    out = results / 'test15'
    out.mkdir(parents=True)
    (out / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    (out / 'report.txt').write_text(
        f'Single-end reads: {reads}\nQNAME field: colon_extra\n'
        f'UMI length: 10\nDistinct UMIs: {len(labels)}\n'
    )
