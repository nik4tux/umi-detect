"""Exercise supported FASTQ header conventions and the sample-index exclusion."""

from contextlib import ExitStack
import gzip
from itertools import islice, product

from umi_test_helpers import load_report, require, run_detector, test_paths


HEADER_PAIRS = 40


def generate_header_pair(out, field, separator=''):
    """Write a FASTQ pair with the selected UMI field and return the input paths."""
    out.mkdir(parents=True)
    inputs = [out / f'input_R{mate}.fastq.gz' for mate in (1, 2)]
    with ExitStack() as stack:
        streams = [stack.enter_context(gzip.open(path, 'wt', encoding='ascii')) for path in inputs]
        labels = islice(product('ACGT', repeat=5), HEADER_PAIRS)
        for number, bases in enumerate(labels, start=1):
            # Put a variable sample index in every case. For dual labels, keep both halves.
            label = ''.join(bases)
            umi = label + separator + label[::-1] if separator else label
            read_id = f'fixture:1:FC:1:1101:100:{number}'
            if field == 'colon_extra':
                read_id += f':{umi}'
            elif field == 'underscore_suffix':
                read_id += f'_{umi}'
            annotation = f' {field}:Z:{umi}' if field in ('RX', 'UR', 'UB') else ''
            for mate, stream in enumerate(streams, start=1):
                sequence = 'GACT' * 12
                stream.write(f'@{read_id} {mate}:N:0:{label}{annotation}\n'
                             f'{sequence}\n+\n{"I" * len(sequence)}\n')
    return inputs


if __name__ == '__main__':
    _, results = test_paths()
    layouts = (
        ('colon_extra', ''), ('underscore_suffix', ''),
        ('RX', ''), ('UR', ''), ('UB', ''), ('sample_index_field', ''),
        ('colon_extra', '+'), ('colon_extra', '-'),
    )
    for field, separator in layouts:
        # Give the plain, plus-delimited and minus-delimited layouts separate outputs.
        name_suffix = {'': '', '+': '_plus', '-': '_minus'}[separator]
        fixture = results / 'test13' / f'{field}{name_suffix}'
        inputs = generate_header_pair(fixture, field, separator)
        analysis = fixture / 'analysis'
        run = run_detector(*inputs, analysis, HEADER_PAIRS)
        require(run.returncode == 0, f'{fixture.name}: fast mode failed: {run.stderr}')
        report = load_report(fixture, 'analysis')
        require(report['pairs'] == HEADER_PAIRS, f'{fixture.name}: wrong pair count')
        observed = {(candidate['mate'], candidate['field'], candidate['unique'])
                    for candidate in report['header_candidates']}
        expected = (set() if field == 'sample_index_field'
                    else {(mate, field, HEADER_PAIRS) for mate in (1, 2)})
        require(observed == expected, f'{fixture.name}: unexpected header candidates: {observed}')
        expected_length = '11' if separator else '5'
        require(all(candidate['lengths'] == {expected_length: HEADER_PAIRS}
                    for candidate in report['header_candidates']),
                f'{fixture.name}: header barcode lengths do not match the fixture')
        indexed_mates = {header['mate'] for header in report['headers']
                         if header['field'] == 'sample_index_field' and header['unique'] == HEADER_PAIRS}
        require(indexed_mates == {1, 2}, f'{fixture.name}: missing variable sample index')
        require(report['umi_tools_pattern'] is None, f'{fixture.name}: unexpected trimming pattern')
