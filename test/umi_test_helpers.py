"""Shared helpers for the fixture verification tests."""

import gzip
from itertools import islice, zip_longest
import json
import os
from pathlib import Path
import subprocess
import sys


def test_paths():
    """Return the input fixture directory and test results directory from the command line."""
    return tuple(Path(argument) for argument in sys.argv[1:3])


def load_report(results, case):
    """Load the JSON report generated for case under results."""
    return json.loads((results / case / 'report.json').read_text())


def require(condition, message):
    """Fail the test with a diagnostic if condition is false."""
    if not condition:
        raise AssertionError(message)


def fastq_records(path):
    """Yield read name, sequence and quality from a gzipped FASTQ."""
    with gzip.open(path, 'rt', encoding='ascii') as stream:
        for header in stream:
            sequence, separator, quality = (stream.readline().rstrip('\r\n') for _ in range(3))
            require(
                header.startswith('@') and separator.startswith('+')
                and sequence and len(sequence) == len(quality),
                f'Malformed FASTQ record in {path}: {header.rstrip()}',
            )
            yield header.split()[0], sequence, quality


def verify_extraction(inputs, report, out, expected_umi, trims, expected_pairs):
    """Run the reported pattern and check read names, trims and yield against an independent rule.

    expected_umi takes the two input sequences and returns their expected shared UMI, or None
    for a rejected pair. trims gives the number of positions removed at the start and end of each mate.
    """
    out.mkdir()
    # Use the arguments from this run's report, rather than the reference argument string.
    pattern = report['umi_tools_pattern']
    require(pattern is not None, 'The analysis did not produce an extraction pattern')
    executable = os.environ.get('UMI_TOOLS', 'umi_tools')
    outputs = [out / f'R{mate}.fastq.gz' for mate in (1, 2)]
    subprocess.run([
        executable, 'extract', *pattern['umi_tools_args'],
        '--stdin', str(inputs[0]), '--read2-in', str(inputs[1]),
        '--stdout', str(outputs[0]), '--read2-out', str(outputs[1]),
        '--log', str(out / 'extract.log'),
    ], check=True)

    # Advance the output streams only when the independent rule accepts this input pair.
    output_records = [fastq_records(path) for path in outputs]
    input_pairs = islice(zip_longest(*(fastq_records(path) for path in inputs)), report['pairs'])
    seen = accepted = 0
    for pair in input_pairs:
        seen += 1
        require(None not in pair, f'Missing input mate at pair {seen}')
        umi = expected_umi(pair[0][1], pair[1][1])
        if umi is None:
            continue
        for read, stream, (leading, trailing) in zip(pair, output_records, trims):
            name, sequence, quality = read
            retained = slice(leading, len(sequence) - trailing)
            expected_read = (f'{name}_{umi}', sequence[retained], quality[retained])
            require(next(stream, None) == expected_read, f'Unexpected extraction result for {name}')
        accepted += 1
    require(seen == report['pairs'], f'Expected {report["pairs"]} input pairs, read {seen}')
    require(accepted == expected_pairs, f'Expected {expected_pairs} extracted pairs, saw {accepted}')
    require(all(next(stream, None) is None for stream in output_records), 'Unexpected extra mate output')


def run_detector(r1, r2, out, pairs):
    """Run fast mode on the given files and return its process result with captured output."""
    test_dir = Path(__file__).resolve().parent
    return subprocess.run([
        sys.executable, str(test_dir.parent / 'detect_umi.py'),
        '--env', 'umi-detect-test00.env', '--mode', 'fast', '--pairs', str(pairs),
        '--r1', str(r1.resolve()), '--r2', str(r2.resolve()), '--out', str(out.resolve()),
    ], cwd=test_dir, capture_output=True, text=True)


def verify_published_prefix_fixture(inputs, out, expected_pairs, prefix_lengths):
    """Save the fast-mode reports and verify extraction against documented prefix lengths."""
    # Sample the entire fixture and check that the expected number of pairs was analyzed.
    run = run_detector(*inputs, out, expected_pairs)
    require(run.returncode == 0, f'Fast mode failed: {run.stderr}')
    report = load_report(out.parent, out.name)
    require(report['pairs'] == expected_pairs, f'Expected {expected_pairs} input pairs')

    # The published layout provides an independent pattern when fast mode emits no suggestion.
    args = ['--extract-method=regex']
    for mate, length in enumerate(prefix_lengths, start=1):
        if length:
            option = '--bc-pattern' if mate == 1 else '--bc-pattern2'
            args.append(f'{option}=^(?P<umi_{mate}>.{{{length}}}).*')
    extraction = out / 'extraction'
    verify_extraction(
        inputs, {'pairs': expected_pairs, 'umi_tools_pattern': {'umi_tools_args': args}},
        extraction,
        lambda r1, r2: r1[:prefix_lengths[0]] + r2[:prefix_lengths[1]],
        [(length, 0) for length in prefix_lengths],
        expected_pairs,
    )
