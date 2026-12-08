#!/usr/bin/env python3
"""Run umi-detect on all generated paired and single-end FASTQ cases."""

import argparse
import json
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import mkdtemp

from test_catalog import SCHEMES, SINGLE_SCHEMES, expected_decision, fixture_lock


ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent


def check_report(kind, scheme, report):
    """Return the observed decision and any differences from the catalog expectation."""
    status, scheme_id, components = expected_decision(kind, scheme)
    layout = report['umi_layout']
    actual_status, actual_scheme, action = layout['status'], layout['scheme_id'], layout['action']
    expected_action = 'extract' if status == 'inline' else 'copy'
    allowed = ('not_detected', 'unresolved') if status == 'unsupported' else (status,)
    problems = []
    count_field = 'pairs' if kind == 'paired' else 'reads'
    if not isinstance(report.get(count_field), int) or report[count_field] < 1:
        problems.append(f'missing positive {count_field} count')
    if actual_status not in allowed or action != expected_action:
        problems.append(f'expected {status}/{expected_action}, got {actual_status}/{action}')
    if scheme_id is not None and scheme_id != actual_scheme:
        problems.append(f'expected scheme {scheme_id}, got {actual_scheme or "-"}')
    if components and components != layout.get('components'):
        expected = ', '.join(f'{part["end"]} {part["umi_length"]}+{part["discard_length"]}' for part in components)
        actual = ', '.join(f'{part["end"]} {part["umi_length"]}+{part["discard_length"]}'
                           for part in layout.get('components', []))
        problems.append(f'expected UMI+spacer {expected}, got {actual or "-"}')
    if expected_action == 'extract' and not (report.get('umi_tools_pattern') or {}).get('umi_tools_args'):
        problems.append('no extraction arguments')
    if status == 'unresolved' and report.get('umi_tools_pattern') is not None:
        problems.append('unexpected extraction pattern for unresolved layout')
    observed = f'{report["mode"]}, {actual_status}, {action}'
    if actual_scheme:
        observed += f', {actual_scheme}'
    return observed, problems


def run_case(kind, scheme, run_dir, log):
    """Run the detector for one fixture and return a summary row and its pass flag."""
    source = ROOT / f'data_{kind}' / scheme.id
    output = run_dir / kind / scheme.id
    fastqs = [source / 'R1.fastq.gz']
    if kind == 'paired':
        fastqs.append(source / 'R2.fastq.gz')
    flags = ('--r1', '--r2') if kind == 'paired' else ('--fastq',)
    command = [sys.executable, str(REPO / 'detect_umi.py'), '--mode', 'auto',
               '--env', str(REPO / 'umi-detect-full-template.env'), '--out', str(output)]
    for flag, path in zip(flags, fastqs):
        command.extend((flag, str(path)))
    log.write(f'\n[{kind} {scheme.id}]\n{shlex.join(command)}\n')
    log.flush()
    missing = [str(path) for path in fastqs if not path.is_file()]
    if missing:
        observed, problems = '-', [f'missing inputs: {", ".join(missing)}']
    else:
        try:
            result = subprocess.run(command, cwd=REPO, stdout=log, stderr=subprocess.STDOUT)
            if result.returncode:
                observed, problems = '-', [f'detect_umi exited {result.returncode}']
            else:
                report = json.loads((output / 'report.json').read_text())
                observed, problems = check_report(kind, scheme, report)
        except (OSError, ValueError, KeyError, TypeError) as error:
            observed, problems = '-', [str(error)]
    status = 'FAIL' if problems else 'PASS'
    details = f' | {" / ".join(problems)}' if problems else ''
    row = f'{kind:6} {scheme.id:28} {status} | {observed}{details}'
    log.write(f'{row}\n')
    return row, not problems


def main():
    """Save logs and reports, print the saved summary and fail on any unexpected result."""
    argparse.ArgumentParser(description=__doc__).parse_args()
    with fixture_lock(ROOT):
        return run_suite()


def run_suite():
    """Run all configured cases against a stable snapshot of the fixture directories."""
    result_root = ROOT / 'test_results'
    result_root.mkdir(exist_ok=True)
    run_dir = Path(mkdtemp(prefix='run-', dir=result_root))
    log_path = run_dir / 'test.log'
    lines = [f'Run: {run_dir}', f'Log: {log_path}']
    count = passed = 0
    with log_path.open('w', encoding='utf-8') as log:
        for kind, schemes in (('paired', SCHEMES), ('single', SINGLE_SCHEMES)):
            results = [run_case(kind, scheme, run_dir, log) for scheme in schemes]
            passed_kind = sum(success for _, success in results)
            count += len(results)
            passed += passed_kind
            lines.extend(('', f'{kind}: {passed_kind}/{len(results)} passed'))
            lines.extend(row for row, _ in results)
    summary = '\n'.join([*lines, '', f'Summary: {passed} passed, {count - passed} failed, {count} total.']) + '\n'
    (run_dir / 'test_summary.txt').write_text(summary, encoding='utf-8')
    (ROOT / 'test_summary.txt').write_text(summary, encoding='utf-8')
    print(summary, end='')
    return int(passed != count)


if __name__ == '__main__':
    sys.exit(main())
