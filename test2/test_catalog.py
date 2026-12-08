"""Layouts and expected detector decisions for the BAM-backed test sets."""

from contextlib import contextmanager
import fcntl

from simulate_fastq import SCHEMES, SINGLE_SCHEMES


@contextmanager
def fixture_lock(root):
    """Keep publishing and running suites from touching the fixture directories concurrently."""
    with (root / '.test_sets.lock').open('a') as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        yield


def expected_decision(kind, scheme):
    """Return the required status, catalog ID and inline components for one fixture."""
    if kind == 'single':
        status = scheme.expected
        scheme_id = scheme.id.removeprefix('SE-') if scheme.header else scheme.protocol or None
        layouts = (scheme.read,)
    else:
        layouts = (scheme.r1, scheme.r2)
        if scheme.id.startswith('00-'):
            status = 'not_detected'
        elif scheme.id.startswith(('16-', '17-')):
            status = 'unsupported'
        else:
            status = 'header' if scheme.header else 'inline'
        scheme_id = scheme.id if status in ('header', 'inline') else None
    components = [
        dict(end=f'R{mate}_{"3prime" if layout.position == -1 else "5prime"}',
             umi_length=layout.umi_length, discard_length=layout.extra_bases - layout.umi_length)
        for mate, layout in enumerate(layouts, 1) if layout.umi_length
    ] if status == 'inline' else []
    if kind == 'single' and scheme.protocol == 'qiaseq-mirna':
        components[0].update(umi_position='after_anchor', discard_trailing=True)
    return status, scheme_id, components
