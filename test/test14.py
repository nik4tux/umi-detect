"""Check that unsupported, ambiguous or adapter-only layouts do not propose extraction."""

from synthetic_umi_fixtures import analyze_fixture, generate_aligned_pair
from umi_test_helpers import require, test_paths


if __name__ == '__main__':
    _, results = test_paths()
    cases = (
        ('no_umi', {}, {}),
        ('ordinary_adapter', {'R2_3prime': (0, 'AGATCGGA')}, {}),
        ('internal_umi', {}, {'internal_umi': True}),
        ('copied_label', {'R1_5prime': (6, 'TGCA'), 'R2_3prime': (6, 'TGCA')}, {'copy_label': True}),
        ('two_ends_on_one_mate', {'R1_5prime': (6, 'TCCA'), 'R1_3prime': (7, 'AGCA')}, {}),
    )
    for case, layout, options in cases:
        fixture = results / 'test14' / case
        inputs, bam_path = generate_aligned_pair(fixture, layout, **options)
        report = analyze_fixture(fixture, inputs, bam_path)
        require(report['umi_tools_pattern'] is None, f'{case}: unexpected extraction pattern')
        clipped_ends = {candidate['end']: candidate['length'] for candidate in report['clipping_candidates']}
        expected_clips = {end: length + len(spacer) for end, (length, spacer) in layout.items()}
        require(clipped_ends == expected_clips, f'{case}: unexpected clipping: {clipped_ends}')
        if len(layout) == 2:
            # Both terminal candidates should be individually plausible before the ambiguous
            # layout is rejected. This catches tests that accidentally miss the ambiguity branch.
            supported = {candidate['end'] for candidate in report['terminal_umi_candidates']
                         if candidate.get('groups', 0) >= 100
                         and (candidate['umi_variable_groups'] - candidate['control_variable_groups'])
                         / candidate['groups'] >= 0.20}
            require(supported == set(layout), f'{case}: did not reach the ambiguity check')
