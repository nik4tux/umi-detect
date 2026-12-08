"""Exercise general split-UMI inference in all four mate-end combinations."""

from itertools import product

from synthetic_umi_fixtures import verify_terminal_fixture
from umi_test_helpers import test_paths


if __name__ == '__main__':
    _, results = test_paths()
    for side_r1, side_r2 in product(('5prime', '3prime'), repeat=2):
        layout = {f'R1_{side_r1}': (6, ''), f'R2_{side_r2}': (7, 'TGCA')}
        verify_terminal_fixture(results / 'test12' / f'R1_{side_r1}_R2_{side_r2}', layout)
