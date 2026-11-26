"""Exercise a single terminal UMI at every mate/end, with and without a spacer."""

from itertools import product

from synthetic_umi_fixtures import verify_terminal_fixture
from umi_test_helpers import test_paths


if __name__ == '__main__':
    _, results = test_paths()
    for mate, side, spacer in product((1, 2), ('5prime', '3prime'), ('', 'TCGA')):
        end = f'R{mate}_{side}'
        suffix = 'spacer' if spacer else 'no_spacer'
        verify_terminal_fixture(results / 'test11' / f'{end}_{suffix}', {end: (6, spacer)})
