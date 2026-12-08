"""Load the published UMI set and the fixed-length pools used by the simulator."""

from functools import lru_cache
from pathlib import Path


UMI_LIBRARY = Path(__file__).resolve().parent / 'test2' / 'umi_library.txt'


@lru_cache(maxsize=1)
def load_umi_library():
    """Return the distinct UMI sequences by length in deterministic order."""
    published = [line.strip() for line in UMI_LIBRARY.read_text(encoding='ascii').splitlines()
                 if line.strip() and not line.lstrip().startswith('#')]
    if len(published) != 32 or len(set(published)) != 32 or any(
        len(umi) != 8 or set(umi) - set('ACGT') for umi in published
    ):
        raise ValueError(f'{UMI_LIBRARY} must contain 32 distinct 8-base A/C/G/T sequences')
    # The 8-base entries are published. The other lengths preserve the simulator layouts.
    return {length: tuple(sorted({(umi * 2)[:length] for umi in published}))
            for length in (5, 8, 10, 12)}
