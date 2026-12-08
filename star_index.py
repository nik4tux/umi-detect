"""Resolve and reuse STAR indices for a statically configured read length."""

import fcntl
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


DEFAULT_INDEX_READ_LENGTH = 150
INDEX_FILES = (
    'Genome', 'SA', 'SAindex', 'genomeParameters.txt',
    'chrName.txt', 'chrNameLength.txt', 'chrLength.txt', 'chrStart.txt',
)


def index_read_length(settings):
    """Return the configured STAR index read length or the default of 150 bases."""
    value = settings.get('ReadLength', str(DEFAULT_INDEX_READ_LENGTH))
    if not re.fullmatch(r'[0-9]+', value) or int(value) < 2:
        raise ValueError('ReadLength must be an integer of at least 2.')
    return int(value)


def star_index_path(settings):
    """Return the configured index directory, normalizing legacy length-specific names."""
    index_name = f'STAR_index_{index_read_length(settings)}'
    if settings.get('ref_STAR_index'):
        path = Path(settings['ref_STAR_index']).expanduser()
        if re.fullmatch(r'STAR_index_[0-9]+', path.name):
            path = path.with_name(index_name)
    elif settings.get('ref_base_final'):
        path = Path(settings['ref_base_final']).expanduser() / index_name
    else:
        raise ValueError('Set ref_STAR_index or ref_base_final in --env for the STAR index.')
    return path.absolute()


def index_is_ready(path, read_length=DEFAULT_INDEX_READ_LENGTH):
    """Check whether path has a complete STAR index for the requested read length."""
    if not path.exists() and not path.is_symlink():
        return False
    if path.is_dir() and not path.is_symlink() and not any(path.iterdir()):
        return False
    for filename in INDEX_FILES:
        file = path / filename
        if not file.is_file() or not os.access(file, os.R_OK) or not file.stat().st_size:
            raise ValueError(f'Incomplete STAR index at {path}: missing or unreadable {filename}. '
                             f'Choose a new directory for the {read_length}-base index.')
    overhang = read_length - 1
    for line in (path / 'genomeParameters.txt').read_text().splitlines():
        fields = line.split()
        if fields and fields[0] == 'sjdbOverhang' and fields[1:] == [str(overhang)]:
            return True
    raise ValueError(f'STAR index at {path} must have sjdbOverhang {overhang}. '
                     f'Choose a new directory for the {read_length}-base index.')


def reference_files(settings):
    """Return the readable FASTA and GTF required to generate a missing STAR index."""
    paths = []
    for key in ('ref_genome_fa', 'ref_genome_gtf'):
        if not settings.get(key):
            raise ValueError(f'Set {key} in --env to build the missing STAR index.')
        path = Path(settings[key]).expanduser().absolute()
        if not path.is_file() or not os.access(path, os.R_OK):
            raise ValueError(f'Cannot read {key}: {path}')
        paths.append(path)
    return paths


def ensure_star_index(settings, star, log_path=None):
    """Reuse a complete index or build it once, publishing only a validated directory."""
    read_length = index_read_length(settings)
    index = star_index_path(settings)
    if index_is_ready(index, read_length):
        return index
    index.parent.mkdir(parents=True, exist_ok=True)
    lock_path = index.with_name(f'.{index.name}.lock')
    with lock_path.open('a') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        if index_is_ready(index, read_length):
            return index
        fasta, gtf = reference_files(settings)
        with TemporaryDirectory(prefix=f'.{index.name}.build-', dir=index.parent) as temporary:
            work = Path(temporary)
            staging = work / 'index'
            staging.mkdir()
            command = [
                star, '--runMode', 'genomeGenerate', '--runThreadN', settings['NThreads'],
                '--genomeDir', str(staging), '--genomeFastaFiles', str(fasta), '--sjdbGTFfile', str(gtf),
                '--sjdbOverhang', str(read_length - 1), '--outFileNamePrefix', str(work / 'star_'),
            ]
            if log_path is None:
                subprocess.run(command, check=True, env=settings)
            else:
                with log_path.open('w') as log:
                    log.write(repr(command) + '\n')
                    log.flush()
                    try:
                        subprocess.run(command, check=True, env=settings, stdout=log, stderr=subprocess.STDOUT)
                    except subprocess.CalledProcessError as error:
                        raise ValueError(f'STAR index generation failed. See {log_path}.') from error
            if not index_is_ready(staging, read_length):
                raise ValueError(f'STAR did not produce an index for {read_length}-base reads.')
            staging.rename(index)
    return index
