#!/bin/bash

mode=build
if [[ ${1:-} == --check ]]; then
  mode=check
  shift
fi
if [ "$#" -ne 1 ]; then
  printf 'Usage: %s [--check] INPUT_ENV\n' "$0" >&2
  exit 1
fi

input_env=$(realpath -e -- "$1") || exit 1
repo_dir=$(cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd) || exit 1
exec python3 - "$repo_dir" "$input_env" "$mode" <<'PY'
from pathlib import Path
import shutil
import subprocess
import sys

repo_dir, input_env, mode = sys.argv[1:]
sys.path.insert(0, repo_dir)
from detect_umi import config, executable
from star_index import ensure_star_index, index_is_ready, index_read_length, reference_files, star_index_path

try:
    settings = config(Path(input_env))
    if int(settings['NThreads']) < 1:
        raise ValueError('NThreads must be a positive integer.')
    star = executable(settings, 'STAR_PATH', 'STAR')
    if mode == 'build':
        print(ensure_star_index(settings, star))
    else:
        if not index_is_ready(star_index_path(settings), index_read_length(settings)):
            reference_files(settings)
        if settings.get('RunFastQC', 'no') not in ('yes', 'no'):
            raise ValueError('RunFastQC must be yes or no.')
        if settings.get('FASTQC_PATH'):
            executable(settings, 'FASTQC_PATH', 'fastqc')
        elif not shutil.which('fastqc', path=settings.get('PATH')):
            raise ValueError('FastQC executable not found. Set FASTQC_PATH or add fastqc to PATH.')
        print('All checks are OK')
except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
    sys.exit(f'ERROR: {error}')
PY
