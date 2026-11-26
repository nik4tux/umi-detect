#!/bin/bash

if [ "$#" -ne 1 ]; then
  printf 'Usage: %s INPUT_ENV\n' "$0" >&2
  exit 1
fi

file_env=$(realpath -e -- "$1") || exit 1
if [[ ! -f "$file_env" || ! -r "$file_env" ]]; then
  printf 'ERROR: cannot read configuration file: %s\n' "$file_env" >&2
  exit 1
fi
# Stop on a failed command in the configuration, including a nested source.
set -e
source "$file_env"
set +e

if [[ ! "$NThreads" =~ ^0*[1-9][0-9]*$ ]]; then
  echo 'ERROR: NThreads must be a positive integer' >&2
  exit 1
fi
if [[ -z "$STAR_PATH" || ! -f "$STAR_PATH/STAR" || ! -x "$STAR_PATH/STAR" ]]; then
  printf 'ERROR: STAR is not executable: %s/STAR\n' "$STAR_PATH" >&2
  exit 1
fi

# Full mode opens a prebuilt STAR index. FASTA and GTF are needed only to build it.
if [ ! -d "$ref_STAR_index" ]; then
  printf 'ERROR: STAR index directory does not exist: %s\n' "$ref_STAR_index" >&2
  exit 1
fi
for index_file in Genome SA SAindex genomeParameters.txt chrName.txt chrLength.txt chrNameLength.txt chrStart.txt; do
  path="$ref_STAR_index/$index_file"
  if [[ ! -f "$path" || ! -r "$path" || ! -s "$path" ]]; then
    printf 'ERROR: STAR index file is missing, empty or unreadable: %s\n' "$path" >&2
    exit 1
  fi
done

# Match the analysis code: only a nonzero RunFastQC requires the executable.
run_fastqc=${RunFastQC-0}
if [[ ! "$run_fastqc" =~ ^[+-]?[0-9]+$ ]]; then
  echo 'ERROR: RunFastQC must be an integer' >&2
  exit 1
fi
if [[ ! "$run_fastqc" =~ ^[+-]?0+$ ]] &&
   [[ -z "$FASTQC_PATH" || ! -f "$FASTQC_PATH/fastqc" || ! -x "$FASTQC_PATH/fastqc" ]]; then
  printf 'ERROR: FastQC is not executable: %s/fastqc\n' "$FASTQC_PATH" >&2
  exit 1
fi

echo 'All checks are OK'
