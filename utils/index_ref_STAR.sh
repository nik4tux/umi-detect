#!/bin/bash

if [ "$#" -ne 1 ]; then
  printf 'Usage: %s INPUT_ENV\n' "$0" >&2
  exit 1
fi

input_env=$(realpath -e -- "$1") || exit 1
if [[ ! -f "$input_env" || ! -r "$input_env" ]]; then
  printf 'ERROR: cannot read configuration file: %s\n' "$input_env" >&2
  exit 1
fi
# Stop on a failed command in the configuration, including a nested source.
set -e
source "$input_env"
set +e

if [[ ! "$ReadLength" =~ ^0*[1-9][0-9]*$ || ! "$NThreads" =~ ^0*[1-9][0-9]*$ ]]; then
  echo 'ERROR: ReadLength and NThreads must be positive integers' >&2
  exit 1
fi
if [[ -z "$STAR_PATH" || ! -f "$STAR_PATH/STAR" || ! -x "$STAR_PATH/STAR" ]]; then
  printf 'ERROR: STAR is not executable: %s/STAR\n' "$STAR_PATH" >&2
  exit 1
fi
for reference in "$ref_genome_fa" "$ref_genome_gtf"; do
  if [[ ! -f "$reference" || ! -r "$reference" ]]; then
    printf 'ERROR: cannot read reference file: %s\n' "$reference" >&2
    exit 1
  fi
done
if [ -z "$ref_STAR_index" ]; then
  echo 'ERROR: ref_STAR_index is not set' >&2
  exit 1
fi
mkdir -p -- "$ref_STAR_index" || exit 1

# Interpret the configured lengths as decimal, including values with leading zeros.
overhang=$((10#$ReadLength - 1))
"$STAR_PATH/STAR" --runMode genomeGenerate \
  --runThreadN "$((10#$NThreads))" \
  --genomeDir "$ref_STAR_index" \
  --genomeFastaFiles "$ref_genome_fa" \
  --sjdbGTFfile "$ref_genome_gtf" \
  --sjdbOverhang "$overhang"
