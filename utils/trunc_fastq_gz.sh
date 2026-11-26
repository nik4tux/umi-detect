#!/bin/bash

if [ $# -lt 5 ]; then
  echo "ERROR: no or insufficient inputs"
  echo "Run as follows: $0 nreads_to_keep  dir_in dir_out r1.fq.gz r2.fq.gz"
  exit 1
fi

nreads_to_keep=$1
dir_in=$2
dir_out=$3
r1_fq_gz=$4
r2_fq_gz=$5

source "/home/Common/seqkit.env" || exit 1
if [ -z "seqkit_exe" ]; then
  echo "ERROR: seqkit isnt inited"
  exit 1
fi

if [ ! -x "$seqkit_exe" ]; then
  echo "ERROR: seqkit isnt found: $seqkit_exe"
  exit 1
fi

if [[ "$nreads_to_keep" =~ ^[0-9]+$ ]]; then
  if [ "$nreads_to_keep" -lt 10 ]; then
    echo "ERROR: nreads_to_keep is too small ($nreads_to_keep), must be at least 10"
    exit 1
  fi
else
  echo "ERROR: Input #1 (nreads_to_keep) must be a positive integer."
  exit 1
fi

if [ ! -d "$dir_in" ]; then
  echo "ERROR: input dir $dir_in is not found"
  exit 1
fi
mkdir -p -- "$dir_out" || exit 1

r1_in=${dir_in}/${r1_fq_gz}
r2_in=${dir_in}/${r2_fq_gz}
r1_out=${dir_out}/${r1_fq_gz}
r2_out=${dir_out}/${r2_fq_gz}

if [ ! -f "$r1_in" ]; then
  echo "ERROR: input file $r1_in is not found"
  exit 1
fi
if [ ! -f "$r2_in" ]; then
  echo "ERROR: input file $r2_in is not found"
  exit 1
fi

for output in "$r1_out" "$r2_out"; do
  if [[ -L "$output" || ( -e "$output" && ! -f "$output" ) ]]; then
    echo "ERROR: output must be a regular file or a new path: $output" >&2
    exit 1
  fi
  if [[ "$output" -ef "$r1_in" || "$output" -ef "$r2_in" ]]; then
    echo "ERROR: refusing to overwrite an input FASTQ: $output" >&2
    exit 1
  fi
done
r1_destination=$(realpath -m -- "$r1_out") || exit 1
r2_destination=$(realpath -m -- "$r2_out") || exit 1
if [[ "$r1_destination" == "$r2_destination" || "$r1_out" -ef "$r2_out" ]]; then
  echo "ERROR: R1 and R2 must have separate output paths" >&2
  exit 1
fi

# Stage both mates on the destination filesystem before replacing either output.
staging_dir=$(mktemp -d -- "$dir_out/.trunc-fastq.XXXXXXXX") || exit 1
trap 'rm -rf -- "$staging_dir"' EXIT
staged_r1="$staging_dir/R1.${r1_fq_gz##*/}"
staged_r2="$staging_dir/R2.${r2_fq_gz##*/}"
"$seqkit_exe" head -n "$nreads_to_keep" -o "$staged_r1" -- "$r1_in" || exit $?
"$seqkit_exe" head -n "$nreads_to_keep" -o "$staged_r2" -- "$r2_in" || exit $?

# Keep the old R1 available for rollback if publishing R2 fails.
backup_r1="$staging_dir/previous-r1"
if [[ -f "$r1_out" ]]; then
  ln -- "$r1_out" "$backup_r1" || exit 1
fi
mv -fT -- "$staged_r1" "$r1_out" || exit 1
if ! mv -fT -- "$staged_r2" "$r2_out"; then
  if [[ -f "$backup_r1" ]]; then
    if ! mv -fT -- "$backup_r1" "$r1_out"; then
      trap - EXIT
      echo "ERROR: could not restore previous R1. Backup: $backup_r1" >&2
    fi
  else
    rm -f -- "$r1_out"
  fi
  exit 1
fi
