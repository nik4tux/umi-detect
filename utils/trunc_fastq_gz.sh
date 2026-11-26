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

source "/home/Common/seqkit.env"
if [ -z "seqkit_exe" ]; then
  echo "ERROR: seqkit isnt inited"
  exit 1
fi

if [ ! -f "$seqkit_exe" ]; then
  echo "ERROR: seqkit isnt found: $seqkit_exe"
  exit 1
fi

if [[ "$nreads_to_keep" =~ ^[0-9]+$ ]]; then
  if [ $nreads_to_keep -lt 10 ]; then
    echo "ERROR: nreads_to_keep is too small ($nreads_to_keep), must be >10"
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
if [ ! -d "$dir_out" ]; then
  mkdir $dir_out
fi
if [ ! -d "$dir_out" ]; then
  echo "ERROR: cannot create output dir $dir_out"
  exit 1
fi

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

$seqkit_exe head -n $nreads_to_keep $r1_in -o $r1_out
$seqkit_exe head -n $nreads_to_keep $r2_in -o $r2_out
exit 0
