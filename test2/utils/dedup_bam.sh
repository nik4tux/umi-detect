#!/bin/bash
if [ $# -lt 1 ]; then
  echo "ERROR: no onput. Use as follows:"
  echo "$0 input_duplicated.bam"
  exit 1
fi

input=$1
if [ ! -f "$input" ]; then
  echo "ERROR: input bam file $input isnt found"
  exit 1
fi

nThreads=8

exe_base="/home/Common"
samtools_PATH="${exe_base}/samtools/bin"

if ! echo $PATH | /bin/grep -q $samtools_PATH
then export PATH=$PATH:$samtools_PATH
fi

base=$(basename $input .bam)
output="${base}.dedup.bam"

samtools view -@ $nThreads -b -F 0x400 -o "$output" "$input" &&
  samtools index -@ $nThreads "$output"