#!/bin/bash
if [ $# -lt 1 ]; then
  echo "ERROR: no input env file"
  echo "use as follows: $0 input.env"
  exit 1
fi

input_env=$1
if [ ! -f "$input_env" ]; then
  echo "ERROR: input env file $input_env is not found"
  exit 1
fi

source $input_env

if [ -z "$ReadLength" ]; then
  echo "ERROR: variable ReadLength is not set"
  exit 1
fi

ReadLengthMinus1=$(($ReadLength-1))


# build STAR index
${STAR_PATH}/STAR --runMode genomeGenerate \
     --runThreadN $NThreads \
     --genomeDir $ref_STAR_index \
     --genomeFastaFiles $ref_genome_fa \
     --sjdbGTFfile $ref_genome_gtf \
     --sjdbOverhang $ReadLengthMinus1

