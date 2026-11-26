#!/bin/bash

if [ $# -lt 1 ]; then
  echo "ERROR: no input env"
  echo "Run as follows: $0 input_env"
  exit 1
fi

file_env=$1
if [ ! -f "$file_env" ]; then
  echo "ERROR: input env $file_env is not found"
  exit 1
fi

source $file_env

if [ -z "$NThreads" ]; then
  echo "ERROR: NThreads is not set"
  exit 1
fi

if [ -z "$ReadLength" ]; then
  echo "ERROR: ReadLength is not set"
  exit 1
fi

if [ -z "$ref_base" ]; then
  echo "ERROR: ref_base is not set"
  exit 1
fi

if [ ! -d "$ref_base" ]; then
  echo "ERROR: dir ref_base ($ref_base) doesnt exist"
  exit 1
fi

if [ ! -d "$ref_STAR_index" ]; then
  echo "ERROR: dir ref_STAR_index ($ref_STAR_index) doesnt exist"
  exit 1
fi

if [ ! -f "$ref_genome_fa" ]; then
  echo "ERROR: file ref_genome_fa ($ref_genome_fa) doesnt exist"
  exit 1
fi

if [ ! -f "$ref_genome_gtf" ]; then
  echo "ERROR: file ref_genome_gtf ($ref_genome_gtf) doesnt exist"
  exit 1
fi

if [ ! -f "${STAR_PATH}/STAR" ]; then
  echo "ERROR: STAR ${STAR_PATH}/STAR doesnt exist"
  exit 1
fi

if [ ! -f "${FASTQC_PATH}/fastqc" ]; then
  echo "ERROR: FastQC {FASTQC_PATH}/fastqc doesnt exist"
  exit 1
fi


echo "All checks are OK"
