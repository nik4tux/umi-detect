#!/bin/bash
source ./tests.env || exit 1
#dir_test_data=test_data
#dir_tmp_results=test_results_tmp
dir_input=${dir_test_data}/fq2
r1=SRR38150736_1.fastq.gz
r2=SRR38150736_2.fastq.gz

if [ $# -eq 0 ]; then
  set -- fast full
fi
for mode in "$@"; do
  python ../detect_umi.py --env "umi-detect-test02.env" --mode "$mode" \
    --r1 "$dir_input/$r1" --r2 "$dir_input/$r2" --out "$dir_tmp_results/test02.$mode" || exit $?
done





