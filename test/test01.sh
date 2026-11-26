#!/bin/bash
source ./tests.env || exit 1
#dir_test_data=test_data
#dir_tmp_results=test_results_tmp
dir_input=${dir_test_data}/fq1
r1=CT021793_1.fq.gz
r2=CT021793_2.fq.gz

if [ $# -eq 0 ]; then
  set -- fast full
fi
for mode in "$@"; do
  python ../detect_umi.py --env "umi-detect-test01.env" --mode "$mode" \
    --r1 "$dir_input/$r1" --r2 "$dir_input/$r2" --out "$dir_tmp_results/test01.$mode" || exit $?
done





