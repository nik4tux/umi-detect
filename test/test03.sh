#!/bin/bash
source ./tests.env || exit 1
#dir_test_data=test_data
#dir_tmp_results=test_results_tmp
dir_input=${dir_test_data}/fq3
r1=GLDS-568_rna-seq_RR10_Cb_GC_WT_G9_R1_raw.fastq.gz
r2=GLDS-568_rna-seq_RR10_Cb_GC_WT_G9_R2_raw.fastq.gz

if [ $# -eq 0 ]; then
  set -- fast full
fi
for mode in "$@"; do
  python ../detect_umi.py --env "umi-detect-test03.env" --mode "$mode" \
    --r1 "$dir_input/$r1" --r2 "$dir_input/$r2" --out "$dir_tmp_results/test03.$mode" || exit $?
done





