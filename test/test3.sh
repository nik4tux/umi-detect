#!/bin/bash
source tests.env
#dir_test_data=test_data
#dir_tmp_results=test_results_tmp
dir_input=${dir_test_data}/fq3
r1=GLDS-568_rna-seq_RR10_Cb_GC_WT_G9_R1_raw.fastq.gz
r2=GLDS-568_rna-seq_RR10_Cb_GC_WT_G9_R2_raw.fastq.gz

python ../detect_umi.py --env "umi-detect-test3.env" --mode fast --r1 ${dir_input}/${r1}  --r2 ${dir_input}/${r2} --out ${dir_tmp_results}/03.fast
python ../detect_umi.py --env "umi-detect-test3.env" --mode full --r1 ${dir_input}/${r1}  --r2 ${dir_input}/${r2} --out ${dir_tmp_results}/03.full





