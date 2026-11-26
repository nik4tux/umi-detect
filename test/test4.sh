#!/bin/bash
source tests.env
#dir_test_data=test_data
#dir_tmp_results=test_results_tmp
dir_input=${dir_test_data}/fq4

r1=umitools.test.RNA-seq.r1.fq.gz
r2=umitools.test.RNA-seq.r2.fq.gz

python ../detect_umi.py --env "umi-detect-test4.env" --mode fast --r1 ${dir_input}/${r1}  --r2 ${dir_input}/${r2} --out ${dir_tmp_results}/04.fast
python ../detect_umi.py --env "umi-detect-test4.env" --mode full --r1 ${dir_input}/${r1}  --r2 ${dir_input}/${r2} --out ${dir_tmp_results}/04.full





