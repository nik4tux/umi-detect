#!/bin/bash
source tests.env
#dir_test_data=test_data
#dir_tmp_results=test_results_tmp
dir_input=${dir_test_data}/fq2
r1=SRR38150736_1.fastq.gz
r2=SRR38150736_2.fastq.gz

python ../detect_umi.py --env "umi-detect-test2.env" --mode fast --r1 ${dir_input}/${r1}  --r2 ${dir_input}/${r2} --out ${dir_tmp_results}/02.fast
python ../detect_umi.py --env "umi-detect-test2.env" --mode full --r1 ${dir_input}/${r1}  --r2 ${dir_input}/${r2} --out ${dir_tmp_results}/02.full





