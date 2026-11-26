#!/bin/bash
source tests.env
if [ -z "$dir_test_data" ]; then
  echo "ERROR: required dir_test_data variable is not set"
  exit
fi

if [ ! -d "$dir_test_data" ]; then
  echo "ERROR: input dir with test data does not exist: $dir_test_data"
  exit 1
fi

if [ -z "$dir_tmp_results" ]; then
  echo "ERROR: required dir_tmp_results variable is not set"
  exit
fi

if [ -d "$dir_tmp_results" ]; then
  rm -rf $dir_tmp_results
  sleep 1s
fi

mkdir $dir_tmp_results
sleep 1s

echo '''
Check the prerequisites:
paths to the executables (STAR, FastQC), paths to the reference data, and paths to the STAR indices.
Note: The paths to the executables and reference data are host-specific;
the STAR indices depend on the reference data and the read length — they must be generated before running the tests.
(The repository does not include the reference genome data or the STAR and FastQC executables, but it does include sample FASTQ files.)
'''

#../utils/check_env.sh umi-detect-test0.env
../utils/check_env.sh umi-detect-test1.env
../utils/check_env.sh umi-detect-test2.env
../utils/check_env.sh umi-detect-test3.env
../utils/check_env.sh umi-detect-test4.env

echo "run tests:"
./test0.sh
./test1.sh
./test2.sh
./test3.sh
./test4.sh
echo "done."
echo "results are placed to $dir_tmp_results. Compare it with results in dir test_results_expected"
