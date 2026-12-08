#!/bin/bash
cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" || exit 1
set -o pipefail
log_dir="$PWD/test_logs"
mkdir -p -- "$log_dir" || exit 1
log_path=$(mktemp -- "$log_dir/run_all_tests.XXXXXXXX.log") || exit 1

run_suite() {
  printf 'Test log: %s\n' "$log_path"
  python --version

  source ./tests.env || exit 1
  source ./common.env || exit 1
  export UMI_TOOLS
  printf 'UMI extractor: %s\n' "$UMI_TOOLS"
  if [ -z "$dir_test_data" ]; then
    echo "ERROR: required dir_test_data variable is not set"
    exit 1
  fi

  if [ ! -d "$dir_test_data" ]; then
    echo "ERROR: input dir with test data does not exist: $dir_test_data"
    exit 1
  fi

  if [ -z "$dir_tmp_results" ]; then
    echo "ERROR: required dir_tmp_results variable is not set"
    exit 1
  fi
  if [ ! -d "$dir_expected_results" ]; then
    echo "ERROR: reference results directory is missing: $dir_expected_results" >&2
    exit 1
  fi

  ./cleanup_test_results.sh || exit 1
  mkdir -- "$dir_tmp_results" || exit 1
  touch -- "$dir_tmp_results/.umi-detect-test-results" || exit 1

  printf '\n%s\n%s\n' \
    'Checking FastQC, STAR and the 150-base indices or their source references.' \
    'See common.env for host-specific settings and the per-test env files for index paths.'

  for test_number in 01 02 03 04; do
    if ! ../utils/check_env.sh "umi-detect-test$test_number.env"; then
      printf 'WARNING: prerequisites check failed for test%s.\n' "$test_number" >&2
    fi
  done

  passed=0
  execution_failures=0
  comparison_failures=0
  verification_failures=0

  # Each invocation runs one mode so an execution failure can only skip its own comparison.
  run_test() {
    local test_number=$1 mode=$2
    local case_id="test$test_number.$mode"
    local status

    printf 'Running %s\n' "$case_id"
    "./test$test_number.sh" "$mode"
    status=$?
    if [ "$status" -ne 0 ]; then
      printf 'ERROR: %s failed (exit code %s). Report comparison skipped.\n' "$case_id" "$status" >&2
      execution_failures=$((execution_failures + 1))
    elif ./compare_test_results.sh "$dir_tmp_results/$case_id" "$dir_expected_results/$case_id"; then
      printf 'PASS: %s\n' "$case_id"
      passed=$((passed + 1))
    else
      printf 'FAIL: %s did not match the reference reports.\n' "$case_id" >&2
      comparison_failures=$((comparison_failures + 1))
    fi
  }

  run_test 00 fast
  for test_number in 01 02 03 04; do
    run_test "$test_number" fast
    run_test "$test_number" full
  done

  for test_number in 05 06 07 08 09 10 11 12 13 14 15 16 17 18 19 20 21; do
    case_id="test$test_number"
    printf 'Running %s\n' "$case_id"
    python -B "./$case_id.py" "$dir_test_data" "$dir_tmp_results"
    status=$?
    if [ "$status" -ne 0 ]; then
      printf 'FAIL: %s verification failed (exit code %s).\n' "$case_id" "$status" >&2
      verification_failures=$((verification_failures + 1))
    elif [ "$test_number" -ge 15 ] && [ "$test_number" -le 17 ] &&
         ! ./compare_test_results.sh "$dir_tmp_results/$case_id" "$dir_expected_results/$case_id"; then
      printf 'FAIL: %s did not match the reference reports.\n' "$case_id" >&2
      comparison_failures=$((comparison_failures + 1))
    else
      printf 'PASS: %s\n' "$case_id"
      passed=$((passed + 1))
    fi
  done

  failed=$((execution_failures + comparison_failures + verification_failures))
  printf '\nSummary: %s passed, %s failed (%s execution, %s comparison, %s verification), %s total.\n' \
    "$passed" "$failed" "$execution_failures" "$comparison_failures" "$verification_failures" "$((passed + failed))"
  printf 'Generated reports: %s\n' "$dir_tmp_results"
  if [ "$failed" -ne 0 ]; then
    exit 1
  fi
}

run_suite 2>&1 | tee -- "$log_path"
