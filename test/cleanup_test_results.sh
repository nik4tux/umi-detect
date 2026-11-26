#!/bin/bash
cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" || exit 1
source ./tests.env || exit 1

if [ -z "$dir_tmp_results" ]; then
  echo "ERROR: required dir_tmp_results variable is not set" >&2
  exit 1
fi

# Drop trailing slashes so the symlink test checks the final directory entry.
results_path=$dir_tmp_results
while [[ "$results_path" == */ && "$results_path" != / ]]; do
  results_path=${results_path%/}
done
if [ -L "$results_path" ]; then
  echo "ERROR: refusing to clean a symlink: $results_path" >&2
  exit 1
fi
results_dir=$(realpath -m -- "$results_path") || exit 1
if [[ "$results_dir" == / || "$results_dir" == "$PWD" || "$PWD" == "$results_dir/"* ]]; then
  echo "ERROR: refusing to clean the test directory or one of its ancestors: $results_dir" >&2
  exit 1
fi

# Check canonical paths so aliases and symlinks cannot hide inputs under the results directory.
for protected_path in "$dir_test_data" "$dir_expected_results"; do
  if [ -z "$protected_path" ]; then
    continue
  fi
  protected_dir=$(realpath -m -- "$protected_path") || exit 1
  if [[ "$protected_dir" == "$results_dir" || "$protected_dir" == "$results_dir/"* ]]; then
    printf 'ERROR: refusing to clean %s because it contains test data or reference reports: %s\n' \
      "$results_dir" "$protected_dir" >&2
    exit 1
  fi
done

if [ ! -e "$results_dir" ]; then
  exit 0
fi
if [ ! -d "$results_dir" ]; then
  echo "ERROR: test results path is not a directory: $results_dir" >&2
  exit 1
fi

# The test runner marks the directory it creates. Only an empty directory can be
# removed without that marker.
marker="$results_dir/.umi-detect-test-results"
if [ ! -f "$marker" ] || [ -L "$marker" ]; then
  if rmdir -- "$results_dir" 2>/dev/null; then
    exit 0
  fi
  echo "ERROR: refusing to clean an unmarked, nonempty directory: $results_dir" >&2
  exit 1
fi
rm -rf -- "$results_dir"
