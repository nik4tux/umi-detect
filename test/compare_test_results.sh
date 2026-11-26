#!/bin/bash

if [ $# -ne 2 ]; then
  echo "Usage: $0 ACTUAL_DIR EXPECTED_DIR" >&2
  exit 2
fi

actual_dir=$1
expected_dir=$2
status=0
for report in report.json report.txt; do
  actual="$actual_dir/$report"
  expected="$expected_dir/$report"
  if [ ! -f "$expected" ]; then
    echo "ERROR: missing reference report: $expected" >&2
    status=1
  elif [ ! -f "$actual" ]; then
    echo "ERROR: missing generated report: $actual" >&2
    status=1
  elif ! diff -u -- "$expected" "$actual"; then
    echo "ERROR: could not match generated report to reference: $actual" >&2
    status=1
  fi
done
exit "$status"
