#!/bin/bash
source tests.env

if [ -z "$dir_tmp_results" ]; then
  echo "ERROR: required dir_tmp_results variable is not set"
  exit
fi

if [ -d "$dir_tmp_results" ]; then
  rm -rf $dir_tmp_results
  sleep 1s
fi

