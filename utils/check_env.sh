#!/bin/bash

if [ "$#" -ne 1 ]; then
  printf 'Usage: %s INPUT_ENV\n' "$0" >&2
  exit 1
fi

script_dir=$(cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd) || exit 1
exec "$script_dir/index_ref_STAR.sh" --check "$1"
