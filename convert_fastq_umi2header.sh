#!/usr/bin/env bash
# Detect inline UMIs and prepare the original pair for alignment.
set -euo pipefail

# Print the command-line help.
usage() {
    cat <<'EOF'
Usage: prepare_umi_fastq.sh --dir_in DIR --r1 R1.fastq.gz --r2 R2.fastq.gz --dir_out DIR
                            [--mode auto|fast|full] [--env FILE]

Use the FASTQ action reported by umi-detect to extract an inline UMI or copy the pair.
Auto mode is the default. It starts with fast and uses full when the layout remains uncertain.
Auto and full use umi-detect-full-template.env by default. Fast uses umi-detect-fast.env.
Pass plain or gzip-compressed FASTQ filenames relative to --dir_in, without paths.
Existing output files are protected.
Export UMI_TOOLS_EXE to override the configured extractor.
EOF
}

# Report the supplied error and exit with status 1.
fail() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

r1=
r2=
dir_in=
dir_out=
mode=auto
env_file=
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --mode=*) mode=${1#*=}; shift ;;
        --r1|--r2|--dir_in|--dir_out|--mode|--env)
            [[ $# -ge 2 && -n "$2" && "$2" != --* ]] || fail "Missing value for $1. See --help."
            case "$1" in
                --r1) r1=$2 ;;
                --r2) r2=$2 ;;
                --dir_in) dir_in=$2 ;;
                --dir_out) dir_out=$2 ;;
                --mode) mode=$2 ;;
                --env) env_file=$2 ;;
            esac
            shift 2
            ;;
        *) fail "Unknown option $1. See --help." ;;
    esac
done
[[ -n "$r1" && -n "$r2" && -n "$dir_in" && -n "$dir_out" ]] ||
    fail 'Provide --dir_in, --r1, --r2 and --dir_out. See --help.'
[[ "$mode" == auto || "$mode" == fast || "$mode" == full ]] || fail '--mode must be auto, fast or full.'
[[ "$r1" != */* && "$r2" != */* ]] || fail '--r1 and --r2 must be filenames without paths.'
[[ -d "$dir_in" ]] || fail "Input directory does not exist: $dir_in"
[[ "$dir_in" = /* ]] || dir_in="$PWD/$dir_in"

# Reuse the input filenames and compression for the output pair.
name_r1=$r1
name_r2=$r2
r1="$dir_in/$name_r1"
r2="$dir_in/$name_r2"
[[ -f "$r1" && -r "$r1" ]] || fail "Cannot read R1 FASTQ: $r1"
[[ -f "$r2" && -r "$r2" ]] || fail "Cannot read R2 FASTQ: $r2"
[[ ! "$r1" -ef "$r2" ]] || fail 'R1 and R2 must be separate files.'
output_r1="$dir_out/$name_r1"
output_r2="$dir_out/$name_r2"
for output in "$output_r1" "$output_r2"; do
    [[ ! -e "$output" && ! -L "$output" ]] || fail "Output already exists: $output"
done

path_script=$(realpath -- "${BASH_SOURCE[0]}")
repo_dir=$(cd -P -- "$(dirname -- "$path_script")/.." && pwd)
full_env="$repo_dir/umi-detect-full-template.env"
if [[ -z "$env_file" ]]; then
    env_file=$full_env
    if [[ "$mode" == fast ]]; then
        env_file="$repo_dir/umi-detect-fast.env"
    fi
fi
[[ "$env_file" = /* ]] || env_file="$PWD/$env_file"
tmp_base=${TMPDIR:-${HOME:-}/tmp}
if [[ -z "${TMPDIR:-}" && ! -d "$tmp_base" ]]; then
    tmp_base=/tmp
fi
work=$(mktemp -d -- "${tmp_base%/}/umi-detect-prepare.XXXXXXXX")
published_r1=
cleanup() {
    # Roll back R1 if R2 could not be published.
    if [[ -n "$published_r1" ]]; then
        rm -f -- "$published_r1"
    fi
    rm -rf -- "$work"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

if ! python3 "$repo_dir/detect_umi.py" --mode "$mode" --env "$env_file" \
    --r1 "$r1" --r2 "$r2" --out "$work/analysis" >/dev/null; then
    fail "umi-detect failed in $mode mode."
fi

# Read the structured argument array and preserve each regex argument verbatim.
python3 - "$work/analysis/report.json" > "$work/decision" <<'PY'
import json
import sys

with open(sys.argv[1], encoding='utf-8') as handle:
    report = json.load(handle)
layout = report['umi_layout']
decision = [layout['action'], layout['status'], layout['scheme_id'] or 'undetermined', report['mode']]
if layout['action'] == 'extract':
    decision.extend(report['umi_tools_pattern']['umi_tools_args'])
sys.stdout.buffer.write(('\0'.join(decision) + '\0').encode())
PY
mapfile -d '' -t decision < "$work/decision"

mkdir -- "$work/fastq"
staged_r1="$work/fastq/$name_r1"
staged_r2="$work/fastq/$name_r2"
printf 'UMI layout: %s. Scheme: %s. FASTQ action: %s. Mode used: %s.\n' \
    "${decision[1]}" "${decision[2]}" "${decision[0]}" "${decision[3]}" >&2
case "${decision[0]}" in
    extract)
        extractor=${UMI_TOOLS_EXE:-${UMI_TOOLS:-}}
        if [[ -z "$extractor" ]]; then
            # Read the configured extractor path in a subshell.
            extractor=$(
                source "$env_file" >/dev/null || exit 1
                if [[ -z "${UMI_TOOLS_EXE:-}" && "$env_file" != "$full_env" ]]; then
                    source "$full_env" >/dev/null || exit 1
                fi
                printf '%s' "${UMI_TOOLS_EXE:-}"
            ) || fail 'Cannot read the extractor configuration.'
            if [[ -z "$extractor" ]] || ! command -v -- "$extractor" >/dev/null; then
                extractor=umi-tools-rs
            fi
        fi
        command -v -- "$extractor" >/dev/null || fail "Cannot find umi-tools-rs executable: $extractor"
        printf 'Applying the inline UMI pattern to the full FASTQ pair.\n' >&2
        if ! "$extractor" extract "${decision[@]:4}" --ignore-read-pair-suffixes \
            --stdin "$r1" --read2-in "$r2" --stdout "$staged_r1" --read2-out "$staged_r2"; then
            fail 'umi-tools-rs extraction failed.'
        fi
        ;;
    copy)
        case "${decision[1]}" in
            header) printf 'Header UMI candidate detected. Copying the original FASTQs.\n' >&2 ;;
            unresolved) printf 'WARNING: UMI evidence without an extraction pattern. Copying the original FASTQs.\n' >&2 ;;
            not_detected) printf 'No extraction pattern found. Copying the original FASTQs.\n' >&2 ;;
        esac
        cp -- "$r1" "$staged_r1"
        cp -- "$r2" "$staged_r2"
        ;;
    *) fail 'Invalid decision from umi-detect report.' ;;
esac
[[ -f "$staged_r1" && -f "$staged_r2" ]] || fail 'The output pair is incomplete.'

# GNU mv may succeed without moving a file when --no-clobber skips it.
mkdir -p -- "$dir_out"
mv -nT -- "$staged_r1" "$output_r1"
[[ ! -e "$staged_r1" ]] || fail "Output already exists: $output_r1"
published_r1=$output_r1
mv -nT -- "$staged_r2" "$output_r2"
[[ ! -e "$staged_r2" ]] || fail "Output already exists: $output_r2"
published_r1=
printf '%s\n' "$output_r1" "$output_r2"
