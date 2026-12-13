#!/usr/bin/env bash
set -euo pipefail

project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
env_dir="$project_dir/.venv-linux312"
python_bin="$env_dir/bin/python"

if [[ "${1:-}" == "--help" || "${1:-}" == "-h" ]]; then
    printf 'Usage: bash run_linux.sh [--cli COMMAND ... | --gate-info]\n'
    exit 0
fi

if [[ ! -x "$python_bin" || ! -f "$env_dir/.virtualdelta4mc-ready" ]]; then
    printf 'Complete setup with bash "%s/build_linux.sh" first.\n' "$project_dir" >&2
    exit 1
fi

case "${1:-}" in
    --cli) shift; exec "$python_bin" -m virtualdelta4mc.cli "$@" ;;
    --gate-info)
        shift
        if [[ "${GLIBC_TUNABLES:-}" != *glibc.rtld.optional_static_tls=* ]]; then
            export GLIBC_TUNABLES="${GLIBC_TUNABLES:+$GLIBC_TUNABLES:}glibc.rtld.optional_static_tls=2000000"
        fi
        exec "$env_dir/bin/opengate_info" "$@"
        ;;
    "") exec "$python_bin" -m virtualdelta4mc.gui ;;
    *) printf 'Use --cli for command-line arguments. See bash run_linux.sh --help.\n' >&2; exit 2 ;;
esac
