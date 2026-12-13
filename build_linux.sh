#!/usr/bin/env bash
set -euo pipefail

project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$project_dir"
env_dir="$project_dir/.venv-linux312"
ready_file="$env_dir/.virtualdelta4mc-ready"
system_deps=false
run_tests=false

usage() {
    cat <<'EOF'
Usage: bash build_linux.sh [--system-deps] [--test]

Build the Python 3.12 environment, install VirtualDelta4MC with OpenGATE
10.0.2 and its Geant4 bindings, and run a short Geant4 installation check.

  --system-deps  Install the Linux shared libraries listed in
                 linux/apt-packages.txt on Debian or Ubuntu using apt.
  --test         Also install pytest and run the synthetic regression tests.
EOF
}

for argument in "$@"; do
    case "$argument" in
        --system-deps) system_deps=true ;;
        --test) run_tests=true ;;
        -h|--help) usage; exit 0 ;;
        *) printf 'Unknown option: %s\n' "$argument" >&2; usage >&2; exit 2 ;;
    esac
done

if [[ $(uname -s) != Linux ]]; then
    printf 'This build script requires Linux.\n' >&2
    exit 1
fi

if "$system_deps"; then
    if ! command -v apt-get >/dev/null; then
        printf 'The --system-deps option requires apt-get. See README.md for other Linux distributions.\n' >&2
        exit 1
    fi
    admin=()
    if (( EUID != 0 )); then
        admin=(sudo)
    fi
    mapfile -t apt_packages < linux/apt-packages.txt
    "${admin[@]}" apt-get update
    if apt-cache show libglib2.0-0t64 >/dev/null 2>&1; then
        apt_packages+=(libglib2.0-0t64)
    else
        apt_packages+=(libglib2.0-0)
    fi
    "${admin[@]}" apt-get install -y --no-install-recommends "${apt_packages[@]}"
fi

if [[ -x "$project_dir/.tools/uv" ]]; then
    uv_bin="$project_dir/.tools/uv"
elif command -v uv >/dev/null; then
    uv_bin=$(command -v uv)
elif [[ -x "${HOME}/.local/bin/uv" ]]; then
    uv_bin="${HOME}/.local/bin/uv"
else
    if ! command -v curl >/dev/null; then
        printf 'Install curl or uv, or run bash build_linux.sh --system-deps on Debian/Ubuntu.\n' >&2
        exit 1
    fi
    mkdir -p "$project_dir/.tools"
    uv_installer=$(mktemp)
    trap 'rm -f -- "$uv_installer"' EXIT
    curl --fail --silent --show-error --location --retry 2 \
        https://astral.sh/uv/install.sh -o "$uv_installer"
    UV_UNMANAGED_INSTALL="$project_dir/.tools" sh "$uv_installer"
    uv_bin="$project_dir/.tools/uv"
fi

if [[ ! -x "$env_dir/bin/python" ]]; then
    if [[ -e "$env_dir" ]]; then
        printf 'The build directory %s exists and has no usable interpreter. Move it aside and rerun.\n' "$env_dir" >&2
        exit 1
    fi
    "$uv_bin" --no-config venv --python cpython@3.12 "$env_dir"
fi

python_bin="$env_dir/bin/python"
if ! "$python_bin" -c 'import sys; sys.exit(not (sys.prefix != sys.base_prefix and sys.implementation.name == "cpython" and sys.version_info[:2] == (3, 12)))'; then
    printf 'The build directory %s must contain a CPython 3.12 virtual environment. Move it aside and rerun.\n' "$env_dir" >&2
    exit 1
fi

rm -f -- "$ready_file"
"$python_bin" --version
extras=montecarlo
if "$run_tests"; then
    extras=montecarlo,test
fi
"$uv_bin" --no-config pip install --python "$python_bin" -e ".[$extras]"
"$uv_bin" --no-config pip check --python "$python_bin"
"$python_bin" -c 'import pydicom, SimpleITK, virtualdelta4mc.cli; from PySide6 import QtWidgets'

# Importing the pinned Gate runtime initializes its Geant4 physics datasets.
# This transport smoke test exercises dataset loading with a simple air world.
gate_tunables=${GLIBC_TUNABLES:-}
if [[ "$gate_tunables" != *glibc.rtld.optional_static_tls=* ]]; then
    gate_tunables="${gate_tunables:+$gate_tunables:}glibc.rtld.optional_static_tls=2000000"
fi
GLIBC_TUNABLES="$gate_tunables" "$python_bin" -u linux/check_install.py
if "$run_tests"; then
    "$python_bin" -m pytest -q
fi
"$uv_bin" --no-config pip freeze --python "$python_bin" > "$env_dir/installed-requirements.txt"
touch "$ready_file"
printf '\nBuild complete. Start VirtualDelta4MC with bash run_linux.sh\n'
