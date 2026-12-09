#!/usr/bin/env bash
# ==============================================================================
# One-Go Relativistic Physics & Numerical Relativity Installer
# Covers:
#   - C++20 Relativistic Structures (4-vectors, Lorentz, Schwarzschild/Kerr Geodesics, ADM 3+1)
#   - Python GR & NR Toolkits (EinsteinPy, NRPy+, Kuibit, Astropy, SymPy)
#   - Optional Einstein Toolkit (GetComponents ET_2026_05) & Cactus System Deps
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/config/relativity_env.conf"

VENV_DIR=".venv-relativity"
CONDA_ENV=""
PYTHON_BIN="python3"
INSTALLER_MODE="auto"
INSTALL_SYSTEM_DEPS=false
CPP_BUILD_TYPE="release"
BUILD_CPP_SUITE=true
WITH_EINSTEIN_TOOLKIT=false
ET_RELEASE="ET_2026_05"
LOG_DIR="logs"
LOG_FILE=""
DRY_RUN=false
VERIFY_ONLY=false

usage() {
    cat <<EOF
Usage: $(basename "$0") [OPTIONS]

Options:
  --config FILE             Load defaults from config file
  --venv DIR                Virtual environment path (default: .venv-relativity)
  --conda NAME              Use/create Conda environment instead of venv
  --system-deps             Install Cactus/NR OS deps (GSL, OpenMPI, HDF5, FFTW3, Eigen3)
  --with-einstein-toolkit   Fetch Einstein Toolkit (${ET_RELEASE}) via GetComponents
  --cpp-preset NAME         CMake preset: release | debug-asan (default: release)
  --no-cpp-build            Skip building C++20 relativistic library & tests
  --dry-run                 Print resolved configuration and exit
  --verify-only             Run scripts/verify_relativity_stack.py only
  -h, --help                Show this help message
EOF
}

ARGS=("$@")
for ((i=0; i<${#ARGS[@]}; i++)); do
    if [[ "${ARGS[$i]}" == "--config" && $((i+1)) -lt ${#ARGS[@]} ]]; then
        CONFIG_FILE="${ARGS[$((i+1))]}"
    fi
done
[[ -f "$CONFIG_FILE" ]] && source "$CONFIG_FILE"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)                CONFIG_FILE="$2"; shift 2 ;;
        --venv)                  VENV_DIR="$2"; shift 2 ;;
        --conda)                 CONDA_ENV="$2"; shift 2 ;;
        --system-deps)           INSTALL_SYSTEM_DEPS=true; shift ;;
        --with-einstein-toolkit) WITH_EINSTEIN_TOOLKIT=true; shift ;;
        --cpp-preset)            CPP_BUILD_TYPE="$2"; shift 2 ;;
        --no-cpp-build)          BUILD_CPP_SUITE=false; shift ;;
        --dry-run)               DRY_RUN=true; shift ;;
        --verify-only)           VERIFY_ONLY=true; shift ;;
        -h|--help)               usage; exit 0 ;;
        *)                       echo "Unknown option: $1" >&2; usage; exit 1 ;;
    esac
done

mkdir -p "${SCRIPT_DIR}/${LOG_DIR}"
LOG_FILE="${LOG_FILE:-${SCRIPT_DIR}/${LOG_DIR}/relativity_install_$(date +%Y%m%d_%H%M%S).log}"
if [[ "$DRY_RUN" == false ]]; then
    exec > >(tee -a "$LOG_FILE") 2>&1
fi

log()  { printf "\n\033[1;34m==>\033[0m \033[1m%s\033[0m\n" "$*"; }
warn() { printf "\033[1;33m[WARN]\033[0m %s\n" "$*"; }

if [[ "$DRY_RUN" == true ]]; then
    cat <<EOF
[DRY RUN] Relativistic Physics Stack Configuration:
  Env Mode:         $( [[ -n "$CONDA_ENV" ]] && echo "conda (${CONDA_ENV})" || echo "venv (${VENV_DIR})" )
  System Deps:      ${INSTALL_SYSTEM_DEPS}
  Einstein Toolkit: ${WITH_EINSTEIN_TOOLKIT} (${ET_RELEASE})
  C++ CMake Preset: ${CPP_BUILD_TYPE} (build=${BUILD_CPP_SUITE})
  Log File:         ${LOG_FILE}
EOF
    exit 0
fi

install_system_deps() {
    log "Installing Cactus / Numerical Relativity OS dependencies..."
    if command -v apt-get >/dev/null 2>&1; then
        sudo apt-get update
        sudo apt-get install -y --no-install-recommends \
            build-essential cmake ninja-build gfortran pkg-config git curl subversion \
            numactl libhwloc-dev libgsl-dev libfftw3-dev liblapack-dev \
            libopenmpi-dev libhdf5-dev libhdf5-openmpi-dev libeigen3-dev
    elif command -v brew >/dev/null 2>&1; then
        brew install cmake ninja gcc gsl fftw open-mpi hdf5 eigen
    else
        warn "Unsupported OS package manager. Install GSL, FFTW3, OpenMPI, HDF5, and Eigen3 manually."
    fi
}

fetch_einstein_toolkit() {
    log "Fetching Einstein Toolkit (${ET_RELEASE}) via GetComponents..."
    mkdir -p "${SCRIPT_DIR}/external"
    cd "${SCRIPT_DIR}/external"
    curl -kLO "https://raw.githubusercontent.com/gridaphobe/CRL/${ET_RELEASE}/GetComponents"
    chmod a+x GetComponents
    ./GetComponents --shallow "https://bitbucket.org/einsteintoolkit/manifest/raw/${ET_RELEASE}/einsteintoolkit.th"
    cd "${SCRIPT_DIR}"
}

if [[ "$VERIFY_ONLY" == false ]]; then
    [[ "$INSTALL_SYSTEM_DEPS" == true ]] && install_system_deps
    [[ "$WITH_EINSTEIN_TOOLKIT" == true ]] && fetch_einstein_toolkit
fi

if [[ -n "$CONDA_ENV" ]]; then
    CONDA_BIN=$(command -v mamba || command -v conda)
    if [[ "$VERIFY_ONLY" == false ]] && ! "$CONDA_BIN" env list | awk '{print $1}' | grep -qx "$CONDA_ENV"; then
        "$CONDA_BIN" create -y -n "$CONDA_ENV" python=3.11
    fi
    eval "$(conda shell.bash hook)"
    conda activate "$CONDA_ENV"
else
    if [[ "$VERIFY_ONLY" == false && ! -d "$VENV_DIR" ]]; then
        log "Creating virtual environment at ${VENV_DIR}..."
        "$PYTHON_BIN" -m venv "$VENV_DIR"
    fi
    # shellcheck disable=SC1091
    source "${VENV_DIR}/bin/activate"
fi

if [[ "$VERIFY_ONLY" == false ]]; then
    if [[ "$INSTALLER_MODE" == "uv" ]] || { [[ "$INSTALLER_MODE" == "auto" ]] && command -v uv >/dev/null 2>&1; }; then
        uv pip install -r "${SCRIPT_DIR}/requirements.txt"
    else
        python -m pip install --upgrade pip setuptools wheel
        python -m pip install -r "${SCRIPT_DIR}/requirements.txt"
    fi

    if [[ "$BUILD_CPP_SUITE" == true ]] && command -v cmake >/dev/null 2>&1; then
        log "Configuring & building C++20 relativistic library (preset: ${CPP_BUILD_TYPE})..."
        cmake -S "${SCRIPT_DIR}/cpp" --preset "${CPP_BUILD_TYPE}"
        cmake --build --preset "${CPP_BUILD_TYPE}" -j
        ctest --preset "${CPP_BUILD_TYPE}" --output-on-failure
    fi
fi

log "Running Relativistic Physics Stack verification..."
python "${SCRIPT_DIR}/scripts/verify_relativity_stack.py"
log "Done! Log saved to: ${LOG_FILE}"
