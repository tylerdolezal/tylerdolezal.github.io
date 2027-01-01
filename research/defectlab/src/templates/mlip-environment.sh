#!/bin/bash
# Source in preparation AND production. One shared user activation, no global
# package changes, no implicit environment substitution.
sf_mlip_environment() {
    local engine="$1" potential="${2:-mace}" phase="${3:-prepare}"
    local activation="${SIMSFORGE_ENV_FILE:-$HOME/software/lammps-python-env.sh}"
    if [[ -r "$activation" ]]; then
        source "$activation" || return 2
        echo "simsForge: using $activation"
    elif [[ -r "$HOME/.simsforge/simsForge.env" ]]; then
        source "$HOME/.simsforge/simsForge.env" || return 2
    fi
    if [[ -r ./site-setup.sh ]]; then source ./site-setup.sh || return 2; fi
    export CUDA_VISIBLE_DEVICES=""
    export OMP_NUM_THREADS="${SF_THREADS:-1}" MKL_NUM_THREADS="${SF_THREADS:-1}" OPENBLAS_NUM_THREADS="${SF_THREADS:-1}"
    command -v python3 >/dev/null || { echo 'No Python in the shared environment.' >&2; return 2; }
    source ./mlip-python-setup.sh || return 2
    sf_mlip_python "$engine" "$potential" "$phase" || return 2
    if [[ "$engine" != lammps ]]; then return 0; fi

    # Capture the launcher BEFORE loading any native dependencies; an Intel
    # toolchain module can put Hydra/mpiexec ahead of Open MPI on PATH.
    local launcher="${MACE_MPI_LAUNCHER:-$(command -v mpirun || true)}"
    [[ -n "$launcher" && -x "$launcher" && "$launcher" == /* ]] || {
        echo 'Native MACE needs an absolute MPI launcher from the shared activation.' >&2; return 2;
    }
    export MACE_MPI_LAUNCHER="$launcher"
    local prefix="${MACE_LAMMPS_PREFIX:-$HOME/software/lammps-mace-cpu}"
    local src="${MACE_LAMMPS_SRC:-$HOME/software/lammps-mace-src}"
    local pyroot="${MACE_LAMMPS_PYTHONPATH:-$src/python}"
    local libdir="${MACE_LAMMPS_LIBDIR:-}" suffix="${MACE_LAMMPS_NAME:-}" d
    local libname="liblammps${suffix:+_$suffix}.so"
    # Torch may be CUDA-linked even when simulation is CPU-only. Match toolkit
    # major/minor to torch.version.cuda; never assume a GPU or driver is needed.
    local cuda_ver
    cuda_ver=$(python3 -c 'import torch; print(torch.version.cuda or "")') || return 2
    if [[ -n "$cuda_ver" && "${MACE_CUDA_MODULE:-auto}" != none ]]; then
        if type module >/dev/null 2>&1; then
            local cuda_module="${MACE_CUDA_MODULE:-auto}"
            if [[ "$cuda_module" == auto ]]; then
                cuda_module=$( (module -t avail cuda 2>&1 || true) | awk -v v="$cuda_ver" '$1 ~ "^cuda/"v"([.]|$)" {print $1; exit}')
            fi
            if [[ -n "$cuda_module" ]]; then module load "$cuda_module" || return 2; fi
        fi
    fi
    # MKL headers belong to build-mace.sh, not runtime setup. In particular
    # do not load an Intel HPC developer stack merely because mkl.h is absent.
    if [[ -n "${MACE_MKL_ROOT:-}" ]]; then export MKLROOT="$MACE_MKL_ROOT"; fi
    if [[ -z "$libdir" ]]; then
        for d in "$prefix/lib" "$prefix/lib64" "${MACE_LAMMPS_BUILD:-$HOME/software/lammps-mace-build}"; do
            if [[ -r "$d/$libname" ]]; then libdir="$d"; break; fi
        done
    fi
    if [[ ! -r "$pyroot/lammps/__init__.py" || -z "$libdir" || ! -r "$libdir/$libname" ]]; then
        if [[ "$phase" == prepare && "${SIMSFORGE_ALLOW_NATIVE_BUILD:-0}" == 1 && -z "${MACE_LAMMPS_LIBDIR:-}" && -z "$suffix" ]]; then
            echo 'simsForge: native build explicitly enabled; running toolchain probe and pinned build.'
            SF_MLIP_ACTIVE=1 bash build-mace.sh --build || return 2
            for d in "$prefix/lib" "$prefix/lib64" "${MACE_LAMMPS_BUILD:-$HOME/software/lammps-mace-build}"; do
                if [[ -r "$d/$libname" ]]; then libdir="$d"; break; fi
            done
        fi
        [[ -r "$pyroot/lammps/__init__.py" && -n "$libdir" && -r "$libdir/$libname" ]] || {
            echo 'Native ML-MACE requires a matching wrapper and shared library. Searched lib, lib64 and build directory. Run bash build-mace.sh --check; if it passes, build in an allocation with bash build-mace.sh --build (or explicitly permit automatic build in site-setup.sh via SIMSFORGE_ALLOW_NATIVE_BUILD=1).' >&2; return 2;
        }
    fi
    local torchlib="${MACE_LIBTORCH_LIBDIR:-}"
    if [[ -z "$torchlib" ]]; then
        torchlib=$(python3 -c 'import pathlib,torch; print(pathlib.Path(torch.__file__).parent/"lib")') || return 2
    fi
    [[ -d "$torchlib" ]] || return 2
    export PYTHONPATH="$pyroot${PYTHONPATH:+:$PYTHONPATH}"
    local cuda_root="${CUDA_HOME:-${CUDA_ROOT:-}}"
    if [[ -z "$cuda_root" ]] && command -v nvcc >/dev/null 2>&1; then
        cuda_root=$(dirname "$(dirname "$(command -v nvcc)")")
    fi
    if [[ -n "$cuda_ver" && -d "$cuda_root/lib64" ]]; then
        export LD_LIBRARY_PATH="$cuda_root/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    fi
    export LD_LIBRARY_PATH="$libdir:$torchlib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    for d in "${MKLROOT:-/nonexistent}/lib" "${MKLROOT:-/nonexistent}/lib/intel64"; do
        [[ ! -d "$d" ]] || export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:$d"
    done
    # If a real MKL runtime dependency is unresolved, discover its library
    # root in a subshell, never import the Intel MPI module environment.
    if ldd "$libdir/$libname" 2>/dev/null | grep -E 'libmkl[^ ]* => not found' >/dev/null && type module >/dev/null 2>&1; then
        local m candidate
        while IFS= read -r m; do
            candidate=$( (module load "$m" >/dev/null 2>&1 && printf '%s' "${MKLROOT:-}") ) || continue
            if [[ -n "$candidate" && -d "$candidate" ]]; then
                for d in "$candidate/lib" "$candidate/lib/intel64"; do
                    [[ ! -d "$d" ]] || export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:$d"
                done
                break
            fi
        done < <((module -t avail 2>&1 || true) | awk '$1 ~ /^(intel-hpc|intel|mkl|oneapi)\/[A-Za-z0-9_.+-]+$/ {print $1}')
    fi
    export MACE_EXPECTED_LIBRARY="$(realpath "$libdir/$libname")"
    export MACE_EXPECTED_PYROOT="$(realpath "$pyroot")" MACE_LAMMPS_NAME="$suffix"
    export MACE_LAMMPS_SOURCE_COMMIT="$(git -C "$src" rev-parse HEAD 2>/dev/null || echo unknown)"
    # Runtime identity is rechecked after every module and path change.
    source ./native-mpi-runtime.sh || return 2
    sf_native_mpi_runtime "$phase" "$prefix" || return 2
    echo "simsForge: native library $MACE_EXPECTED_LIBRARY; wrapper $MACE_EXPECTED_PYROOT"
}
