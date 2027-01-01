#!/bin/bash
# CPU ML-MACE build preflight; no build until explicitly approved.
# Designed for a Linux HPC compute allocation, not a login node.
set -eo pipefail
cd "$(dirname "$0")"
mode="${1:---check}"
[[ "$mode" == --check || "$mode" == --build ]] || { echo 'Usage: bash build-mace.sh [--check|--build]' >&2; exit 2; }
activation="${SIMSFORGE_ENV_FILE:-$HOME/software/lammps-python-env.sh}"
if [[ "${SF_MLIP_ACTIVE:-0}" != 1 ]]; then
 [[ ! -r "$activation" ]] || source "$activation"
 [[ ! -r ./site-setup.sh ]] || source ./site-setup.sh
fi
if ! type module >/dev/null 2>&1; then
 for init in /etc/profile.d/modules.sh /etc/profile.d/lmod.sh /usr/share/lmod/lmod/init/bash /usr/share/Modules/init/bash; do
   [[ ! -r "$init" ]] || source "$init"
   type module >/dev/null 2>&1 && break
 done
fi
if ! command -v cmake >/dev/null && type module >/dev/null 2>&1; then
 for m in $( (module -t avail cmake 2>&1 || true) | awk '$1 ~ /^cmake\/3\.[0-9.]+$/ {print $1}'); do
   module load "$m" && command -v cmake >/dev/null && break
 done
fi
for tool in python3 cmake git mpicc mpicxx mpirun; do
 command -v "$tool" >/dev/null || { echo "Missing $tool: load site module or configure environment." >&2; exit 2; }
done
# Capture the active MPI toolchain before loading CUDA/MKL SDK modules.
mpi_cc=$(command -v mpicc)
mpi_cxx=$(command -v mpicxx)
mpi_launcher=${MACE_MPI_LAUNCHER:-$(command -v mpirun)}
[[ "$(dirname "$mpi_cc")" == "$(dirname "$mpi_cxx")" && "$(dirname "$mpi_cc")" == "$(dirname "$mpi_launcher")" ]] || { echo 'MPI compiler and launcher directories do not match.' >&2; exit 2; }
mpi_info="$(dirname "$mpi_launcher")/ompi_info"
mpi_compiler_before=$("$mpi_cxx" --version)
mpi_command_before=$("$mpi_cxx" --showme:command)
[[ -x "$mpi_info" ]] && [[ "$("$mpi_launcher" --version)" == *"Open MPI"* ]] || { echo 'Native CPU build currently certifies Open MPI; select a matching shared activation.' >&2; exit 2; }
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=1
torch_prefix=$(python3 -c 'import torch; print(torch.utils.cmake_prefix_path)')
cuda_version=$(python3 -c 'import torch; print(torch.version.cuda or "")')
python3 - <<'PY'
import torch, pathlib, sys
p=pathlib.Path(torch.__file__).parent
assert torch.compiled_with_cxx11_abi(), 'Native build requires matching CXX11 ABI'
for f in ('include/torch/csrc/api/include/torch/torch.h','include/torch/script.h','lib/libtorch_cpu.so','lib/libc10.so'):
    assert (p/f).is_file(), f'Missing {p/f}'
print('Python',sys.version.split()[0], 'Torch',torch.__version__, 'CUDA',torch.version.cuda)
PY
args=()
if [[ -n "$cuda_version" ]]; then
 if type module >/dev/null 2>&1; then
  selected="${MACE_CUDA_MODULE:-auto}"
  if [[ "$selected" == auto ]]; then selected=$( (module -t avail cuda 2>&1 || true) | awk -v v="$cuda_version" '$1 ~ "^cuda/"v"([.]|$)" {print $1; exit}'); fi
  if [[ -n "$selected" && "$selected" != none ]]; then module load "$selected"; fi
 fi
 command -v nvcc >/dev/null || { echo "Torch is CUDA-linked ($cuda_version): its matching toolkit is required even for CPU ML-MACE. nvcc not found." >&2; exit 2; }
 cuda_root=$(dirname "$(dirname "$(command -v nvcc)")")
 nvcc --version | grep -F "release $cuda_version" || { echo 'CUDA toolkit does not match Torch.' >&2; exit 2; }
 export TORCH_CUDA_ARCH_LIST="${TORCH_CUDA_ARCH_LIST:-8.0}"
 args+=("-DCUDAToolkit_ROOT=$cuda_root")
fi
if [[ -n "${MACE_MKL_ROOT:-}" ]]; then export MKLROOT="$MACE_MKL_ROOT"; fi
if [[ ! -r "${MKLROOT:-/nonexistent}/include/mkl.h" ]] && type module >/dev/null 2>&1; then
 while IFS= read -r m; do
  [[ -n "$m" ]] || continue
  if (module load "$m" >/dev/null 2>&1 && [[ -r "${MKLROOT:-/nonexistent}/include/mkl.h" ]]); then module load "$m"; break; fi
 done < <((module -t avail 2>&1 || true) | awk '$1 ~ /^(intel-hpc|intel|mkl|oneapi)\/[A-Za-z0-9_.+-]+$/ {print $1}')
fi
if [[ -r "${MKLROOT:-/nonexistent}/include/mkl.h" ]]; then
 args+=("-DMKL_INCLUDE_DIR=$MKLROOT/include" "-DMKL_ROOT=$MKLROOT")
 echo "MKLROOT=$MKLROOT"
fi
# Restore the original wrapper/launcher search path after SDK module loads.
# This avoids Intel's MPI wrappers shadowing the compiler selected above.
export PATH="$(dirname "$mpi_launcher"):$PATH"
[[ "$("$mpi_cxx" --version)" == "$mpi_compiler_before" && "$("$mpi_cxx" --showme:command)" == "$mpi_command_before" ]] || { echo "MPI compiler changed after SDK module load; restore matching GCC/MPI modules." >&2; exit 2; }
mpi_libdir=$("$mpi_info" --path libdir --parsable | awk -F: '$1=="path" && $2=="libdir" {sub(/^path:libdir:/,""); print; exit}')
[[ -d "$mpi_libdir" ]] || { echo 'Cannot resolve MPI library directory.' >&2; exit 2; }
export LD_LIBRARY_PATH="$mpi_libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
# Reproduce the real CMake imported-target generation, not just a header check.
mkdir -p logging
probe=$(mktemp -d)
trap 'rm -rf "$probe"' EXIT
cat > "$probe/CMakeLists.txt" <<'CMAKE'
cmake_minimum_required(VERSION 3.18)
project(simsForgeTorchProbe LANGUAGES CXX)
find_package(Torch REQUIRED)
add_executable(probe main.cpp)
target_link_libraries(probe PRIVATE "${TORCH_LIBRARIES}")
CMAKE
cat > "$probe/main.cpp" <<'CPP'
#include <torch/torch.h>
int main(){return torch::ones({2}).sum().item<int>()==2 ? 0 : 1;}
CPP
cmake -S "$probe" -B "$probe/build" "-DCMAKE_PREFIX_PATH=$torch_prefix" "-DCMAKE_CXX_COMPILER=$mpi_cxx" -DCMAKE_CXX_STANDARD=20 "${args[@]}" > logging/mace-toolchain.log 2>&1 || {
 echo 'Torch CMake generate failed. Inspect logging/mace-toolchain.log (MKL_INCLUDE_DIR-NOTFOUND means the MKL SDK headers are missing).' >&2; exit 2;
}
cmake --build "$probe/build" --parallel 1 >> logging/mace-toolchain.log 2>&1 || { echo 'Torch C++ ABI/link probe failed. See logging/mace-toolchain.log.' >&2; exit 2; }
"$probe/build/probe" >> logging/mace-toolchain.log 2>&1 || { echo 'Torch CPU link/runtime probe failed.' >&2; exit 2; }
echo 'Torch C++/MPI compiler probe passed.'
if [[ "$mode" == --check ]]; then exit 0; fi
[[ -n "${SLURM_JOB_ID:-}${PBS_JOBID:-}" || "${SIMSFORGE_LOCAL_BUILD:-}" == 1 ]] || { echo 'Run --build in a compute allocation (or explicitly set SIMSFORGE_LOCAL_BUILD=1 for local workstation).' >&2; exit 2; }
src="${MACE_LAMMPS_SRC:-$HOME/software/lammps-mace-src}"
prefix="${MACE_LAMMPS_PREFIX:-$HOME/software/lammps-mace-cpu}"
build="${MACE_LAMMPS_BUILD:-$HOME/software/lammps-mace-build}"
commit=4d222cb3ee2a6b14083c778968497bf9e0efc4b4
mkdir -p "$(dirname "$src")"
if [[ ! -d "$src/.git" ]]; then
 [[ ! -e "$src" ]] || { echo "Refusing to replace $src" >&2; exit 2; }
 git clone --branch mace --single-branch https://github.com/ACEsuit/lammps.git "$src"
 git -C "$src" checkout --detach "$commit"
fi
[[ "$(git -C "$src" rev-parse HEAD)" == "$commit" ]] || { echo 'Existing MACE source is not the validated commit; use a separate source path.' >&2; exit 2; }
[[ -z "$(git -C "$src" status --porcelain)" ]] || { echo 'Source tree has changes; use a clean validated checkout.' >&2; exit 2; }
[[ -f "$src/src/ML-MACE/pair_mace.cpp" ]] || exit 2
[[ ! -e "$prefix/lib/liblammps.so" && ! -e "$prefix/lib64/liblammps.so" ]] || { echo 'Existing native library found; do not overwrite. Select a new prefix.' >&2; exit 2; }
# Reuse failed build directories only if CMake confirms this configuration.
cmake -S "$src/cmake" -B "$build" -DCMAKE_BUILD_TYPE=Release "-DCMAKE_INSTALL_PREFIX=$prefix" "-DCMAKE_PREFIX_PATH=$torch_prefix" \
 "-DCMAKE_C_COMPILER=$mpi_cc" "-DCMAKE_CXX_COMPILER=$mpi_cxx" -DCMAKE_CXX_STANDARD=20 \
 -DBUILD_MPI=ON -DBUILD_SHARED_LIBS=ON -DPKG_ML-MACE=ON -DPKG_MANYBODY=ON "${args[@]}" > logging/mace-build.log 2>&1
cmake --build "$build" --parallel "${SLURM_CPUS_PER_TASK:-2}" >> logging/mace-build.log 2>&1
cmake --install "$build" >> logging/mace-build.log 2>&1
echo 'Native installation built; rerun actual model preflight. Compilation alone is not certification.'
