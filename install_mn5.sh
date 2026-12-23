#!/bin/bash
# Build and install nekRS on MareNostrum 5 ACC (nvhpc 24.3, CUDA).
#   ./install_mn5.sh                 configure if needed, build, install
#   RECONFIGURE=1 ./install_mn5.sh   rerun cmake configure
#   NJ=16 ./install_mn5.sh           build jobs (default 32)
# The prefix comes from NRS_INSTALL_PREFIX, not NEKRS_HOME (often set in
# ~/.bashrc for another install).
set -e

SCRATCH=${SCRATCH:-/gpfs/scratch/bsc21/bsc021712}
PREFIX=${NRS_INSTALL_PREFIX:-$SCRATCH/.local/nekrs_v26_wm}
SRC_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD_DIR=${BUILD_DIR:-$SRC_DIR/build}
NJ=${NJ:-32}

# nvhpc by module where it loads (ACC login, compute nodes), else by path (GPP login)
NVH=/apps/ACC/NVIDIA-HPC-SDK/24.3/Linux_x86_64/24.3
module purge > /dev/null 2>&1 || true
if module load nvidia-hpc-sdk/24.3 > /dev/null 2>&1 && command -v nvc++ > /dev/null; then
  echo "toolchain: module nvidia-hpc-sdk/24.3"
else
  echo "toolchain: nvhpc 24.3 by path"
  export NVHPC=/apps/ACC/NVIDIA-HPC-SDK/24.3 NVHPC_ROOT=$NVH
  export PATH=$NVH/comm_libs/mpi/bin:$NVH/compilers/bin:$NVH/cuda/bin:/apps/GPP/CMAKE/3.30.5/bin:$PATH
  export LD_LIBRARY_PATH=$NVH/comm_libs/nvshmem/lib:$NVH/comm_libs/ucx/lib:$NVH/comm_libs/nccl/lib:$NVH/math_libs/lib64:$NVH/compilers/lib:$NVH/cuda/lib64:$LD_LIBRARY_PATH
fi
command -v cmake > /dev/null || export PATH=/apps/GPP/CMAKE/3.30.5/bin:$PATH
unset LDFLAGS
export CC=mpicc CXX=mpic++ FC=mpif77

echo "source : $SRC_DIR"
echo "build  : $BUILD_DIR"
echo "install: $PREFIX"

if [ -f "$BUILD_DIR/CMakeCache.txt" ] && [ -z "$RECONFIGURE" ]; then
  cached=$(grep "^CMAKE_INSTALL_PREFIX:" "$BUILD_DIR/CMakeCache.txt" | cut -d= -f2)
  if [ "$cached" != "$PREFIX" ]; then
    echo "ERROR: $BUILD_DIR was configured for $cached, not $PREFIX (use RECONFIGURE=1)" >&2
    exit 1
  fi
fi
if [ ! -f "$BUILD_DIR/CMakeCache.txt" ] || [ -n "$RECONFIGURE" ]; then
  cmake -S "$SRC_DIR" -B "$BUILD_DIR" -Wfatal-errors -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DENABLE_HYPRE_GPU=OFF -DENABLE_ADIOS=OFF
fi
cmake --build "$BUILD_DIR" --target install -j "$NJ"

echo
echo "installed in $PREFIX"
echo "  export NEKRS_HOME=$PREFIX; export PATH=\$NEKRS_HOME/bin:\$PATH"
