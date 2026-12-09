#!/bin/bash
set -e

BUILD_TYPE=${BUILD_TYPE:-Debug}

rm -rf ./build && mkdir -p ./build
cd ./build

# Resolve Spack HDF5 prefix dynamically (works in CI and local Spack envs)
if command -v spack >/dev/null 2>&1; then
  HDF5_DIR=$(spack location -i hdf5)
else
  HDF5_DIR="/home/21b/KORC/korc_gnu/.spack-env/view"
fi

cmake -DCMAKE_BUILD_TYPE:String=$BUILD_TYPE \
      -DCMAKE_PREFIX_PATH="$HDF5_DIR" \
      -DUSE_PSPLINE=ON \
      -DUSE_FIO=ON \
      -DKORC_TEST=OFF \
      -DCMAKE_Fortran_FLAGS="-fconvert='big-endian' -fopenmp" \
      -DCMAKE_C_FLAGS="-fopenmp" \
      -DCMAKE_CXX_FLAGS="-fopenmp" \
      -DCMAKE_Fortran_FLAGS_DEBUG="-g3 -O0 -fsanitize=address -fcheck=bounds,mem,pointer -ffpe-trap='zero,overflow' -fbacktrace" \
      -DCMAKE_C_FLAGS_DEBUG="-g3 -O0 -fsanitize=address" \
      -DCMAKE_CXX_FLAGS_DEBUG="-g3 -O0 -fsanitize=address" \
      -DCMAKE_EXE_LINKER_FLAGS_DEBUG="-fsanitize=address" \
      -DFIO_INCLUDE_PATH="$PWD/../FIO/install/include" \
      -DFIO_LIBRARIES="$PWD/../FIO/install/lib/libfusionio.a" \
      -DM3DC1_LIBRARIES="$PWD/../FIO/install/lib/libm3dc1.a;-L${HDF5_DIR}/lib;-Wl,-rpath,${HDF5_DIR}/lib;-lhdf5_fortran;-lhdf5;-lz;-ldl;-lm" \
      ../

make -j$(nproc) VERBOSE=1
