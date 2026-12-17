#!/bin/bash

set -e

BUILD_TYPE=${BUILD_TYPE:-Release}

rm -f CMakeCache.txt
rm -rf CMakeFiles

rm -rf ./build_gnu && mkdir $_
cd build_gnu

# Resolve Spack HDF5 prefix dynamically (works in CI and local Spack envs)
if command -v spack >/dev/null 2>&1; then
  HDF5_DIR=$(spack location -i hdf5)
else
  HDF5_DIR="/home/21b/KORC/korc_gnu/.spack-env/view"
fi

export CC=/usr/bin/gcc-11
export CXX=/usr/bin/g++-11
export FC=/usr/bin/gfortran-11

SANITIZE_FLAG="OFF"
#if [ "$BUILD_TYPE" = "Debug" ]; then
#  SANITIZE_FLAG="ON"
#fi

cmake -DCMAKE_BUILD_TYPE:String=$BUILD_TYPE \
      -DCMAKE_PREFIX_PATH="$HDF5_DIR" \
      -DUSE_PSPLINE=ON \
      -DUSE_FIO=ON \
      -DSANITIZE_ADDRESS=$SANITIZE_FLAG \
      -DCMAKE_Fortran_FLAGS="-fconvert='big-endian' -fopenmp" \
      -DCMAKE_C_FLAGS="-fopenmp" \
      -DCMAKE_CXX_FLAGS="-fopenmp" \
      -DCMAKE_Fortran_FLAGS_DEBUG="-g3 -O0 -fcheck=bounds,mem,pointer -ffpe-trap='zero,overflow' -fbacktrace" \
      -DCMAKE_C_FLAGS_DEBUG="-g3 -O0" \
      -DCMAKE_CXX_FLAGS_DEBUG="-g3 -O0" \
      -DFIO_LIBRARIES="$PWD/../FIO/install/lib/libfusionio.a"  \
      -DFIO_INCLUDE_PATH="$PWD/../FIO/install/include"  \
      -DM3DC1_LIBRARIES="$PWD/../FIO/install/lib/libm3dc1.a;-L${HDF5_DIR}/lib;-Wl,-rpath,${HDF5_DIR}/lib;-lhdf5_fortran;-lhdf5;-lz;-ldl;-lm" \
      ../

make -j VERBOSE=1

cd ..

#ctest --output-on-failure 

#testexit=$?

#if [ $testexit -eq 0 ]
#then
#  exit 0
#else
#  exit 1
#fi