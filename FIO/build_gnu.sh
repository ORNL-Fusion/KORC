#!/bin/bash
set -e

BUILD_TYPE=${BUILD_TYPE:-Release}

rm -rf install build
mkdir install build
cd build

export CC=/usr/bin/gcc-11
export CXX=/usr/bin/g++-11
export FC=/usr/bin/gfortran-11

if command -v spack >/dev/null 2>&1; then
  HDF5_DIR=$(spack location -i hdf5)
else
  HDF5_DIR="/home/21b/KORC/korc_gnu/.spack-env/view"
fi

cmake ../ \
  -DCMAKE_BUILD_TYPE:String=$BUILD_TYPE \
  -DCMAKE_INSTALL_PREFIX="$PWD/../install" \
  -DCMAKE_PREFIX_PATH="$HDF5_DIR" \
  -DCMAKE_Fortran_FLAGS="-fconvert='big-endian' -fopenmp" \
  -DCMAKE_C_FLAGS="-fopenmp" \
  -DCMAKE_CXX_FLAGS="-fopenmp" \
  -DCMAKE_Fortran_FLAGS_DEBUG="-g3 -O0 -fsanitize=address -ffpe-trap='zero,overflow' -ffpe-summary='all' -fbacktrace" \
  -DCMAKE_C_FLAGS_DEBUG="-g3 -O0 -fsanitize=address" \
  -DCMAKE_CXX_FLAGS_DEBUG="-g3 -O0 -fsanitize=address"

make -j VERBOSE=1
make install
