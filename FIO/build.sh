#!/bin/bash

BUILD_TYPE=Debug

rm -rf install/
mkdir install

rm -rf build/
mkdir build
cd build

rm -f CMakeCache.txt
rm -rf CMakeFiles

cmake ../ -DCMAKE_BUILD_TYPE:String=$BUILD_TYPE                                          \
  -DCMAKE_INSTALL_PREFIX="$PWD/../install" \
  -DCMAKE_PREFIX_PATH=$MPICH_DIR \
  -DCMAKE_Fortran_FLAGS="-malign-double -fconvert='big-endian' -fopenmp" \
  -DCMAKE_C_FLAGS="-malign-double"  \
  -DCMAKE_CXX_FLAGS="-malign-double" \
  -DCMAKE_Fortran_FLAGS_DEBUG="-g3 -ffpe-trap='zero,overflow' -ffpe-summary='all'  -fbacktrace" \
  -DCMAKE_C_FLAGS_DEBUG="-g3" \
  -DCMAKE_CXX_FLAGS_DEBUG="-g3" \

make -j VERBOSE=1

make install
