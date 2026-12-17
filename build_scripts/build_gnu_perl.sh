#!/bin/bash

module swap gpu cpu
GCC_LIB_DIR=$(dirname $(gfortran -print-file-name=libgomp.so.1))

BUILD_TYPE=RelWithDebInfo

rm -f CMakeCache.txt
rm -rf CMakeFiles

rm -rf ./build_gnu && mkdir $_
cd build_gnu

#export FC=/usr/bin/gfortran-11

cmake -DCMAKE_BUILD_TYPE:String=$BUILD_TYPE \
      -DUSE_PSPLINE=ON \
      -DUSE_FIO=ON \
      -DKORC_TEST=OFF \
      -DCMAKE_Fortran_FLAGS="-fconvert='big-endian' -fopenmp" \
      -DCMAKE_C_FLAGS="-fopenmp" \
      -DCMAKE_CXX_FLAGS="-fopenmp" \
      -DCMAKE_EXE_LINKER_FLAGS="-Wl,-rpath,${GCC_LIB_DIR} -Wl,--no-as-needed -lgomp" \
      -DCMAKE_Fortran_FLAGS_DEBUG="-g3 -O0 -fsanitize=address -fcheck=bounds,mem,pointer -ffpe-trap='zero,overflow' -fbacktrace" \
      -DCMAKE_C_FLAGS_DEBUG="-g3 -O0 -fsanitize=address" \
      -DCMAKE_CXX_FLAGS_DEBUG="-g3 -O0 -fsanitize=address" \
      -DCMAKE_EXE_LINKER_FLAGS_DEBUG="-fsanitize=address" \
      -DFIO_LIBRARIES=/global/cfs/cdirs/m3236/build_FIO_6_2026/KORC/FIO/install_gnu/lib/libfusionio.a  \
      -DFIO_INCLUDE_PATH=/global/cfs/cdirs/m3236/build_FIO_6_2026/KORC/FIO/install_gnu/include  \
      -DM3DC1_LIBRARIES="/global/cfs/cdirs/m3236/build_FIO_6_2026/KORC/FIO/install_gnu/lib/libm3dc1.a;-lhdf5_fortran;-lz;-ldl;-lm" \
      ../

make -j VERBOSE=1

#ctest --output-on-failure 

#testexit=$?

#if [ $testexit -eq 0 ]
#then
#  exit 0
#else
#  exit 1
#fi