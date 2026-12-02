#!/bin/sh
# Builds libconforming_engine.so (Linux/macOS/MinGW) with g++ and OpenMP. On Windows use build_conforming.bat.
set -e
cd "$(dirname "$0")"
case "$(uname -s)" in
  Darwin) OUT=libconforming_engine.dylib; OMP="" ;;           # Apple clang: install libomp and add -Xpreprocessor -fopenmp -lomp
  MINGW*|MSYS*|CYGWIN*) OUT=conforming_engine.dll; OMP="-fopenmp" ;;
  *) OUT=libconforming_engine.so; OMP="-fopenmp" ;;
esac
g++ -O2 -std=c++14 -fPIC -shared $OMP -DVOROPP_VERBOSE=1 -o "$OUT" conforming_engine.cpp \
  voro/c_loops.cc voro/cell.cc voro/common.cc voro/container.cc voro/container_prd.cc voro/pre_container.cc \
  voro/unitcell.cc voro/v_base.cc voro/v_compute.cc voro/wall.cc
echo "Built $OUT"
