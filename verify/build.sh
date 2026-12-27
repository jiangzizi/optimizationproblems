#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "$(uname -s)" in
    Darwin) compiler=${CXX:-clang++}; use_omp=${OPENMP:-0} ;;
    *) compiler=${CXX:-g++}; use_omp=${OPENMP:-1} ;;
esac
set -- -O3 -std=c++17 -Wall -Wextra
if [ "$use_omp" = 1 ]; then set -- "$@" -fopenmp; fi
target=./ntt.build.$$
trap 'rm -f "$target"' EXIT
"$compiler" "$@" ntt.cpp -o "$target"
mv "$target" ./ntt
