#!/bin/sh
set -eu
case "$(uname -s)" in
    Darwin) "${CXX:-clang++}" -std=c++17 -O3 ../verify/square.cpp -L/opt/homebrew/lib -lgmp -o square ;;
    Linux) "${CXX:-g++}" -std=c++17 -O3 ../verify/square.cpp -l:libgmp.so.10 -o square ;;
    *) exit 2 ;;
esac
