#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p ../../build/sparse
g++ -std=c++17 -O3 -march=native -Wall -Wextra sparse.cpp -o ../../build/sparse/sparse
