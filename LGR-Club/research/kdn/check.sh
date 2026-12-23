#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
make
g++ -O3 -std=c++17 research/kdn/exhaustive.cpp -o build/bin/kdn_exhaustive
g++ -O3 -std=c++17 tests/kdn_bfs.cpp -o build/bin/test_bfs
for mode in batch cone; do
    export LGR_KDN=$mode
    echo "$mode"
    build/bin/kdn_exhaustive
    build/bin/test_bfs
    python3 tests/check_kdn_solver.py
    python3 tests/check_large_k_solver.py
done
g++ -O3 -std=c++17 -mavx2 -mbmi -mbmi2 -mpopcnt -mlzcnt tests/search_index.cpp -o build/bin/search_index
build/bin/search_index
