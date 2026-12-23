#!/bin/bash
set -eu
cd "$(dirname "$0")"
build=../../../build/direct
mkdir -p "$build"
for app in tests experiment blocks; do
    g++ -O3 -march=native -std=c++17 -Wall -Wextra "$app.cpp" -o "$build/$app"
done
"$build/tests"
mode=${1:-full}
graphs=../../../../instance/DIMACS
{
    for args in 'adjnoun 17 2' 'dolphins 1 3' 'polbooks 67 4' 'football 8 2' 'jazz 189 2'; do
        set -- $args
        "$build/blocks" "$graphs/$1.txt" "$2" "$3" 2 3 4 5 6 8 10 12 15
    done
} > "$build/blocks.txt"
cmp blocks.txt "$build/blocks.txt"
python3 certificates.py
if [[ "$mode" != "quick" ]]; then
    "$build/experiment" "$graphs"/{adjnoun,dolphins,football,jazz,karate,lesmis,polbooks}.txt > "$build/direct.csv"
    cmp direct.csv "$build/direct.csv"
fi
python3 summary.py
