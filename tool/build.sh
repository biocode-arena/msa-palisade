#!/bin/sh
# Compile the aligner into the copied align/ directory.
set -e
d=$(cd "$(dirname "$0")" && pwd)
cd "$d"

CXX=${CXX:-g++}
command -v "$CXX" >/dev/null 2>&1 || CXX=c++

# -march=native is a nice-to-have; fall back if the compiler rejects it.
if "$CXX" -O2 -std=c++17 -fopenmp -march=native -funroll-loops \
        -o msa msa.cpp 2>/dev/null; then
    :
elif "$CXX" -O2 -std=c++17 -fopenmp -funroll-loops -o msa msa.cpp 2>/dev/null; then
    :
else
    "$CXX" -O2 -std=c++17 -o msa msa.cpp
fi
chmod +x msa
