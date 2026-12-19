#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
compiler=g++
if [[ -x /opt/nbb-agent-env/bin/g++ ]]; then
    compiler=/opt/nbb-agent-env/bin/g++
fi
"$compiler" -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra -o loomfin main.cpp -l:libz.so.1
