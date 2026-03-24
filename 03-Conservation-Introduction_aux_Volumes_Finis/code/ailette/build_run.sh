#!/usr/bin/env bash
set -euo pipefail

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/ailette.x

# pour compile sur mac
# clang++ -std=c++23 ailette.cpp -o ailette.x -I /opt/homebrew/Cellar/eigen/5.0.1/include/eigen3/ && ./ailette.x

