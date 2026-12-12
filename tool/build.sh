#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -march=native -std=c++20 -fopenmp -DNDEBUG main.cpp -o crown
