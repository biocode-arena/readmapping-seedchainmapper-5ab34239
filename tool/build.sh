#!/bin/sh
set -e
cd "$(dirname "$0")"
CXX="${CXX:-g++}"
"$CXX" -O3 -std=c++17 -pthread -o mapper_bin src/mapper.cpp
