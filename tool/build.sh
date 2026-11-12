#!/usr/bin/env bash
# Build Mycelix.  Writes the binary into this directory (bin/mycelix).
# Pure C++17, no external libraries; takes a few seconds.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$here/bin"
CXX="${CXX:-g++}"
# No -march: the binary must run wherever it is built, and none of the hot
# loops benefit from newer ISA extensions.
"$CXX" -std=c++17 -O3 -funroll-loops -pthread \
    -o "$here/bin/mycelix" "$here/src/main.cpp"
echo "built $here/bin/mycelix"
