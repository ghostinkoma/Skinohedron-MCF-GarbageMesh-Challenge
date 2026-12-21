#!/bin/sh
# CPU-only checks for train_core.cu (no GPU needed). Requires g++ with C++20.
set -e
cd "$(dirname "$0")"
out=${TMPDIR:-/tmp}/train_core_tests
mkdir -p "$out"

echo "== gradient check (CPU path, double precision)"
sed -E 's/\bfloat\b/double/g; s/\b(tanh|exp|log|sqrt|pow|cos|fmax|fmin)f\b/\1/g' \
    ../src/train_core.cu > "$out/train_core_double.cu"
cp test_gradcheck.cpp "$out/"
g++ -O1 -std=c++20 -x c++ "$out/test_gradcheck.cpp" -o "$out/gradcheck"
"$out/gradcheck"

echo "== CUDA path (emulated) vs CPU path"
g++ -O1 -std=c++20 -pthread -DCUDA_EMU -include cuda_emu.h -x c++ test_gpu_emu.cpp -o "$out/gpu_emu"
"$out/gpu_emu"

echo "== plain CPU build"
g++ -O2 -fopenmp -Wall -x c++ ../src/train_core.cu -o "$out/train_core" 2>&1 | grep -v "^$" || true
test -x "$out/train_core" && echo "OK"
