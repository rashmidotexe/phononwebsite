#!/bin/sh
set -eu

ROOT="$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

# MacPorts (llvm-22, eigen3) or Homebrew (emscripten brings its own LLVM)
if [ -z "${EM_LLVM_ROOT:-}" ] && [ -d /opt/local/libexec/llvm-22/bin ]; then
  EM_LLVM_ROOT=/opt/local/libexec/llvm-22/bin
  export EM_LLVM_ROOT
fi
EIGEN_INCLUDE="${EIGEN_INCLUDE:-}"
for dir in /opt/local/include/eigen3 /opt/homebrew/include/eigen3 /usr/local/include/eigen3; do
  if [ -z "$EIGEN_INCLUDE" ] && [ -d "$dir" ]; then
    EIGEN_INCLUDE="$dir"
  fi
done

mkdir -p src

# two builds: with WebAssembly SIMD (about 1.5 times faster; Chrome 91, Firefox 89,
# Safari 16.4 and later) and without, for older browsers (eigenwasm.js picks one)
build() {
  output="$1"
  shift
  em++ wasm/eigen_solver.cpp \
    -O3 \
    -DNDEBUG \
    -std=c++17 \
    -I"$EIGEN_INCLUDE" \
    "$@" \
    -sMODULARIZE=1 \
    -sEXPORT_ES6=1 \
    -sSINGLE_FILE=1 \
    -sWASM_ASYNC_COMPILATION=0 \
    -sALLOW_MEMORY_GROWTH=1 \
    -sSTACK_SIZE=2097152 \
    -sENVIRONMENT=web,node \
    -sEXPORTED_FUNCTIONS=_solve_hermitian_eigen,_solve_hermitian_eigenvalues,_matrix_buffer,_solve_buffer_eigenvalues,_rank_columns_buffer,_rank_sum_buffer,_hermitian_rank_update,_malloc,_free \
    -sEXPORTED_RUNTIME_METHODS=cwrap,getValue,setValue,HEAPF64 \
    -o "$output"
}

build src/eigen_solver.generated.mjs
# Eigen's SSE code paths, which emscripten turns into WebAssembly SIMD
build src/eigen_solver_simd.generated.mjs -msimd128 -msse3
