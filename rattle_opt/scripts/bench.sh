#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_DIR="$(cd "$RO_DIR/.." && pwd)"
DC="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
ROUNDS="${1:-41}"
CAND_REF="${2:-perf/csc-axpby-t-unroll}"

mkdir -p "$RO_DIR/build"
if [ ! -f "$RO_DIR/build/libclarabel_rattle.so" ]; then
    (cd "$RO_DIR" && bazel build --disk_cache="$DC" //:libclarabel_rattle.so)
    cp -f "$RO_DIR/bazel-bin/libclarabel_rattle.so" "$RO_DIR/build/"
fi

git -C "$REPO_DIR" show upstream/main:src/algebra/csc/matrix_math.rs > "$RO_DIR/build/upstream_matrix_math.rs"
git -C "$REPO_DIR" show "${CAND_REF}:src/algebra/csc/matrix_math.rs" > "$RO_DIR/build/cand_matrix_math.rs"

cd "$RO_DIR/harness"
CLARABEL_UPSTREAM_MATRIX_MATH_RS="$RO_DIR/build/upstream_matrix_math.rs" \
CLARABEL_MATRIX_MATH_RS="$RO_DIR/build/cand_matrix_math.rs" \
taskset -c 0 cargo run --release -- --bench "$ROUNDS"
