#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_DIR="$(cd "$RO_DIR/.." && pwd)"
DC="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
CAND_REF="${1:-perf/csc-axpby-t-unroll}"

echo "=== 1. Rattle proofs & bridge build (0 axioms, 0 duplicates) ==="
if rg -n '\baxiom\b|\bunproved\b|proved\s*=\s*False' \
    "$RO_DIR/base" "$RO_DIR/opt" "$RO_DIR/src" "$RO_DIR/proofs" >/dev/null 2>&1; then
    echo "FAIL: axiom or unproved found in rattle_opt/"
    exit 1
fi
echo "OK: 0 axioms/unproved in rattle_opt/"

if [ -f ${RATTLE_DSP:-$HOME/rattle}/docs/dsp/tools/dup_scan.py ]; then
    dup_out="$(python3 ${RATTLE_DSP:-$HOME/rattle}/docs/dsp/tools/dup_scan.py --min 2 --extra "$RO_DIR")"
    echo "$dup_out"
    if echo "$dup_out" | grep -qE '^[0-9]'; then
        echo "FAIL: dsp_core duplicate detected"
        exit 1
    fi
fi

(
    cd "$RO_DIR"
    bazel test --override_module=rattle="${RATTLE_DSP:-$HOME/rattle}/rattle" --override_module=rattle_dsp_proofs="${RATTLE_DSP:-$HOME/rattle}/proofs" --nocache_test_results --disk_cache="$DC" \
        @rattle_dsp_proofs//dsp_core:dsp_core_test //base/... //opt/...
    bazel build --override_module=rattle="${RATTLE_DSP:-$HOME/rattle}/rattle" --override_module=rattle_dsp_proofs="${RATTLE_DSP:-$HOME/rattle}/proofs" --disk_cache="$DC" //:clarabel_bridge //:libclarabel_rattle.so
)
mkdir -p "$RO_DIR/build"
cp -f "$RO_DIR/bazel-bin/libclarabel_rattle.so" "$RO_DIR/build/"

echo "=== 2. Codegen audit on libclarabel_rattle.so ==="
ud2_count="$(objdump -d "$RO_DIR/build/libclarabel_rattle.so" \
    | awk '/<clarabel_(base|opt|rattle)/{flag=1} /^$/{flag=0} flag' \
    | grep -c '\bud2\b' || true)"
echo "ud2 traps in clarabel Rattle kernels: $ud2_count"
test "$ud2_count" -eq 0

echo "=== 3. FFI parity & two-reference exact-Q accuracy audit ==="
git -C "$REPO_DIR" show upstream/main:src/algebra/csc/matrix_math.rs > "$RO_DIR/build/upstream_matrix_math.rs"
git -C "$REPO_DIR" show "${CAND_REF}:src/algebra/csc/matrix_math.rs" > "$RO_DIR/build/cand_matrix_math.rs"

(
    cd "$RO_DIR/harness"
    CLARABEL_UPSTREAM_MATRIX_MATH_RS="$RO_DIR/build/upstream_matrix_math.rs" \
    CLARABEL_MATRIX_MATH_RS="$RO_DIR/build/cand_matrix_math.rs" \
    cargo run --release -- --parity

    CLARABEL_UPSTREAM_MATRIX_MATH_RS="$RO_DIR/build/upstream_matrix_math.rs" \
    CLARABEL_MATRIX_MATH_RS="$RO_DIR/build/cand_matrix_math.rs" \
    cargo run --release -- --dump-both "$RO_DIR/build/upstream_oracle.json" "$RO_DIR/build/cand_oracle.json"

    python3 exact_ref.py "$RO_DIR/build/upstream_oracle.json" "$RO_DIR/build/cand_oracle.json"
)

echo "=== 4. Clean topic branch verification (${CAND_REF}) ==="
if git -C "$REPO_DIR" ls-tree -r --name-only "$CAND_REF" | grep -qE '^rattle_opt/|\.rt$|\.antt$|BUILD\.bazel|MODULE\.bazel'; then
    echo "FAIL: Rattle/Bazel leakage found on ${CAND_REF}"
    exit 1
fi
echo "OK: zero Rattle/Bazel leakage on ${CAND_REF}"

WT_DIR="$HOME/scratch/clarabel-check-$$"
trap 'git -C "$REPO_DIR" worktree remove --force "$WT_DIR" >/dev/null 2>&1 || true; rm -rf "$WT_DIR"' EXIT
git -C "$REPO_DIR" worktree add --detach "$WT_DIR" "$CAND_REF" >/dev/null 2>&1
(
    cd "$WT_DIR"
    rustfmt --check src/algebra/csc/matrix_math.rs src/algebra/tests/matrix.rs
    cargo test --release --lib
    cargo test --release --no-default-features --lib
    cargo test --doc
)

echo "=== 5. Pinned CPU-0 interleaved benchmark (25 rounds) ==="
"$SCRIPT_DIR/bench.sh" 25 "$CAND_REF"

echo "=== ALL CHECKS PASSED ==="
