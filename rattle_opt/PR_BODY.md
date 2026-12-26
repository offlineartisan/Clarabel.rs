> **AI disclosure:** AI agents wrote this patch, its tests and this description, working under my direction.

Clarabel's interior-point solver calls `_csc_axpby_T` and `_csc_axpby_N` on every iteration in `DefaultResiduals::update`. Hoisting column slices, scalar multipliers, and the column accumulator in safe Rust speeds up `_csc_axpby_T` by 2.21× to 5.43× on L1 to L3 matrices (1.37× on 2-nnz short columns), including 3.39× on the `a = -1, b = 0` residual shape (`11.551 µs` down to `3.411 µs` for a `1000×500` matrix with 7,510 nonzeros).

## What users get

Measurements run on Linux x86-64 (`AMD Ryzen 9 7900X3D`, `taskset -c 0`) with `rustc 1.100.1`, default Cargo features (`serde`), and `--release`. All timings are interleaved medians over 41 rounds against unmodified `main` (`f0fd359`) on the pure-Rust CSC backend:

### `_csc_axpby_T` (`Adjoint::gemv`, `y = a * A^T * x + b * y`)

| Workload (`m×n`, avg nnz/col, `a`, `b`) | Nonzeros | Before (µs) | After (µs) | Speedup |
|---|---:|---:|---:|---:|
| `1000×500`, d=16, `a=-1, b=0` (`residuals.rs` shape) | 7,510 | 11.551 | 3.411 | 3.39× |
| `1000×500`, d=16, `a=2.5, b=-0.5` | 7,461 | 11.412 | 4.598 | 2.48× |
| `8000×4000`, d=16, `a=-1, b=0` | 60,041 | 89.493 | 27.145 | 3.30× |
| `8000×4000`, d=16, `a=2.5, b=-0.5` | 60,207 | 92.864 | 33.996 | 2.73× |
| `4000×2000`, d=80, `a=-1, b=0` | 151,287 | 329.336 | 68.232 | 4.83× |
| `4000×2000`, d=80, `a=2.5, b=-0.5` | 150,949 | 309.945 | 57.105 | 5.43× |
| `40000×20000`, d=20, `a=-1, b=0` | 376,022 | 634.845 | 287.462 | 2.21× |
| `20000×10000`, d=2, `a=-1, b=0` (short columns) | 23,552 | 27.131 | 19.807 | 1.37× |

### `_csc_axpby_N` (`CscMatrix::gemv`, `y = a * A * x + b * y`)

| Workload (`m×n`, avg nnz/col, `a`, `b`) | Nonzeros | Before (µs) | After (µs) | Speedup |
|---|---:|---:|---:|---:|
| `1000×500`, d=16, `a=-1, b=0` | 7,510 | 4.116 | 3.318 | 1.24× |
| `1000×500`, d=16, `a=2.5, b=-0.5` | 7,461 | 6.207 | 4.175 | 1.49× |
| `8000×4000`, d=16, `a=-1, b=0` | 60,041 | 44.882 | 35.378 | 1.27× |
| `8000×4000`, d=16, `a=2.5, b=-0.5` | 60,207 | 42.979 | 34.589 | 1.24× |
| `4000×2000`, d=80, `a=-1, b=0` | 151,287 | 98.365 | 75.759 | 1.30× |
| `4000×2000`, d=80, `a=2.5, b=-0.5` | 150,949 | 142.305 | 100.292 | 1.42× |
| `40000×20000`, d=20, `a=-1, b=0` | 376,022 | 307.319 | 268.411 | 1.14× |
| `20000×10000`, d=2, `a=-1, b=0` | 23,552 | 22.261 | 17.738 | 1.25× |

**Who sees no change:** Calls with `a == 0` return right after scaling `y` by `b`. Dense SDP BLAS/LAPACK routines stay untouched. Sparse `CscMatrix` SpMV runs this pure-Rust path across all Cargo features.

**Cost (`cargo build --release --example lp`, `rustc 1.100.1`):**
- Linked `.text` size: `627,592` B before vs `629,816` B after (`+2,224` B, `+0.35%`).
- Runtime helpers (`nm -u` diff): `0` new symbols.
- Stack frame: O(1) scalar registers (`s0..s3` and slice pointers), no stack arrays or heap allocations.
- Code footprint: `+32` net lines in `src/algebra/csc/matrix_math.rs` (`+77 / -45`) and `+155` lines of unit tests in `src/algebra/tests/matrix.rs`, zero `unsafe`, zero new dependencies, and MSRV `1.70.0`-compatible APIs (`chunks_exact`, `windows`, `zip`).

## What changed

- `src/algebra/csc/matrix_math.rs`:
  - `_csc_axpby_T` (called via `Adjoint<'_, CscMatrix<T>>::gemv` from `DefaultResiduals::update` at `src/solver/implementations/default/residuals.rs:87`):
    - Checks `A.rowval.len() == A.nzval.len()` and `A.colptr.len() > ncols` once at entry. Slices `&A.nzval[first..last]` and `&A.rowval[first..last]` per column via `A.colptr[..=ncols].windows(2)` to remove per-nonzero `nzval` and `rowval` bounds checks.
    - Accumulates each column dot product in local registers (`_csc_col_dot`) instead of loading and storing `*yj` on every nonzero. Skips the redundant `y[..ncols].fill(0)` pass when `b == 0`.
    - Hoists scalar `a` multiplication out of the inner loop (`*yj = a * dot` or `*yj += a * dot`), collapsing six loops into two.
    - Unrolls column dot products 4-way with `chunks_exact(4)`, pairwise reduction `(s0 + s1) + (s2 + s3)`, and a scalar remainder loop. Keeps a direct `< 4` fast path for short columns.
  - `_csc_axpby_N` (called via `CscMatrix<T>::gemv` from `src/solver/implementations/default/residuals.rs:92` and `src/solver/chordal/decomp/reverse_standard.rs:26-27`):
    - Hoists `&A.rowval[first..last]`, `&A.nzval[first..last]`, and `let axj = a * xj;` out of the inner loop, collapsing three loops into one.
- `src/algebra/tests/matrix.rs`:
  - Adds unit tests for column lengths `0..=17`, all `(a, b)` scalar branches, `f32` and `f64`, trailing `y` elements when `y.len() > A.n`, empty matrices, and malformed-input panics.

## Testing

**Numerical behavior (FP reassociation):** 4-way unrolling and hoisting `a` change floating-point summation order in `_csc_axpby_T`. We compared unmodified `main` and this patch against an exact rational (`ℚ`, Python `fractions.Fraction`) reference across 9 deterministic matrices (714 outputs, column lengths `0..65` and random matrices up to `400×200` with avg 64 nnz/col):
- Compatibility vs previous code: `481 / 714` outputs differ (`max_abs = 7.11e-15`, `max_ulp = 352` on near-zero cancellation in `accuracy_m400_n200_d64_1_1` col 134: exact `ℚ = 0.017180227365843667`, previous `= 0.01718022736584368`, patched `= 0.01718022736584246`).
- Accuracy vs exact `ℚ`: worst error drops from `6.91e-15` (previous) to `5.55e-15` (patched). Out of 714 outputs, `282` move closer to exact `ℚ`, `186` move farther, and `246` tie. The worst patched error is on `accuracy_m400_n200_d64_1_1` col 182 (exact `ℚ = -9.476122815161894`, previous `= -9.476122815161895`, patched `= -9.476122815161899`).

**Suites and checks:**
- Linux x86-64 (`rustc 1.100.1`, default features `serde` and `--no-default-features`): **run**
  - `cargo test --release --lib`: 126 passed, 0 failed
  - `cargo test --release --tests`: all integration tests passed
  - `cargo test --doc`: 4 passed, 0 failed
  - `cargo test --release --no-default-features --lib`: 126 passed, 0 failed
  - `rustfmt --check src/algebra/csc/matrix_math.rs src/algebra/tests/matrix.rs`: clean
  - `cargo clippy --tests`: 0 warnings in touched files
- macOS / ARM64 / Windows / WASM / `rustc 1.70.0`: **not tested** on this host.

## Proof

> **Proof scope:** the proofs cover our separate Rattle kernels, not this patch.

We wrote separate `#![total]` Rattle kernels for scalar (`csc_axpby_t_f64_base`) and 4-way striped AVX2/FMA (`csc_axpby_t_f64_opt`) CSC transpose SpMV on a local `rattle-opt` branch (not published). The proofs check structural bounds safety (`valid_csr`), show that 4-way accumulation and hoisted scalar `a` match the sequential formula over exact `ℚ` (`csc_col_axpby_4way_eq_base_q`, reusing `dsp_core::dot_4way_eq_seq_q`), and establish binary64 forward rounding bounds (`Near`/`Estimate`) with **0 axioms**. Local check command: `bazel test --nocache_test_results @rattle_dsp_proofs//dsp_core:dsp_core_test //base/... //opt/...` (3/3 passed).
