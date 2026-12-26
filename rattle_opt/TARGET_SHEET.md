# Target Sheet — `oxfordcontrol/Clarabel.rs`

## 1. Repository & Upstream Policy

- **Upstream repository:** `https://github.com/oxfordcontrol/Clarabel.rs`
- **Direct fork:** `https://github.com/offlineartisan/Clarabel.rs`
- **Base commit (integration branch `main`):** `f0fd359` (`Merge pull request #262 from oxfordcontrol/mg-fix-no-feature-compile-error`)
- **Root license:** `Apache-2.0` (`LICENSE.md`, `Cargo.toml:7`)
- **Per-file license of touched files:** `src/algebra/csc/matrix_math.rs` and `src/algebra/tests/matrix.rs` have no separate SPDX header and inherit the repository `Apache-2.0` license. No copyleft dependencies or optional GPL flags exist in the target files. (`rattle-opt` branch is permissive; keep `rattle_opt/` off upstream PR branches per workflow rules.)
- **PR base branch:** `main` (CI triggers on PRs to `main` and `develop`; `upstream/HEAD -> upstream/main`).
- **Branch naming:** `perf/csc-axpby-t-unroll` for the clean native Rust patch; `rattle-opt` for all local Rattle/Bazel/FFI/ledger artifacts.
- **AI policy:** None stated (no `CONTRIBUTING.md`, no AI clause in `README.md` or `.github/`). Standard AI disclosure still required in PR body per `rattlecage-pr`.
- **Issue-first rule:** None.
- **Language / MSRV / formatter / lints:**
  - Rust edition `2021`, MSRV `1.70.0` (`Cargo.toml:5-6`, verified in `.github/workflows/msrv.yml` on `1.70.0`, `stable`, `beta`).
  - Formatter: `rustfmt` (`cargo fmt --check`, local `rustfmt 1.11.0-stable`).
  - Lints: `cargo clippy` (local `clippy 0.1.100`). Note open PR #238 proposes enforcing `rustfmt` and `clippy` in CI, so our diff must be 100% `cargo fmt --check` and `cargo clippy` clean (and must use only Rust 1.70-compatible standard library APIs, e.g. `chunks_exact(4)` instead of nightly/newer features).
- **Coding conventions (from `src/algebra/csc/matrix_math.rs`):**
  - Generic over `T: FloatT` (`f64` and `f32`).
  - `#[allow(non_snake_case)]` for mathematical matrix names (`A`, `M`).
  - Uses `assert_eq!` / `assert!` for structural dimension checks at entry.
  - Safe Rust preferred where competitive (`_csc_axpby_N`, `_csc_axpby_T`, `_csc_quad_form`, `_csc_symv_safe` are 100% safe Rust; only `_csc_symv_unsafe` uses `unsafe`).
- **Work in flight (upstream PRs checked 2026-12-25 via `gh pr list`):**
  - **PR #224 (OPEN, stale):** "Feature: Native Pure-Rust Arbitrary-Precision (MpfrFloat) and Symbolic (RationalReal) SDP Support" — massive feature touching 100+ files including `matrix_math.rs`. Not actively merging; our focused change stays generic over `T: FloatT` so it remains compatible.
  - **PR #230 / #231 (OPEN):** Focused perf PRs touching `src/qdldl/qdldl.rs` only — zero overlap with `src/algebra/csc/matrix_math.rs`.
  - **PR #238 (OPEN):** "Enforce rustfmt and clippy in CI" — reinforces keeping our diff strictly `cargo fmt` + `cargo clippy` clean.
  - **PR #259 / #262 (MERGED):** CI cleanup and `--no-default-features` build fix — already in our base `f0fd359`.

## 2. Intended Execution Environments & Build Matrix

| Target / Preset | Hot-Path Backend | Compiler / Arch | Default FP Contraction | Stack Constraints | Verification Method |
|---|---|---|---|---|---|
| Default Rust library (`cargo test --release`) | Pure Rust CSC SpMV (`_csc_axpby_T`, `_csc_axpby_N`) | `rustc 1.100.1` / x86-64 Linux (Zen 4) | Off for `+`/`*` in Rust (LLVM does not contract unless `mul_add` is called) | Default OS thread stack (8 MiB); O(1) scalar stack frame | **Run** (native Linux x86-64) |
| `--no-default-features` (`cargo test --release --no-default-features`) | Same pure Rust CSC SpMV | `rustc 1.100.1` / x86-64 Linux | Off for `+`/`*` | O(1) stack frame | **Run** (native Linux x86-64) |
| macOS / Apple Silicon (`sdp-accelerate,faer-sparse,serde` CI) | Same pure Rust CSC SpMV (Accelerate is only for dense SDP BLAS/LAPACK) | `rustc` / aarch64-apple-darwin | Off for `+`/`*` | Default macOS stack | **Not tested** on this host |
| WebAssembly (`wasm32`) | Same pure Rust CSC SpMV | `rustc` / wasm32 | Off for `+`/`*` | Compact WASM stack; O(1) frame | **Not tested** (no wasm32 target installed) |
| MSRV 1.70.0 (`msrv.yml`) | Same pure Rust CSC SpMV | `rustc 1.70.0` | Off for `+`/`*` | O(1) stack frame | **Not tested** on 1.70 binary (audited for 1.70 APIs: `chunks_exact`, `zip`, `windows`) |

## 3. Configuration Options

| Option (Cargo feature) | Default | Effect on `_csc_axpby_T` / `_csc_axpby_N` output | Effect on speed or memory | Upstream tests that build it |
|---|---|---|---|---|
| `default` (`["serde"]`) | **ON (default)** | None (pure-Rust CSC SpMV) | None | `msrv.yml` (`cargo test`) |
| `--no-default-features` | OFF | None | Disables JSON I/O only | `ci.yml` (`cargo check --no-default-features`) |
| `sdp` / `sdp-accelerate` / `sdp-openblas` / `sdp-mkl` / `sdp-netlib` | OFF | None (dense SDP cones only; sparse `CscMatrix` never calls BLAS) | None on CSC SpMV | `ci.yml` (`sdp-accelerate,faer-sparse,serde`) |
| `faer-sparse` / `pardiso*` | OFF | None (linear KKT direct solver only) | None on CSC SpMV | `ci.yml` (`faer-sparse`) |
| `python` / `julia` | OFF | None (`cdylib` FFI wrapper calling the same Rust solver) | None on CSC SpMV | `pypi.yaml` |
| `bench` | OFF | None | Enables extra benchmark tests | Manual |

Default configuration (`default = ["serde"]`, `--release`) is tested and benchmarked first; `--no-default-features` is also tested.

## 4. Shipped-Build Impact Truth Table

| File / Symbol | Callers in Clarabel.rs | Targets Executing This Code | Targets Bypassing This Code |
|---|---|---|---|
| `src/algebra/csc/matrix_math.rs::_csc_axpby_T` | `Adjoint<'_, CscMatrix<T>>::gemv` -> `DefaultResiduals::update` (`src/solver/implementations/default/residuals.rs:87`, called every interior-point iteration for `rx_inf = -A^T z`) | **All** shipped builds (Rust default, `--no-default-features`, `sdp-*`, `faer-sparse`, `python`, `julia`, `wasm32`) | **None** |
| `src/algebra/csc/matrix_math.rs::_csc_axpby_N` | `CscMatrix<T>::gemv` -> `DefaultResiduals::update` (`residuals.rs:92`, called every iteration for `rz_inf = A x + s`), `reverse_standard.rs:26-27` | **All** shipped builds | **None** |

## 5. Numerical & Cross-Backend API Contract

- **Precision Regime:** **Regime C** (IEEE-754 `binary64`/`binary32` non-exact floating-point reassociation).
  - Unrolling the column dot product 4-way (`s0, s1, s2, s3` reduced pairwise `(s0 + s1) + (s2 + s3)` plus scalar tail) and factoring the outer scalar `a` out of the inner dot product in the general `a ∉ {0, 1, -1}` branch reassociates floating-point additions/multiplications.
  - Algebraic equivalence to sequential `y[j] = b * y[j] + a * sum_{k=colptr[j]}^{colptr[j+1]-1} nzval[k] * x[rowval[k]]` is proved over exact `ℚ` in Rattle (`dsp_core::dot_4way_eq_seq_q` + `csc_col_4way_eq_seq_q`), with Regime C forward rounding error bounds proved over `ℝ` via `dsp_core::Near`/`Estimate`.
- **Two References (per `BACKPORT.md` §3):**
  1. **Previous implementation (frozen oracle):** Unmodified upstream `clarabel` at `f0fd359` (`Adjoint::gemv` -> `_csc_axpby_T` and `CscMatrix::gemv` -> `_csc_axpby_N`). Measures compatibility (number of differing outputs, worst ULP / `max_abs` diff).
  2. **Independent reference (exact `ℚ`):** Python `fractions.Fraction` exact arithmetic computed from the exact IEEE-754 `f64` input values (`Fraction(v)` is exact for every finite `f64`) and rounded once at the end. Measures accuracy (worst error vs exact `ℚ` for both upstream and optimized implementations, plus counts of outputs closer vs farther from exact `ℚ`).
- **Structural & Edge-Case Semantics:**
  - `b == 0` zeroes `y`; `b == 1` preserves `y`; `b == -1` negates `y`; other `b` scales `y` by `b`.
  - `a == 0` returns immediately after applying `b * y`.
  - Upfront assertions preserve panic behavior on malformed `CscMatrix` (`colptr.len() >= A.n + 1`, `A.nzval.len() == *A.colptr.last().unwrap()`, `A.rowval.len() == A.nzval.len()`, `x.len() == A.m`, monotone `colptr` bounds within `nnz`, and valid `rowval[k] < x.len()`).
  - Note: If `y.len() < A.n`, upstream iterates `y.iter_mut().enumerate().take(A.n)` (i.e. `ncols = y.len().min(A.n)`). We preserve this exact `ncols = y.len().min(A.n)` loop bound.

## 6. Stack Frame Budget

- Baseline `_csc_axpby_T::<f64>`: O(1) scalar frame (no stack arrays).
- Optimized `_csc_axpby_T::<f64>`: O(1) scalar frame (4 scalar `T` accumulators `s0..s3` + slice pointers, zero heap allocations, zero stack arrays). Well under 1 KB on all architectures including WASM.

## 7. Role of Rattle on Each Target

- **x86-64 Linux (this host):** Proved Rattle kernels (`rattle_opt/base/`, `rattle_opt/opt/`, `rattle_opt/src/lib.rt`, `#![total]`, `proved = True`, 0 axioms, reusing `@rattle_dsp_proofs//dsp_core`) compiled to `libclarabel_rattle.so` and verified via direct Rust FFI parity & pinned CPU-0 benchmark harness (`rattle_opt/harness/`).
- **All upstream shipped targets (Linux, macOS, Windows, ARM64, WASM):** Clean, idiomatic, zero-Rattle, zero-`unsafe` native Rust patch in `src/algebra/csc/matrix_math.rs` on branch `perf/csc-axpby-t-unroll`. Rattle proofs cover the separate x86-64 Linux `.rt` kernels in `rattle_opt/` only, never the native Rust patch.
