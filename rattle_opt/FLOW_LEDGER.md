# Flow Ledger — `oxfordcontrol/Clarabel.rs`

## 0. Session Metadata & Upstream Policy Record

- **Repository:** `oxfordcontrol/Clarabel.rs` (local checkout `/home/offlineartisan/code/rattle-scratchpad/Clarabel.rs`)
- **Base commit (`upstream/main`):** `f0fd359` (`Merge pull request #262 from oxfordcontrol/mg-fix-no-feature-compile-error`)
- **Branches:**
  - `rattle-opt`: Rattle proofs, Bazel module, C ABI header, Rust FFI parity & benchmark harness, ledgers, PR draft.
  - `perf/csc-axpby-t-unroll` (commit `815c6dd`): Clean zero-Rattle, zero-`unsafe` native Rust optimization + unit tests off `upstream/main`.
- **Host:** Linux x86-64 (`Linux omarchy 7.3.6-11-omarchy`), CPU `AMD Ryzen 9 7900X3D 12-Core Processor` (AVX2 + FMA + AVX-512), `rustc 1.100.1 (20ddd0171 2026-11-25)`, `cargo 1.100.1`, `rustfmt 1.11.0-stable`, `clippy 0.1.100`.
- **Policy check (`rattlecage-pr` §1):**
  1. **Effective license:** `Apache-2.0` (root `LICENSE.md`, `Cargo.toml:7`, no conflicting headers in `src/algebra/csc/matrix_math.rs` or `src/algebra/tests/matrix.rs`). Permissive; `rattle-opt` is kept local per workflow.
  2. **AI policy:** None stated (no `CONTRIBUTING.md`; no AI policy in `README.md` or `.github/`).
  3. **Issue / go-ahead rule:** None stated.
  4. **Base branch & template:** `main`, no PR template in `.github/`.
  5. **Tests / checks required:** `cargo test --release` (default features + `--no-default-features` + doctests), MSRV `1.70.0` API compatibility, `rustfmt --check`, `cargo clippy`.
  6. **Overlapping PRs:** Stale PR #224 (massive MPFR/Rational feature touching 100+ files incl. `matrix_math.rs`); active perf PRs #230/#231 touch `src/qdldl/qdldl.rs` only; PR #238 proposes enforcing `rustfmt` and `clippy` in CI.

## 1. Baseline & Jev Proof Match

- **Baseline upstream suite (`f0fd359`):**
  - `cargo test --release --lib`: 120 passed, 0 failed.
  - `cargo test --doc`: 4 passed, 0 failed.
- **Frozen oracle digest (`upstream/main`, 9 deterministic cases, 714 outputs):**
  - `SHA-256 = 4c3308bb9b97b5a72ca6adc3ddd1e0c1bee41974e76584c910e2aaab7aeb44c3`
  - Upstream worst error vs exact `ℚ` (`fractions.Fraction`): `6.912501e-15`
- **Jev proof matcher:**
  - Scout live TypeSafe Jev: `family = csr_dot_linalg (p=0.97)`, `coverage = 1.39`, `headroom = 2.79`.
  - Direct CLI run `jev_proof_match.py match src/algebra/csc/matrix_math.rs`: exited `0` (`failed to locate body for pub fn load_f64x4`); proceeded by inspecting `@rattle_dsp_proofs//dsp_core` directly per `SKILL.md` §2.2.
  - Reused `@rattle_dsp_proofs//dsp_core` primitives & lemmas (0 duplicates confirmed by `dup_scan.py --min 2 --extra rattle_opt`):
    - `dsp_core::specs::Csr::{valid_csr, u32_at}`
    - `dsp_core::specs::Dot::{fir_mac64, fir_mac_fma64, dot4_fma64, dot_seq_q, dot_lane4_q}`
    - `dsp_core::{fir_mac64, fir_mac_fma64, fir_mac_fma_f64x4, load_f64x4, add64, mul64}`
    - `dsp_core::specs::Lemmas::DotAlgebra::dot_4way_eq_seq_q`
    - `dsp_core::specs::Lemmas::{Near, Estimate, ErrorFloats, ErrorLinear}`

## 2. Rattle Proofs (`stage: rattle-base` & `stage: rattle-opt`)

- **Trust tier:** Tier 1 (`#![total]`, `proved = True`, **0 axioms**, **0 `dsp_core` duplicates**).
- **Verified crates & theorems:**
  - `//base:clarabel_base` (`csc_axpby_t_f64_base`): exact sequential IEEE-754 binary64 model of Clarabel `_csc_axpby_T` under `dsp_core::valid_csr`.
  - `//opt:clarabel_opt` (`csc_axpby_t_f64_opt`): hoisted-accumulator + hoisted scalar `a` + 4-way striped `f64x4` FMA (`load_f64x4`, `fir_mac_fma_f64x4`) + pairwise reduction + scalar FMA tail (`fir_mac_fma64`), plus `opt/proofs/CscTheorems.antt`:
    - `dot_seq_scale_l_q`: factoring scalar `a` out of `dot_seq_q` over exact `ℚ`.
    - `csc_col_dot_4way_eq_seq_q`: 4-way striped + tail dot equals `dot_seq_q` (directly invoking `dsp_core::dot_4way_eq_seq_q`).
    - `csc_col_axpby_4way_eq_base_q`: full optimized column axpby equals sequential base spec over exact `ℚ`.
    - `fir_mac64_near`, `dot4_fma64_near`, `axpby_final_fma64_near`: Regime C forward rounding error bounds over `ℝ` via `dsp_core::Near`/`Estimate`.
  - `//:clarabel_bridge` + `//:libclarabel_rattle.so`: C ABI exports in `rattle_opt/include/clarabel_rattle.h`.
- **Bazel verification (`--nocache_test_results`):**
  - `@rattle_dsp_proofs//dsp_core:dsp_core_test`: PASSED
  - `//base:clarabel_base_test`: PASSED
  - `//opt:clarabel_opt_test`: PASSED
  - `//:clarabel_bridge` & `//:libclarabel_rattle.so`: BUILT
- **Codegen audit (`objdump -d rattle_opt/build/libclarabel_rattle.so`):**
  - `0` `ud2` traps across `clarabel_base`, `clarabel_opt`, and bridge wrappers.
  - Emits hardware AVX2/FMA (`vfmadd231pd`, `vfmadd231sd`) in `csc_axpby_t_f64_opt`.
- **Rattle planted-bug checks:**
  1. `base/src/lib.rt`: dropped scalar `a` scaling (`scaled` -> `nzval[k]`) -> **REJECTED** by `bazel test //base:clarabel_base_test`; restored.
  2. `opt/src/lib.rt`: corrupted lane 3 in pairwise sum (`lanes[3]` -> `lanes[2]`) -> **REJECTED** by `bazel test //opt:clarabel_opt_test`; restored.
- **Direct FFI parity (11 deterministic cases, 3,533 outputs):**
  - Unmodified upstream vs `rattle-base`: `max_abs = 0.000e0`, **`0 ULP`** across all 3,533 outputs (exact bit-for-bit match of upstream formula).
  - Candidate native vs `rattle-opt`: `max_abs = 7.105e-15` (Regime C).

## 3. Native Rust Backport & Verification (`stage: backport`, `perf/csc-axpby-t-unroll`)

### Triage (Bucket A vs Bucket B)
- **Bucket A (shipped in clean safe Rust on `perf/csc-axpby-t-unroll`, zero `unsafe`):**
  - Upfront O(1) structural slice assertions (`A.nzval.len() == *A.colptr.last().unwrap()`, `A.rowval.len() == A.nzval.len()`, `x.len() == A.m`, `A.colptr.len() > ncols`).
  - Column slice hoisting (`&A.nzval[first..last]`, `&A.rowval[first..last]`) via `A.colptr[..=ncols].windows(2)`, eliminating per-nonzero `nzval` and `rowval` bounds checks.
  - Hoisted register accumulator (`_csc_col_dot`), eliminating per-nonzero `*yj` memory load/store and eliminating the pre-zero `y.fill(0)` sweep over `y[..ncols]` when `b == 0`.
  - Hoisted scalar `a` multiply out of the inner loop (`*yj = a * dot` / `*yj += a * dot` in `_csc_axpby_T`, and `let axj = a * xj;` in `_csc_axpby_N`).
  - 4-way unrolled accumulation (`chunks_exact(4)` into `s0..s3` + pairwise `(s0 + s1) + (s2 + s3)` + remainder loop) with a `< 4` short-column fast path to protect sparse short columns.
- **Bucket B (Rattle-only, kept in `rattle_opt/`):**
  - Proof-discharged elimination of the `x[row]` gather bounds check (`valid_csr` without `unsafe`) and `u32` index compaction + explicit `f64x4` FMA intrinsics. This accounts for the small remaining 2%–17% gap between `native-backport` and `rattle-opt` on medium/dense columns.

### Test Suites, Format, Lint, and Planted-Bug Checks
- `rustfmt --check src/algebra/csc/matrix_math.rs src/algebra/tests/matrix.rs`: **clean** (0 diffs).
- `cargo clippy --tests`: **0 warnings** in touched files.
- `cargo test --release --lib` (default features): **126 passed, 0 failed** (+6 new unit tests in `src/algebra/tests/matrix.rs`).
- `cargo test --release --tests` (all integration tests): **passed**.
- `cargo test --doc`: **4 passed, 0 failed**.
- `cargo test --release --no-default-features --lib`: **126 passed, 0 failed**.
- **Native planted-bug checks (7/7 caught red by `cargo test --lib algebra::tests::matrix`):**
  1. Corrupt `< 4` fast path (`+=` -> `-=`) -> **RED** (`test_gemv`, `test_gemv_unrolled_lengths_and_scalars`).
  2. Corrupt lane 3 of 4-way unroll (`rc[3]` -> `rc[2]`) -> **RED** (`test_gemv_unrolled_lengths_and_scalars`).
  3. Drop mod-4 remainder loop (`.take(0)`) -> **RED** (`test_gemv_unrolled_lengths_and_scalars`).
  4. Skip trailing `y[ncols..].fill(T::zero())` when `b == 0` -> **RED** (`test_gemv_unrolled_lengths_and_scalars`).
  5. Drop `assert_eq!(A.rowval.len(), A.nzval.len())` in `_csc_axpby_N` -> **RED** (`test_gemv_n_panics_on_rowval_len_mismatch`).
  6. Drop `assert_eq!(A.rowval.len(), A.nzval.len())` in `_csc_axpby_T` -> **RED** (`test_gemv_t_panics_on_rowval_len_mismatch`).
  7. Drop scalar `a` multiply in `_csc_axpby_N` (`let axj = xj`) -> **RED** (`test_gemv`, `test_gemv_unrolled_lengths_and_scalars`).

### Two-Reference Compatibility & Accuracy Audit (`exact_ref.py`, 9 cases, 714 outputs)
- **Frozen upstream oracle SHA-256:** `4c3308bb9b97b5a72ca6adc3ddd1e0c1bee41974e76584c910e2aaab7aeb44c3`
- **Candidate native SHA-256:** `980e66cee2212b06e14c13c866a6f166916c5d29b8819a0acbe08189d3e055bc`
- **Compatibility vs upstream:** `481 / 714` outputs differ (expected under Regime C 4-way reassociation + hoisted `a`), `max_abs = 7.105427e-15`, `max_ulp = 352` (due to near-zero cancellation on `accuracy_m400_n200_d64_1_1` col 134: exact `ℚ = 0.017180227365843667`, upstream `= 0.01718022736584368`, candidate `= 0.01718022736584246`, `|diff| = 1.221e-15`).
- **Accuracy vs exact `ℚ` (`fractions.Fraction`):**
  - Upstream `max |y - ℚ|`: `6.912501e-15`
  - Candidate native `max |y - ℚ|`: `5.554023e-15` (worst case: `accuracy_m400_n200_d64_1_1` col 182: exact `ℚ = -9.476122815161894`, upstream `= -9.476122815161895` err `2.001e-15`, candidate `= -9.476122815161899` err `5.554e-15`)
  - Rattle-opt `max |y - ℚ|`: `5.554023e-15`
  - Counts vs exact `ℚ`: **`282` closer**, **`186` farther**, **`246` tied**.

### Pinned CPU-0 Interleaved Multi-Arm Benchmark
- **Setup:** Linux x86-64, `AMD Ryzen 9 7900X3D`, `taskset -c 0`, `rustc 1.100.1 --release` (default features), interleaved 4-arm median over **41 rounds** after 5 warm-up rounds.

#### `_csc_axpby_T` (`Adjoint<'_, CscMatrix<f64>>::gemv`)

| Workload (`m x n`, avg nnz/col, `a`, `b`) | `nnz` | `upstream-shipped` (µs) | `native-backport` (µs) | `rattle-base` (µs) | `rattle-opt` (µs) | Native Speedup (`up/cand`) | Capture of `rattle-opt` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `L1_1000x500_d16_neg1_0` (`residuals.rs:87` shape) | 7,510 | 11.551 | **3.411** | 3.212 | 3.338 | **3.39×** | 97.9% |
| `L1_1000x500_d16_gen` (`a=2.5, b=-0.5`) | 7,461 | 11.412 | **4.598** | 4.043 | 4.320 | **2.48×** | 94.0% |
| `L2_8000x4000_d16_neg1_0` | 60,041 | 89.493 | **27.145** | 26.582 | 25.860 | **3.30×** | 95.3% |
| `L2_8000x4000_d16_gen` (`a=2.5, b=-0.5`) | 60,207 | 92.864 | **33.996** | 29.431 | 28.664 | **2.73×** | 84.3% |
| `DenseCol_4000x2000_d80_neg1_0` | 151,287 | 329.336 | **68.232** | 83.469 | 60.697 | **4.83×** | 89.0% |
| `DenseCol_4000x2000_d80_gen` (`a=2.5, b=-0.5`) | 150,949 | 309.945 | **57.105** | 72.829 | 47.399 | **5.43×** | 83.0% |
| `L3_40000x20000_d20_neg1_0` | 376,022 | 634.845 | **287.462** | 266.528 | 263.002 | **2.21×** | 91.5% |
| `ShortCol_20000x10000_d2_neg1_0` (tail-heavy) | 23,552 | 27.131 | **19.807** | 18.212 | 22.244 | **1.37×** | 112.3% |

#### `_csc_axpby_N` (`CscMatrix<f64>::gemv`)

| Workload | `nnz` | `upstream-shipped` (µs) | `native-backport` (µs) | Native Speedup (`up/cand`) |
|---|---:|---:|---:|---:|
| `L1_1000x500_d16_neg1_0` | 7,510 | 4.116 | **3.318** | **1.24×** |
| `L1_1000x500_d16_gen` | 7,461 | 6.207 | **4.175** | **1.49×** |
| `L2_8000x4000_d16_neg1_0` | 60,041 | 44.882 | **35.378** | **1.27×** |
| `L2_8000x4000_d16_gen` | 60,207 | 42.979 | **34.589** | **1.24×** |
| `DenseCol_4000x2000_d80_neg1_0` | 151,287 | 98.365 | **75.759** | **1.30×** |
| `DenseCol_4000x2000_d80_gen` | 150,949 | 142.305 | **100.292** | **1.42×** |
| `L3_40000x20000_d20_neg1_0` | 376,022 | 307.319 | **268.411** | **1.14×** |
| `ShortCol_20000x10000_d2_neg1_0` | 23,552 | 22.261 | **17.738** | **1.25×** |

### Complete Cost (`cargo build --release --example lp`, `rustc 1.100.1`)
- **Linked `.text` size:** `627,592` B -> `629,816` B (**+2,224 B**, `+0.35%`; total `dec` `661,467` -> `665,563` B).
- **Function symbol sizes in linked `lp`:** `_csc_axpby_N::<f64>` = `822 B` (`0x336`), `_csc_axpby_T::<f64>` = `2,277 B` (`0x8e5`).
- **Runtime helpers (`nm -u` diff):** **0 new undefined symbols**.
- **Stack usage:** O(1) scalar registers only (4 `T` accumulators `s0..s3` + slice pointers; 0 heap allocations, 0 stack arrays).
- **Maintenance:** `+32` net lines in `src/algebra/csc/matrix_math.rs` (`+77 / -45`), `+155` lines of unit tests in `src/algebra/tests/matrix.rs`, 0 `unsafe` blocks, 0 new Cargo features/dependencies, MSRV `1.70.0` compatible.

### Verification Coverage Summary
- **Linux x86-64 (`rustc 1.100.1`, default features & `--no-default-features`):** **Run** (all 126 lib tests + integration tests + 4 doctests + FFI parity + 41-round pinned CPU-0 benchmark).
- **macOS / ARM64 / Windows / WASM / `rustc 1.70.0`:** **Not tested** on this host (pure safe Rust using Rust 1.70 stdlib APIs only: `chunks_exact`, `windows`, `zip`).
