# Flow Ledger — `oxfordcontrol/Clarabel.rs`

## 0. Session Metadata & Upstream Policy Record

- **Repository:** `oxfordcontrol/Clarabel.rs` (local checkout `/home/offlineartisan/code/rattle-scratchpad/Clarabel.rs`)
- **Base commit (`upstream/main`):** `f0fd359` (`Merge pull request #262 from oxfordcontrol/mg-fix-no-feature-compile-error`)
- **Branches:**
  - `rattle-opt`: Rattle proofs, Bazel module, C ABI header, Rust FFI parity & benchmark harness, ledgers, PR draft.
  - `perf/csc-axpby-t-unroll`: Clean zero-Rattle native Rust optimization + unit tests off `upstream/main`.
- **Host:** Linux x86-64 (`Linux omarchy 7.3.6-11-omarchy`), CPU `AMD Ryzen 9 7900X3D 12-Core Processor` (AVX2 + FMA + AVX-512), `rustc 1.100.1 (20ddd0171 2026-11-25)`, `cargo 1.100.1`, `rustfmt 1.11.0-stable`, `clippy 0.1.100`.
- **Policy check (`rattlecage-pr` §1):**
  1. **Effective license:** `Apache-2.0` (root `LICENSE.md`, `Cargo.toml:7`, no conflicting headers in `src/algebra/csc/matrix_math.rs` or `src/algebra/tests/matrix.rs`). Permissive; `rattle-opt` is not copyleft-restricted, kept local per workflow.
  2. **AI policy:** None stated (no `CONTRIBUTING.md`; no AI policy in `README.md` or `.github/`).
  3. **Issue / go-ahead rule:** None stated.
  4. **Base branch & template:** `main`, no PR template in `.github/`.
  5. **Tests / checks required:** `cargo test` (default features + `--no-default-features`), MSRV `1.70.0` API compatibility, `cargo fmt --check`, `cargo clippy`.
  6. **Overlapping PRs:** Stale PR #224 (massive MPFR/Rational feature touching 100+ files incl. `matrix_math.rs`); active perf PRs #230/#231 touch `src/qdldl/qdldl.rs` only; PR #238 proposes enforcing `rustfmt` and `clippy` in CI.

## 1. Baseline & Jev Proof Match

- **Baseline upstream suite (`f0fd359`):**
  - `cargo test --release --lib`: 120 passed, 0 failed.
  - `cargo test --doc`: 4 passed, 0 failed.
- **Jev proof matcher:**
  - Scout live TypeSafe Jev: `family = csr_dot_linalg (p=0.97)`, `coverage = 1.39`, `headroom = 2.79`.
  - Direct CLI run `jev_proof_match.py match src/algebra/csc/matrix_math.rs`: exited `0` with `failed to locate body for pub fn load_f64x4 in /home/offlineartisan/rattle/proofs/dsp_core/src/lib.rt`; proceeded by inspecting `@rattle_dsp_proofs//dsp_core` directly per `SKILL.md` §2.2.
  - Reused `@rattle_dsp_proofs//dsp_core` primitives & lemmas (zero duplication):
    - `dsp_core::specs::Csr::{valid_csr, u32_at}`
    - `dsp_core::specs::Dot::{fir_mac64, fir_mac_fma64, dot4_fma64, dot_seq_q, dot_lane4_q}`
    - `dsp_core::{fir_mac64, fir_mac_fma64, fir_mac_fma_f64x4, load_f64x4, add64, mul64}`
    - `dsp_core::specs::Lemmas::DotAlgebra::dot_4way_eq_seq_q`
    - `dsp_core::specs::Lemmas::{Near, Estimate, ErrorFloats, ErrorLinear}`

## 2. Rattle Proofs (`stage: rattle-base` & `stage: rattle-opt`)

_To be populated after Bazel verification, dup scan, planted-bug check, and FFI parity run._

## 3. Native Rust Backport & Verification (`stage: backport`)

_To be populated after clean native optimization, planted-bug check, exact-ℚ accuracy audit, linked code size check, and pinned CPU-0 multi-arm benchmark._
