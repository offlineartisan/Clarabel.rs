use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

/// Minimal local `algebra` module exposing the exact types/traits that
/// `src/algebra/csc/matrix_math.rs` imports via `use crate::algebra::*;`,
/// allowing us to compile and execute Clarabel's verbatim `matrix_math.rs`
/// without altering Clarabel's public API.
#[allow(dead_code, non_snake_case)]
pub mod algebra {
    pub use clarabel::algebra::{FloatT, VectorMath};

    #[derive(Copy, Clone, Debug, PartialEq, Eq)]
    pub enum MatrixTriangle {
        Triu,
        Tril,
    }

    pub struct CscMatrix<T = f64> {
        pub m: usize,
        pub n: usize,
        pub colptr: Vec<usize>,
        pub rowval: Vec<usize>,
        pub nzval: Vec<T>,
    }

    impl<T> CscMatrix<T> {
        pub fn t(&self) -> Adjoint<'_, Self> {
            Adjoint { src: self }
        }
    }

    pub struct Adjoint<'a, M> {
        pub src: &'a M,
    }

    pub struct Symmetric<'a, M> {
        pub src: &'a M,
        pub uplo: MatrixTriangle,
    }

    pub trait MatrixVectorMultiply<T> {
        fn gemv(&self, y: &mut [T], x: &[T], a: T, b: T);
    }

    pub trait SymMatrixMath<T> {
        fn symv(&self, y: &mut [T], x: &[T], a: T, b: T);
        fn quad_form(&self, y: &[T], x: &[T]) -> T;
    }

    pub trait MatrixMath<T> {
        fn col_sums(&self, sums: &mut [T]);
        fn row_sums(&self, sums: &mut [T]);
        fn col_norms(&self, norms: &mut [T]);
        fn col_norms_no_reset(&self, norms: &mut [T]);
        fn col_norms_sym(&self, norms: &mut [T]);
        fn col_norms_sym_no_reset(&self, norms: &mut [T]);
        fn row_norms(&self, norms: &mut [T]);
        fn row_norms_no_reset(&self, norms: &mut [T]);
    }

    pub trait MatrixMathMut<T> {
        fn scale(&mut self, c: T);
        fn negate(&mut self);
        fn lscale(&mut self, l: &[T]);
        fn rscale(&mut self, r: &[T]);
        fn lrscale(&mut self, l: &[T], r: &[T]);
    }
}

#[allow(dead_code, non_snake_case)]
mod matrix_math_under_test {
    include!(concat!(env!("OUT_DIR"), "/matrix_math_under_test.rs"));
}

use crate::algebra::{CscMatrix as LocalCscMatrix, MatrixVectorMultiply};

extern "C" {
    fn clarabel_rattle_csc_axpby_t_f64_base(
        m: usize,
        n: usize,
        nnz: usize,
        colptr_ptr: *const u32,
        colptr_len: usize,
        rowval_ptr: *const u32,
        rowval_len: usize,
        nzval_ptr: *const f64,
        nzval_len: usize,
        x_ptr: *const f64,
        x_len: usize,
        y_ptr: *mut f64,
        y_len: usize,
        a: f64,
        b: f64,
    );

    fn clarabel_rattle_csc_axpby_t_f64_opt(
        m: usize,
        n: usize,
        nnz: usize,
        colptr_ptr: *const u32,
        colptr_len: usize,
        rowval_ptr: *const u32,
        rowval_len: usize,
        nzval_ptr: *const f64,
        nzval_len: usize,
        x_ptr: *const f64,
        x_len: usize,
        y_ptr: *mut f64,
        y_len: usize,
        a: f64,
        b: f64,
    );
}

struct XorShift64(u64);

impl XorShift64 {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn next_f64(&mut self) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        3.0 * u - 1.5
    }
}

struct CscCase {
    name: String,
    mat: LocalCscMatrix<f64>,
    colptr_u32: Vec<u32>,
    rowval_u32: Vec<u32>,
    x: Vec<f64>,
    y0: Vec<f64>,
    a: f64,
    b: f64,
}

fn make_random_csc(
    name: &str,
    m: usize,
    n: usize,
    avg_nnz_per_col: usize,
    seed: u64,
    a: f64,
    b: f64,
) -> CscCase {
    let mut rng = XorShift64::new(seed);
    let mut colptr = Vec::with_capacity(n + 1);
    let mut rowval = Vec::new();
    let mut nzval = Vec::new();
    colptr.push(0usize);
    for j in 0..n {
        let count = if avg_nnz_per_col == 0 {
            0
        } else {
            let spread = (avg_nnz_per_col / 2).max(1);
            let base = avg_nnz_per_col - spread / 2;
            let raw = base + (rng.next_u64() as usize % (spread + 1));
            if j % 17 == 0 {
                0
            } else {
                raw.min(m)
            }
        };
        let mut rows = Vec::with_capacity(count);
        if count > 0 {
            let step = (m / count).max(1);
            let mut r = (rng.next_u64() as usize) % step;
            for _ in 0..count {
                if r >= m {
                    break;
                }
                rows.push(r);
                r += 1 + ((rng.next_u64() as usize) % step);
            }
        }
        for r in rows {
            rowval.push(r);
            nzval.push(rng.next_f64());
        }
        colptr.push(rowval.len());
    }
    // Validate via real clarabel::algebra::CscMatrix::check_format
    let check_mat = clarabel::algebra::CscMatrix::new(
        m,
        n,
        colptr.clone(),
        rowval.clone(),
        nzval.clone(),
    );
    assert!(check_mat.check_format().is_ok());

    let colptr_u32: Vec<u32> = colptr.iter().map(|&v| v as u32).collect();
    let rowval_u32: Vec<u32> = rowval.iter().map(|&v| v as u32).collect();
    let x: Vec<f64> = (0..m).map(|_| rng.next_f64()).collect();
    let y0: Vec<f64> = (0..n).map(|_| rng.next_f64()).collect();
    let mat = LocalCscMatrix {
        m,
        n,
        colptr,
        rowval,
        nzval,
    };
    CscCase {
        name: name.to_string(),
        mat,
        colptr_u32,
        rowval_u32,
        x,
        y0,
        a,
        b,
    }
}

fn make_edge_lengths_csc(a: f64, b: f64, seed: u64) -> CscCase {
    let lens = [
        0usize, 1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65,
    ];
    let m = 80usize;
    let n = lens.len();
    let mut rng = XorShift64::new(seed);
    let mut colptr = Vec::with_capacity(n + 1);
    let mut rowval = Vec::new();
    let mut nzval = Vec::new();
    colptr.push(0);
    for &len in &lens {
        for r in 0..len {
            rowval.push(r);
            nzval.push(rng.next_f64());
        }
        colptr.push(rowval.len());
    }
    let check_mat = clarabel::algebra::CscMatrix::new(
        m,
        n,
        colptr.clone(),
        rowval.clone(),
        nzval.clone(),
    );
    assert!(check_mat.check_format().is_ok());

    let colptr_u32: Vec<u32> = colptr.iter().map(|&v| v as u32).collect();
    let rowval_u32: Vec<u32> = rowval.iter().map(|&v| v as u32).collect();
    let x: Vec<f64> = (0..m).map(|_| rng.next_f64()).collect();
    let y0: Vec<f64> = (0..n).map(|_| rng.next_f64()).collect();
    let mat = LocalCscMatrix {
        m,
        n,
        colptr,
        rowval,
        nzval,
    };
    CscCase {
        name: format!("edge_lens_a{a}_b{b}"),
        mat,
        colptr_u32,
        rowval_u32,
        x,
        y0,
        a,
        b,
    }
}

fn run_rattle_base(c: &CscCase, y: &mut [f64]) {
    let nnz = c.mat.nzval.len();
    unsafe {
        clarabel_rattle_csc_axpby_t_f64_base(
            c.mat.m,
            c.mat.n,
            nnz,
            c.colptr_u32.as_ptr(),
            c.colptr_u32.len(),
            c.rowval_u32.as_ptr(),
            c.rowval_u32.len(),
            c.mat.nzval.as_ptr(),
            c.mat.nzval.len(),
            c.x.as_ptr(),
            c.x.len(),
            y.as_mut_ptr(),
            y.len(),
            c.a,
            c.b,
        );
    }
}

fn run_rattle_opt(c: &CscCase, y: &mut [f64]) {
    let nnz = c.mat.nzval.len();
    unsafe {
        clarabel_rattle_csc_axpby_t_f64_opt(
            c.mat.m,
            c.mat.n,
            nnz,
            c.colptr_u32.as_ptr(),
            c.colptr_u32.len(),
            c.rowval_u32.as_ptr(),
            c.rowval_u32.len(),
            c.mat.nzval.as_ptr(),
            c.mat.nzval.len(),
            c.x.as_ptr(),
            c.x.len(),
            y.as_mut_ptr(),
            y.len(),
            c.a,
            c.b,
        );
    }
}

#[inline(never)]
fn run_native(c: &CscCase, y: &mut [f64]) {
    c.mat.t().gemv(y, &c.x, c.a, c.b);
}

fn ulp_diff(a: f64, b: f64) -> u64 {
    if a == b {
        return 0;
    }
    let ua = a.to_bits() as i64;
    let ub = b.to_bits() as i64;
    let oa = if ua < 0 { i64::MIN - ua } else { ua };
    let ob = if ub < 0 { i64::MIN - ub } else { ub };
    oa.abs_diff(ob)
}

fn parity_suite() -> Vec<CscCase> {
    vec![
        make_edge_lengths_csc(1.0, 0.0, 0x1001),
        make_edge_lengths_csc(-1.0, 0.0, 0x1002),
        make_edge_lengths_csc(1.0, 1.0, 0x1003),
        make_edge_lengths_csc(-1.0, -1.0, 0x1004),
        make_edge_lengths_csc(2.5, -3.25, 0x1005),
        make_edge_lengths_csc(0.0, 2.5, 0x1006),
        make_edge_lengths_csc(0.0, 0.0, 0x1007),
        make_random_csc("med_m2000_n1000_d16_neg1_0", 2000, 1000, 16, 0x2001, -1.0, 0.0),
        make_random_csc("med_m2000_n1000_d16_gen", 2000, 1000, 16, 0x2002, 1.75, -0.375),
        make_random_csc("densecol_m1000_n400_d80_1_1", 1000, 400, 80, 0x2003, 1.0, 1.0),
        make_random_csc("shortcol_m2000_n1000_d2_neg1_1", 2000, 1000, 2, 0x2004, -1.0, 1.0),
    ]
}

fn run_parity() {
    let cases = parity_suite();
    let mut worst_abs_native_vs_base = 0.0f64;
    let mut worst_abs_native_vs_opt = 0.0f64;
    let mut worst_abs_opt_vs_base = 0.0f64;
    let mut total_outputs = 0usize;

    for c in &cases {
        let mut y_nat = c.y0.clone();
        let mut y_base = c.y0.clone();
        let mut y_opt = c.y0.clone();
        run_native(c, &mut y_nat);
        run_rattle_base(c, &mut y_base);
        run_rattle_opt(c, &mut y_opt);

        let mut max_nb = 0.0f64;
        let mut max_no = 0.0f64;
        let mut max_ob = 0.0f64;
        let mut max_ulp_nb = 0u64;
        let mut max_ulp_ob = 0u64;
        for j in 0..c.mat.n {
            assert!(y_nat[j].is_finite(), "non-finite native in {}", c.name);
            assert!(y_base[j].is_finite(), "non-finite base in {}", c.name);
            assert!(y_opt[j].is_finite(), "non-finite opt in {}", c.name);
            let d_nb = (y_nat[j] - y_base[j]).abs();
            let d_no = (y_nat[j] - y_opt[j]).abs();
            let d_ob = (y_opt[j] - y_base[j]).abs();
            max_nb = max_nb.max(d_nb);
            max_no = max_no.max(d_no);
            max_ob = max_ob.max(d_ob);
            max_ulp_nb = max_ulp_nb.max(ulp_diff(y_nat[j], y_base[j]));
            max_ulp_ob = max_ulp_ob.max(ulp_diff(y_opt[j], y_base[j]));
            assert!(
                d_nb < 1e-11 && d_no < 1e-11 && d_ob < 1e-11,
                "parity mismatch in {} col {}: nat={} base={} opt={}",
                c.name,
                j,
                y_nat[j],
                y_base[j],
                y_opt[j]
            );
        }
        total_outputs += c.mat.n;
        worst_abs_native_vs_base = worst_abs_native_vs_base.max(max_nb);
        worst_abs_native_vs_opt = worst_abs_native_vs_opt.max(max_no);
        worst_abs_opt_vs_base = worst_abs_opt_vs_base.max(max_ob);
        println!(
            "PARITY {:32} n={:4} nnz={:6} | max|nat-base|={:.3e} (ulp={:3}) | max|opt-base|={:.3e} (ulp={:3}) | max|nat-opt|={:.3e}",
            c.name, c.mat.n, c.mat.nzval.len(), max_nb, max_ulp_nb, max_ob, max_ulp_ob, max_no
        );
    }
    println!(
        "PARITY PASS: {} cases, {} outputs | worst |nat-base|={:.3e} | worst |opt-base|={:.3e} | worst |nat-opt|={:.3e}",
        cases.len(),
        total_outputs,
        worst_abs_native_vs_base,
        worst_abs_opt_vs_base,
        worst_abs_native_vs_opt
    );
}

fn dump_ref(path: &str) {
    let cases = vec![
        make_edge_lengths_csc(1.0, 0.0, 0x1001),
        make_edge_lengths_csc(-1.0, 0.0, 0x1002),
        make_edge_lengths_csc(1.0, 1.0, 0x1003),
        make_edge_lengths_csc(-1.0, -1.0, 0x1004),
        make_edge_lengths_csc(2.5, -3.25, 0x1005),
        make_edge_lengths_csc(0.0, 2.5, 0x1006),
        make_random_csc("accuracy_m400_n200_d24_neg1_0", 400, 200, 24, 0x3001, -1.0, 0.0),
        make_random_csc("accuracy_m400_n200_d24_gen", 400, 200, 24, 0x3002, 1.375, -0.625),
        make_random_csc("accuracy_m400_n200_d64_1_1", 400, 200, 64, 0x3003, 1.0, 1.0),
    ];
    let mut out = BufWriter::new(File::create(path).expect("create dump file"));
    writeln!(out, "[").unwrap();
    for (idx, c) in cases.iter().enumerate() {
        let mut y_nat = c.y0.clone();
        let mut y_base = c.y0.clone();
        let mut y_opt = c.y0.clone();
        run_native(c, &mut y_nat);
        run_rattle_base(c, &mut y_base);
        run_rattle_opt(c, &mut y_opt);

        let comma = if idx + 1 < cases.len() { "," } else { "" };
        writeln!(out, "  {{").unwrap();
        writeln!(out, "    \"name\": {:?},", c.name).unwrap();
        writeln!(out, "    \"m\": {}, \"n\": {},", c.mat.m, c.mat.n).unwrap();
        writeln!(
            out,
            "    \"a_bits\": {}, \"b_bits\": {},",
            c.a.to_bits(),
            c.b.to_bits()
        )
        .unwrap();
        writeln!(out, "    \"colptr\": {:?},", c.mat.colptr).unwrap();
        writeln!(out, "    \"rowval\": {:?},", c.mat.rowval).unwrap();
        let nz_bits: Vec<u64> = c.mat.nzval.iter().map(|v| v.to_bits()).collect();
        let x_bits: Vec<u64> = c.x.iter().map(|v| v.to_bits()).collect();
        let y0_bits: Vec<u64> = c.y0.iter().map(|v| v.to_bits()).collect();
        let ynat_bits: Vec<u64> = y_nat.iter().map(|v| v.to_bits()).collect();
        let ybase_bits: Vec<u64> = y_base.iter().map(|v| v.to_bits()).collect();
        let yopt_bits: Vec<u64> = y_opt.iter().map(|v| v.to_bits()).collect();
        writeln!(out, "    \"nzval_bits\": {:?},", nz_bits).unwrap();
        writeln!(out, "    \"x_bits\": {:?},", x_bits).unwrap();
        writeln!(out, "    \"y0_bits\": {:?},", y0_bits).unwrap();
        writeln!(out, "    \"y_native_bits\": {:?},", ynat_bits).unwrap();
        writeln!(out, "    \"y_rattle_base_bits\": {:?},", ybase_bits).unwrap();
        writeln!(out, "    \"y_rattle_opt_bits\": {:?}", yopt_bits).unwrap();
        writeln!(out, "  }}{}", comma).unwrap();
    }
    writeln!(out, "]").unwrap();
    out.flush().unwrap();
    println!("Dumped {} cases to {}", cases.len(), path);
}

fn median_us<F: FnMut()>(mut f: F, warmup: usize, rounds: usize, iters_per_round: usize) -> f64 {
    for _ in 0..warmup {
        f();
    }
    let mut samples = Vec::with_capacity(rounds);
    for _ in 0..rounds {
        let t0 = Instant::now();
        for _ in 0..iters_per_round {
            f();
        }
        let dt = t0.elapsed().as_secs_f64() * 1e6 / (iters_per_round as f64);
        samples.push(dt);
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    samples[rounds / 2]
}

fn run_bench(rounds: usize) {
    let workloads = vec![
        (
            make_random_csc("L1_1000x500_d16_neg1_0", 1000, 500, 16, 0x4001, -1.0, 0.0),
            200usize,
        ),
        (
            make_random_csc("L1_1000x500_d16_gen", 1000, 500, 16, 0x4002, 2.5, -0.5),
            200usize,
        ),
        (
            make_random_csc("L2_8000x4000_d16_neg1_0", 8000, 4000, 16, 0x4003, -1.0, 0.0),
            40usize,
        ),
        (
            make_random_csc("L2_8000x4000_d16_gen", 8000, 4000, 16, 0x4004, 2.5, -0.5),
            40usize,
        ),
        (
            make_random_csc("DenseCol_4000x2000_d80_neg1_0", 4000, 2000, 80, 0x4005, -1.0, 0.0),
            20usize,
        ),
        (
            make_random_csc("DenseCol_4000x2000_d80_gen", 4000, 2000, 80, 0x4006, 2.5, -0.5),
            20usize,
        ),
        (
            make_random_csc("L3_40000x20000_d20_neg1_0", 40000, 20000, 20, 0x4007, -1.0, 0.0),
            5usize,
        ),
        (
            make_random_csc("ShortCol_20000x10000_d2_neg1_0", 20000, 10000, 2, 0x4008, -1.0, 0.0),
            50usize,
        ),
    ];

    println!(
        "{:<32} {:>7} | {:>10} {:>10} {:>10} | {:>9} {:>9}",
        "Workload", "nnz", "native_us", "rbase_us", "ropt_us", "rbase/nat", "rbase/ropt"
    );
    for (c, iters) in &workloads {
        let mut y_nat = c.y0.clone();
        let mut y_base = c.y0.clone();
        let mut y_opt = c.y0.clone();

        let t_nat = median_us(
            || {
                run_native(c, &mut y_nat);
                std::hint::black_box(&y_nat);
            },
            5,
            rounds,
            *iters,
        );
        let t_base = median_us(
            || {
                run_rattle_base(c, &mut y_base);
                std::hint::black_box(&y_base);
            },
            5,
            rounds,
            *iters,
        );
        let t_opt = median_us(
            || {
                run_rattle_opt(c, &mut y_opt);
                std::hint::black_box(&y_opt);
            },
            5,
            rounds,
            *iters,
        );
        println!(
            "{:<32} {:>7} | {:>10.3} {:>10.3} {:>10.3} | {:>8.2}x {:>8.2}x",
            c.name,
            c.mat.nzval.len(),
            t_nat,
            t_base,
            t_opt,
            t_base / t_nat,
            t_base / t_opt
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!(
            "Usage: clarabel-rattle-harness [--parity | --bench [rounds] | --dump-ref <path>]"
        );
        std::process::exit(2);
    }
    match args[1].as_str() {
        "--parity" => run_parity(),
        "--bench" => {
            let rounds = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(25);
            run_bench(rounds);
        }
        "--dump-ref" => {
            let path = args.get(2).expect("missing path for --dump-ref");
            dump_ref(path);
        }
        other => {
            eprintln!("Unknown mode: {other}");
            std::process::exit(2);
        }
    }
}
