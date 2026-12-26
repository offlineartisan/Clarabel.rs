use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

macro_rules! define_matrix_math_arm {
    ($mod_name:ident, $file_name:expr) => {
        #[allow(dead_code, non_snake_case)]
        mod $mod_name {
            pub mod local_alg {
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

            mod impls {
                use super::local_alg;
                include!(concat!(env!("OUT_DIR"), "/", $file_name));

                #[inline(never)]
                pub fn call_axpby_t(
                    A: &local_alg::CscMatrix<f64>,
                    y: &mut [f64],
                    x: &[f64],
                    a: f64,
                    b: f64,
                ) {
                    _csc_axpby_T(A, y, x, a, b);
                }

                #[inline(never)]
                pub fn call_axpby_n(
                    A: &local_alg::CscMatrix<f64>,
                    y: &mut [f64],
                    x: &[f64],
                    a: f64,
                    b: f64,
                ) {
                    _csc_axpby_N(A, y, x, a, b);
                }
            }

            pub use impls::{call_axpby_n, call_axpby_t};
            pub use local_alg::CscMatrix;
        }
    };
}

define_matrix_math_arm!(upstream_arm, "upstream_matrix_math.rs");
define_matrix_math_arm!(candidate_arm, "candidate_matrix_math.rs");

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
    up_mat: upstream_arm::CscMatrix<f64>,
    cand_mat: candidate_arm::CscMatrix<f64>,
    colptr_u32: Vec<u32>,
    rowval_u32: Vec<u32>,
    x: Vec<f64>,
    y0: Vec<f64>,
    a: f64,
    b: f64,
}

fn build_case(
    name: String,
    m: usize,
    n: usize,
    colptr: Vec<usize>,
    rowval: Vec<usize>,
    nzval: Vec<f64>,
    x: Vec<f64>,
    y0: Vec<f64>,
    a: f64,
    b: f64,
) -> CscCase {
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
    let up_mat = upstream_arm::CscMatrix {
        m,
        n,
        colptr: colptr.clone(),
        rowval: rowval.clone(),
        nzval: nzval.clone(),
    };
    let cand_mat = candidate_arm::CscMatrix {
        m,
        n,
        colptr,
        rowval,
        nzval,
    };
    CscCase {
        name,
        up_mat,
        cand_mat,
        colptr_u32,
        rowval_u32,
        x,
        y0,
        a,
        b,
    }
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
    let x: Vec<f64> = (0..m).map(|_| rng.next_f64()).collect();
    let y0: Vec<f64> = (0..n).map(|_| rng.next_f64()).collect();
    build_case(name.to_string(), m, n, colptr, rowval, nzval, x, y0, a, b)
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
    let x: Vec<f64> = (0..m).map(|_| rng.next_f64()).collect();
    let y0: Vec<f64> = (0..n).map(|_| rng.next_f64()).collect();
    build_case(
        format!("edge_lens_a{a}_b{b}"),
        m,
        n,
        colptr,
        rowval,
        nzval,
        x,
        y0,
        a,
        b,
    )
}

fn run_rattle_base(c: &CscCase, y: &mut [f64]) {
    let nnz = c.cand_mat.nzval.len();
    unsafe {
        clarabel_rattle_csc_axpby_t_f64_base(
            c.cand_mat.m,
            c.cand_mat.n,
            nnz,
            c.colptr_u32.as_ptr(),
            c.colptr_u32.len(),
            c.rowval_u32.as_ptr(),
            c.rowval_u32.len(),
            c.cand_mat.nzval.as_ptr(),
            c.cand_mat.nzval.len(),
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
    let nnz = c.cand_mat.nzval.len();
    unsafe {
        clarabel_rattle_csc_axpby_t_f64_opt(
            c.cand_mat.m,
            c.cand_mat.n,
            nnz,
            c.colptr_u32.as_ptr(),
            c.colptr_u32.len(),
            c.rowval_u32.as_ptr(),
            c.rowval_u32.len(),
            c.cand_mat.nzval.as_ptr(),
            c.cand_mat.nzval.len(),
            c.x.as_ptr(),
            c.x.len(),
            y.as_mut_ptr(),
            y.len(),
            c.a,
            c.b,
        );
    }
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
    let mut worst_up_base = 0.0f64;
    let mut worst_cand_up = 0.0f64;
    let mut worst_cand_opt = 0.0f64;
    let mut total_outputs = 0usize;

    for c in &cases {
        let mut y_up = c.y0.clone();
        let mut y_cand = c.y0.clone();
        let mut y_base = c.y0.clone();
        let mut y_opt = c.y0.clone();
        upstream_arm::call_axpby_t(&c.up_mat, &mut y_up, &c.x, c.a, c.b);
        candidate_arm::call_axpby_t(&c.cand_mat, &mut y_cand, &c.x, c.a, c.b);
        run_rattle_base(c, &mut y_base);
        run_rattle_opt(c, &mut y_opt);

        let mut max_ub = 0.0f64;
        let mut max_cu = 0.0f64;
        let mut max_co = 0.0f64;
        let mut max_ulp_ub = 0u64;
        let mut max_ulp_cu = 0u64;
        for j in 0..c.cand_mat.n {
            assert!(y_up[j].is_finite() && y_cand[j].is_finite() && y_base[j].is_finite() && y_opt[j].is_finite());
            max_ub = max_ub.max((y_up[j] - y_base[j]).abs());
            max_cu = max_cu.max((y_cand[j] - y_up[j]).abs());
            max_co = max_co.max((y_cand[j] - y_opt[j]).abs());
            max_ulp_ub = max_ulp_ub.max(ulp_diff(y_up[j], y_base[j]));
            max_ulp_cu = max_ulp_cu.max(ulp_diff(y_cand[j], y_up[j]));
            assert!(
                (y_up[j] - y_base[j]).abs() < 1e-11
                    && (y_cand[j] - y_up[j]).abs() < 1e-11
                    && (y_cand[j] - y_opt[j]).abs() < 1e-11,
                "parity mismatch in {} col {}",
                c.name,
                j
            );
        }
        total_outputs += c.cand_mat.n;
        worst_up_base = worst_up_base.max(max_ub);
        worst_cand_up = worst_cand_up.max(max_cu);
        worst_cand_opt = worst_cand_opt.max(max_co);
        println!(
            "PARITY {:32} n={:4} nnz={:6} | |up-rbase|={:.2e}(ulp={:2}) | |cand-up|={:.2e}(ulp={:4}) | |cand-ropt|={:.2e}",
            c.name, c.cand_mat.n, c.cand_mat.nzval.len(), max_ub, max_ulp_ub, max_cu, max_ulp_cu, max_co
        );

        // Also check _csc_axpby_N parity
        let mut yn_up = c.x.clone();
        let mut yn_cand = c.x.clone();
        upstream_arm::call_axpby_n(&c.up_mat, &mut yn_up, &c.y0, c.a, c.b);
        candidate_arm::call_axpby_n(&c.cand_mat, &mut yn_cand, &c.y0, c.a, c.b);
        for i in 0..c.cand_mat.m {
            let d = (yn_up[i] - yn_cand[i]).abs();
            assert!(d < 1e-11, "axpby_N mismatch in {} row {}: up={} cand={}", c.name, i, yn_up[i], yn_cand[i]);
        }
    }
    println!(
        "PARITY PASS: {} cases, {} outputs | worst |up-rbase|={:.3e} | worst |cand-up|={:.3e} | worst |cand-ropt|={:.3e}",
        cases.len(),
        total_outputs,
        worst_up_base,
        worst_cand_up,
        worst_cand_opt
    );
}

fn dump_ref(path: &str, use_candidate: bool) {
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
        if use_candidate {
            candidate_arm::call_axpby_t(&c.cand_mat, &mut y_nat, &c.x, c.a, c.b);
        } else {
            upstream_arm::call_axpby_t(&c.up_mat, &mut y_nat, &c.x, c.a, c.b);
        }
        run_rattle_base(c, &mut y_base);
        run_rattle_opt(c, &mut y_opt);

        let comma = if idx + 1 < cases.len() { "," } else { "" };
        writeln!(out, "  {{").unwrap();
        writeln!(out, "    \"name\": {:?},", c.name).unwrap();
        writeln!(out, "    \"m\": {}, \"n\": {},", c.cand_mat.m, c.cand_mat.n).unwrap();
        writeln!(
            out,
            "    \"a_bits\": {}, \"b_bits\": {},",
            c.a.to_bits(),
            c.b.to_bits()
        )
        .unwrap();
        writeln!(out, "    \"colptr\": {:?},", c.cand_mat.colptr).unwrap();
        writeln!(out, "    \"rowval\": {:?},", c.cand_mat.rowval).unwrap();
        let nz_bits: Vec<u64> = c.cand_mat.nzval.iter().map(|v| v.to_bits()).collect();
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
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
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
            8usize,
        ),
        (
            make_random_csc("ShortCol_20000x10000_d2_neg1_0", 20000, 10000, 2, 0x4008, -1.0, 0.0),
            40usize,
        ),
    ];

    println!("=== _csc_axpby_T (interleaved 4-arm median over {rounds} rounds, taskset -c 0) ===");
    println!(
        "{:<32} {:>7} | {:>9} {:>9} {:>9} {:>9} | {:>8} {:>8}",
        "Workload", "nnz", "up_us", "cand_us", "rbase_us", "ropt_us", "up/cand", "up/ropt"
    );

    for (c, iters) in &workloads {
        let mut y_up = c.y0.clone();
        let mut y_cand = c.y0.clone();
        let mut y_base = c.y0.clone();
        let mut y_opt = c.y0.clone();

        // Warmup all 4 arms
        for _ in 0..5 {
            upstream_arm::call_axpby_t(&c.up_mat, &mut y_up, &c.x, c.a, c.b);
            candidate_arm::call_axpby_t(&c.cand_mat, &mut y_cand, &c.x, c.a, c.b);
            run_rattle_base(c, &mut y_base);
            run_rattle_opt(c, &mut y_opt);
        }

        let mut s_up = Vec::with_capacity(rounds);
        let mut s_cand = Vec::with_capacity(rounds);
        let mut s_base = Vec::with_capacity(rounds);
        let mut s_opt = Vec::with_capacity(rounds);

        for _ in 0..rounds {
            let t0 = Instant::now();
            for _ in 0..*iters {
                upstream_arm::call_axpby_t(&c.up_mat, &mut y_up, &c.x, c.a, c.b);
                std::hint::black_box(&y_up);
            }
            s_up.push(t0.elapsed().as_secs_f64() * 1e6 / (*iters as f64));

            let t0 = Instant::now();
            for _ in 0..*iters {
                candidate_arm::call_axpby_t(&c.cand_mat, &mut y_cand, &c.x, c.a, c.b);
                std::hint::black_box(&y_cand);
            }
            s_cand.push(t0.elapsed().as_secs_f64() * 1e6 / (*iters as f64));

            let t0 = Instant::now();
            for _ in 0..*iters {
                run_rattle_base(c, &mut y_base);
                std::hint::black_box(&y_base);
            }
            s_base.push(t0.elapsed().as_secs_f64() * 1e6 / (*iters as f64));

            let t0 = Instant::now();
            for _ in 0..*iters {
                run_rattle_opt(c, &mut y_opt);
                std::hint::black_box(&y_opt);
            }
            s_opt.push(t0.elapsed().as_secs_f64() * 1e6 / (*iters as f64));
        }

        let m_up = median(&mut s_up);
        let m_cand = median(&mut s_cand);
        let m_base = median(&mut s_base);
        let m_opt = median(&mut s_opt);
        println!(
            "{:<32} {:>7} | {:>9.3} {:>9.3} {:>9.3} {:>9.3} | {:>7.2}x {:>7.2}x",
            c.name,
            c.cand_mat.nzval.len(),
            m_up,
            m_cand,
            m_base,
            m_opt,
            m_up / m_cand,
            m_up / m_opt
        );
    }

    println!("\n=== _csc_axpby_N (interleaved 2-arm median over {rounds} rounds, taskset -c 0) ===");
    println!(
        "{:<32} {:>7} | {:>9} {:>9} | {:>8}",
        "Workload", "nnz", "up_us", "cand_us", "up/cand"
    );
    for (c, iters) in &workloads {
        let mut yn_up = c.x.clone();
        let mut yn_cand = c.x.clone();
        for _ in 0..5 {
            upstream_arm::call_axpby_n(&c.up_mat, &mut yn_up, &c.y0, c.a, c.b);
            candidate_arm::call_axpby_n(&c.cand_mat, &mut yn_cand, &c.y0, c.a, c.b);
        }
        let mut s_up = Vec::with_capacity(rounds);
        let mut s_cand = Vec::with_capacity(rounds);
        for _ in 0..rounds {
            let t0 = Instant::now();
            for _ in 0..*iters {
                upstream_arm::call_axpby_n(&c.up_mat, &mut yn_up, &c.y0, c.a, c.b);
                std::hint::black_box(&yn_up);
            }
            s_up.push(t0.elapsed().as_secs_f64() * 1e6 / (*iters as f64));

            let t0 = Instant::now();
            for _ in 0..*iters {
                candidate_arm::call_axpby_n(&c.cand_mat, &mut yn_cand, &c.y0, c.a, c.b);
                std::hint::black_box(&yn_cand);
            }
            s_cand.push(t0.elapsed().as_secs_f64() * 1e6 / (*iters as f64));
        }
        let m_up = median(&mut s_up);
        let m_cand = median(&mut s_cand);
        println!(
            "{:<32} {:>7} | {:>9.3} {:>9.3} | {:>7.2}x",
            c.name,
            c.cand_mat.nzval.len(),
            m_up,
            m_cand,
            m_up / m_cand
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!(
            "Usage: clarabel-rattle-harness [--parity | --bench [rounds] | --dump-both <up.json> <cand.json>]"
        );
        std::process::exit(2);
    }
    match args[1].as_str() {
        "--parity" => run_parity(),
        "--bench" => {
            let rounds = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(25);
            run_bench(rounds);
        }
        "--dump-both" => {
            let p_up = args.get(2).expect("missing upstream json path");
            let p_cand = args.get(3).expect("missing candidate json path");
            dump_ref(p_up, false);
            dump_ref(p_cand, true);
        }
        other => {
            eprintln!("Unknown mode: {other}");
            std::process::exit(2);
        }
    }
}
