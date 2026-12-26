use std::env;
use std::path::PathBuf;

fn copy_with_local_algebra(src: &PathBuf, dst: &PathBuf) {
    let text = std::fs::read_to_string(src).expect("read matrix_math.rs");
    let patched = text.replacen("use crate::algebra::*;", "use super::local_alg::*;", 1);
    std::fs::write(dst, patched).expect("write matrix_math copy");
}

fn main() {
    let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let build_dir = manifest_dir.parent().unwrap().join("build");
    println!("cargo:rustc-link-search=native={}", build_dir.display());
    println!("cargo:rustc-link-lib=dylib=clarabel_rattle");
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}", build_dir.display());
    println!(
        "cargo:rerun-if-changed={}",
        build_dir.join("libclarabel_rattle.so").display()
    );

    let default_src = manifest_dir
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .join("src/algebra/csc/matrix_math.rs");

    let upstream_src = env::var("CLARABEL_UPSTREAM_MATRIX_MATH_RS")
        .map(PathBuf::from)
        .unwrap_or_else(|_| default_src.clone());
    let cand_src = env::var("CLARABEL_MATRIX_MATH_RS")
        .map(PathBuf::from)
        .unwrap_or(default_src);

    println!("cargo:rerun-if-env-changed=CLARABEL_UPSTREAM_MATRIX_MATH_RS");
    println!("cargo:rerun-if-env-changed=CLARABEL_MATRIX_MATH_RS");
    println!("cargo:rerun-if-changed={}", upstream_src.display());
    println!("cargo:rerun-if-changed={}", cand_src.display());

    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());
    copy_with_local_algebra(&upstream_src, &out_dir.join("upstream_matrix_math.rs"));
    copy_with_local_algebra(&cand_src, &out_dir.join("candidate_matrix_math.rs"));
}
