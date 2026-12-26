use std::env;
use std::path::PathBuf;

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

    // Allow selecting a specific matrix_math.rs path (e.g. from another branch/worktree)
    // while defaulting to the live checkout's src/algebra/csc/matrix_math.rs.
    let default_src = manifest_dir
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .join("src/algebra/csc/matrix_math.rs");
    let target_src = env::var("CLARABEL_MATRIX_MATH_RS")
        .map(PathBuf::from)
        .unwrap_or(default_src);
    println!("cargo:rerun-if-env-changed=CLARABEL_MATRIX_MATH_RS");
    println!("cargo:rerun-if-changed={}", target_src.display());

    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());
    let copy_path = out_dir.join("matrix_math_under_test.rs");
    std::fs::copy(&target_src, &copy_path).expect("copy target matrix_math.rs");
}
