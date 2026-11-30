//! Compiles cuda/walk.cu with nvcc into a static library when the `gpu` feature is enabled.
//! Environment: CUDA_HOME (toolkit root; `source code/env.sh`), FMM_CUDA_ARCH (default sm_89),
//! FMM_NVCC_DEFS (extra whitespace-separated nvcc arguments, e.g. `-DFMM_WPB=2 -DFMM_LEAN_RNG`).

use std::{env, path::PathBuf, process::Command};

fn main() {
    println!("cargo:rerun-if-changed=cuda/walk.cu");
    println!("cargo:rerun-if-env-changed=CUDA_HOME");
    println!("cargo:rerun-if-env-changed=FMM_CUDA_ARCH");
    println!("cargo:rerun-if-env-changed=FMM_NVCC_DEFS");
    if env::var_os("CARGO_FEATURE_GPU").is_none() {
        return;
    }
    let cuda = env::var("CUDA_HOME")
        .expect("CUDA_HOME must point to the CUDA toolkit (source code/env.sh), or build with --no-default-features");
    let arch = env::var("FMM_CUDA_ARCH").unwrap_or_else(|_| "sm_89".into());
    let out = PathBuf::from(env::var("OUT_DIR").unwrap());
    let lib = out.join("libfmmgpu.a");
    let status = Command::new(format!("{cuda}/bin/nvcc"))
        .args(["-O3", "--std=c++17", &format!("-arch={arch}"), "-lineinfo", "-Xcompiler", "-fPIC"])
        .args(env::var("FMM_NVCC_DEFS").unwrap_or_default().split_whitespace())
        .args(["-Xptxas", "-warn-spills", "-lib", "cuda/walk.cu", "-o"])
        .arg(&lib)
        .status()
        .expect("failed to run nvcc");
    assert!(status.success(), "nvcc failed");
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=fmmgpu");
    println!("cargo:rustc-link-search=native={cuda}/lib64");
    println!("cargo:rustc-link-lib=static=cudart_static");
    for l in ["stdc++", "dl", "rt", "pthread"] {
        println!("cargo:rustc-link-lib=dylib={l}");
    }
}
