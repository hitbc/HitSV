fn main() {
    let target = std::env::var("TARGET").unwrap();
    let dir = format!("{}/lib/{target}", env!("CARGO_MANIFEST_DIR"));
    assert!(
        std::path::Path::new(&dir).join("libsw_lib.a").is_file(),
        "Missing sw_lib for {target}. Supported targets: Linux x86_64 GNU and musl."
    );
    println!("cargo:rerun-if-changed={dir}/libsw_lib.a");
    println!("cargo:rustc-link-search=native={dir}");
    println!("cargo:rustc-link-lib=static=sw_lib");
}
