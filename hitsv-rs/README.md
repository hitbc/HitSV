# HitSV 3.0.0 build instructions

This directory builds independently on x86-64 Linux. Keep `Cargo.lock`, the hidden `.cargo/` directory and both static libraries under `crates/sw_lib/lib/` when copying it. The [main README](https://github.com/hitbc/HitSV#usage) covers calling and examples.

Install Rust 1.89+ with Cargo, GCC, Make, CMake, pkg-config, Clang and libclang. For static builds, install musl development headers, musl-gcc, binutils and the Rust target (`rustup target add x86_64-unknown-linux-musl`).

Run the following commands from this directory. Cargo downloads missing dependencies from crates.io and caches them locally. All builds use `--locked` to preserve the versions in `Cargo.lock`.

```bash
bash build.sh native
./target/release/hitsv --version
bash build.sh test
bash build.sh musl-test
./target/x86_64-unknown-linux-musl/release/hitsv --version
```

Use `bash build.sh musl` for just the static build. Set `CARGO_BUILD_JOBS` to control build parallelism and `LIBCLANG_PATH` for a nonstandard libclang location. To prepare for offline builds on the same machine, run `cargo fetch --locked` while connected.

The Rust adapter in `crates/sw_lib/src` links the matching precompiled alignment library at build time. Rebuilding the alignment library or targeting other platforms requires separate access to its implementation. Confirm redistribution rights and applicable source requirements before distributing the library or linked executables.
