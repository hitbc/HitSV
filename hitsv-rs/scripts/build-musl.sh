#!/usr/bin/env bash
# Build the x86-64 Linux static executable using the target's bundled libc and
# Rust linker. musl-gcc compiles the native dependencies, not host build tools.
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
source scripts/build-env.sh
target=x86_64-unknown-linux-musl
case ${1:-build} in
    build|test) task=${1:-build} ;;
    *) echo 'Usage: bash scripts/build-musl.sh [build|test]' >&2; exit 2 ;;
esac
fail() { echo "$*" >&2; exit 2; }
[[ $(uname -s)-$(uname -m) == Linux-x86_64 ]] || fail 'Requires x86-64 Linux.'
for tool in rustc cargo readelf; do
    command -v "$tool" >/dev/null || fail "Missing tool: $tool"
done
sysroot=${MUSL_RUST_SYSROOT:-$(rustc --print sysroot)}
[[ -d "$sysroot/lib/rustlib/$target/lib/self-contained" ]] ||
    fail "Install the Rust target first: rustup target add $target"
cc=${CC_x86_64_unknown_linux_musl:-musl-gcc}
command -v "$cc" >/dev/null || fail "Install musl-gcc or set CC_x86_64_unknown_linux_musl."
# Bindgen runs on the host. Point it at the same libc headers as the C compiler.
search=$("$cc" -E -v -x c /dev/null 2>&1)
include=${MUSL_INCLUDE:-}
if [[ -z $include ]]; then
    while read -r dir; do
        if [[ -f "$dir/bits/alltypes.h" && -f "$dir/features.h" ]]; then
            include=$dir
            break
        fi
    done <<< "$search"
fi
[[ -n "$include" && -f "$include/bits/alltypes.h" ]] ||
    fail 'Cannot locate musl headers. Set MUSL_INCLUDE to the musl include directory.'
printf '#include <features.h>\n#ifdef __GLIBC__\n#error Unexpected glibc headers\n#endif\n' |
    "$cc" -E -x c - >/dev/null
export CC_x86_64_unknown_linux_musl="$cc"
export BINDGEN_EXTRA_CLANG_ARGS_x86_64_unknown_linux_musl="-nostdinc -isystem \"$include\""
export LIBZ_SYS_STATIC=1
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/target}"
# HTSlib assertions can embed absolute source paths through __FILE__.
# Quote this option for cc-rs when the build tree contains spaces.
mkdir -p "$CARGO_TARGET_DIR"
build_root=$(cd "$CARGO_TARGET_DIR" && pwd -P)
export CC_SHELL_ESCAPED_FLAGS=1
printf -v map_flag '%q' "-ffile-prefix-map=$build_root=/build"
export CFLAGS_x86_64_unknown_linux_musl="${CFLAGS_x86_64_unknown_linux_musl:-} $map_flag"
# Use Cargo's encoded form to keep paths containing spaces intact.
sep=$'\037'
flags=("--sysroot=$sysroot" -Clinker=rust-lld -Ctarget-feature=+crt-static -Cstrip=symbols
       "--remap-path-prefix=$HOME=/local" "--remap-path-prefix=$(cd .. && pwd -P)=/src"
       "--remap-path-prefix=$(rustc --print sysroot)=/rust" "--remap-path-prefix=$sysroot=/rust-musl")
printf -v CARGO_ENCODED_RUSTFLAGS "%s$sep" "${flags[@]}"
export CARGO_ENCODED_RUSTFLAGS=${CARGO_ENCODED_RUSTFLAGS%"$sep"}
args=(--release --target "$target" --locked -j "${CARGO_BUILD_JOBS:-2}")
if [[ $task == test ]]; then
    # rustdoc needs the target sysroot explicitly for an unpacked Rust target.
    export CARGO_ENCODED_RUSTDOCFLAGS="--sysroot=$sysroot${sep}-Clinker=rust-lld${sep}-Ctarget-feature=+crt-static"
    cargo test "${args[@]}" --workspace --all-features
fi
# Integration tests can replace the top-level executable with a build that
# includes dev-dependency features. Always verify the normal release last.
cargo build "${args[@]}" -p hitsv
binary="$CARGO_TARGET_DIR/$target/release/hitsv"
headers=$(readelf -lW "$binary")
dynamic=$(readelf -dW "$binary")
if grep -qw INTERP <<< "$headers" || grep -q '(NEEDED)' <<< "$dynamic"; then
    fail "Unexpected dynamic dependency in $binary"
fi
"$binary" --version
sha256sum "$binary"
