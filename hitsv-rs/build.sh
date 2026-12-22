#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source scripts/build-env.sh
# A standalone libclang may lack its resource headers on a minimal GNU host.
if ! command -v clang >/dev/null && [[ -z ${BINDGEN_EXTRA_CLANG_ARGS:-} && -z ${BINDGEN_EXTRA_CLANG_ARGS_x86_64_unknown_linux_gnu:-} ]]; then
    export BINDGEN_EXTRA_CLANG_ARGS_x86_64_unknown_linux_gnu="-isystem $(gcc -print-file-name=include)"
fi
case ${1:-native} in
    native) cargo build --locked --release -p hitsv ;;
    test) cargo test --locked --release --workspace --all-features ;;
    musl) bash scripts/build-musl.sh build ;;
    musl-test) bash scripts/build-musl.sh test ;;
    *) echo "Usage: bash build.sh [native|test|musl|musl-test]" >&2; exit 2 ;;
esac
