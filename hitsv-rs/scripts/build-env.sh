# Source from bash before Cargo when the host libclang is incomplete.
# Prefer a libclang beside the selected clang binary (including Conda symlinks).
if [[ -z ${LIBCLANG_PATH:-} ]] && command -v clang >/dev/null 2>&1; then
    _hitsv_clang_root=$(dirname "$(dirname "$(readlink -f "$(command -v clang)")")")
    if compgen -G "$_hitsv_clang_root/lib/libclang.so*" >/dev/null; then
        export LIBCLANG_PATH="$_hitsv_clang_root/lib"
    fi
    unset _hitsv_clang_root
fi

# Some older enterprise distributions pair a recent GCC with a system
# assembler that predates VPCLMULQDQ. Prefer the installed toolset's binutils
# only on those x86 hosts. Keep the selected compiler and any user overrides.
if [[ $(uname -m) == x86_64 && -x /opt/rh/devtoolset-11/root/usr/bin/as ]] &&
   command -v gcc >/dev/null 2>&1 &&
   ! printf '%s\n' 'vpclmulqdq $0,%zmm0,%zmm1,%zmm2' | as -o /dev/null - >/dev/null 2>&1; then
    export PATH="$(dirname "$(command -v gcc)"):/opt/rh/devtoolset-11/root/usr/bin:$PATH"
fi
