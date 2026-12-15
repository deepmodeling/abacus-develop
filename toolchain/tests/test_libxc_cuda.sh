#!/usr/bin/env bash
# Exercise stage 3 with a local archive and a recording CMake executable.
set -eo pipefail
export SCRIPTDIR
SCRIPTDIR=$(cd "$(dirname "$0")/../scripts" && pwd -P)
source "$SCRIPTDIR/package_versions.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export ROOTDIR="$tmp" BUILDDIR="$tmp/build" INSTALLDIR="$tmp/install"
export SETUPFILE="$INSTALLDIR/setup"
mkdir -p "$BUILDDIR" "$INSTALLDIR" "$tmp/bin" "$tmp/scripts/stage3"
cp "$SCRIPTDIR/stage3/install_libxc.sh" "$tmp/scripts/stage3/"
printf 'source "%s/package_versions.sh"\n' "$SCRIPTDIR" > "$tmp/scripts/package_versions.sh"
ln -s "$SCRIPTDIR"/{common_vars,signal_trap,tool_kit}.sh "$tmp/scripts/"
printf 'with_libxc=__INSTALL__\n' > "$INSTALLDIR/toolchain.conf"
ln -s /bin/true "$tmp/bin/make"
cat > "$tmp/bin/cmake" <<'EOF'
#!/bin/bash
printf '%s\n' "$@" >> "$ROOTDIR/args"
for opt in "$@"; do
  if [[ "$opt" == -DCMAKE_INSTALL_PREFIX=* ]]; then
    mkdir -p "${opt#*=}"
  fi
done
exit "${fail_cmake:-0}"
EOF
chmod +x "$tmp/bin/cmake"
export PATH="$tmp/bin:$PATH"

stage() {
  : > "$INSTALLDIR/toolchain.env"
  : > "$SETUPFILE"
  : > "$tmp/args"
  ENABLE_CUDA="$1" ARCH_NUM="$2" bash -e "$tmp/scripts/stage3/install_libxc.sh"
}

for variant in main alt; do
  load_package_vars libxc "$variant"
  mkdir "$tmp/libxc-$libxc_ver"
  archive="$BUILDDIR/libxc-$libxc_ver.tar.bz2"
  tar -cjf "$archive" -C "$tmp" "libxc-$libxc_ver"
  printf 'libxc_%s_sha256=%s\n' "$variant" "$(sha256sum "$archive" | cut -d' ' -f1)" >> "$tmp/scripts/package_versions.sh"
done

stage __FALSE__ no
grep -Fx -- "-DCMAKE_INSTALL_PREFIX=$INSTALLDIR/libxc-$libxc_main_ver" "$tmp/args"
for arch in 70 80; do
  stage __TRUE__ "$arch"
  grep -Fx -- "-DENABLE_CUDA=ON" "$tmp/args"
  grep -Fx -- "-DCMAKE_CUDA_ARCHITECTURES=$arch" "$tmp/args"
  stage __TRUE__ "$arch"
  test ! -s "$tmp/args"
  (
    source "$SCRIPTDIR/tool_kit.sh"
    source "$SETUPFILE"
    cmake_args=()
    source "$SCRIPTDIR/lib/libxc_cmake.sh"
    printf '%s\n' "${cmake_args[@]}" | grep -Fx -- "-DENABLE_LIBXC_CUDA=ON"
    test "$LIBXC_ROOT" = "$INSTALLDIR/libxc-$libxc_main_ver-cuda-sm$arch"
  )
done
if fail_cmake=1 stage __TRUE__ 90; then exit 1; fi
test ! -e "$INSTALLDIR/libxc-$libxc_main_ver-cuda-sm90/install_successful"
ABACUS_TOOLCHAIN_PACKAGE_VERSIONS=libxc:alt stage __TRUE__ 70
grep -Fx -- "-DCMAKE_INSTALL_PREFIX=$INSTALLDIR/libxc-$libxc_alt_ver" "$tmp/args"
