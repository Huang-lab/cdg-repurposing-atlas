#!/usr/bin/env bash
# Build AutoDock Vina v1.2.7 from the pinned GitHub source release against a Boost 1.87.0 that is
# also built from the pinned release tarball (SHA-256 checked against the .txt file of the release).
# Nothing is installed outside this directory.
# Usage: bash scripts/build_vina.sh   (run from the task directory)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
TOOLS="$ROOT/tools"
mkdir -p "$TOOLS"

BOOST_TAR="$ROOT/data/raw/boost_source/boost-1.87.0-b2-nodocs.tar.xz"
BOOST_SUM_FILE="$ROOT/data/raw/boost_source/boost-1.87.0-b2-nodocs.tar.xz.txt"
VINA_TAR="$ROOT/data/raw/vina_source/AutoDock-Vina-v1.2.7.tar.gz"

expected="$(awk '{print $1}' "$BOOST_SUM_FILE")"
actual="$(shasum -a 256 "$BOOST_TAR" | awk '{print $1}')"
if [ "$expected" != "$actual" ]; then
  echo "Boost checksum mismatch" >&2
  exit 1
fi

PREFIX="$TOOLS/boost-1.87.0-install"
if [ ! -f "$PREFIX/lib/libboost_thread.a" ]; then
  rm -rf "$TOOLS/boost-src"
  mkdir -p "$TOOLS/boost-src"
  tar -xJf "$BOOST_TAR" -C "$TOOLS/boost-src" --strip-components=1
  (
    cd "$TOOLS/boost-src"
    ./bootstrap.sh --with-toolset=clang --prefix="$PREFIX" --with-libraries=system,thread,serialization,filesystem,program_options
    ./b2 -j3 toolset=clang cxxflags="-std=c++14" link=static runtime-link=shared threading=multi \
      variant=release address-model=64 --layout=system \
      --with-system --with-thread --with-serialization --with-filesystem --with-program_options install
  )
fi

rm -rf "$TOOLS/vina-src"
mkdir -p "$TOOLS/vina-src"
tar -xzf "$VINA_TAR" -C "$TOOLS/vina-src" --strip-components=1
(
  cd "$TOOLS/vina-src/build/mac/release"
  make -j3 BASE="$PREFIX" BOOST_INCLUDE="$PREFIX/include" BOOST_VERSION="" vina
)
mkdir -p "$TOOLS/bin"
cp "$TOOLS/vina-src/build/mac/release/vina" "$TOOLS/bin/vina"
shasum -a 256 "$TOOLS/bin/vina" > "$TOOLS/bin/vina.sha256"
"$TOOLS/bin/vina" --version
