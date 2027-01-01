#!/usr/bin/env bash
# Optional memory experiment. Does not modify the Elan installation.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=$(cd "${1:-.tmp/reproduce}" && pwd)
export TMPDIR="$work"
cprefix="$work/elan/toolchains/leanprover--lean4---v4.36.0"
export PATH="$cprefix/bin:$PATH"
hash=611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9
test "$(lean -g)" = "$hash"
set -x
cd "$work"
mkdir -p bench/bin downloads/{lean-src,libcxx}
cd downloads
if [[ ! -s lean.tar.gz ]]; then
  curl -fLsS "https://codeload.github.com/leanprover/lean4/tar.gz/$hash" -o lean.tar.gz
fi
tar -xzf lean.tar.gz --strip-components=1 -C lean-src --wildcards 'lean4-*/src/*'
echo 'c6e8c2e7aa6d76efcc7b6d79cc8030496ab084de212c7e224cd3d655f38edc8e  lean-src/src/kernel/type_checker.cpp' | sha256sum -c -
if [[ ! -s libcxx.deb ]]; then
  curl -fLsS 'https://apt.llvm.org/jammy/pool/main/l/llvm-toolchain-23/libc++-23-dev_23.1.9~++20261222103912+e3402e4cd501-1~exp1~20261222104027.113_amd64.deb' -o libcxx.deb
fi
echo '01d40e27341718c4ab50eb5facf8f1a60eb41e8f3680c006193db6887a5ad9f8  libcxx.deb' | sha256sum -c -
dpkg-deb -x libcxx.deb libcxx
src="$work/downloads/lean-src/src"
cxx="$work/downloads/libcxx/usr/lib/llvm-23/include/c++/v1"
cd "$work/bench"
test -d lib || ln -s "$cprefix/lib" lib
test -d include || ln -s "$cprefix/include" include
cp "${GMP_HEADER:-${CONDA_PREFIX:-/usr}/include/gmp.h}" gmp.h
sed "s/@GIT_SHA1@/$hash/" "$src/githash.h.in" >githash.h
patch -o low6.cpp "$src/kernel/type_checker.cpp" <"$here/cache.patch"
echo '4d4add4fe53516ac20234905b67103bbe4381ed74adaa19539e25d411992b54b  low6.cpp' | sha256sum -c -
flags=(-std=c++20 -stdlib=libc++ -nostdinc++ -isystem "$cxx" -isystem "$cprefix/include/clang" -I"$cprefix/include" -I"$src" -I. -O3 -DNDEBUG -DLEAN_USE_GMP -DLEAN_MULTI_THREAD -fstack-clash-protection -ffp-contract=off -fPIC -fvisibility=hidden -ffunction-sections -fdata-sections)
clang "${flags[@]}" -c "$src/util/shell.cpp" -o shell.o
clang "${flags[@]}" -c low6.cpp -o low6.o
leanc -rdynamic -Wl,--threads=2 -O3 -o bin/low6 "$src/shell/lean.cpp" low6.o shell.o -Wl,--whole-archive -lLean -lStd -lInit -Wl,--no-whole-archive
bin/low6 --version
sha256sum bin/low6
