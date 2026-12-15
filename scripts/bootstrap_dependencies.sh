#!/usr/bin/env bash

set -euo pipefail

# Keep Perl/OpenSSL configuration reproducible across Linux and macOS hosts.
export LC_ALL=C
export LANG=C

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT_DIR=$(cd -- "${SCRIPT_DIR}/.." && pwd)
source "${ROOT_DIR}/dependencies/versions.env"

REQUESTED_PLATFORM=${1:-auto}
HOST_SYSTEM=$(uname -s)
HOST_ARCH=$(uname -m)

case "${HOST_SYSTEM}:${REQUESTED_PLATFORM}" in
  Darwin:auto|Darwin:macos-x86_64)
    PLATFORM_ID=macos-x86_64
    OPENSSL_TARGET=darwin64-x86_64-cc
    CMAKE_PLATFORM_ARGS=(-DCMAKE_OSX_ARCHITECTURES=x86_64)
    ;;
  Linux:auto|Linux:linux-x86_64)
    if [[ "${HOST_ARCH}" != "x86_64" ]]; then
      echo "Only Linux x86_64 is supported; found ${HOST_ARCH}." >&2
      exit 1
    fi
    PLATFORM_ID=linux-x86_64
    OPENSSL_TARGET=linux-x86_64
    CMAKE_PLATFORM_ARGS=()
    ;;
  Darwin:*)
    echo "${REQUESTED_PLATFORM} dependencies cannot be built on macOS." >&2
    exit 1
    ;;
  Linux:*)
    echo "${REQUESTED_PLATFORM} dependencies cannot be built on Linux." >&2
    exit 1
    ;;
  *)
    echo "Unsupported host platform: ${HOST_SYSTEM} ${HOST_ARCH}." >&2
    exit 1
    ;;
esac

for command_name in git make perl; do
  if ! command -v "${command_name}" >/dev/null 2>&1; then
    echo "Required command is missing: ${command_name}" >&2
    exit 1
  fi
done

if [[ -n "${WASP_CMAKE_BIN:-}" ]]; then
  CMAKE_BIN=${WASP_CMAKE_BIN}
elif command -v cmake >/dev/null 2>&1; then
  CMAKE_BIN=$(command -v cmake)
else
  echo "CMake 3.21 or newer is required." >&2
  exit 1
fi

CC_BIN=${CC:-clang}
CXX_BIN=${CXX:-clang++}
for compiler in "${CC_BIN}" "${CXX_BIN}"; do
  if ! command -v "${compiler}" >/dev/null 2>&1; then
    echo "Required compiler is missing: ${compiler}" >&2
    exit 1
  fi
done

if [[ "${HOST_SYSTEM}" == "Darwin" ]] && DEFAULT_JOBS=$(sysctl -n hw.logicalcpu 2>/dev/null); then
  :
elif command -v getconf >/dev/null 2>&1; then
  DEFAULT_JOBS=$(getconf _NPROCESSORS_ONLN)
else
  DEFAULT_JOBS=4
fi
JOBS=${JOBS:-${DEFAULT_JOBS}}

DEPS_ROOT=${WASP_DEPS_ROOT:-"${ROOT_DIR}/.deps/install/${PLATFORM_ID}"}
CORE_PREFIX="${DEPS_ROOT}/core"
EMP_PREFIX="${DEPS_ROOT}/emp"
SOURCE_ROOT="${ROOT_DIR}/.deps/sources"
BUILD_ROOT="${ROOT_DIR}/.deps/build/${PLATFORM_ID}"

mkdir -p "${CORE_PREFIX}" "${EMP_PREFIX}" "${SOURCE_ROOT}" "${BUILD_ROOT}"

clone_tag() {
  local repository=$1
  local tag=$2
  local destination=$3

  if [[ ! -e "${destination}" ]]; then
    git clone --depth 1 --branch "${tag}" "${repository}" "${destination}"
    return
  fi
  if [[ ! -d "${destination}/.git" ]]; then
    echo "Existing source is not a Git checkout: ${destination}" >&2
    exit 1
  fi

  local current_tag
  current_tag=$(git -C "${destination}" describe --tags --exact-match 2>/dev/null || true)
  if [[ "${current_tag}" != "${tag}" ]]; then
    echo "Expected ${tag} in ${destination}, found ${current_tag:-an untagged commit}." >&2
    exit 1
  fi
}

apply_patch_once() {
  local repository=$1
  local patch_file=$2

  if git -C "${repository}" apply --reverse --check "${patch_file}" >/dev/null 2>&1; then
    return
  fi
  git -C "${repository}" apply --check "${patch_file}"
  git -C "${repository}" apply "${patch_file}"
}

OPENSSL_SOURCE="${SOURCE_ROOT}/openssl"
ZLIB_SOURCE="${SOURCE_ROOT}/zlib"
HEXL_SOURCE="${SOURCE_ROOT}/hexl"
SEAL_SOURCE="${SOURCE_ROOT}/SEAL"
EMP_TOOL_SOURCE="${SOURCE_ROOT}/emp-tool"
EMP_OT_SOURCE="${SOURCE_ROOT}/emp-ot"

clone_tag https://github.com/openssl/openssl.git "${OPENSSL_TAG}" "${OPENSSL_SOURCE}"
clone_tag https://github.com/madler/zlib.git "${ZLIB_TAG}" "${ZLIB_SOURCE}"
clone_tag https://github.com/intel/hexl.git "${HEXL_TAG}" "${HEXL_SOURCE}"
clone_tag https://github.com/microsoft/SEAL.git "${SEAL_TAG}" "${SEAL_SOURCE}"
clone_tag https://github.com/emp-toolkit/emp-tool.git "${EMP_TOOL_TAG}" "${EMP_TOOL_SOURCE}"
clone_tag https://github.com/emp-toolkit/emp-ot.git "${EMP_OT_TAG}" "${EMP_OT_SOURCE}"

apply_patch_once "${HEXL_SOURCE}" "${ROOT_DIR}/dependencies/patches/hexl-portable-x86_64.patch"
apply_patch_once "${EMP_TOOL_SOURCE}" "${ROOT_DIR}/dependencies/patches/emp-tool-portable-rng.patch"

OPENSSL_BUILD="${BUILD_ROOT}/openssl"
mkdir -p "${OPENSSL_BUILD}"
(
  cd "${OPENSSL_BUILD}"
  CC="${CC_BIN}" "${OPENSSL_SOURCE}/Configure" \
    "${OPENSSL_TARGET}" no-shared no-tests \
    --prefix="${CORE_PREFIX}" \
    --openssldir="${CORE_PREFIX}/ssl"
  make -j"${JOBS}"
  make install_sw
)

"${CMAKE_BIN}" -S "${ZLIB_SOURCE}" -B "${BUILD_ROOT}/zlib" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
  -DCMAKE_C_COMPILER="${CC_BIN}" \
  -DCMAKE_INSTALL_PREFIX="${CORE_PREFIX}" \
  -DCMAKE_INSTALL_LIBDIR=lib \
  "${CMAKE_PLATFORM_ARGS[@]}" \
  -DZLIB_BUILD_EXAMPLES=OFF
"${CMAKE_BIN}" --build "${BUILD_ROOT}/zlib" --parallel "${JOBS}"
"${CMAKE_BIN}" --install "${BUILD_ROOT}/zlib"

"${CMAKE_BIN}" -S "${HEXL_SOURCE}" -B "${BUILD_ROOT}/hexl" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="${CC_BIN}" \
  -DCMAKE_CXX_COMPILER="${CXX_BIN}" \
  -DCMAKE_INSTALL_PREFIX="${CORE_PREFIX}" \
  "${CMAKE_PLATFORM_ARGS[@]}" \
  -DHEXL_BENCHMARK=OFF \
  -DHEXL_TESTING=OFF
"${CMAKE_BIN}" --build "${BUILD_ROOT}/hexl" --parallel "${JOBS}"
"${CMAKE_BIN}" --install "${BUILD_ROOT}/hexl"

"${CMAKE_BIN}" -S "${SEAL_SOURCE}" -B "${BUILD_ROOT}/SEAL" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="${CC_BIN}" \
  -DCMAKE_CXX_COMPILER="${CXX_BIN}" \
  -DCMAKE_INSTALL_PREFIX="${CORE_PREFIX}" \
  -DCMAKE_PREFIX_PATH="${CORE_PREFIX}" \
  "${CMAKE_PLATFORM_ARGS[@]}" \
  -DSEAL_BUILD_DEPS=OFF \
  -DSEAL_USE_INTEL_HEXL=ON \
  -DSEAL_USE_MSGSL=OFF \
  -DSEAL_USE_ZLIB=OFF \
  -DSEAL_USE_ZSTD=OFF \
  -DSEAL_BUILD_EXAMPLES=OFF \
  -DSEAL_BUILD_TESTS=OFF
"${CMAKE_BIN}" --build "${BUILD_ROOT}/SEAL" --parallel "${JOBS}"
"${CMAKE_BIN}" --install "${BUILD_ROOT}/SEAL"

"${CMAKE_BIN}" -S "${EMP_TOOL_SOURCE}" -B "${BUILD_ROOT}/emp-tool" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="${CC_BIN}" \
  -DCMAKE_CXX_COMPILER="${CXX_BIN}" \
  -DCMAKE_INSTALL_PREFIX="${EMP_PREFIX}" \
  -DOPENSSL_ROOT_DIR="${CORE_PREFIX}" \
  "${CMAKE_PLATFORM_ARGS[@]}" \
  -DUSE_RANDOM_DEVICE=ON
"${CMAKE_BIN}" --build "${BUILD_ROOT}/emp-tool" --target emp-tool --parallel "${JOBS}"
"${CMAKE_BIN}" --install "${BUILD_ROOT}/emp-tool"

"${CMAKE_BIN}" -S "${EMP_OT_SOURCE}" -B "${BUILD_ROOT}/emp-ot" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="${CC_BIN}" \
  -DCMAKE_CXX_COMPILER="${CXX_BIN}" \
  -DCMAKE_INSTALL_PREFIX="${EMP_PREFIX}" \
  -DCMAKE_PREFIX_PATH="${EMP_PREFIX};${CORE_PREFIX}" \
  -DOPENSSL_ROOT_DIR="${CORE_PREFIX}" \
  "${CMAKE_PLATFORM_ARGS[@]}" \
  -DUSE_RANDOM_DEVICE=ON
"${CMAKE_BIN}" --install "${BUILD_ROOT}/emp-ot"

required_files=(
  "${CORE_PREFIX}/lib/libcrypto.a"
  "${CORE_PREFIX}/include/zlib.h"
  "${CORE_PREFIX}/lib/libz.a"
  "${CORE_PREFIX}/lib/cmake/hexl-1.2.3/HEXLConfig.cmake"
  "${CORE_PREFIX}/lib/cmake/SEAL-4.0/SEALConfig.cmake"
  "${EMP_PREFIX}/cmake/emp-base.cmake"
  "${EMP_PREFIX}/cmake/emp-tool-config.cmake"
  "${EMP_PREFIX}/cmake/emp-ot-config.cmake"
)
for required_file in "${required_files[@]}"; do
  if [[ ! -e "${required_file}" ]]; then
    echo "Dependency installation is incomplete; missing ${required_file}" >&2
    exit 1
  fi
done

echo "${PLATFORM_ID} dependencies installed under ${DEPS_ROOT}"
echo "Next: ${CMAKE_BIN} --preset ${PLATFORM_ID/macos-x86_64/macos-rosetta}"
