#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT_DIR=$(cd -- "${SCRIPT_DIR}/.." && pwd)

case "$(uname -s)" in
  Darwin) DEFAULT_PRESET=macos-rosetta ;;
  Linux) DEFAULT_PRESET=linux-x86_64 ;;
  *)
    echo "Unsupported host platform: $(uname -s)" >&2
    exit 1
    ;;
esac

if [[ -n "${WASP_CMAKE_BIN:-}" ]]; then
  CMAKE_BIN=${WASP_CMAKE_BIN}
elif command -v cmake >/dev/null 2>&1; then
  CMAKE_BIN=$(command -v cmake)
else
  echo "CMake 3.21 or newer is required." >&2
  exit 1
fi

CTEST_BIN="$(dirname -- "${CMAKE_BIN}")/ctest"
if [[ ! -x "${CTEST_BIN}" ]]; then
  echo "ctest was not found next to ${CMAKE_BIN}." >&2
  exit 1
fi

PRESET=${WASP_CMAKE_PRESET:-${DEFAULT_PRESET}}
cd "${ROOT_DIR}"
"${CMAKE_BIN}" --preset "${PRESET}"
"${CMAKE_BIN}" --build --preset "${PRESET}"
"${CTEST_BIN}" --preset "${PRESET}-smoke"
