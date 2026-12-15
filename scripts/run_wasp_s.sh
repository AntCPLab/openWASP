#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)

if [[ -n "${WASP_CMAKE_BIN:-}" ]]; then
  CMAKE_BIN=${WASP_CMAKE_BIN}
elif command -v cmake >/dev/null 2>&1; then
  CMAKE_BIN=$(command -v cmake)
else
  echo "cmake was not found. Install CMake 3.21 or newer." >&2
  exit 1
fi

case "$(uname -s)" in
  Darwin) DEFAULT_PRESET=macos-rosetta ;;
  Linux) DEFAULT_PRESET=linux-x86_64 ;;
  *)
    echo "Unsupported host platform: $(uname -s)" >&2
    exit 1
    ;;
esac

PRESET=${WASP_CMAKE_PRESET:-${DEFAULT_PRESET}}
BUILD_DIR="${ROOT_DIR}/build/${PRESET}"
BIN="${BUILD_DIR}/bin/test_wasp_s"
OUT_DIR=${OUT_DIR:-"${ROOT_DIR}/results/wasp_s"}
LOG_FILE="${OUT_DIR}/all.log"

cd "${ROOT_DIR}"
"${CMAKE_BIN}" --preset "${PRESET}"
"${CMAKE_BIN}" --build --preset "${PRESET}" --target test_wasp_s

mkdir -p "${OUT_DIR}"
: > "${LOG_FILE}"

for poly_deg in 12 13; do
  case "${poly_deg}" in
    9) arr=(9 10 11 12 13 14 15 16 17) ;;
    10) arr=(10 11 12 13 14 15 16) ;;
    11) arr=(11 12 13 14 15) ;;
    12) arr=(12 13 14) ;;
    13) arr=(13) ;;
  esac

  for log_poly_num in "${arr[@]}"; do
    echo "Running poly_deg=${poly_deg}, log_poly_num=${log_poly_num} ..."
    {
      echo "=============================="
      echo "poly_deg = ${poly_deg}, log_poly_num = ${log_poly_num}"
      echo "=============================="
      "${BIN}" "${poly_deg}" "${log_poly_num}"
      echo
    } >> "${LOG_FILE}" 2>&1
  done
done

echo "All done. Results: ${LOG_FILE}"
