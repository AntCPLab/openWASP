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
PORT=${PORT:-12345}
NUM_LAYER=${NUM_LAYER:-1024}
NUM_THREADS=${NUM_THREADS:-1}
BUILD_DIR="${ROOT_DIR}/build/${PRESET}"
BINARY="${BUILD_DIR}/bin/test_bench_general_zk"
OUT_DIR=${OUT_DIR:-"${ROOT_DIR}/results/antp"}
ALICE_LOG="${OUT_DIR}/Alice.log"
BOB_LOG="${OUT_DIR}/Bob.log"

cd "${ROOT_DIR}"
echo "--- configuring and building (${PRESET}) ---"
"${CMAKE_BIN}" --preset "${PRESET}"
"${CMAKE_BIN}" --build --preset "${PRESET}" --target test_bench_general_zk

mkdir -p "${OUT_DIR}"
: > "${ALICE_LOG}"
: > "${BOB_LOG}"

for LOG_BATCH in 11; do
  for LOG_GATE in 15 16; do
    echo ">> running: BATCH=2^${LOG_BATCH}, GATES=2^${LOG_GATE}"

    for log in "${ALICE_LOG}" "${BOB_LOG}"; do
      {
        echo "-------------------------------------------"
        echo "START: LOG_BATCH=${LOG_BATCH}, LOG_GATE=${LOG_GATE}"
      } >> "${log}"
    done

    "${BINARY}" 1 "${PORT}" "${LOG_BATCH}" "${NUM_LAYER}" "${LOG_GATE}" "${NUM_THREADS}" >> "${ALICE_LOG}" 2>&1 &
    pid1=$!

    "${BINARY}" 2 "${PORT}" "${LOG_BATCH}" "${NUM_LAYER}" "${LOG_GATE}" "${NUM_THREADS}" >> "${BOB_LOG}" 2>&1 &
    pid2=$!

    wait "${pid1}"
    wait "${pid2}"

    echo ">> completed: BATCH=2^${LOG_BATCH}, GATES=2^${LOG_GATE}"
    echo >> "${ALICE_LOG}"
    echo >> "${BOB_LOG}"
  done
done

echo "All runs completed. Logs: ${OUT_DIR}"
