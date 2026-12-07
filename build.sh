#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

detect_htslib_prefix() {
  if [[ -n "${HTSLIB_PREFIX:-}" && -f "${HTSLIB_PREFIX}/include/htslib/sam.h" ]]; then
    echo "${HTSLIB_PREFIX}"
    return 0
  fi
  if [[ -n "${CONDA_PREFIX:-}" && -f "${CONDA_PREFIX}/include/htslib/sam.h" ]]; then
    echo "${CONDA_PREFIX}"
    return 0
  fi
  if command -v samtools >/dev/null 2>&1; then
    local st_bin
    st_bin="$(readlink -f "$(command -v samtools)")"
    local cand
    cand="$(cd "$(dirname "${st_bin}")/.." && pwd)"
    if [[ -f "${cand}/include/htslib/sam.h" ]]; then
      echo "${cand}"
      return 0
    fi
  fi
  for fallback in "/usr/local" "/usr"; do
    if [[ -f "${fallback}/include/htslib/sam.h" ]]; then
      echo "${fallback}"
      return 0
    fi
  done
  return 1
}

CXX_BIN="${CXX:-g++}"
if ! command -v "${CXX_BIN}" >/dev/null 2>&1; then
  echo "[ERROR] C++ compiler '${CXX_BIN}' not found. Please install g++ (C++17) or set CXX." >&2
  exit 1
fi

build_one() {
  local src="$1"
  local out="$2"
  local tmp_out="${out}.tmp.$$"
  trap 'rm -f "${tmp_out}"' RETURN

  if PREFIX="$(detect_htslib_prefix)"; then
    echo "[INFO] Building $(basename "${out}") using htslib at: ${PREFIX}"
    "${CXX_BIN}" -std=c++17 -O3 -pthread "${src}" \
      -I"${PREFIX}/include" \
      -L"${PREFIX}/lib" \
      -Wl,-rpath,"${PREFIX}/lib" \
      -lhts -lz \
      -o "${tmp_out}"
  elif command -v pkg-config >/dev/null 2>&1 && pkg-config --exists htslib; then
    echo "[INFO] Building $(basename "${out}") via pkg-config htslib"
    # shellcheck disable=SC2046
    "${CXX_BIN}" -std=c++17 -O3 -pthread "${src}" $(pkg-config --cflags --libs htslib) -lz -o "${tmp_out}"
  else
    echo "[ERROR] Could not locate htslib headers/libraries (htslib/sam.h & libhts)." >&2
    exit 1
  fi
  mv -f "${tmp_out}" "${out}"
  echo "[OK] Compiled binary: ${out}"
}

build_one "${SCRIPT_DIR}/bam_decontam_engine.cpp" "${SCRIPT_DIR}/bam_decontam_engine"
if [[ -f "${SCRIPT_DIR}/t4_fast_pileup.cpp" ]]; then
  build_one "${SCRIPT_DIR}/t4_fast_pileup.cpp" "${SCRIPT_DIR}/t4_fast_pileup"
fi
if [[ -f "${SCRIPT_DIR}/bam_recount_engine.cpp" ]]; then
  build_one "${SCRIPT_DIR}/bam_recount_engine.cpp" "${SCRIPT_DIR}/bam_recount_engine"
fi
