#!/usr/bin/env bash
# =============================================================================
# Hachlafa — shared shell library
# =============================================================================
# The same house style as hachlafa.R, for the rules whose work is a tool
# invocation rather than a computation: abort with a remedy, record which binary
# ran, assert that expected outputs appeared, and never let a failure inside a
# pipeline be masked by a later stage succeeding.
#
# Source with:  source "${HACHLAFA_LIB}/common.sh"
# =============================================================================

# errexit, nounset, and pipefail together. pipefail matters more here than
# anywhere else: bcftools chains are long, and without it a caller that dies
# mid-stream is hidden by a downstream stage exiting cleanly on truncated input.
set -euo pipefail

# Restore a sane field separator so unquoted expansions cannot split on spaces.
# Several paths in this project contain spaces.
IFS=$'\n\t'

# --- messaging ---------------------------------------------------------------

hl_log()     { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }
hl_section() { printf '\n== %s %s\n' "$*" "$(printf '=%.0s' $(seq 1 40))" >&2; }

# Abort with a message and a remedy. Usage: hl_die "what happened" "how to fix"
hl_die() {
  printf 'ERROR: %s\n' "$1" >&2
  [ $# -ge 2 ] && printf '  Fix: %s\n' "$2" >&2
  exit 1
}

# --- assertions --------------------------------------------------------------

# Require that a file exists and is non-empty.
hl_require_file() {
  local path="$1" what="${2:-input file}"
  [ -e "$path" ] || hl_die "missing ${what}: ${path}" \
    "check the path, and that the rule producing it ran"
  [ -s "$path" ] || hl_die "${what} is empty: ${path}" \
    "the producing step exited cleanly but wrote nothing; check its log"
}

# Require that an executable is on PATH.
hl_require_tool() {
  local bin="$1" pkg="${2:-$1}"
  command -v "$bin" >/dev/null 2>&1 || hl_die \
    "executable not found on PATH: ${bin}" \
    "micromamba install -c conda-forge -c bioconda ${pkg}"
}

# Record a tool's version so a result can be attributed to a build.
hl_tool_version() {
  local bin="$1"; shift
  hl_require_tool "$bin"
  local ver
  ver="$("$bin" "${@:---version}" 2>&1 | head -1 || true)"
  hl_log "${bin}: ${ver}"
}

# Assert that outputs appeared, and are not zero-length.
hl_check_outputs() {
  local f
  for f in "$@"; do
    [ -s "$f" ] || hl_die "expected output missing or empty: ${f}" \
      "the tool reported success without writing it; inspect the log above"
  done
}

# --- atomic writes -----------------------------------------------------------
# A killed job that leaves a half-written file is worse than one that leaves
# nothing, because the workflow engine may accept the truncated file as
# complete. Write to a temporary path and move into place only on success.

hl_tmp_for() { printf '%s.partial.%s' "$1" "$$"; }

hl_commit() {
  local tmp="$1" final="$2"
  [ -s "$tmp" ] || hl_die "refusing to commit empty file to ${final}" \
    "the producing command wrote nothing; check its log"
  mv -f "$tmp" "$final"
}

# Remove partial files if the script dies. Callers register paths with
# hl_cleanup_on_exit before starting work.
_HL_CLEANUP=()
hl_cleanup_on_exit() { _HL_CLEANUP+=("$@"); }
_hl_cleanup() {
  local status=$?
  if [ $status -ne 0 ] && [ ${#_HL_CLEANUP[@]} -gt 0 ]; then
    hl_log "failed (status ${status}); removing partial output"
    rm -f "${_HL_CLEANUP[@]}" || true
  fi
  exit $status
}
trap _hl_cleanup EXIT

# --- reporting ---------------------------------------------------------------

# Write a two-column metric table. Usage: hl_metrics out.tsv key1 val1 key2 val2
hl_metrics() {
  local out="$1"; shift
  mkdir -p "$(dirname "$out")"
  {
    printf 'metric\tvalue\n'
    while [ $# -ge 2 ]; do
      printf '%s\t%s\n' "$1" "$2"
      shift 2
    done
  } > "$out"
  hl_log "metrics -> ${out}"
}

# Percentage helper that does not divide by zero.
hl_pct() { awk -v a="$1" -v b="$2" 'BEGIN{printf (b>0) ? "%.2f" : "NA", (b>0) ? 100*a/b : 0}'; }
