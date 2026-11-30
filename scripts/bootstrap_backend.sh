#!/usr/bin/env bash
set -Eeuo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV_DIR="${BCDB_VENV_DIR:-$ROOT_DIR/.venv}"
PYTHON_BIN="$VENV_DIR/bin/python"
REQUIREMENTS_FILE="$ROOT_DIR/requirements.txt"
RUNTIME_STAMP="$VENV_DIR/.bcdb-requirements.sha256"
FORCE_REBUILD=false

# Keep every uv operation inside a writable cache. This matters on managed
# hosts where the account-level uv cache may be mounted read-only.
export UV_CACHE_DIR="${UV_CACHE_DIR:-/tmp/uv-cache}"
export UV_LINK_MODE="${UV_LINK_MODE:-copy}"

REQUIREMENTS_HASH="$(sha256sum "$REQUIREMENTS_FILE" | awk '{print $1}')"

if [[ "${1:-}" == "--force" ]]; then
  FORCE_REBUILD=true
elif [[ -n "${1:-}" ]]; then
  printf 'Usage: %s [--force]\n' "$0" >&2
  exit 2
fi

runtime_is_ready() {
  [[ -x "$PYTHON_BIN" ]] || return 1
  "$PYTHON_BIN" -c \
    'import duckdb, fastapi, httpx2, lifelines, numpy, pandas, pyarrow, scipy, uvicorn' \
    >/dev/null 2>&1
}

if [[ "$FORCE_REBUILD" == false ]] \
  && runtime_is_ready \
  && [[ -f "$RUNTIME_STAMP" ]] \
  && [[ "$(<"$RUNTIME_STAMP")" == "$REQUIREMENTS_HASH" ]]; then
  printf 'Backend runtime is ready: %s\n' "$PYTHON_BIN"
  exit 0
fi

if ! command -v uv >/dev/null 2>&1; then
  printf 'uv is required to build the backend runtime. Install uv and retry.\n' >&2
  exit 127
fi

printf 'Building backend runtime in %s\n' "$VENV_DIR"
uv venv --clear "$VENV_DIR"
uv pip install --python "$PYTHON_BIN" -r "$REQUIREMENTS_FILE"

if ! runtime_is_ready; then
  printf 'Backend runtime validation failed after dependency installation.\n' >&2
  exit 1
fi

printf '%s\n' "$REQUIREMENTS_HASH" > "$RUNTIME_STAMP"
printf 'Backend runtime is ready: %s\n' "$PYTHON_BIN"
