#!/usr/bin/env bash
set -Eeuo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUN_DIR="${BCDB_RUN_DIR:-$ROOT_DIR/artifacts/server_run}"
LOG_DIR="${BCDB_LOG_DIR:-$ROOT_DIR/artifacts/server_logs}"

SUPERVISOR_PID_FILE="$RUN_DIR/supervisor.pid"
BACKEND_PID_FILE="$RUN_DIR/backend.pid"
FRONTEND_PID_FILE="$RUN_DIR/frontend.pid"
SUPERVISOR_LOCK_FILE="$RUN_DIR/supervisor.lock"

BACKEND_HOST="${BCDB_BACKEND_HOST:-127.0.0.1}"
BACKEND_PORT="${BCDB_BACKEND_PORT:-8001}"
FRONTEND_HOST="${BCDB_FRONTEND_HOST:-127.0.0.1}"
FRONTEND_PORT="${BCDB_FRONTEND_PORT:-5174}"
PUBLIC_HOST="${BCDB_PUBLIC_HOST:-127.0.0.1}"
UVICORN_BIN="${BCDB_UVICORN_BIN:-$ROOT_DIR/.venv/bin/uvicorn}"
NPM_BIN="${BCDB_NPM_BIN:-npm}"
RESTART_DELAY_SECONDS="${BCDB_RESTART_DELAY_SECONDS:-5}"
HEALTHCHECK_SECONDS="${BCDB_HEALTHCHECK_SECONDS:-45}"
HEALTHCHECK_TIMEOUT_SECONDS="${BCDB_HEALTHCHECK_TIMEOUT_SECONDS:-10}"
STARTUP_GRACE_SECONDS="${BCDB_STARTUP_GRACE_SECONDS:-90}"
MAX_HEALTH_FAILURES="${BCDB_MAX_HEALTH_FAILURES:-5}"
START_READY_TIMEOUT_SECONDS="${BCDB_START_READY_TIMEOUT_SECONDS:-120}"
CORS_ORIGINS="${BCDB_CORS_ORIGINS:-http://$PUBLIC_HOST:$FRONTEND_PORT,http://127.0.0.1:$FRONTEND_PORT,http://localhost:$FRONTEND_PORT}"

mkdir -p "$RUN_DIR" "$LOG_DIR"

timestamp() {
  date +"%Y-%m-%d %H:%M:%S"
}

log_msg() {
  printf '[%s] %s\n' "$(timestamp)" "$*"
}

pid_from_file() {
  local pid_file="$1"
  [[ -s "$pid_file" ]] || return 1
  local pid
  pid="$(<"$pid_file")"
  [[ "$pid" =~ ^[0-9]+$ ]] || return 1
  printf '%s\n' "$pid"
}

is_pid_running() {
  local pid="$1"
  kill -0 "$pid" 2>/dev/null
}

is_running_file() {
  local pid
  pid="$(pid_from_file "$1" 2>/dev/null)" || return 1
  is_pid_running "$pid"
}

stop_pid_file() {
  local name="$1"
  local pid_file="$2"
  local pid

  pid="$(pid_from_file "$pid_file" 2>/dev/null)" || {
    rm -f "$pid_file"
    return 0
  }

  if ! is_pid_running "$pid"; then
    rm -f "$pid_file"
    return 0
  fi

  log_msg "Stopping $name pid=$pid"
  kill -- "-$pid" 2>/dev/null || kill "$pid" 2>/dev/null || true

  for _ in {1..30}; do
    if ! is_pid_running "$pid"; then
      rm -f "$pid_file"
      return 0
    fi
    sleep 1
  done

  log_msg "$name pid=$pid did not exit after TERM; sending KILL"
  kill -KILL -- "-$pid" 2>/dev/null || kill -KILL "$pid" 2>/dev/null || true
  rm -f "$pid_file"
}

cleanup_listen_port() {
  local name="$1"
  local port="$2"

  command -v fuser >/dev/null 2>&1 || return 0

  local pids
  pids="$(fuser -n tcp "$port" 2>/dev/null || true)"
  [[ -n "$pids" ]] || return 0

  log_msg "Stopping existing $name listener(s) on tcp/$port: $pids"
  fuser -k -TERM -n tcp "$port" >/dev/null 2>&1 || true
  sleep 2
  if fuser -n tcp "$port" >/dev/null 2>&1; then
    log_msg "$name tcp/$port still occupied; sending KILL"
    fuser -k -KILL -n tcp "$port" >/dev/null 2>&1 || true
  fi
}

supervise_process() {
  local name="$1"
  local pid_file="$2"
  local work_dir="$3"
  local log_file="$4"
  shift 4

  while true; do
    log_msg "Starting $name" | tee -a "$log_file"
    if command -v setsid >/dev/null 2>&1; then
      (
        cd "$work_dir"
        exec setsid "$@"
      ) >>"$log_file" 2>&1 &
    else
      (
        cd "$work_dir"
        "$@"
      ) >>"$log_file" 2>&1 &
    fi

    local child_pid=$!
    printf '%s\n' "$child_pid" > "$pid_file"
    log_msg "$name running pid=$child_pid" | tee -a "$log_file"

    set +e
    wait "$child_pid"
    local status=$?
    set -e

    # Some process managers, such as npm, may leave grandchildren behind when
    # the direct child exits. Each service is launched with setsid, so this
    # cleans the whole service group before the next restart attempt.
    kill -- "-$child_pid" 2>/dev/null || true
    sleep 1
    kill -KILL -- "-$child_pid" 2>/dev/null || true

    rm -f "$pid_file"
    log_msg "$name exited status=$status; restart in ${RESTART_DELAY_SECONDS}s" | tee -a "$log_file"
    sleep "$RESTART_DELAY_SECONDS"
  done
}

restart_unhealthy() {
  local name="$1"
  local pid_file="$2"
  local url="$3"
  local -n failure_count_ref="$4"

  if curl -fsS --max-time "$HEALTHCHECK_TIMEOUT_SECONDS" "$url" >/dev/null 2>&1; then
    failure_count_ref=0
    return 0
  fi

  failure_count_ref=$((failure_count_ref + 1))
  log_msg "$name health check failed ${failure_count_ref}/${MAX_HEALTH_FAILURES}: $url"
  if (( failure_count_ref >= MAX_HEALTH_FAILURES )); then
    log_msg "$name is unhealthy; stopping child so supervisor can restart it"
    stop_pid_file "$name" "$pid_file"
    failure_count_ref=0
  fi
}

healthcheck_loop() {
  local backend_failures=0
  local frontend_failures=0

  log_msg "Health checks begin after ${STARTUP_GRACE_SECONDS}s startup grace"
  sleep "$STARTUP_GRACE_SECONDS"

  while true; do
    restart_unhealthy "backend" "$BACKEND_PID_FILE" "http://127.0.0.1:$BACKEND_PORT/health" backend_failures
    restart_unhealthy "frontend" "$FRONTEND_PID_FILE" "http://127.0.0.1:$FRONTEND_PORT/" frontend_failures
    sleep "$HEALTHCHECK_SECONDS"
  done
}

ensure_backend_runtime() {
  if [[ -x "$UVICORN_BIN" ]] && "$UVICORN_BIN" --version >/dev/null 2>&1; then
    return 0
  fi

  if [[ -n "${BCDB_UVICORN_BIN:-}" ]]; then
    log_msg "Configured backend uvicorn is not runnable: $UVICORN_BIN"
    return 127
  fi

  log_msg "Backend runtime is missing or unhealthy; rebuilding project-local .venv"
  "$ROOT_DIR/scripts/bootstrap_backend.sh" >>"$LOG_DIR/backend.log" 2>&1

  if [[ ! -x "$UVICORN_BIN" ]] || ! "$UVICORN_BIN" --version >/dev/null 2>&1; then
    log_msg "Backend uvicorn is still unavailable after rebuilding $ROOT_DIR/.venv"
    return 127
  fi
}

foreground() {
  if command -v flock >/dev/null 2>&1; then
    exec 9>"$SUPERVISOR_LOCK_FILE"
    if ! flock -n 9; then
      log_msg "Another supervisor already holds $SUPERVISOR_LOCK_FILE; exiting"
      return 0
    fi
  fi

  printf '%s\n' "$$" > "$SUPERVISOR_PID_FILE"
  log_msg "Supervisor starting"
  log_msg "Backend:  http://127.0.0.1:$BACKEND_PORT"
  log_msg "Frontend: http://$PUBLIC_HOST:$FRONTEND_PORT"

  local backend_watch_pid=""
  local frontend_watch_pid=""
  local healthcheck_pid=""

  shutdown() {
    log_msg "Supervisor stopping"
    [[ -n "$healthcheck_pid" ]] && kill "$healthcheck_pid" 2>/dev/null || true
    stop_pid_file "frontend" "$FRONTEND_PID_FILE"
    stop_pid_file "backend" "$BACKEND_PID_FILE"
    [[ -n "$frontend_watch_pid" ]] && kill "$frontend_watch_pid" 2>/dev/null || true
    [[ -n "$backend_watch_pid" ]] && kill "$backend_watch_pid" 2>/dev/null || true
    rm -f "$SUPERVISOR_PID_FILE"
    exit 0
  }
  trap shutdown INT TERM

  ensure_backend_runtime
  cleanup_listen_port "backend" "$BACKEND_PORT"
  cleanup_listen_port "frontend" "$FRONTEND_PORT"

  supervise_process \
    "backend" \
    "$BACKEND_PID_FILE" \
    "$ROOT_DIR" \
    "$LOG_DIR/backend.log" \
    env "BCDB_CORS_ORIGINS=$CORS_ORIGINS" \
    "$UVICORN_BIN" app.main:app --app-dir "$ROOT_DIR" --host "$BACKEND_HOST" --port "$BACKEND_PORT" &
  backend_watch_pid=$!

  supervise_process \
    "frontend" \
    "$FRONTEND_PID_FILE" \
    "$ROOT_DIR/frontend" \
    "$LOG_DIR/frontend.log" \
    env "VITE_PROXY_TARGET=http://127.0.0.1:$BACKEND_PORT" \
    "$NPM_BIN" run dev -- --host "$FRONTEND_HOST" --port "$FRONTEND_PORT" --strictPort &
  frontend_watch_pid=$!

  healthcheck_loop >>"$LOG_DIR/healthcheck.log" 2>&1 &
  healthcheck_pid=$!

  wait "$backend_watch_pid" "$frontend_watch_pid" "$healthcheck_pid"
}

start() {
  if is_running_file "$SUPERVISOR_PID_FILE"; then
    log_msg "Supervisor already running pid=$(<"$SUPERVISOR_PID_FILE")"
    return 0
  fi

  if command -v flock >/dev/null 2>&1; then
    exec 8>"$SUPERVISOR_LOCK_FILE"
    if ! flock -n 8; then
      log_msg "Supervisor lock is already held; refusing to start a duplicate"
      exec 8>&-
      return 0
    fi
    flock -u 8
    exec 8>&-
  fi

  rm -f "$SUPERVISOR_PID_FILE" "$BACKEND_PID_FILE" "$FRONTEND_PID_FILE"
  log_msg "Starting detached supervisor"
  local script_path="$ROOT_DIR/scripts/platform_service.sh"
  if command -v setsid >/dev/null 2>&1; then
    nohup setsid "$script_path" foreground </dev/null >>"$LOG_DIR/supervisor.log" 2>&1 &
  else
    nohup "$script_path" foreground </dev/null >>"$LOG_DIR/supervisor.log" 2>&1 &
  fi
  local launcher_pid=$!
  for _ in {1..20}; do
    [[ -s "$SUPERVISOR_PID_FILE" ]] && break
    is_pid_running "$launcher_pid" || break
    sleep 0.1
  done
  if [[ -s "$SUPERVISOR_PID_FILE" ]]; then
    log_msg "Supervisor pid=$(<"$SUPERVISOR_PID_FILE")"
  else
    log_msg "Supervisor launcher pid=$launcher_pid"
  fi
  if wait_for_service "backend" "http://127.0.0.1:$BACKEND_PORT/health" \
    && wait_for_service "frontend" "http://127.0.0.1:$FRONTEND_PORT/"; then
    log_msg "Frontend ready: http://$PUBLIC_HOST:$FRONTEND_PORT"
  else
    log_msg "Services are still starting; inspect $LOG_DIR for details"
    return 1
  fi
}

stop() {
  if is_running_file "$SUPERVISOR_PID_FILE"; then
    stop_pid_file "supervisor" "$SUPERVISOR_PID_FILE"
  else
    rm -f "$SUPERVISOR_PID_FILE"
  fi
  stop_pid_file "frontend" "$FRONTEND_PID_FILE"
  stop_pid_file "backend" "$BACKEND_PID_FILE"
}

status_one() {
  local name="$1"
  local pid_file="$2"
  if is_running_file "$pid_file"; then
    printf '%-10s running pid=%s\n' "$name" "$(<"$pid_file")"
  else
    printf '%-10s stopped\n' "$name"
  fi
}

status_health() {
  local name="$1"
  local url="$2"
  if curl -fsS --max-time 2 "$url" >/dev/null 2>&1; then
    printf '%-10s healthy %s\n' "$name" "$url"
  else
    printf '%-10s unreachable %s\n' "$name" "$url"
  fi
}

wait_for_service() {
  local name="$1"
  local url="$2"
  local deadline=$((SECONDS + START_READY_TIMEOUT_SECONDS))

  log_msg "Waiting for $name readiness: $url"
  while (( SECONDS < deadline )); do
    if curl -fsS --max-time 2 "$url" >/dev/null 2>&1; then
      log_msg "$name is ready"
      return 0
    fi
    sleep 1
  done

  log_msg "$name did not become ready within ${START_READY_TIMEOUT_SECONDS}s"
  return 1
}

status() {
  status_one "supervisor" "$SUPERVISOR_PID_FILE"
  status_one "backend" "$BACKEND_PID_FILE"
  status_one "frontend" "$FRONTEND_PID_FILE"
  status_health "backend_http" "http://127.0.0.1:$BACKEND_PORT/health"
  status_health "frontend_http" "http://127.0.0.1:$FRONTEND_PORT/"
  printf 'frontend_url http://%s:%s\n' "$PUBLIC_HOST" "$FRONTEND_PORT"
  printf 'backend_url  http://127.0.0.1:%s\n' "$BACKEND_PORT"
  printf 'logs         %s\n' "$LOG_DIR"
}

case "${1:-status}" in
  foreground)
    foreground
    ;;
  start)
    start
    ;;
  stop)
    stop
    ;;
  restart)
    stop
    start
    ;;
  status)
    status
    ;;
  *)
    printf 'Usage: %s {start|stop|restart|status|foreground}\n' "$0" >&2
    exit 2
    ;;
esac
