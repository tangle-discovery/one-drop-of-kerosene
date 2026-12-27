#!/usr/bin/env bash
# From a fresh copy to a working page. Needs python 3.10+ and node 18+. Safe to run again and again.
#   ./remix.sh                      the historic engine, with whatever page/ride.config.json says
#   ./remix.sh --lox-warmer 3       a what-if (./remix.sh --help lists them)
#   ./remix.sh --no-open ...        do not open a browser
set -euo pipefail
cd "$(dirname "$0")"; start=$(date +%s); open=1; ask=()
for a in "$@"; do if [ "$a" = --no-open ]; then open=0; else ask+=("$a"); fi; done
say() { printf '\n== %s\n' "$1"; }; fail() { printf '\nSTOPPED: %s\n' "$1" >&2; exit 1; }
PY=""; for p in "${PYTHON:-}" python3 python3.13 python3.12 python3.11 python3.10 python; do
  [ -n "$p" ] && command -v "$p" >/dev/null 2>&1 && "$p" -c 'import sys; sys.exit(sys.version_info<(3,10))' 2>/dev/null && { PY=$p; break; }; done
[ -n "$PY" ] || fail "python 3.10 or newer was not found. Install it from python.org, or set PYTHON=/path/to/python3."
command -v node >/dev/null 2>&1 || fail "node was not found. Install version 18 or newer from nodejs.org."
[ "$(node -p 'parseInt(process.versions.node)')" -ge 18 ] || fail "node is too old ($(node -v)). Version 18 or newer is needed."
command -v npm >/dev/null 2>&1 || fail "npm was not found. It normally comes with node."
if [ ! -f .venv/ready ] || [ requirements.txt -nt .venv/ready ]; then
  say "Setting up python in .venv (first time only)"
  "$PY" -m venv .venv || fail "python could not make a virtual environment. On Debian or Ubuntu: sudo apt install python3-venv"
  .venv/bin/python -m pip install --quiet --disable-pip-version-check -r requirements.txt || fail "the python packages did not install. Is there a network connection?"
  touch .venv/ready
fi
py=.venv/bin/python; export PYTHONDONTWRITEBYTECODE=1 PYTHONWARNINGS=ignore
$py -c 'import json,sys
try: json.load(open("page/ride.config.json",encoding="utf-8"))
except json.JSONDecodeError as e: sys.exit(f"page/ride.config.json has a typing mistake near line {e.lineno}: {e.msg}. A missing or extra comma is the usual cause.")' || fail "fix that file and run ./remix.sh again."
if [ ! -f page/node_modules/.package-lock.json ] || [ page/package-lock.json -nt page/node_modules/.package-lock.json ]; then say "Setting up the page builder (first time only)"; (cd page && npm ci --no-audit --no-fund --silent) || fail "npm ci did not work. Is there a network connection?"; touch page/node_modules/.package-lock.json; fi
if [ ${#ask[@]} -gt 0 ]; then say "Asking the balance"; $py remix/whatif.py "${ask[@]}" || exit $?
  case " ${ask[*]} " in *" --help "*|*" -h "*) exit 0;; esac
else rm -f remix/out/whatif.json remix/out/start.json; say "Solving the engine balance and the start"; $py analysis/balance/balance.py >/dev/null; $py analysis/balance/start.py | tail -2; fi
say "Following the traveller"; $py remix/traveller.py
say "Building the page"; $py page/make_proof.py >/dev/null; w=""; [ ${#ask[@]} -gt 0 ] && w=1; (cd page && WHATIF=$w node build.mjs)
page="$PWD/page/index.html"; say "Done in $(( $(date +%s) - start )) s. Open this file in a browser:"; echo "$page"
if [ $open = 1 ]; then if [ "$(uname)" = Darwin ]; then open "$page" || true; elif [ -n "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ] && command -v xdg-open >/dev/null 2>&1; then xdg-open "$page" >/dev/null 2>&1 || true; fi; fi
