#!/bin/sh
# Rebuild every module (or the ones named), several at a time, then count the pieces. wiring comes last: it looks for the surfaces of the others.  ./cad2/build.sh [module ...]
cd "$(dirname "$0")"; [ $# -gt 0 ] || set -- $(ls mods/*.py | sed 's|mods/||;s|\.py||')
N=$(printf '%s\n' "$@" | grep -v '^wiring$'); W=$(printf '%s\n' "$@" | grep '^wiring$')
printf '%s\n' $N | xargs -P 4 -I{} sh -c '[ {} = "" ] || timeout 300 python mods/{}.py || echo "FAILED {}"'
[ -z "$W" ] || timeout 300 python mods/wiring.py || echo "FAILED wiring"
python count.py
