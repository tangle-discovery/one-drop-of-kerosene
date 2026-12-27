#!/usr/bin/env bash
# Reruns the headline numbers from source and fails if one has drifted. Parts run side by side.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=2
fail=0; pids=(); names=(); mkdir -p .check
for s in analysis/balance/check_balance.py analysis/gas/check_gas.py analysis/thermal/check_thermal.py analysis/structure/check_structure.py analysis/sound/check_sound.py tolerances/check_stack.py cad/check_cad.py validation/check_frontier.py page/check_page.py page/check_film.py page/check_view.py validation/check_page_data.py; do
  [ -f "$s" ] || { echo "MISSING $s"; fail=1; continue; }
  n=$(echo "$s" | tr '/' '_'); rm -f ".check/$n".{rc,s}; ( t=$SECONDS; timeout 540 python "$s" > ".check/$n.log" 2>&1; echo $? > ".check/$n.rc"; echo $((SECONDS-t)) > ".check/$n.s" ) & pids+=($!); names+=("$n"); [ ${#pids[@]} -ge 3 ] && wait -n
done; wait
# every failure and every note in full; the rest is in .check/
for n in "${names[@]}"; do rc=$(cat ".check/$n.rc" 2>/dev/null || echo none); k=$(grep -ciE '^ *ok ' ".check/$n.log")
  echo "== ${n%.py}: $k hold, $(cat ".check/$n.s" 2>/dev/null) s"; grep -iE '^ *(FAIL|note|miss|drift)' ".check/$n.log"
  [ "$rc" = 0 ] || { tail -4 ".check/$n.log"; echo "FAILED $n (exit $rc)"; fail=1; }; done
echo "whole run: $SECONDS s"
[ $fail = 0 ] && echo "ALL CHECKS PASS" || echo "CHECKS FAILED"; exit $fail
