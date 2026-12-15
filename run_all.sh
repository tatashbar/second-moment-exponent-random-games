#!/bin/bash
# Reruns every program and writes its output to ../outputs_rerun (relative to code/),
# so that the saved outputs in ../outputs stay available for comparison.
# NODE must point to a Node.js executable (default: node); PYTHON to Python 3 with mpmath (default: python3).
cd "$(dirname "$0")/code"
NODE="${NODE:-node}"
PYTHON="${PYTHON:-python3}"
OUT=../outputs_rerun
mkdir -p "$OUT"
: > "$OUT/times.txt"
run() { # name, output file, command...
  local name=$1 out=$2; shift 2
  local start=$SECONDS
  "$@" > "$OUT/$out"; local rc=$?
  echo "$name exit=$rc seconds=$((SECONDS-start))" >> "$OUT/times.txt"
}
for f in global_exterior_cover global_witness_region global_lower_bound_and_tails; do
  run $f.js $f.json "$NODE" $f.js
done
for f in local_low_correlation local_far_correlation local_window local_outer_hessian local_outer_gradient; do
  run $f.js $f.txt "$NODE" $f.js
done
run exterior_cover_second.py exterior_cover_second.txt "$PYTHON" exterior_cover_second.py
# the run time printed by the second cover varies from run to run; it is kept out of the saved output
grep -v '^time ' "$OUT/exterior_cover_second.txt" > "$OUT/tmp.txt" && mv "$OUT/tmp.txt" "$OUT/exterior_cover_second.txt"
"$PYTHON" check_global_outputs.py "$OUT" > "$OUT/check_global_outputs.txt"; echo "check_global_outputs.py exit=$?" >> "$OUT/times.txt"
