#!/usr/bin/env bash
# One XML = one native clot. Run from the directory where the results should live.
set -euo pipefail
[[ $# == 1 ]] || { echo "Usage: ./run.sh input.xml" >&2; exit 2; }
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
xml=$(realpath -e -- "$1")
[[ -f $xml && $xml == *.xml ]] || { echo "Expected an input XML file" >&2; exit 2; }
bin=$here/build/bend-model
[[ -x $bin ]] || { echo "Build the solver in $here/build first" >&2; exit 2; }
out=$PWD/runs/$(basename -- "$xml" .xml)_1800s
mkdir -p -- "$PWD/runs"
mkdir -- "$out" || { echo "Cannot create fresh run folder: $out" >&2; exit 3; }
cp -- "$xml" "$out/input.xml"
cd -- "$out"
echo "Running 1800 simulated seconds -> $out"
status=0
"$bin" input.xml > execution.log 2>&1 || status=$?
echo "$status" > exit_code.txt
((status == 0)) || { echo "Solver failed; see $out/execution.log" >&2; exit "$status"; }
python3 "$here/tools/make_vtk_series.py" . --expected-final-time 1800
