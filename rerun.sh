#!/bin/sh
# From the archive root. Output goes to a fresh directory.
set -eu
root=$PWD
out=$(mktemp -d "$root/replay.XXXXXX")
export PYTHONDONTWRITEBYTECODE=1
export DRIFT32_BITS=144
workers=$(printenv WORKERS || printf 4)
printf 'Recomputing in %s\n' "$out"
cd verification
runjob() {
  job=$1
  shift
  printf 'Checking %s\n' "$job"
  "$@" > "$out/$job.log" 2>&1 || { tail -18 "$out/$job.log"; exit 1; }
}
runjob hashes python3 -B verify.py files
runjob cells python3 -B inspect_tables.py
runjob cutoff python3 -B audit/check_cutoff.py
runjob integer python3 -B verify.py integer
runjob bridge python3 -B bridge.py
runjob depth python3 -B depth/check_depth.py
(cd depth && runjob quartic python3 -B audit_logs.py)
runjob experiments python3 -B samples/tails.py
runjob previous python3 -B earlier/drift32/verify.py
(cd earlier/drift32/principal && python3 -B verify_dimensions.py && python3 -B verify.py) > "$out/itineraries.log" 2>&1
if [ "$#" -gt 0 ] && [ "$1" = "--quick" ]; then
  (cd "$root" && python3 -B results.py)
  echo 'Short checks passed. The table audit reads the distributed logs.'
  exit 0
fi
runjob functional python3 -B -u verify.py limit
(cd limit && python3 -B initial.py && python3 -B proof.py && python3 -B crosscheck.py) >"$out/inverse.log" 2>&1
runjob order32 python3 -B -u verify.py 32 --bits 160 --workers "$workers"
runjob ab32 python3 -B -u ab32/run.py "$workers"
runjob high160 python3 -B -u high/run.py --bits 160 --workers "$workers"
cd "$root"
python3 -B results.py --logdir "$out"
echo 'All numerical replays and table checks passed. The analytic steps require mathematical review.'
