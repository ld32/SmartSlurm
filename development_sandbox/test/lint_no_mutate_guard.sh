#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# lint_no_mutate_guard.sh -- a --lint invocation must NEVER mutate the jobRecord
# store, regardless of how --mode / --dry-run are ordered around it.
#
# runAsPipeline's own comment (bin/runAsPipeline ~line 324) states the contract:
#   "Real submissions only -- a --lint / --mode dryrun must not mutate the store."
# The up-front v1->v2 migration at that site is guarded only by `RUN_MODE != dryrun`.
# `--lint` sets both LINT_MODE=yes and RUN_MODE=dryrun, but a later `--mode run`
# resets RUN_MODE to "" (the deprecated-but-accepted real-run normalization) while
# leaving LINT_MODE=yes. The two booleans desync and `--lint --mode run` silently
# migrates (mutates) the store -- exit 0, "Lint: OK", nothing submitted.
#
#   SMARTSLURM_ROOT=/path/to/smartslurm test/lint_no_mutate_guard.sh
# Exit 0 = contract holds for every ordering; non-zero = a lint mutated the store.
# ---------------------------------------------------------------------------
set -u
SL="$(cd "$(dirname "$0")/.." && pwd)"
export SMARTSLURM_ROOT="${SMARTSLURM_ROOT:-$SL/..}"
[ -r "$SMARTSLURM_ROOT/bin/runAsPipeline" ] || { echo "guard: set SMARTSLURM_ROOT" >&2; exit 2; }
cd "$SL" || exit 2
. test/lib/harness.sh
ss_activate >/dev/null 2>&1
WORK="${SS_SCRATCH:-/tmp}/lint_no_mutate_guard"; mkdir -p "$WORK"

mk_pipe() { printf '%s\n' '#!/bin/sh' \
  '#@1,0,hello,,,sbatch -p short -c 1 --mem 100M -t 5:0' \
  'echo hi > out.hello.txt' '#@end' > pipeline.sh; chmod +x pipeline.sh; }
# genuine 21-col v1 row (so the store is schema version 1 and migratable)
v1row21() { printf '%s,%s,0,0,4096,120,%s,95,%s,tester,,%s,%s,%s,1,0,0,0,0,2026-01-01,%s\n' \
              "$1" "$2" "$3" "${6:-COMPLETED}" "$4" "${5:-none}" "1.0.$4.$1" "$(( 1735700000 + $1 ))"; }

fail=0
check() {   # check <label> <rap-flags...>
  local label="$1"; shift
  ss_new_workspace "$WORK/$label" >/dev/null 2>&1
  mk_pipe
  local jr="$smartSlurmJobRecordDir/jobRecord.txt"
  v1row21 1001 5000 3800 bwa hg38 > "$jr"
  local before; before=$(md5sum "$jr" | cut -d' ' -f1)
  SS_WF_MODE= bash "$SMARTSLURM_ROOT/bin/runAsPipeline" \
    --script "./pipeline.sh" --sbatch-options "sbatch -p short -c 1 --mem 100M -t 5:0" \
    --tmp noTmp "$@" >"$WORK/$label.log" 2>&1
  local after; after=$(md5sum "$jr" | cut -d' ' -f1)
  if [ "$before" = "$after" ]; then
    echo "PASS  lint ($label) left the store byte-unchanged"
  else
    echo "FAIL  lint ($label) MUTATED the jobRecord store (migrated v1->v2 behind a --lint)"
    fail=1
  fi
}

check "lint_only"          --lint
check "lint_then_moderun"  --lint --mode run
check "moderun_then_lint"  --mode run --lint
check "lint_mode_dryrun"   --lint --mode dryrun
check "lint_then_dryrun"   --lint --dry-run
check "dryrun_then_lint"   --dry-run --lint

exit $fail
