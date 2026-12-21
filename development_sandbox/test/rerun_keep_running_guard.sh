#!/bin/bash
# ===========================================================================
# rerun_keep_running_guard.sh
#
# Empirical reproduction + regression guard for the "resubmit while jobs are in
# flight" (keep-running) bug, and the unclearable-OOT premise behind it.
#
# Context (what we observed on a real cluster, now reproduced here):
#   A middle step dies OOT; SmartSlurm auto-requeues it with more time up to its
#   3-try cap and it NEVER clears. Resubmitting the pipeline WHILE other jobs are
#   still in flight routes through cancelAllJobsReRun.sh's "keep running" (n) path,
#   which makes the driver APPEND to allJobs.txt instead of truncating it -> the new
#   attempt is "overlaid" on the previous grid (the @ multi-job cells in checkRun).
#   Draining the queue first (clean path) truncates allJobs.txt -> a clean grid.
#
# IMPORTANT harness limitation (why COND-3 has to be *forced*):
#   The mock scheduler runs jobs SYNCHRONOUSLY and mock `squeue` reports nothing
#   in flight in rAP mode, so cancelAllJobsReRun never naturally finds running jobs
#   and the keep-running path is unreachable on its own. We reproduce the TRIGGER
#   faithfully with a `squeue` shim (reports the prior run's jobs as pending) + a
#   pty that answers the cancel prompt with "n". The downstream afterok-on-purged-id
#   "Invalid job id" / orphan symptom needs a real async scheduler (or a mock scontrol
#   that validates dep ids) and is NOT asserted here -- it is covered by code review.
#
# Assessing a fix:
#   A fix that resets/segments allJobs.txt on the keep-running path should flip
#   COND-3 from "appended (overlay)" to "reset". When that lands, COND-3's overlay
#   assertions below must be inverted (or the fix is detected as a diff here).
#
#   Run:  SMARTSLURM_ROOT=/path/to/smartslurm ./test/rerun_keep_running_guard.sh
# ===========================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/lib/harness.sh"
ss_activate >/dev/null 2>&1

P=0; F=0
pass(){ echo "  PASS - $1"; P=$((P+1)); }
fail(){ echo "  FAIL - $1"; [ -n "${2:-}" ] && echo "         $2"; F=$((F+1)); }

_mk_pipeline(){   # $1 = extra step? ; writes a 3-sample pipeline, $2 steps
  cat > pipeline.sh <<'PIPE'
#!/bin/sh
#@pipeline ootdemo
number=$1
for s in 1 2 3; do
    input=numbers$s.txt
    #@1,0,stepA,,input,sbatch -p short -c 1 --mem 1G -t 10:0
    findNumber.sh $number $input > a$s.txt

    #@2,1,stepB,,,sbatch -p short -c 1 --mem 1G -t 10:0
    cp a$s.txt b$s.txt

    #@3,2,midStep,,,sbatch -p short -c 1 --mem 1G -t 10:0
    cp b$s.txt c$s.txt

    #@4,3,stepD,,,sbatch -p short -c 1 --mem 1G -t 10:0
    cp c$s.txt d$s.txt

done
PIPE
  cp "$HERE"/fixtures/clean_2step/findNumber.sh .; chmod +x ./*.sh
  local s; for s in 1 2 3; do printf '777\n%d%d%d\n' $s $s $s > numbers$s.txt; done
}

# ---------------------------------------------------------------------------
echo "== [COND-1] unclearable OOT at a middle step (auto-requeue exhausts, never clears) =="
ss_new_workspace "${SS_SCRATCH:-/tmp/ss-scratch}/kr_oot" >/dev/null
_mk_pipeline
MOCK_FAIL_MODE=timeout MOCK_FAIL_JOB="midStep.2" \
  ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 1G -t 10:0" >run1.log 2>&1
nReq=$(ls smartSlurmLog/3.2.midStep.2.failed.requeued.*.time 2>/dev/null | wc -l)
[ "$nReq" -eq 3 ] && pass "sample2 midStep auto-requeued to the 3-try cap (never cleared)" \
                   || fail "expected 3 requeue-time markers, got $nReq"
[ ! -f smartSlurmLog/3.2.midStep.2.success ] && pass "sample2 midStep never reached .success" \
                   || fail "sample2 midStep unexpectedly succeeded"
{ [ -f smartSlurmLog/4.3.stepD.1.success ] && [ -f smartSlurmLog/4.3.stepD.3.success ]; } \
  && pass "other samples (1,3) completed through stepD" \
  || fail "other samples did not complete"
[ ! -f smartSlurmLog/4.3.stepD.2.success ] && pass "sample2 downstream (stepD) left incomplete behind the dead midStep" \
                   || fail "sample2 downstream unexpectedly completed"

# ---------------------------------------------------------------------------
echo "== [COND-2] clean serial rerun (drained queue) resets allJobs.txt and clears the sample =="
# reuse COND-1 state (jobRecord + logdir persist); injection LIFTED this time
export smartSlurmLogDir="$PWD/smartSlurmLog"
sq_before=$(squeue -u "$USER" -t PD,R -o '%.18i' 2>/dev/null)
[ -z "$sq_before" ] && pass "mock squeue empty at resubmit (clean path precondition)" \
                    || fail "mock squeue unexpectedly non-empty: [$sq_before]"
smartSlurmRerun=failed bash "$SMARTSLURM_ROOT/bin/runAsPipeline" --script "./pipeline.sh 777" \
    --sbatch-options "sbatch -p short -c 1 --mem 1G -t 10:0" --tmp noTmp >rerun_clean.log 2>&1
seps=$(grep -cE '^[A-Z][a-z]{2} .* [0-9]{4}' smartSlurmLog/allJobs.txt)
[ "$seps" -eq 0 ] && pass "clean rerun TRUNCATED allJobs.txt (no keep-running append marker)" \
                  || fail "clean rerun left $seps append marker(s) -- unexpected overlay"
[ ! -f smartSlurmLog/keepRunningJobs.txt ] && pass "no keepRunningJobs.txt on clean path" \
                  || fail "keepRunningJobs.txt present on a drained rerun"
[ -f smartSlurmLog/3.2.midStep.2.success ] && pass "sample2 midStep cleared on the clean rerun" \
                  || fail "sample2 midStep still not cleared"

# ---------------------------------------------------------------------------
# Force the keep-running path: squeue reports in-flight jobs ONLY for cancelAllJobsReRun's
# detection query (-t PD,R) so later polls don't hang; a pty answers the cancel prompt "n".
# $1 = smartSlurmPreempt value (yes = preempt eligible flyers; no = let them ride). Sets $SCLOG.
_force_keeprun_rerun() {
  local preempt="$1"
  local SHIM="${SS_SCRATCH:-/tmp/ss-scratch}/kr_shim.$$"; mkdir -p "$SHIM"
  cat > "$SHIM/squeue" <<'SH'
#!/bin/bash
case "$*" in *PD,R*) : ;; *) exit 0 ;; esac
ld="${smartSlurmLogDir:-smartSlurmLog}"
grep -v '^job_id' "$ld/allJobs.txt" 2>/dev/null | awk 'NF>2{print $1}'
SH
  chmod +x "$SHIM/squeue"
  rm -f "$MOCK_SLURM_STATE/scancel.log"
  PATH="$SHIM:$PATH" smartSlurmRerun=failed smartSlurmPreempt="$preempt" \
    python3 - "$SMARTSLURM_ROOT/bin/runAsPipeline" >rerun_forced.log 2>&1 <<'PY'
import os, pty, sys
cmd=[sys.argv[1],"--script","./pipeline.sh 777","--sbatch-options","sbatch -p short -c 1 --mem 1G -t 10:0","--tmp","noTmp"]
fed={"n":False}
def rd(fd): return os.read(fd,1024)
def wr(fd):
    if not fed["n"]: fed["n"]=True; return b"n\n"
    return b""
pty.spawn(cmd,rd,wr)
PY
  SCLOG="$MOCK_SLURM_STATE/scancel.log"
}

echo "== [COND-3] in-flight re-run (FIXED keep-running): preempt affected, keep unaffected, no dup, no orphan =="
ss_new_workspace "${SS_SCRATCH:-/tmp/ss-scratch}/kr_fix" >/dev/null
_mk_pipeline
ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 1G -t 10:0" >run_f1.log 2>&1
# synthesize post-failure state: sample2 midStep failed-before (.adjust survives the preamble)
# with an orphaned downstream; sample3 stepD is a HEALTHY flyer (no failure history).
rm -f smartSlurmLog/3.2.midStep.2.success smartSlurmLog/4.3.stepD.2.success d2.txt
echo "1514599 1024 10 5" > smartSlurmLog/3.2.midStep.2.adjust
rm -f smartSlurmLog/4.3.stepD.3.success
d3_id_before=$(awk '$3=="4.3.stepD.3"{print $1}' smartSlurmLog/allJobs.txt | tail -1)
_force_keeprun_rerun yes
[ -f smartSlurmLog/keepRunningJobs.txt ] && pass "keep-running path taken (keepRunningJobs.txt created)" \
                  || fail "keep-running path did not trigger"
grep -q 'name=3.2.midStep.2$' "$SCLOG" 2>/dev/null && pass "affected failed step preempted by name" \
                  || fail "affected step not preempted"
grep -q 'name=4.3.stepD.2$' "$SCLOG" 2>/dev/null && pass "affected downstream preempted by name (re-wired, not orphaned)" \
                  || fail "affected downstream not preempted"
grep -q 'name=4.3.stepD.3$' "$SCLOG" 2>/dev/null && fail "unaffected HEALTHY flyer was preempted (should be kept)" \
                  || pass "unaffected healthy flyer kept (not preempted)"
grep -qE 'name=.*(stepA|stepB|midStep)\.(1|3)$|name=4.3.stepD.1$' "$SCLOG" 2>/dev/null && fail "unaffected successful step preempted" \
                  || pass "unaffected successful steps untouched"
[ "$(awk '$3=="3.2.midStep.2"' smartSlurmLog/allJobs.txt | wc -l)" -eq 1 ] && pass "no duplicate allJobs row for the resubmitted flag (no '@')" \
                  || fail "duplicate allJobs rows for the flag"
grep -q 'preempting in-flight 3.2.midStep.2' rerun_forced.log && pass "explicit warning emitted on preempt" \
                  || fail "no preempt warning"
{ [ -f smartSlurmLog/3.2.midStep.2.success ] && [ -f smartSlurmLog/4.3.stepD.2.success ] && [ -f d2.txt ]; } \
                  && pass "sample cleared with NO orphan (midStep + downstream + output)" \
                  || fail "sample not cleared / orphan remains"
grep -qE 'Invalid|Request aborted' rerun_forced.log && fail "stale-id afterok splice still present" \
                  || pass "no stale-id afterok splice (no Invalid/Request aborted)"
# F2: lock in the re-wire at the record level — the resubmitted downstream's depend_on
# must equal the resubmitted upstream's NEW id (not a stale/purged id).
_newmid=$(awk '$3=="3.2.midStep.2"{print $1}' smartSlurmLog/allJobs.txt | tail -1)
_depD2=$(awk '$3=="4.3.stepD.2"{print $2}' smartSlurmLog/allJobs.txt | tail -1)
{ [ -n "$_newmid" ] && [ "$_depD2" = "$_newmid" ]; } \
                  && pass "downstream depend_on re-wired to the new upstream id ($_depD2)" \
                  || fail "downstream dep not re-wired to new id (dep=$_depD2 new upstream=$_newmid)"
# F2: the kept healthy flyer is untouched on the record too — exactly one row, same id.
_d3n=$(awk '$3=="4.3.stepD.3"' smartSlurmLog/allJobs.txt | wc -l)
_d3id=$(awk '$3=="4.3.stepD.3"{print $1}' smartSlurmLog/allJobs.txt | tail -1)
{ [ "$_d3n" -eq 1 ] && [ "$_d3id" = "$d3_id_before" ]; } \
                  && pass "kept flyer untouched on the record (1 row, id unchanged $_d3id)" \
                  || fail "kept flyer record changed (rows=$_d3n id=$_d3id was=$d3_id_before)"

echo "== [COND-4] in-flight re-run, 'let it ride' (smartSlurmPreempt=no): still-flying failed job NOT preempted =="
ss_new_workspace "${SS_SCRATCH:-/tmp/ss-scratch}/kr_ride" >/dev/null
_mk_pipeline
ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 1G -t 10:0" >run_r1.log 2>&1
rm -f smartSlurmLog/3.2.midStep.2.success smartSlurmLog/4.3.stepD.2.success d2.txt
echo "1514599 1024 10 5" > smartSlurmLog/3.2.midStep.2.adjust
_force_keeprun_rerun no
grep -q 'name=3.2.midStep.2$' "$SCLOG" 2>/dev/null && fail "let-it-ride still preempted the flyer" \
                  || pass "let-it-ride kept the still-flying failed job (not preempted)"

echo "== [COND-5] two consecutive keep-running reruns: no row/marker accumulation (preamble wipe) =="
ss_new_workspace "${SS_SCRATCH:-/tmp/ss-scratch}/kr_round" >/dev/null
_mk_pipeline
ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 1G -t 10:0" >run_rr1.log 2>&1
# round A: fail sample2 midStep, force keep-running rerun
rm -f smartSlurmLog/3.2.midStep.2.success smartSlurmLog/4.3.stepD.2.success d2.txt
echo "1514599 1024 10 5" > smartSlurmLog/3.2.midStep.2.adjust
_force_keeprun_rerun yes
# round B: fail it again, force keep-running rerun again (exercises the *.resubmitted preamble wipe)
rm -f smartSlurmLog/3.2.midStep.2.success smartSlurmLog/4.3.stepD.2.success d2.txt
echo "1514599 1024 10 5" > smartSlurmLog/3.2.midStep.2.adjust
_force_keeprun_rerun yes
_rrows=$(awk '$3=="3.2.midStep.2"' smartSlurmLog/allJobs.txt | wc -l)
_drows=$(awk '$3=="4.3.stepD.2"' smartSlurmLog/allJobs.txt | wc -l)
{ [ "$_rrows" -eq 1 ] && [ "$_drows" -eq 1 ]; } \
                  && pass "after 2 keep-running rounds: still 1 row per flag (no allJobs accumulation)" \
                  || fail "allJobs rows accumulated across rounds (midStep.2=$_rrows stepD.2=$_drows)"
{ [ -f smartSlurmLog/3.2.midStep.2.success ] && [ -f smartSlurmLog/4.3.stepD.2.success ]; } \
                  && pass "round 2 cleared the sample (no orphan carried across rounds)" \
                  || fail "round 2 did not clear the sample"

echo
echo "RESULT: $([ "$F" -eq 0 ] && echo PASS || echo FAIL)   ($P passed, $F failed)"
[ "$F" -eq 0 ]
