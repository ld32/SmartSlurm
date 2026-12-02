#!/bin/bash
# ---------------------------------------------------------------------------
# harness.sh  --  activate a Slurm-free environment for running SmartSlurm.
#
# Source this from a test or an interactive shell:
#     source test/lib/harness.sh
#     ss_activate                 # set up PATH, sh->bash, scratch state
#     ss_run_pipeline <script> <sbatchOpts> [--dryrun]
#
# It provides:
#   ss_activate            - prepare environment (idempotent)
#   ss_new_workspace <dir> - fresh working dir with clean state
#   ss_run_pipeline ...    - run runAsPipeline under the mocks
#   assertion helpers      - assert_ok / assert_file / assert_empty / etc.
#
# WHY sh->bash: SmartSlurm scripts declare `#!/bin/sh` but use bash features.
# On the production RHEL cluster /bin/sh IS bash, so this is faithful emulation,
# not a hack. On Debian/Ubuntu sandboxes /bin/sh is dash and the scripts break;
# ss_activate repoints /bin/sh at bash when it can (root), else warns.
# ---------------------------------------------------------------------------
set -uo pipefail

# This file lives at <harness>/test/lib/harness.sh, so TEST_DIR is its grandparent.
_HARNESS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export TEST_DIR="$(cd "$_HARNESS_DIR/.." && pwd)"
export MOCK_BIN="$TEST_DIR/mockSlurm"

# SMARTSLURM_ROOT = the SmartSlurm checkout whose bin/ holds the tools under test.
# Resolve it robustly so the harness works at ANY nesting depth:
#   - vendored : SmartSlurm/development_sandbox/test/  -> root is two levels up
#   - legacy   : SmartSlurm/test/            -> root is one level up
#   - external : an out-of-tree SmartSlurm clone -> set SMARTSLURM_ROOT yourself
# Honor an explicit SMARTSLURM_ROOT; otherwise walk up from TEST_DIR looking for
# the dir that actually contains bin/runAsPipeline (the definitive marker), so the
# path is correct no matter how deep development_sandbox is vendored. Fall back to the
# legacy one-level-up if no marker is found (e.g. a dry run with no tools present).
if [ -z "${SMARTSLURM_ROOT:-}" ]; then
  _d="$TEST_DIR"
  while [ "$_d" != "/" ]; do
    if [ -e "$_d/bin/runAsPipeline" ]; then SMARTSLURM_ROOT="$_d"; break; fi
    _d="$(dirname "$_d")"
  done
  SMARTSLURM_ROOT="${SMARTSLURM_ROOT:-$(cd "$TEST_DIR/.." && pwd)}"
fi
export SMARTSLURM_ROOT

# v2 stats key the fit as (pipeline, step, refGroup). Pin the pipeline name used by
# the estimator blocks to ONE value, shared by the records we write (ss_run_sweep
# passes --pipeline) and the fits we read (ss_fit passes the same name), so they land
# on the same stat key. Without this, runAsPipeline derives the pipeline from the
# script name ("pipeline") while ss_fit would query a different key -> the fit input
# is empty and every estimator block silently fails.
# MUST be a VALID, non-reserved name: runAsPipeline (and jobRecordsCurate) now REJECT
# 'unknown' and 'legacy' as --pipeline values -- they are reserved jobRecord markers
# (unknown = the estimator's standalone default; legacy = migrated jR1 rows). The
# harness once used 'unknown' here; once the tool added that validation, --pipeline
# unknown errored out, no jobs were recorded, and every estimator block failed at its
# first "N COMPLETED records" assertion. Keep this a plain pipeline name.
export SS_PIPELINE=estim

# _ss_tmpbase: pick a writable base dir for the disposable scratch tree, PREFERRING
# RAM (tmpfs, e.g. /dev/shm) so the harness's heavy per-workspace file churn
# (rm -rf + mkdir + many tiny flag/jobRecord writes per job) avoids disk I/O. This
# is safe because the scratch is already ephemeral (ss_new_workspace rm -rf's it and
# nothing is reused across runs), and tmpfs is a full POSIX filesystem -- every op the
# flag-folder / jobRecord "disk database" uses (rename, flock, mkdir-locks, mtime,
# append) behaves identically. It only relocates the harness's throwaway scratch; it
# changes NO bin/ code and does not affect real-cluster runAsPipeline paths.
# Falls back to $TMPDIR then /tmp when no tmpfs is writable with >=256MB free, so a
# manual run on any server (incl. one with a tiny/absent/cgroup-capped /dev/shm) still
# works. An explicit SS_SCRATCH always overrides this choice.
_ss_tmpbase() {
  local c av
  for c in /dev/shm "${TMPDIR:-}" /tmp; do
    [ -n "$c" ] && [ -d "$c" ] && [ -w "$c" ] || continue
    av=$(df -Pk "$c" 2>/dev/null | awk 'NR==2{print $4+0}')
    [ "${av:-0}" -ge 262144 ] && { printf '%s' "$c"; return 0; }
  done
  printf '/tmp'
}

# ss_activate: prepare a Slurm-free environment. It has two environment-mutating
# side effects appropriate for a disposable sandbox or CI runner but surprising on
# a shared workstation; each can be opted out of (the harness then expects the
# host to already satisfy it):
#   SS_NO_INSTALL=1     do not apt-get install gnuplot (curve-fit blocks skip)
#   SS_NO_SH_REPOINT=1  do not repoint /bin/sh -> bash (assume sh is already bash)
# A one-line summary of what it changed is printed at the end.
ss_activate() {
  local _gp="present" _sh="already-bash"

  # Default the disposable scratch root to RAM (tmpfs) when possible; an explicit
  # SS_SCRATCH always overrides. Parallel workers receive SS_SCRATCH from
  # ss_parallel_run, so this only fires for a serial run or the parallel dispatcher.
  export SS_SCRATCH="${SS_SCRATCH:-$(_ss_tmpbase)/ss-scratch}"
  mkdir -p "$SS_SCRATCH"
  local _scr_kind; case "$(df -PT "$SS_SCRATCH" 2>/dev/null | awk 'NR==2{print $2}')" in
    tmpfs|ramfs) _scr_kind=RAM;; *) _scr_kind=disk;; esac

  # 0) gnuplot is required by estimateResource.sh for curve fitting. Install it
  #    if missing (sandbox images lose apt packages on reset). Non-fatal: the
  #    curve-fit blocks guard on it, functional blocks don't need it.
  if ! command -v gnuplot >/dev/null 2>&1; then
    if [ -n "${SS_NO_INSTALL:-}" ]; then
      _gp="missing(SS_NO_INSTALL)"
    else
      echo "[harness] gnuplot missing; attempting install (needed for curve fitting; set SS_NO_INSTALL=1 to skip)..."
      if { sudo apt-get update -qq && sudo apt-get install -y --no-install-recommends gnuplot-nox; } >/dev/null 2>&1 \
         || { apt-get update -qq && apt-get install -y --no-install-recommends gnuplot-nox; } >/dev/null 2>&1; then
        _gp="installed"
      else
        _gp="missing"
        echo "[harness] WARNING: could not install gnuplot; curve-fit blocks will skip." >&2
      fi
    fi
  fi

  # 1) sh -> bash (match production). Only if currently dash and we can fix it.
  if [ "$(readlink -f /bin/sh 2>/dev/null)" != "$(readlink -f /bin/bash)" ]; then
    if [ -n "${SS_NO_SH_REPOINT:-}" ]; then
      _sh="dash(SS_NO_SH_REPOINT)"
      echo "[harness] WARNING: /bin/sh is not bash and SS_NO_SH_REPOINT is set;" >&2
      echo "[harness]          SmartSlurm's #!/bin/sh scripts may fail under dash." >&2
    elif ln -sf bash /bin/sh 2>/dev/null; then
      ln -sf bash /usr/bin/sh 2>/dev/null || true
      _sh="repointed"
      echo "[harness] repointed /bin/sh -> bash (matches production RHEL)"
    else
      _sh="dash(no-root)"
      echo "[harness] WARNING: /bin/sh is not bash and cannot repoint (need root)." >&2
      echo "[harness]          SmartSlurm's #!/bin/sh scripts may fail under dash." >&2
    fi
  fi

  # 2) Stage the mock commands into a NEUTRAL path (no "SmartSlurm" in it).
  #    ssbatch finds the real sbatch with `which -a sbatch | grep -v SmartSlurm`,
  #    so a mock living under the repo's test/mockSlurm/ (which contains the
  #    substring "SmartSlurm") would be filtered out and realSbatch would be
  #    empty. Copying the shims to $SS_SCRATCH/slurm-shims avoids that.
  export SHIM_BIN="${SS_SCRATCH:-/tmp/ss-scratch}/slurm-shims"
  mkdir -p "$SHIM_BIN"
  cp -f "$MOCK_BIN"/* "$SHIM_BIN"/ 2>/dev/null
  chmod +x "$SHIM_BIN"/* 2>/dev/null
  # Keep only real Slurm-command shims on PATH; drop docs/helpers that share the dir.
  rm -f "$SHIM_BIN/README.md" "$SHIM_BIN/check_sacct_format.sh"

  # 3) PATH: staged mocks first, then SmartSlurm/bin, then the rest
  export PATH="$SHIM_BIN:$SMARTSLURM_ROOT/bin:$PATH"
  # Capture this clean base so ss_new_workspace resets PATH to base + the CURRENT
  # workspace each time, instead of ACCUMULATING every block's workspace dir. Without
  # it, a serial full-suite run leaks each block's workspace onto PATH and a tool
  # planted in an earlier block (e.g. a wf_* fixture .sh) shadows a later block's
  # bare-name lookup -- which made sweep/estimator blocks fail only in the full serial
  # run (parallel -jN is one process per block, so it never accumulated and passed).
  export _SS_BASE_PATH="$PATH"

  # 3) Redirect HOME into the scratch tree. config.txt sets
  #       export smartSlurmJobRecordDir=$HOME/.smartSlurm
  #    UNCONDITIONALLY, and ssbatch/cleanUp.sh re-source config in subprocesses,
  #    so exporting smartSlurmJobRecordDir from here does NOT survive -- it gets
  #    clobbered back to $HOME/.smartSlurm. Pointing HOME at the scratch dir is
  #    the faithful fix (it is exactly the path production resolves) and keeps the
  #    learning DB, stats, and any user config off a real ~/.smartSlurm. We also
  #    set USER (workflowPlot.py and cleanUp.sh read $USER).
  export HOME="${SS_SCRATCH:-/tmp/ss-scratch}/home"
  export USER="${USER:-sstester}"
  mkdir -p "$HOME"
  export smartSlurmJobRecordDir="$HOME/.smartSlurm"
  mkdir -p "$smartSlurmJobRecordDir/stats"
  # shellcheck disable=SC1090
  source "$SMARTSLURM_ROOT/config/config.txt"
  export smartSlurmJobRecordDir="$HOME/.smartSlurm"   # match config's resolution
  # jobRecords v2: disable ref size-class pooling by default so stat filenames are
  # deterministic (refGroup==ref). The dedicated ref_class block sets it on to test
  # pooling. (Default JOB_RECORDS_REF_CLASS pools mm*/hg*/GRC* -> "mammal".)
  export JOB_RECORDS_REF_CLASS=""

  # 4) mock scheduler state
  export MOCK_SLURM_STATE="${SS_SCRATCH:-/tmp/ss-scratch}/mockstate"
  mkdir -p "$MOCK_SLURM_STATE/jobs"

  # Concise summary of what was set up / changed, so a human running this
  # interactively can see exactly what the harness touched.
  echo "[harness] activated: SMARTSLURM_ROOT=$SMARTSLURM_ROOT | /bin/sh=$_sh | gnuplot=$_gp | scratch=$SS_SCRATCH ($_scr_kind; set SS_SCRATCH to override)"
}

# create (or reset) a clean workspace and cd into it
ss_new_workspace() {
  local dir="$1"
  rm -rf "$dir"; mkdir -p "$dir"; cd "$dir" || return 1
  # fresh mock state per workspace so job ids/inject don't leak between tests
  export MOCK_SLURM_STATE="$dir/.mockstate"; mkdir -p "$MOCK_SLURM_STATE/jobs"
  rm -rf "$smartSlurmJobRecordDir"; mkdir -p "$smartSlurmJobRecordDir/stats"
  # Pipelines call their step tools by bare name (e.g. `findNumber.sh`), relying on
  # PATH, so the workspace must be FIRST. Reset PATH to the captured clean base + THIS
  # workspace only -- never accumulate prior blocks' workspaces (see _SS_BASE_PATH),
  # so a serial run isolates blocks exactly as a parallel (one-process-per-block) run does.
  export PATH="$dir:${_SS_BASE_PATH:-$PATH}"
  # Block-isolation boundary for test-only STEERING state. A real
  # one-process-per-block run (which this serial harness emulates -- see the PATH
  # note above) would inherit NONE of these from a prior block, so clear them here
  # rather than trust every block to clean up after itself.
  #   SS_WF_MODE is the dangerous one: a workflow block leaves it set
  #   (ss_wf_activate never unsets it), and while set the mock sbatch
  #   registers-don't-run. An rAP pipeline invoked DIRECTLY -- bypassing
  #   ss_run_pipeline's inline `SS_WF_MODE=` guard, as rerun's reissue() and the
  #   estimator blocks' `bash runAsPipeline` do -- is then silently NOT executed,
  #   so its .success flags never appear and the block fails late and confusingly,
  #   only in full-suite order. The rest are reset for the same isolation reason.
  unset SS_WF_MODE SS_MODEL smartSlurmRerun MOCK_FAIL_MODE MOCK_FAIL_JOB
  export JOB_RECORDS_REF_CLASS=""
}

# --- resource model selection -------------------------------------------------
# ss_use_model NAME|PATH : activate a resource model so the mock sbatch/sacct/
#   memCpuMonitor synthesize mem/time from input size. NAME resolves to
#   $TEST_DIR/models/NAME.model; an explicit path is used as-is.
# ss_clear_model         : deactivate (mocks revert to fixed/real behavior).
ss_use_model() {
  local m="$1"
  [ -f "$m" ] || m="$TEST_DIR/models/$1.model"
  [ -f "$m" ] || { echo "ss_use_model: no such model: $1" >&2; return 1; }
  export SS_MODEL="$(cd "$(dirname "$m")" && pwd)/$(basename "$m")"
}
ss_clear_model() { unset SS_MODEL; }

# ss_run_sweep MODEL "size1 size2 ..." "sbatchOpts"
#   Submit the SAME one-step pipeline once per input size (KB), accumulating rows
#   in the shared jobRecord.txt so a curve can be fit. Each size runs in its own
#   workspace subdir (fresh smartSlurmLog + mock state) -- otherwise the step's
#   .success checkpoint from the previous size would make rAP skip resubmission --
#   but the record DB ($smartSlurmJobRecordDir) is NOT wiped between points.
#   The step name (= program key) is taken from the model's MODEL_PROGRAM.
#   Requires that the caller has already created a base workspace (ss_new_workspace),
#   which establishes a clean record DB for this sweep.
ss_run_sweep() {
  local model="$1" sizes="$2" opts="$3"
  ss_use_model "$model" || return 1
  local prog; prog="$(sed -n 's/^MODEL_PROGRAM=//p' "$SS_MODEL" | head -1)"; : "${prog:=sweepJob}"
  local base="${PWD}/_sweep"; mkdir -p "$base"
  local sz d
  for sz in $sizes; do
    d="$base/size_$sz"; rm -rf "$d"; mkdir -p "$d"
    ( cd "$d" || exit 1
      export MOCK_SLURM_STATE="$d/.mockstate"; mkdir -p "$MOCK_SLURM_STATE/jobs"
      truncate -s "${sz}K" in.dat
      printf '#!/bin/sh\ninput=$1\n#@1,0,%s,,input,%s\ncat $input > /dev/null\n\n' "$prog" "$opts" > pipeline.sh
      chmod +x pipeline.sh
      bash "$SMARTSLURM_ROOT/bin/runAsPipeline" \
        --script "./pipeline.sh in.dat" --sbatch-options "$opts" --tmp noTmp \
        --pipeline "$SS_PIPELINE" \
        >"$d/rap.log" 2>&1
    )
  done
}

# ss_fit PROGRAM REF [PIPELINE]  : force estimateResource.sh to (re)build the fit
#   from the current jobRecord.txt and echo the fitted mem.stat keys. Returns non-zero
#   if gnuplot is unavailable. Use a size well within the observed range so the builder
#   runs rather than returning outOfRange.
#   PIPELINE defaults to "unknown" -- the marker ss_seed_record writes and that a bare
#   estimateResource/calculateMemTime reads, i.e. the harness's standalone default, so
#   SEED-based callers need no argument. A caller whose history was built by ss_run_sweep
#   (recorded via runAsPipeline --pipeline, which REJECTS "unknown") passes $SS_PIPELINE
#   explicitly, so the fit lands on the same stat key those swept rows carry.
ss_fit() {
  local prog="$1" ref="${2:-none}" pipe="${3:-unknown}"
  command -v gnuplot >/dev/null 2>&1 || { echo "gnuplot-missing"; return 2; }
  # pick a mid-range size from the existing records to avoid the outOfRange guard
  local mid
  # v2: step=$2, ref=$3, inputSize=$6 (header row excluded by the $6+0>0 guard).
  mid="$(awk -F, -v p="$prog" -v r="$ref" '$2==p&&$3==r&&$6+0>0{print $6}' \
        "$smartSlurmJobRecordDir/jobRecord.txt" | sort -n | awk '{a[NR]=$1} END{print a[int(NR/2)+1]}')"
  : "${mid:=1000}"
  # Force a fresh fit from ALL current records: estimateResource.sh otherwise
  # reuses a <2-min-old stat file (staleness guard), which during a fast sweep
  # can be an early, few-point fit. Removing it makes the builder re-run.
  # ss_fit estimates under $SS_PIPELINE -- the SAME name ss_run_sweep recorded the
  # rows under -- so the record and fit sides share the stat key $SS_PIPELINE.PROG.REF
  # (JOB_RECORDS_REF_CLASS="" in the harness => refGroup==ref). The pipeline name is passed as
  # the 8th positional arg, exactly as ssbatch calls estimateResource in production.
  rm -f "$smartSlurmJobRecordDir/stats/$pipe.$prog.$ref.mem.stat" \
        "$smartSlurmJobRecordDir/stats/$pipe.$prog.$ref.time.stat"
  estimateResource.sh "$prog" "$ref" ",jobSize:$mid" fitflag 4096 120 "" "$pipe" >/dev/null 2>&1
  cat "$smartSlurmJobRecordDir/stats/$pipe.$prog.$ref.mem.stat" 2>/dev/null
}

# ss_firstpass_rate PROGRAM REF MODEL PCT DIM PATH "sizes" "seeds"
#   Integer % of (size,seed) trials where the estimate at target PCT covers the
#   model's realized need -- i.e. the job would complete on the FIRST try.
#     DIM  = mem | time        which dimension to score
#     PATH = cmt | full        cmt  -> calculateMemTime.sh (the B1 margin alone)
#                              full -> estimateResource.sh (adds extraMem + floor)
#   A non-numeric estimate (e.g. "outOfRange") counts as a miss. Requires the
#   gnuplot stats to be built already (call ss_fit first).
ss_firstpass_rate() {
  local prog="$1" ref="$2" model="$3" pct="$4" dim="$5" path="$6" sizes="$7" seeds="$8"
  local n=0 ok=0 size seed true est tcol ecol
  [ "$dim" = time ] && tcol=2 || tcol=1          # resourceModel prints "mem time rc"
  for size in $sizes; do
    for seed in $seeds; do
      true=$("$HERE/mockSlurm/resourceModel.sh" "$model" "$size" "$seed" | cut -d' ' -f"$tcol")
      if [ "$path" = full ]; then                # estimateResource: "size mem min extra"
        [ "$dim" = time ] && ecol=3 || ecol=2
        est=$(targetFirstPassPct="$pct" estimateResource.sh "$prog" "$ref" ",jobSize:$size" fp 4096 120 2>/dev/null | cut -d' ' -f"$ecol")
      else                                        # calculateMemTime: "mem time ..."
        [ "$dim" = time ] && ecol=2 || ecol=1
        est=$(targetFirstPassPct="$pct" calculateMemTime.sh "$prog" "$ref" "$size" 2>/dev/null | cut -d' ' -f"$ecol")
      fi
      case "$est" in ''|*[!0-9]*) est=0;; esac    # outOfRange / blank -> miss
      case "$true" in ''|*[!0-9]*) true=0;; esac
      n=$((n+1)); [ "$est" -ge "$true" ] && ok=$((ok+1))
    done
  done
  [ "$n" -gt 0 ] && echo $(( ok * 100 / n )) || echo 0
}

# ss_alloc_ladder STEP : the allocated-mem sequence across a step's jobRecord rows
#   in time order, with status, as "memAllocated:status" tokens. Lets a convergence
#   block show/verify the monotonic escalation ladder.
#   v2 columns: step=$2, memAllocated=$8, status=$12 (matching the inline awk the
#   convergence blocks use). Rows are appended in time order, so file order == time
#   order; the v2 header (step field == literal "step") never matches a real step.
ss_alloc_ladder() {
  awk -F, -v p="$1" '$2==p{printf "%s:%s ", $8, $12}' \
      "$smartSlurmJobRecordDir/jobRecord.txt" 2>/dev/null
}

# ss_seed_record PROGRAM REF SIZE MEM TIME STATUS [count] [saccMem]
#   Append crafted row(s) directly to jobRecord.txt, bypassing a real run, for
#   testing the readers / fit / pruning against good OR contaminated data
#   deterministically. Production jobRecord.txt is HEADERLESS (cleanUp.sh just
#   appends rows), so this writes no header either — a seeded file is then
#   byte-indistinguishable from a real one. Column layout matches cleanUp.sh's
#   21-field record:
#     jobID,inputSize,memDef,minDef,allocMem,allocTime,memUsed,timeUsed,status,
#     USER,saccMem,program,ref,flag,core,extraMem,extraTime,ratioM,ratioT,date,epoch
ss_seed_record() {
  local prog="$1" ref="$2" size="$3" mem="$4" tim="$5" status="$6" count="${7:-1}" sacc="${8:-$4}" pipe="${9:-unknown}"
  local jr="$smartSlurmJobRecordDir/jobRecord.txt"
  mkdir -p "$smartSlurmJobRecordDir"
  # v2 schema (18 cols). Seed pipeline defaults to "unknown" to match ss_fit's
  # query (estimateResource invoked without --pipeline), so records land in the
  # queried group directly. Ensure a v2 header so jobRecordsSchemaVersion detects v2.
  [ -s "$jr" ] || printf 'pipeline,step,ref,sample,jobID,inputSize,memUsed,memAllocated,timeUsed,timeAllocated,cores,status,user,node,epoch,isoDate,flag,notes\n' > "$jr"
  local i jid
  for ((i=0; i<count; i++)); do
    jid=$(( (RANDOM % 90000) + 10000 ))
    printf '%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,\n' \
      "$pipe" "$prog" "$ref" "" "$jid" "$size" "$mem" "$mem" "$tim" "$tim" 1 \
      "$status" "${USER:-tester}" "node" "$(date +%s)" "$(date +%Y-%m-%dT%H:%M:%S)" "$prog" >> "$jr"
  done
}

# assert_near EXPECTED GOT TOL_FRACTION MSG : pass if |got-expected| <= tol*|expected|
assert_near() {
  local exp="$1" got="$2" tol="$3" msg="$4"
  local ok
  ok="$(awk -v e="$exp" -v g="$got" -v t="$tol" 'BEGIN{
    d=e-g; if(d<0)d=-d; lim=(e<0?-e:e)*t; if(lim<1e-9)lim=1e-9; print (d<=lim)?"1":"0"}')"
  [ "$ok" = "1" ] && _pass "$msg" || _fail "$msg" "expected ~$exp (+/-$(awk -v e="$exp" -v t="$tol" 'BEGIN{print e*t}')), got $got"
}

# stat_val KEY FILE : echo the value of KEY= in a stat file (empty if absent)
stat_val() { sed -n "s/^$1=//p" "$2" 2>/dev/null | head -1; }

# run the pipeline. usage: ss_run_pipeline "<script args>" "<sbatch opts>" [--dryrun]
# writes combined output to $LAST_RUN_LOG, returns rAP's exit code.
ss_run_pipeline() {   # extra runAsPipeline options: SS_RAP_ARGS="--email allJobs"
  local script="$1" opts="$2" mode="${3:-}"
  export LAST_RUN_LOG="${MOCK_SLURM_STATE%/*}/rap.log"
  local mflag=()
  [ "$mode" = "--dryrun" ] && mflag=(--mode dryrun)
  # Clear SS_WF_MODE for the rAP arm: runAsPipeline -> ssbatch -> the mock sbatch,
  # and if the user-workflow mode were still active the mock would register-don't-run
  # instead of executing, silently breaking the pipeline. This keeps a differential
  # test (original user workflow in wf-mode + its rAP port) from crosstalking through
  # the shared mock. (Each arm must still use its own ss_new_workspace / state.)
  SS_WF_MODE= bash "$SMARTSLURM_ROOT/bin/runAsPipeline" \
       --script "$script" --sbatch-options "$opts" --tmp noTmp "${mflag[@]}" ${SS_RAP_ARGS:-} \
       >"$LAST_RUN_LOG" 2>&1
}

# --- user-workflow harness (Migration Assistant) ------------------------------
# Run an UNMODIFIED user submit-script (naked sbatch / afterok dependencies) in
# the sandbox. The mock sbatch, in SS_WF_MODE, records each job instead of running
# it (register-don't-run), so the user's own `jid=$(sbatch ...)` capture +
# `--dependency=afterok:$jid` build a real DAG; ss_wf_drain then executes it in
# dependency order. The mock stays invisible to the script.
# Thin slice: afterok dependencies only (other --dependency types are recorded
# but not yet honored at drain).
ss_wf_activate() { export SS_WF_MODE=1; mkdir -p "$MOCK_SLURM_STATE/wf"; }

# ss_wf_drain : execute the registered DAG via the shared wfdrain engine (the same
# engine the mock sbatch's --wait path uses). It runs every READY job (an array job
# runs all its tasks), honors the full --dependency grammar (after/afterany/afterok/
# afternotok/afterburstbuffer/aftercorr/singleton, ,/? joins, +time,
# --kill-on-invalid-dep), and records $wf/.order. See test/mockSlurm/wfdrain.
ss_wf_drain() { bash "$MOCK_BIN/wfdrain"; }

# ss_run_workflow "<submit-script and args>" : convenience — activate workflow
# mode, run the (unmodified) submit script so it registers jobs, then drain.
ss_run_workflow() {
  ss_wf_activate
  export LAST_WF_LOG="${MOCK_SLURM_STATE%/*}/wf.log"
  bash $1 > "$LAST_WF_LOG" 2>&1
  ss_wf_drain
}

# --- assertion helpers + grouped PASS/FAIL report -----------------------------
: "${FAILS:=0}" "${CHECKS:=0}"
# Results are accumulated to a temp file so the end-of-run report can group each
# check under its parent block (survives subshells too). Records are TSV:
#   B <key> <purpose>        (one per block, in run order)
#   C <key> PASS|FAIL <name> (one per check)
: "${SS_REPORT:=}"
[ -n "$SS_REPORT" ] || { SS_REPORT="$(mktemp)"; export SS_REPORT; }
CUR_KEY="-"

# _begin <key> [purpose] : start a block; prints its live header and records it.
# If no purpose is given, it is looked up from the suite's ss_purpose() catalog.
_begin() {
  CUR_KEY="$1"
  local purpose="${2:-}"
  [ -n "$purpose" ] || purpose="$(ss_purpose "$1")"
  printf 'B\t%s\t%s\n' "$1" "$purpose" >> "$SS_REPORT"
  echo "== [$1] $purpose =="
}

_pass() { CHECKS=$((CHECKS+1)); printf 'C\t%s\tPASS\t%s\n' "$CUR_KEY" "$1" >> "$SS_REPORT"; echo "    PASS - $1"; }
_fail() { CHECKS=$((CHECKS+1)); FAILS=$((FAILS+1)); printf 'C\t%s\tFAIL\t%s\n' "$CUR_KEY" "$1" >> "$SS_REPORT"; echo "    FAIL - $1"; [ -n "${2:-}" ] && echo "           $2"; }

# ss_parallel_run JOBS SELF BLOCK... : run each BLOCK as its own isolated process
# (unique SS_SCRATCH -> own HOME/jobRecord DB/mock state/report), up to JOBS at a
# time, then merge the per-block reports into one grouped report. Block-level
# parallelism only; each block stays internally sequential. The suite is
# sleep-bound (cleanUp.sh waits for the slurm DB), so JOBS can exceed core count.
# The caller must have done the one-time global setup (gnuplot, /bin/sh->bash);
# workers skip it via SS_NO_INSTALL/SS_NO_SH_REPOINT. Per-block wall-clock cap is
# SS_BLOCK_TIMEOUT (default 600s). Returns non-zero if any block failed.
ss_parallel_run() {
  local jobs="$1" self="$2"; shift 2
  local blocks="$*" to="${SS_BLOCK_TIMEOUT:-600}" b
  # Keep each worker's scratch (SS_SCRATCH="$pardir/s_$b", below) on RAM too when
  # possible; fall back to the system default if the tmpfs mktemp fails.
  local pardir; pardir="$(mktemp -d "$(_ss_tmpbase)/ss-par.XXXXXX" 2>/dev/null || mktemp -d)"
  echo "== running $(echo $blocks | wc -w) blocks, up to $jobs in parallel (per-block cap ${to}s) =="
  for b in $blocks; do
    while [ "$(jobs -rp 2>/dev/null | wc -l)" -ge "$jobs" ]; do wait -n 2>/dev/null || sleep 0.3; done
    (
      # SS_ONLY pins the worker to EXACTLY this block and forces it serial, so a
      # worker can never re-enter the parallel dispatcher. Without it, a block name
      # that is a substring of another (e.g. 'rerun' in 'manual_rerun_floor') makes
      # the worker's substring filter re-select >1 block and recurse -> fork bomb.
      SS_SCRATCH="$pardir/s_$b" SS_REPORT="$pardir/r_$b.tsv" \
      SS_NO_INSTALL=1 SS_NO_SH_REPOINT=1 SS_ONLY="$b" \
        timeout "$to" bash "$self" "$b" > "$pardir/log_$b.txt" 2>&1
      r=$(grep -E 'RESULT:' "$pardir/log_$b.txt" | tail -1)
      printf '  %-28s %s\n' "$b" "${r:-<no RESULT - crash/timeout>}"
    ) &
  done
  wait
  # merge per-block TSV reports in run order, then print one grouped report
  local merged="$pardir/all.tsv"; : > "$merged"
  for b in $blocks; do [ -f "$pardir/r_$b.tsv" ] && cat "$pardir/r_$b.tsv" >> "$merged"; done
  SS_REPORT="$merged" ss_report
  # overall status: any FAIL check, or any block that produced no report at all
  local fails; fails=$(grep -c $'\tFAIL\t' "$merged" 2>/dev/null); : "${fails:=0}"
  for b in $blocks; do [ -s "$pardir/r_$b.tsv" ] || fails=$((fails+1)); done
  if [ "$fails" -eq 0 ]; then rm -rf "$pardir"; else echo "  (logs kept: $pardir)" >&2; fi
  [ "$fails" -eq 0 ]
}

# ss_report : print the tidy grouped report (blocks, with checks indented).
ss_report() {
  [ -f "$SS_REPORT" ] || return 0
  awk -F'\t' '
    $1=="B" { if (!(($2) in seen)) { order[++n]=$2; seen[$2]=1 } purpose[$2]=$3 }
    $1=="C" { k=$2; tot[k]++; if ($3=="FAIL") fail[k]++
              line[k]=line[k] sprintf("           %-4s  %s\n", $3, $4) }
    END {
      print  ""
      print  "=========================  TEST REPORT  ========================="
      print  ""
      bpass=0; bfail=0
      for (i=1; i<=n; i++) {
        k=order[i]; f=fail[k]+0; t=tot[k]+0; p=t-f
        st=(f>0)?"FAIL":"PASS"
        if (f>0) bfail++; else bpass++
        printf "[%s]  %s  (%s)   %d/%d\n", st, purpose[k], k, p, t
        printf "%s", line[k]
        print ""
      }
      ctot=0; cfail=0
      for (k in tot) { ctot+=tot[k]; cfail+=fail[k] }
      print  "----------------------------------------------------------------"
      printf "Blocks: %d/%d PASS    Checks: %d/%d PASS    RESULT: %s\n", \
             bpass, bpass+bfail, ctot-cfail, ctot, (cfail>0 || bfail>0)?"FAIL":"PASS"
    }' "$SS_REPORT"
}

# ss_catalog <key...> : print "<key> — <purpose>" for --list, without running.
# Purposes come from the suite-level ss_purpose() defined in run_tests.sh.
ss_catalog() {
  local k
  for k in "$@"; do printf '  %-22s  %s\n' "$k" "$(ss_purpose "$k")"; done
}

assert_rc()        { [ "$1" -eq "$2" ] && _pass "$3" || _fail "$3" "expected rc=$2 got rc=$1"; }
assert_file()      { [ -f "$1" ] && _pass "${2:-file exists: $1}" || _fail "${2:-file exists: $1}" "missing: $1"; }
assert_no_file()   { [ ! -e "$1" ] && _pass "${2:-absent: $1}" || _fail "${2:-absent: $1}" "unexpected: $1"; }
assert_nonempty()  { [ -s "$1" ] && _pass "${2:-non-empty: $1}" || _fail "${2:-non-empty: $1}" "empty/missing: $1"; }
assert_empty()     { [ -e "$1" ] && [ ! -s "$1" ] && _pass "${2:-empty: $1}" || _fail "${2:-empty: $1}" "not empty/missing: $1"; }
assert_contains()  { grep -q -- "$2" "$1" 2>/dev/null && _pass "${3:-'$2' in $1}" || _fail "${3:-'$2' in $1}" "not found in $1"; }
assert_valid_bash(){ bash -n "$1" 2>/dev/null && _pass "${2:-valid bash: $1}" || _fail "${2:-valid bash: $1}" "syntax error in $1"; }
assert_invalid_bash(){ bash -n "$1" 2>/dev/null && _fail "${2:-invalid bash: $1}" "unexpectedly valid" || _pass "${2:-invalid bash (known issue): $1}"; }
assert_lacks()     { grep -q -- "$2" "$1" 2>/dev/null && _fail "${3:-'$2' absent from $1}" "unexpectedly found in $1" || _pass "${3:-'$2' absent from $1}"; }

# ss_scn <homedir> : run a shell scenario in a PRISTINE bash and echo its
# combined output. The scenario script is read from stdin. The child shell gets
# a clean environment (env -i) with a sandbox HOME, SMARTSLURM_HOME pointing at
# the checkout under test, and a minimal PATH that contains no 'sbatch' -- so
# 'command -v sbatch' resolving to the SmartSlurm shim is proof of aliasing, and
# resolving to nothing is proof of a clean deactivate. Used by the activation
# blocks, which must exercise PATH/PS1 changes without touching the harness's
# own shell. Caller redirects 2>&1 to capture warnings too.
ss_scn() {
  local home="$1"; mkdir -p "$home"
  env -i HOME="$home" SMARTSLURM_HOME="$SMARTSLURM_ROOT" \
      PATH="/usr/bin:/bin" TERM=dumb \
      bash --noprofile --norc
}
