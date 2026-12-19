#!/bin/bash
# ===========================================================================
# checkrun_ui_tests.sh -- UX regression tests for the checkRun rework (M3).
#
#   ./test/checkrun_ui_tests.sh              run all UI blocks
#   ./test/checkrun_ui_tests.sh grid         run only blocks matching "grid"
#
# Builds REAL fixtures with runAsPipeline under the mock scheduler (same M0
# harness as run_tests.sh), then exercises:
#   * the checkRunGrid ENGINE  -- framed grid render + address/number resolve
#   * the checkRun CONTROLLER   -- grid-as-home, <verb> <addr> dispatch, list
#     view, raw browser, and in-place (non-flooding) redraw -- driven over a
#     pseudo-terminal because checkRun reads from /dev/tty.
#
# Exit status is non-zero if any assertion fails (CI-friendly).
# ===========================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/harness.sh
source "$HERE/lib/harness.sh"
ss_activate

FILTER="${1:-}"
WORK="${SS_SCRATCH:-/tmp/ss-scratch}/work"
_want() { [ -z "$FILTER" ] || [[ "$1" == *"$FILTER"* ]]; }

# --- stubs + pty driver so the interactive controller never blocks ----------
STUBS="${SS_SCRATCH:-/tmp/ss-scratch}/ui-stubs"
mkdir -p "$STUBS"
printf '#!/bin/sh\nexec cat "$@"\n' > "$STUBS/less"      # pager -> dump, no block
printf '#!/bin/sh\nexit 0\n'        > "$STUBS/display"    # X viewer -> no-op
chmod +x "$STUBS"/*

PTY="$STUBS/pty_drive.py"
cat > "$PTY" <<'PYEOF'
import os, pty, select, time, sys, re
workdir, extra_path = sys.argv[1], sys.argv[2]
cmd = sys.argv[3:]
inputs = [l.rstrip("\n") for l in sys.stdin]     # each line: "TEXT" or "DELAY\tTEXT"
pid, fd = pty.fork()
if pid == 0:
    env = dict(os.environ)
    env["PATH"] = extra_path + ":" + env.get("PATH", "")
    env["TERM"] = "xterm-256color"
    os.chdir(workdir); os.execvpe(cmd[0], cmd, env); os._exit(127)
buf = []
def drain(t):
    end = time.time() + t
    while time.time() < end:
        r, _, _ = select.select([fd], [], [], 0.15)
        if r:
            try: d = os.read(fd, 65536)
            except OSError: return
            if not d: return
            buf.append(d.decode(errors="replace")); end = time.time() + t
drain(0.8)
for line in inputs:
    delay, text = ("0.4", line)
    if "\t" in line: delay, text = line.split("\t", 1)
    if text.startswith("@WAIT"):                # observe output without sending keys
        secs = float(text.split(":", 1)[1]) if ":" in text else 4.0
        end = time.time() + secs
        while time.time() < end: drain(0.3)
        continue
    os.write(fd, (text + "\n").encode()); time.sleep(float(delay)); drain(0.5)
drain(0.8)
try: os.close(fd)
except OSError: pass
try: os.waitpid(pid, 0)
except Exception: pass
raw = "".join(buf)
# metrics to stderr; ANSI-stripped transcript to stdout
sys.stderr.write("##esc_home=%d\n"  % raw.count("\x1b[H"))
sys.stderr.write("##esc_clear=%d\n" % (raw.count("\x1b[2J") + raw.count("\x1b[3J")))
sys.stdout.write(re.sub(r"\x1b\[[0-9;?]*[A-Za-z]", "", raw))
PYEOF

# drive_checkrun OUTFILE  <- inputs on stdin ; transcript->OUTFILE, metrics->OUTFILE.meta
drive_checkrun() {
  python3 "$PTY" "$PWD" "$STUBS" bash "$SMARTSLURM_ROOT/bin/checkRun" > "$1" 2> "$1.meta"
}

# ===========================================================================
_want grid && {
  echo "== checkRunGrid engine: framed grid render + address resolve =="
  ss_new_workspace "$WORK/ui_grid"
  cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
  ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1

  checkRunGrid --render --no-color --no-hint --log smartSlurmLog > grid.txt 2>&1
  if grep -qE 'sample .*row' grid.txt; then _pass "grid: sample/row header present"; else _fail "grid: sample/row header present"; fi
  assert_contains grid.txt "findNum"     "grid: step NAME row present (truncated)"
  assert_contains grid.txt "┌"           "grid: top frame line drawn"
  assert_contains grid.txt "│"           "grid: cell frame drawn"
  assert_contains grid.txt "└"           "grid: bottom frame line drawn"
  # numbers row sits on its own line (just the step number, right above the frame)
  if grep -qE '^[[:space:]]+1[[:space:]]*$' grid.txt; then _pass "grid: step-number row is separate from names"; else _fail "grid: step-number row is separate from names"; fi

  chk() { local got; got="$(checkRunGrid --resolve "$1" --log smartSlurmLog 2>/dev/null)"
          [ "$got" = "$2" ] && _pass "resolve $1 -> $2" || _fail "resolve $1 -> $2" "got '$got'"; }
  chk a1 1.0.findNumber.1
  chk b1 1.0.findNumber.2
  chk e2 2.1.mergeNumber
  # reversed order must resolve to the same cell (verbs are separate tokens now)
  chk 1a 1.0.findNumber.1
  chk 1b 1.0.findNumber.2
  chk 2e 2.1.mergeNumber
  checkRunGrid --resolve z9 --log smartSlurmLog >/dev/null 2>&1; assert_rc $? 1 "resolve unknown address exits non-zero"
  # the boxed legend must keep its colored glyphs under --color (regression guard)
  if checkRunGrid --render --color --no-hint --log smartSlurmLog 2>&1 | grep -a 'multi-job' | grep -q "$(printf '\033')\["; then
    _pass "legend glyphs are colored with --color"
  else
    _fail "legend glyphs are colored with --color"
  fi
  echo
}

# ===========================================================================
_want linear && {
  echo "== checkRunGrid engine: linear view + integer-address agreement =="
  ss_new_workspace "$WORK/ui_linear"
  cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
  ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1

  # The sample-blocked linear view packs jobs into N columns by width. Force a
  # single column so every job sits on its own line -> the N->flag extraction is
  # exact. COLUMNS=200 so flags are never truncated.
  CHECKRUN_LINEAR_COLS=1 COLUMNS=200 checkRunGrid --render --linear --no-color --no-hint --log smartSlurmLog > lin.txt 2>&1
  assert_contains lin.txt "linear view" "linear: linear view is produced"
  # regression: a successful render must exit 0 even with --no-hint (a trailing
  # '[ -z "$NO_HINT" ] && echo' once leaked exit 1, tripping checkRun's fallback)
  checkRunGrid --render --linear --no-hint --log smartSlurmLog >/dev/null 2>&1; assert_rc $? 0 "linear render exits 0 with --no-hint"
  checkRunGrid --render         --no-hint --log smartSlurmLog >/dev/null 2>&1; assert_rc $? 0 "grid render exits 0 with --no-hint"
  # the number shown for each job MUST resolve to that same job (1-column: one job/line)
  ok=1
  while read -r num _glyph flag; do
    [ -z "${num:-}" ] && continue
    n="$(checkRunGrid --resolve "$num" --log smartSlurmLog 2>/dev/null)"
    [ "$n" = "$flag" ] || { ok=0; echo "       mismatch: N=$num render=$flag resolve=$n"; }
  done < <(grep -E '^[[:space:]]+[0-9]+[[:space:]]' lin.txt | awk '{print $1, $2, $3}')
  [ "$ok" = 1 ] && _pass "linear: render number N == resolve N for every job (1 column)" \
                || _fail "linear: render/resolve numbering disagree (1 column)"

  # Numbering is LAYOUT-INVARIANT: packing the same jobs into 2 columns must show
  # the SAME number next to each flag. Extract every (N, flag) pair from each
  # render and compare the maps (both columns covered). Guards a packing bug that
  # would renumber jobs when the layout changes.
  CHECKRUN_LINEAR_COLS=2 COLUMNS=200 checkRunGrid --render --linear --no-color --no-hint --log smartSlurmLog > lin2.txt 2>&1
  pairs() { grep -oE '(^|[[:space:]])[0-9]+[[:space:]]+[^[:space:]]+[[:space:]]+[0-9][^[:space:]]*' "$1" \
            | awk '{print $1"="$NF}' | sort -n; }
  if [ "$(pairs lin.txt)" = "$(pairs lin2.txt)" ] && [ -n "$(pairs lin.txt)" ]; then
    _pass "linear: N->flag map is identical in 1-column and 2-column layouts"
  else _fail "linear: 2-column packing changed the numbering"; fi

  # aesthetics: each sample is a labelled block with a divider; headers carry the
  # sample name, not a leading number.
  assert_contains lin.txt "─" "linear: sample blocks are separated by a divider rule"
  echo
}

# ===========================================================================
_want linear_order && {
  echo "== checkRunGrid linear view: SAMPLE-GROUPED order (per-sample blocks, experiment-level last), status-independent =="
  ss_new_workspace "$WORK/ui_linorder"
  L=smartSlurmLog; mkdir -p "$L"
  # A ragged run (disjoint samples per step). NOTE: a ragged run now renders the
  # COLLAPSED grid (see the `collapsed` block); this block instead pins
  # render_linear's ordering, so it FORCES the linear view with --linear and ONE
  # column (so order reads straight down). The linear view is now SAMPLE-GROUPED:
  # each sample's jobs form one contiguous block (samples in version-sort order),
  # the experiment-level job (empty sample, here 2.1.mergeNumber) comes LAST, and
  # the order is status-INDEPENDENT. step 1 is DONE and step 3 is RUNNING, yet
  # sample 1 (done) still precedes sample 4 (running) by sample order, not status
  # -- the property the old status-grouped order violated.
  { printf 'job_id\tdepend_on\tjob_flag\n'; i=1000
    for n in 1 2 3; do printf '%s\tnull\t1.0.findNumber.%s\n' "$((i++))" "$n"; : > "$L/1.0.findNumber.$n.success"; done
    printf '%s\tnull\t2.1.mergeNumber\n' "$((i++))"; : > "$L/2.1.mergeNumber.success"
    for n in 4 5 6; do printf '%s\tnull\t3.2.findNumber1.%s\n' "$((i++))" "$n"; printf 'started\n' > "$L/3.2.findNumber1.$n.out"; done
  } > "$L/allJobs.txt"

  CHECKRUN_LINEAR_COLS=1 COLUMNS=200 checkRunGrid --render --linear --no-color --no-hint --log "$L" > lo.txt 2>&1
  assert_contains lo.txt "showing linear view" "forced linear view is produced for a ragged run"
  s1=$(grep -n '1\.0\.findNumber\.1'  lo.txt | head -1 | cut -d: -f1)   # sample 1 (done step 1)
  s4=$(grep -n '3\.2\.findNumber1\.4' lo.txt | head -1 | cut -d: -f1)   # sample 4 (running step 3)
  sE=$(grep -n '2\.1\.mergeNumber'    lo.txt | head -1 | cut -d: -f1)   # experiment-level
  # sample 1 before sample 4 (status-independent: done before running by sample order)
  if [ -n "$s1" ] && [ -n "$s4" ] && [ "$s1" -lt "$s4" ]; then
    _pass "linear order is status-independent (sample 1 done precedes sample 4 running)"
  else _fail "linear order status-independent" "s1=$s1 s4=$s4"; fi
  # experiment-level job is LAST (after the running step-3 sample block)
  if [ -n "$sE" ] && [ -n "$s4" ] && [ "$sE" -gt "$s4" ]; then
    _pass "experiment-level job is listed last"
  else _fail "experiment-level job is last" "sE=$sE s4=$s4"; fi

  # numbering follows sample-grouped order
  chk() { local got; got="$(checkRunGrid --resolve "$1" --log "$L" 2>/dev/null)"
          [ "$got" = "$2" ] && _pass "resolve $1 -> $2" || _fail "resolve $1 -> $2" "got '$got'"; }
  chk 1 1.0.findNumber.1          # sample 1 first
  chk 3 1.0.findNumber.3          # sample 3 (last individual at step 1)
  chk 4 3.2.findNumber1.4         # sample 4 begins (step-3 block), NOT the experiment job
  chk 6 3.2.findNumber1.6         # sample 6
  chk 7 2.1.mergeNumber           # experiment-level LAST
  echo
}

# ===========================================================================
_want linear_cols && {
  echo "== checkRunGrid linear view: column packing (width fallback, never-split a sample, no overflow) =="
  ss_new_workspace "$WORK/ui_lincols"
  L=smartSlurmLog; mkdir -p "$L"
  # 4 samples x 3 steps + one experiment-level job -> 5 blocks.
  { printf 'job_id\tdepend_on\tjob_flag\n'; i=1000
    for s in sampA sampB sampC sampD; do
      for st in 1 2 3; do
        nm=trim; [ "$st" = 2 ] && nm=align; [ "$st" = 3 ] && nm=dedup
        printf '%s\tnull\t%s.0.%s.%s\n' "$((i++))" "$st" "$nm" "$s"; : > "$L/$st.0.$nm.$s.success"
      done
    done
    printf '%s\tnull\t4.3.summary\n' "$((i++))"; : > "$L/4.3.summary.success"
  } > "$L/allJobs.txt"
  total=13

  # WIDE terminal, 2 columns requested -> 2 columns actually used (a physical line
  # carrying two job numbers proves it).
  CHECKRUN_LINEAR_COLS=2 COLUMNS=200 checkRunGrid --render --linear --no-color --no-hint --log "$L" > w.txt 2>&1
  if grep -qE '^[[:space:]]+[0-9]+[[:space:]]+\S[[:space:]]+\S+[[:space:]]+[0-9]+[[:space:]]+\S[[:space:]]+\S+' w.txt; then
    _pass "wide terminal packs the linear view into 2 columns"
  else _fail "wide terminal does not use 2 columns"; fi

  # NARROW terminal -> falls back to 1 column.
  CHECKRUN_LINEAR_COLS=2 COLUMNS=40 checkRunGrid --render --linear --no-color --no-hint --log "$L" > n.txt 2>&1
  if grep -qE '^[[:space:]]+[0-9]+[[:space:]]+\S[[:space:]]+\S+[[:space:]]+[0-9]+[[:space:]]+\S' n.txt; then
    _fail "narrow terminal still used 2 columns"
  else _pass "narrow terminal falls back to 1 column"; fi
  # no linear GRID line (job rows / headers -- all ASCII here; NOT dividers or the
  # shared legend) exceeds the 40-col width. Byte length == visible for ASCII lines.
  overflow=$(LC_ALL=C awk '/^(Legend|This run|Status|Found)/{next} /^$/{next} /[^ -~]/{next} {if(length($0)>40)c++} END{print c+0}' n.txt)
  [ "${overflow:-1}" = 0 ] && _pass "narrow: no linear grid line overflows the terminal width" \
                           || _fail "narrow: a linear grid line overflows" "lines over 40: $overflow"

  # never split a sample across columns (debug hook: each sample -> exactly one col)
  CHECKRUN_LINEAR_COLS=2 COLUMNS=200 CHECKRUN_LINEAR_DEBUG=1 checkRunGrid --render --linear --no-color --no-hint --log "$L" >/dev/null 2>d.txt
  dup=$(grep '^#blk' d.txt | sed -E 's/.*sample=//' | sort | uniq -d | wc -l)
  [ "$dup" = 0 ] && _pass "no sample block is split across two columns" \
                 || _fail "a sample block spans two columns" "dup=$dup"

  # experiment-level job carries the LAST number (packed after all sample blocks)
  lastflag="$(checkRunGrid --resolve "$total" --log "$L" 2>/dev/null)"
  [ "$lastflag" = "4.3.summary" ] && _pass "experiment-level job carries the last number" \
                                  || _fail "experiment-level job is not last" "got '$lastflag'"

  # a NON-NUMERIC CHECKRUN_LINEAR_COLS must not abort the render: the arithmetic
  # column-packing runs under `set -u`, so an unvalidated value (e.g. "abc") used to
  # crash with an unbound-variable error and print only the status header. It must
  # now fall back to the default and still render the full job list.
  CHECKRUN_LINEAR_COLS=abc COLUMNS=200 checkRunGrid --render --linear --no-color --no-hint --log "$L" > bad.txt 2>&1
  badrc=$?
  { [ "$badrc" = 0 ] && grep -q 'sampA' bad.txt; } \
    && _pass "non-numeric CHECKRUN_LINEAR_COLS renders (rc 0, job list intact)" \
    || _fail "non-numeric CHECKRUN_LINEAR_COLS aborted or truncated the render" "rc=$badrc"
  echo
}

# ===========================================================================
_want collapsed && {
  echo "== checkRunGrid engine: COLLAPSED grid for a ragged run (tiers + n/a fill + address resolve) =="
  ss_new_workspace "$WORK/ui_collapsed"
  L=smartSlurmLog; mkdir -p "$L"
  # A ragged run with THREE tiers, like ChIP-seq: individual samples (1,2,3) go
  # through step 1; a later step RE-GROUPS onto a disjoint axis (groups 7,8 at
  # step 2); and an experiment-level step (3) spans everything. This used to fall
  # to the linear view; it now renders ONE collapsed grid -- individual rows, a
  # group tier, and an experiment row -- with n/a fill where a tier skips a step.
  { printf 'job_id\tdepend_on\tjob_flag\n'; i=2000
    for n in 1 2 3; do printf '%s\tnull\t1.0.align.%s\n'    "$((i++))" "$n"; : > "$L/1.0.align.$n.success"; done
    for g in 7 8; do   printf '%s\tnull\t2.1.perGroup.%s\n' "$((i++))" "$g"; : > "$L/2.1.perGroup.$g.success"; done
    printf '%s\tnull\t3.2.aggregate\n' "$((i++))"; printf 'started\n' > "$L/3.2.aggregate.out"
  } > "$L/allJobs.txt"

  checkRunGrid --render --no-color --no-hint --log "$L" > col.txt 2>&1
  # it is a grid, NOT the linear fallback
  if grep -q 'showing linear view' col.txt; then _fail "ragged run renders the COLLAPSED grid (not linear)"; else _pass "ragged run renders the COLLAPSED grid (not linear)"; fi
  if grep -qE 'sample .*row' col.txt; then _pass "collapsed: sample/row header present"; else _fail "collapsed: sample/row header present"; fi
  assert_contains col.txt "n/a"              "collapsed: legend documents the n/a cell"
  assert_contains col.txt "experiment-level" "collapsed: experiment row present"
  # the regroup axis (groups 7,8) is shown as its own tier of rows
  if grep -qE '^[[:space:]]*7[[:space:]]' col.txt && grep -qE '^[[:space:]]*8[[:space:]]' col.txt; then
    _pass "collapsed: group tier rows (7,8) present"; else _fail "collapsed: group tier rows (7,8) present"; fi

  # address resolution across the tiers (letters are a..c individual, d..e group,
  # f experiment -- the render and the resolver share _collapsed_rows' order)
  chk() { local got; got="$(checkRunGrid --resolve "$1" --log "$L" 2>/dev/null)"
          [ "$got" = "$2" ] && _pass "resolve $1 -> $2" || _fail "resolve $1 -> $2" "got '$got'"; }
  chk a1 1.0.align.1          # individual tier
  chk c1 1.0.align.3
  chk d2 2.1.perGroup.7       # group tier (first group row)
  chk e2 2.1.perGroup.8
  chk f3 3.2.aggregate        # experiment row
  # a cell a row's tier does NOT run is n/a -> resolves to nothing (exit 1), never
  # a wrong log. This is the safety property that matters most.
  checkRunGrid --resolve a2 --log "$L" >/dev/null 2>&1; assert_rc $? 1 "n/a cell a2 (individual has no group step) resolves to no job"
  checkRunGrid --resolve d1 --log "$L" >/dev/null 2>&1; assert_rc $? 1 "n/a cell d1 (group has no individual step) resolves to no job"
  # the experiment step is also reachable by its E-address alias
  chk E3 3.2.aggregate
  # REGRESSION (render/resolve agreement): row letter 'e' is a REAL rendered row
  # here (group 8, tier 2), and at the experiment-level step 3 its cell renders as
  # n/a (░). Typing the lowercase address 'e3' must therefore resolve to NOTHING --
  # it must NOT be shadowed by the experiment-'E' alias and hand back the
  # experiment-level log (3.2.aggregate) for a cell the grid shows as n/a. Uppercase
  # E3 (just above) is the only address that reaches the experiment job. Before the
  # mode-aware fix, 'e3' leaked 3.2.aggregate -- a wrong-log-served bug.
  checkRunGrid --resolve e3 --log "$L" >/dev/null 2>&1; assert_rc $? 1 "n/a cell e3 (row e=group at experiment step) resolves to no job, not the experiment log"

  # budget guard: when the collapsed grid would exceed the row cap, fall back to
  # linear rather than draw a sparse wall (here forced with a cap of 1).
  CHECKRUN_GRID_ROWCAP=1 checkRunGrid --render --no-color --no-hint --log "$L" > colcap.txt 2>&1
  assert_contains colcap.txt "showing linear view" "collapsed: row-cap budget falls back to linear"
  echo
}

# ===========================================================================
_want orphan_cascade && {
  echo "== checkRunGrid engine: MULTI-LEVEL orphan cascade across a shifting-group aggregation chain =="
  ss_new_workspace "$WORK/ui_orphan_cascade"
  L=smartSlurmLog; mkdir -p "$L"
  # ChIP-seq's deep experiment-level aggregation: a per-LIBRARY step errors, and
  # the experiment aggregators chain off each other (stats_agg -> multiqc_agg ->
  # cleanup). A job blocked ONLY through an already-orphaned intermediate (not a
  # directly-errored dep) must itself read as orphaned, not "pending" -- "pending"
  # falsely implies it will still run. The orphan pass resolves this in ONE pass
  # because allJobs.txt is topologically ordered (every dep id < job id). A
  # SIBLING aggregator whose deps all finished must stay pending: the cascade is
  # precise, it must not over-orphan.
  #   2001 bam(lib)      error          (upstream per-library step)
  #   2002 stats_agg  <- 2001  orphan   (direct child of the error)
  #   2003 multiqc_agg <- 2002  orphan  (grandchild -- THE FIX: was shown pending)
  #   2004 cleanup     <- 2003  orphan  (great-grandchild -- cascade goes deep)
  #   2005 metaplots(lib) done
  #   2006 metaplot_agg<- 2005  pending (precision: deps done -> must NOT orphan)
  { printf 'job_id\tdepend_on\tjob_flag\n'
    printf '2001\tnull\t7.5.bam.H3K4me3_rep1\n';   : > "$L/7.5.bam.H3K4me3_rep1.failed"; printf 'body\n' > "$L/7.5.bam.H3K4me3_rep1.out"
    printf '2002\t2001\t14.7.stats_agg\n'
    printf '2003\t2002\t18.14.multiqc_agg\n'
    printf '2004\t2003\t19.18.cleanup\n'
    printf '2005\tnull\t10.8.metaplots.H3K4me3_rep1\n'; : > "$L/10.8.metaplots.H3K4me3_rep1.success"
    printf '2006\t2005\t15.10.metaplot_agg\n'
  } > "$L/allJobs.txt"

  checkRunGrid --render --no-color --no-hint --log "$L" > orph.txt 2>&1
  orphan_n="$(grep -oE '[0-9]+ orphaned' orph.txt | grep -oE '^[0-9]+' | head -1)"; : "${orphan_n:=0}"
  pending_n="$(grep -oE '[0-9]+ pending'  orph.txt | grep -oE '^[0-9]+' | head -1)"; : "${pending_n:=0}"
  # Red-without-fix: the unmodified single-pass orphan logic taints only the
  # DIRECT child (2002), so it reports 1 orphaned / 3 pending. The fix cascades
  # through 2002 -> 2003 -> 2004, giving 3 orphaned / 1 pending.
  [ "$orphan_n" = 3 ] && _pass "deep cascade: 3 jobs orphaned (stats_agg, multiqc_agg, cleanup)" \
                      || _fail "deep cascade: 3 jobs orphaned (stats_agg, multiqc_agg, cleanup)" "got orphaned=$orphan_n"
  [ "$pending_n" = 1 ] && _pass "precision: exactly 1 job pending (metaplot_agg, whose deps are done)" \
                       || _fail "precision: exactly 1 job pending (metaplot_agg, whose deps are done)" "got pending=$pending_n"
  # the error itself and the done job are unaffected
  assert_contains orph.txt "1 error" "upstream error still counted once"
  # render still succeeds (addressing intact: every job remains reachable)
  if grep -q 'Found 6 jobs' orph.txt; then _pass "all 6 jobs present/addressable"; else _fail "all 6 jobs present/addressable"; fi
  echo
}

# ===========================================================================
_want linear_hint && {
  echo "== checkRun controller (pty): command hint matches the view (numbers in linear, b2 in grid) =="
  if command -v python3 >/dev/null 2>&1; then
    # (a) a run that renders the LINEAR view -> hint must instruct a job NUMBER,
    # never 'b2'. A ragged run now collapses to a grid, so to reach the linear
    # view we drop the collapsed-grid row budget to 1 (CHECKRUN_GRID_ROWCAP=1):
    # the run exceeds it and falls through to linear, exercising the linear hint.
    ss_new_workspace "$WORK/ui_linhint"
    : > .smartSlurm.log            # checkRun refuses to launch without the submission log
    L=smartSlurmLog; mkdir -p "$L"
    { printf 'job_id\tdepend_on\tjob_flag\n'; i=1000
      for n in 1 2 3; do printf '%s\tnull\t1.0.findNumber.%s\n' "$((i++))" "$n"; : > "$L/1.0.findNumber.$n.success"; done
      for n in 4 5 6; do printf '%s\tnull\t3.2.findNumber1.%s\n' "$((i++))" "$n"; printf 'started\n' > "$L/3.2.findNumber1.$n.out"; done
    } > "$L/allJobs.txt"
    export COLUMNS=100 LINES=44 CHECKRUN_GRID_ROWCAP=1
    printf '%s\n' "@WAIT:0.6" "qq" | drive_checkrun lh.txt
    unset COLUMNS LINES CHECKRUN_GRID_ROWCAP
    assert_contains lh.txt "showing linear view" "budget-exceeded run renders the linear view in checkRun"
    assert_contains lh.txt "type a job number"   "linear hint tells the user to type a number"
    if grep -q 'b2' lh.txt; then _fail "linear hint must NOT mention the grid address b2"; else _pass "linear hint does not mention grid address b2"; fi

    # (b) clean grid -> grid view -> hint still uses the b2 grid address
    ss_new_workspace "$WORK/ui_gridhint"
    cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
    ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1
    export COLUMNS=100 LINES=44
    printf '%s\n' "@WAIT:0.6" "qq" | drive_checkrun gh.txt
    unset COLUMNS LINES
    assert_contains gh.txt "b2" "grid hint uses the b2 grid address"
    if grep -q 'type a job number' gh.txt; then _fail "grid hint must NOT use the linear number wording"; else _pass "grid hint does not use the linear number wording"; fi
  else
    _fail "linear_hint: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want interactive && {
  echo "== checkRun controller (pty): full traversal — verbs, raw-log descent, list, redraw =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_interactive"
    cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
    MOCK_FAIL_JOB=mergeNumber MOCK_FAIL_MODE=oom \
      ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1

    # Traversal script:
    #   d e2   diagnose the failed experiment step   (+ "" to ack the pause)
    #   a1     view a good job's log
    #   r a1   descend into the raw-file browser
    #   1      OPEN a raw file (pager) and return to the browser
    #   q      back up to the grid home
    #   l      list view  ->  q back to home
    #   qq     quit
    printf '%s\n' "d e2" "" "a1" "r a1" "1" "q" "l" "q" "qq" | drive_checkrun t.txt

    assert_contains t.txt "Showing run: /"          "home LOCATION BAR shows the current run dir as a full path"
    assert_contains t.txt "┌"                          "home shows the framed grid"
    assert_contains t.txt "diagnose"                  "home shows the command area (usage)"
    assert_contains t.txt "state="                     "'d e2' produced a diagnosis card"
    assert_contains t.txt "Raw files for 1.0.findNumber.1" "'r a1' descended into the raw-file browser"
    # opening a file re-renders the browser afterward: >=2 browser headers means
    # we selected a file, viewed it (pager), and returned to the browser
    nlist="$(grep -c 'Raw files for' t.txt)"
    [ "${nlist:-0}" -ge 2 ] && _pass "opened a raw file and returned to the browser" \
                            || _fail "opened a raw file and returned to the browser" "browser rendered ${nlist:-0}x"
    assert_contains t.txt "Available logs"             "'l' opened the list view"
    # after descending into raw logs and back, we must be at the grid home again
    if [ "$(grep -c 'Showing run: /' t.txt)" -ge 2 ]; then _pass "returned to grid home after descending into raw logs"; else _fail "returned to grid home after descending into raw logs"; fi

    home="$(grep -o '##esc_home=[0-9]*'  t.txt.meta | head -1 | cut -d= -f2)"
    [ "${home:-0}" -ge 3 ] && _pass "redraw is in-place (${home} cursor-home paints, no flooding)" \
                           || _fail "redraw is in-place" "esc_home=${home:-0}"
  else
    _fail "interactive: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want traversal && {
  echo "== checkRun lateral movement: switch between run directories via 'o' =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_traversal"
    cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
    ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1
    # fabricate a SECOND, older run directory so there is somewhere to switch to
    cp -r smartSlurmLog smartSlurmLog.old
    touch -d '2 hours ago' smartSlurmLog.old smartSlurmLog.old/* 2>/dev/null

    # launch -> home should say 1 other run is available; open switcher; pick the
    # older run (#2 by recency); confirm the location bar now names it; quit.
    printf '%s\n' "@WAIT:0.5" "o" "2" "@WAIT:0.5" "qq" | drive_checkrun v.txt

    if grep -qE 'Showing run: .*/smartSlurmLog($|[^.])' v.txt; then _pass "launch shows the most-recent run as current"; else _fail "launch shows the most-recent run as current"; fi
    assert_contains v.txt "other run(s) available"            "home advertises that other runs exist"
    assert_contains v.txt "Runs and logs in"                  "'o' opened the run switcher"
    assert_contains v.txt "smartSlurmLog.old"                 "switcher lists the older run directory"
    if grep -q '/smartSlurmLog.old' v.txt; then _pass "after switching, location bar names the OTHER run dir"; else _fail "after switching, location bar names the OTHER run dir"; fi
  else
    _fail "traversal: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want waiting && {
  echo "== checkRun launch race: waiting screen auto-refreshes until run is ready =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_waiting"
    # Simulate 'checkRun run immediately after runAsPipeline': the submission log
    # exists, but the run's folder/allJobs.txt does not yet.
    : > .smartSlurm.log
    # a background task makes the run "ready" ~1s in, while checkRun waits
    ( sleep 1
      mkdir -p smartSlurmLog
      printf 'job_id\tdepend_on\tjob_flag\n101\tnull\t1.0.step.a\n' > smartSlurmLog/allJobs.txt
      : > smartSlurmLog/1.0.step.a.success
    ) &
    # short countdown; @WAIT lets the auto-refresh fire (no keypress), then quit
    printf '%s\n' "@WAIT:5" "qq" | CHECKRUN_WAIT_SECS=2 drive_checkrun w.txt

    assert_contains w.txt "Waiting for the run"     "shows the waiting screen when nothing is ready"
    assert_contains w.txt "refresh in"              "waiting screen shows the countdown"
    assert_contains w.txt "Showing run:"             "auto-entered the grid once the run appeared (no keypress)"
  else
    _fail "waiting: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want readycheck && {
  echo "== checkRun launch gate: a COMPLETED run must open the grid, never wait =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_ready"
    cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
    ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1
    # regression for the cluster bug: readiness must NOT depend on the allJobs.txt
    # header text (a non-standard first column stranded a real completed run on
    # the waiting screen).
    sed -i '1s/^job_id/RUNID/' smartSlurmLog/allJobs.txt
    printf '%s\n' "@WAIT:0.6" "qq" | drive_checkrun ready.txt
    assert_contains    ready.txt "Showing run:"      "completed run opens the grid at launch"
    if grep -q "Waiting for the run" ready.txt; then _fail "completed run does NOT show the waiting screen"; else _pass "completed run does NOT show the waiting screen"; fi
  else
    _fail "readycheck: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want dryrun && {
  echo "== checkRun launch gate: a DRY-RUN folder browses scripts, never waits =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_dryrun"
    : > .smartSlurm.log
    mkdir -p smartSlurmLog
    printf '#!/bin/bash\necho dry\n' > smartSlurmLog/slurmPipeLine.deadbeef.dryrun.sh
    printf '%s\n' "@WAIT:0.6" "q" | drive_checkrun dry.txt
    assert_contains dry.txt "Dry-run log folder"                "dry-run folder shows the dry-run panel"
    assert_contains dry.txt "slurmPipeLine.deadbeef.dryrun.sh"  "dry-run panel lists the generated script"
    if grep -q "Waiting for the run" dry.txt; then _fail "dry-run folder does NOT show the waiting screen"; else _pass "dry-run folder does NOT show the waiting screen"; fi
  else
    _fail "dryrun: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want waitcap && {
  echo "== checkRun launch gate: bounded wait then give-up guidance (no run appears) =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_waitcap"
    : > .smartSlurm.log
    export CHECKRUN_WAIT_SECS=2 CHECKRUN_WAIT_MAX=3
    printf '%s\n' "@WAIT:6" | drive_checkrun cap.txt
    unset CHECKRUN_WAIT_SECS CHECKRUN_WAIT_MAX
    assert_contains cap.txt "Waiting for the run"        "shows the waiting screen while checking"
    assert_contains cap.txt "None of the expected files" "gives up with guidance after the wait cap"
  else
    _fail "waitcap: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want height && {
  echo "== checkRun height-adaptive: a tall frame collapses usage to one line =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_height"
    cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
    ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1

    export COLUMNS=90 LINES=12
    printf '%s\n' "@WAIT:0.6" "qq" | drive_checkrun tall.txt
    unset LINES COLUMNS
    if grep -q 'b2 view  d b2 diagnose' tall.txt; then _pass "tall frame uses the compact one-line usage"; else _fail "tall frame uses the compact one-line usage"; fi
    if grep -q 'view log        (just type' tall.txt; then _fail "tall frame omits the verbose usage block"; else _pass "tall frame omits the verbose usage block"; fi

    export COLUMNS=90 LINES=44
    printf '%s\n' "@WAIT:0.6" "qq" | drive_checkrun norm.txt
    unset LINES COLUMNS
    assert_contains norm.txt "view log        (just type" "normal height shows the full usage block"
    assert_contains norm.txt "┌─ legend"                  "grid shows the boxed legend"
  else
    _fail "height: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want addressverb && {
  echo "== checkRun input grammar: a verb never collides with an address (the '3a' bug) =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_addrverb"
    cp "$TEST_DIR"/fixtures/clean_2step/* .; chmod +x ./*.sh
    ss_run_pipeline "./pipeline.sh 777" "sbatch -p short -c 1 --mem 4G -t 50:0" >/dev/null 2>&1
    export COLUMNS=90 LINES=44
    printf '%s\n' "@WAIT:0.5" "1a" "@WAIT:0.5" "qq" | drive_checkrun av.txt
    unset COLUMNS LINES
    if grep -q "Asking AI" av.txt; then _fail "'1a' must NOT trigger AI (no glued verb suffix)"; else _pass "'1a' does not silently trigger AI"; fi
    if grep -q "Did not understand '1a'" av.txt; then _fail "'1a' is accepted as an address (reversed order)"; else _pass "'1a' is accepted as an address (reversed order)"; fi
  else
    _fail "addressverb: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want experiment && {
  echo "== checkRunGrid: e-disambiguation (experiment 'E' vs row 'e') + capital-E display =="
  ss_new_workspace "$WORK/ui_exp"
  # hand-built 5-sample run: step 1 per-sample (rows a..e), step 2 experiment-level
  L=smartSlurmLog; mkdir -p "$L"
  { printf 'job_id\tdepend_on\tjob_flag\n'; i=1000
    for s in s1 s2 s3 s4 s5; do i=$((i+1)); printf '%s\tnull\t1.0.align.%s\n' "$i" "$s"; : > "$L/1.0.align.$s.success"; done
    printf '1099\tnull\t2.1.summary\n'; } > "$L/allJobs.txt"; : > "$L/2.1.summary.success"

  checkRunGrid --render --no-color --no-hint --log "$L" > exp.txt 2>&1
  assert_contains exp.txt "E2" "experiment step displays with a capital E"

  chkx() { local got; got="$(checkRunGrid --resolve "$1" --log "$L" 2>/dev/null)"
           [ "$got" = "$2" ] && _pass "resolve $1 -> $2" || _fail "resolve $1 -> $2" "got '$got'"; }
  chkx e1 1.0.align.s5     # row e (5th sample), step 1 per-sample -> reachable now
  chkx 1e 1.0.align.s5     # reversed
  chkx e2 2.1.summary      # experiment step 2 (lowercase accepted)
  chkx E2 2.1.summary      # capital accepted
  chkx 2e 2.1.summary      # reversed
  echo
}

# ===========================================================================
_want gapsteps && {
  echo "== checkRunGrid: grid uses ACTUAL #@ step numbers (gaps preserved, not renumbered) =="
  ss_new_workspace "$WORK/ui_gap"
  # a pipeline whose step numbers skip 2 and 3 (rAP allows increasing-with-gaps)
  L=smartSlurmLog; mkdir -p "$L"
  { printf 'job_id\tdepend_on\tjob_flag\n'; i=1000
    for s in alpha bravo; do
      i=$((i+1)); printf '%s\tnull\t1.0.align.%s\n'  "$i" "$s"; : > "$L/1.0.align.$s.success"
      i=$((i+1)); printf '%s\t0\t4.1.call.%s\n'      "$i" "$s"; : > "$L/4.1.call.$s.success"
      i=$((i+1)); printf '%s\t0\t5.4.report.%s\n'    "$i" "$s"; : > "$L/5.4.report.$s.success"
    done; } > "$L/allJobs.txt"

  checkRunGrid --render --no-color --no-hint --log "$L" > gap.txt 2>&1
  # the step-number header row must read "1 4 5", never "1 2 3"
  if grep -qE '^[[:space:]]+1[[:space:]]+4[[:space:]]+5[[:space:]]*$' gap.txt; then _pass "column header shows real step numbers 1 4 5"; else _fail "column header shows real step numbers 1 4 5"; fi
  if grep -qE '^[[:space:]]+1[[:space:]]+2[[:space:]]+3[[:space:]]*$' gap.txt; then _fail "columns must NOT be renumbered to 1 2 3"; else _pass "columns are not renumbered to 1 2 3"; fi

  chkg() { local got; got="$(checkRunGrid --resolve "$1" --log "$L" 2>/dev/null)"
           [ "$got" = "$2" ] && _pass "resolve $1 -> $2" || _fail "resolve $1 -> $2" "got '$got'"; }
  chkg a4 4.1.call.alpha       # addressed by the ACTUAL step number
  chkg b5 5.4.report.bravo
  checkRunGrid --resolve a2 --log "$L" >/dev/null 2>&1; assert_rc $? 1 "a2 (skipped step) resolves to nothing"
  echo
}

# ===========================================================================
_want listview && {
  echo "== checkRun list view: consecutive numbering + untruncated summaries =="
  if command -v python3 >/dev/null 2>&1; then
    ss_new_workspace "$WORK/ui_list"
    : > .smartSlurm.log
    L=smartSlurmLog; mkdir -p "$L"
    { printf 'job_id\tdepend_on\tjob_flag\n1\tnull\t1.0.align.s1\n2\tnull\t1.0.align.s2\n3\tnull\t2.1.count.s1\n'; } > "$L/allJobs.txt"
    : > "$L/1.0.align.s1.success"                 # job 3 has no flags -> UNCONFIRMED (summary contains '/')
    export COLUMNS=120 LINES=44
    printf '%s\n' "@WAIT:0.6" "l" "@WAIT:0.4" "q" "qq" | drive_checkrun lv.txt
    unset COLUMNS LINES
    assert_contains lv.txt "check the cluster / requeue" "list view shows full summaries (no '/' truncation)"
    if grep -qE '^1 ' lv.txt && grep -qE '^2 ' lv.txt && grep -qE '^3 ' lv.txt; then _pass "list view numbers rows consecutively (1,2,3)"; else _fail "list view numbers rows consecutively"; fi
  else
    _fail "listview: python3 required for the pty test (not found)"
  fi
  echo
}

# ===========================================================================
_want multidep && {
  echo "== checkRunGrid: multi-dependency flags parse to the right sample (grid, not linear) =="
  ss_new_workspace "$WORK/ui_multidep"
  L=smartSlurmLog; mkdir -p "$L"
  # flags with a VARIABLE number of numeric dependency fields between step & name
  { printf 'job_id\tdepend_on\tjob_flag\n'; i=1000
    for s in sampA sampB; do
      i=$((i+1)); printf '%s\t0\t2.0.trim.%s.fastq.gz\n'       "$i" "$s"   # 1 dep
      i=$((i+1)); printf '%s\t0\t3.1.2.map.%s.fastq.gz\n'      "$i" "$s"   # 2 deps
      i=$((i+1)); printf '%s\t0\t7.4.5.6.dedup.%s.fastq.gz\n'  "$i" "$s"   # 3 deps
    done
    printf '1099\t0\t11.10.multistats\n'; } > "$L/allJobs.txt"
  checkRunGrid --render --no-color --no-hint --log "$L" > md.txt 2>&1
  if grep -q "┌" md.txt && ! grep -q "does not flatten" md.txt; then _pass "multi-dep flags still flatten to a grid (not linear)"; else _fail "multi-dep flags still flatten to a grid (not linear)"; fi
  chkm() { local got; got="$(checkRunGrid --resolve "$1" --log "$L" 2>/dev/null)"
           [ "$got" = "$2" ] && _pass "resolve $1 -> $2" || _fail "resolve $1 -> $2" "got '$got'"; }
  chkm a3 3.1.2.map.sampA.fastq.gz       # step 3 (2 deps) -> sampA
  chkm b7 7.4.5.6.dedup.sampB.fastq.gz   # step 7 (3 deps) -> sampB
  chkm E11 11.10.multistats              # experiment step (no sample)
  echo
}

# ===========================================================================
_want sampletrim && {
  echo "== checkRunGrid: sample labels are trimmed to DISTINCT strings (prefix/suffix+window) =="
  ss_new_workspace "$WORK/ui_trim"
  L=smartSlurmLog; mkdir -p "$L"
  # three names sharing a long prefix AND suffix, diverging deep in the middle
  { printf 'job_id\tdepend_on\tjob_flag\n'; i=1000
    for s in PFX_LIB066167_SRN00305666_SFX PFX_LIB066167_SRN00305667_SFX PFX_LIB069225_SRN00322925_SFX; do
      i=$((i+1)); printf '%s\t0\t2.0.trim.%s\n' "$i" "$s"
    done; } > "$L/allJobs.txt"
  export CHECKRUN_SAMPLE_W=8
  local nrows ndist
  nrows=$(checkRunGrid --samples --log "$L" | grep -c .)
  ndist=$(checkRunGrid --samples --log "$L" | cut -f2 | sort -u | grep -c .)
  unset CHECKRUN_SAMPLE_W
  [ "$nrows" -eq 3 ] && _pass "--samples emits one row per sample (a,b,c)" || _fail "--samples row count" "got $nrows"
  [ "$ndist" -eq 3 ] && _pass "hierarchically-similar names get DISTINCT trimmed labels at W=8" || _fail "distinct labels" "got $ndist distinct at W=8"
  # the full name column carries the untrimmed sample back
  if checkRunGrid --samples --log "$L" | grep -q 'PFX_LIB069225_SRN00322925_SFX'; then _pass "--samples carries the full sample name"; else _fail "--samples carries the full sample name"; fi
  echo
}

echo "==========================================================="
echo "checks: $CHECKS   failures: $FAILS"
[ "$FAILS" -eq 0 ] && { echo "RESULT: PASS"; exit 0; } || { echo "RESULT: FAIL"; exit 1; }