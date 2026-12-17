#!/bin/bash
# ssRerunDecide.sh -- decide the pipeline re-run SCOPE once, UP FRONT, before the
# Stage-2 progress table is drawn.
#
# This logic used to live inside the per-step `ssbatch` call (its pipeline-reissue
# branch), where it fired lazily on the FIRST already-completed step. That had three
# bad effects: it prompted even during a `--mode dryrun`; it interrupted the first
# progress row mid-render (orphaning that sample's glyph onto its own line without a
# label); and it wrote scope markers during a dry run. runAsPipeline now calls this
# once in the generated driver's preamble, before any row is printed. `ssbatch` is
# UNCHANGED -- it still just reads the skip*/reRun* marker files this writes, so by
# the time the step loop runs the scope is already decided and ssbatch never prompts.
#
#   Env in : smartSlurmLogDir  -- dir holding the *.success flags + allJobs.txt
#            smartSlurmRerun    -- optional non-interactive override: all|failed|fromStep:N
#   Arg 1  : "dryrun" on a dry run -> never prompt; default to 'failed'
#   Exit   : 0 proceed (markers written, or nothing to decide); 2 cancel (abort the run)
#
# Markers written (exactly the names ssbatch reads at its lines ~442/445):
#   reRunAllSuccessJobs.txt           all successful steps re-run
#   skipAllSuccessJobs.txt            all successful steps kept
#   reRunAllSuccessJobs<N>.txt        step N (and up) re-run      } from-step
#   skipAllSuccessJobs<N>.txt         step N kept                 }

logDir="${smartSlurmLogDir:-smartSlurmLog}"

# Nothing completed in a prior run -> no re-run decision to make.
ls "$logDir"/*.success >/dev/null 2>&1 || exit 0

# Completed step numbers (the steps you can re-run from).
reachable=$(ls "$logDir"/*.success 2>/dev/null | sed 's#.*/##' | cut -d. -f1 | sort -un | tr '\n' ' ')
reachable=$(echo $reachable)   # trim

if [ -n "${smartSlurmRerun:-}" ]; then
    x="$smartSlurmRerun"                       # scripts / CI / tests
elif [ "${1:-}" = dryrun ]; then
    x=failed                                   # a dry run previews the default, never prompts
else
    interactive=1
    {
        echo
        echo "!!! Some jobs already completed. What would you like to re-run?"
        echo "    (type a letter or the full word, then press Enter)"
        echo
        printf '  %-12s %-38s %s\n' "Everything"  "re-run ALL jobs (failed + successful)" "(a, all)"
        printf '  %-12s %-38s %s\n' "Failed-only" "re-run ONLY failed/incomplete jobs"    "(f, failed, Enter)"
        printf '  %-12s %-38s %s\n' "Step"        "re-run from a step you choose onward"  "(s, step)"
        printf '  %-12s %-38s %s\n' "Abort"       "abort, submit nothing"                 "(c, cancel)"
        echo
        printf 'Choice [Enter = Failed-only]: '
    } >&2
    read x </dev/tty || x=""
    [ -z "$x" ] && emptyChoice=1
fi
x=${x:-failed}

# say -- print a plain-language confirmation of what will happen (interactive runs only).
say(){ [ -n "${interactive:-}" ] && echo "$*" >&2; }

case "$x" in
    all|yall|a|A|Everything|everything)
        say "=> Re-running EVERYTHING: all failed AND successful jobs (completed work will be redone)."
        touch "$logDir/reRunAllSuccessJobs.txt" ;;
    failed|nall|f|F|Failed-only|failed-only)
        if [ -n "${emptyChoice:-}" ]; then
            say "=> No choice entered -- using the default: re-running ONLY failed/incomplete jobs, keeping the successful ones."
        else
            say "=> Re-running ONLY failed/incomplete jobs; the successful ones are kept."
        fi
        touch "$logDir/skipAllSuccessJobs.txt" ;;
    cancel|q|quit|c|C|Abort|abort)
        echo "=> Cancelled -- nothing was submitted." >&2
        exit 2 ;;
    step|ystep|from|fromStep|fromStep:*|from:*|s|S|Step)
        fromStep=""
        case "$x" in fromStep:*|from:*) fromStep=${x#*:};; esac
        if [ -z "$fromStep" ]; then
            echo "Completed steps you can re-run from:" >&2
            for s in $reachable; do
                nm=$(awk -v s=$s 'NR>1 && $3 ~ ("^"s"\\.") {split($3,f,"."); print f[3]; exit}' "$logDir/allJobs.txt" 2>/dev/null)
                printf '    %-4s %s\n' "$s" "$nm" >&2
            done
            printf 'Re-run from which step? ' >&2
            read fromStep </dev/tty || fromStep=""
        fi
        if [[ " $reachable " != *" $fromStep "* ]]; then
            if [ -z "$fromStep" ]; then
                echo "=> No step entered; keeping all successful jobs (re-running failures only)." >&2
            else
                echo "=> Step '$fromStep' is not in the completed set ($reachable); keeping all successful jobs (re-running failures only)." >&2
            fi
            # invalid target -> keep all successful (safe default); do not abort the run
            touch "$logDir/skipAllSuccessJobs.txt"
            exit 0
        fi
        say "=> Re-running from step $fromStep onward; earlier completed steps are kept."
        # keep steps below the chosen one, re-run it and everything above (downstream
        # then propagates through the live dependencies).
        for s in $reachable; do
            if [ "$s" -ge "$fromStep" ]; then touch "$logDir/reRunAllSuccessJobs$s.txt"
            else touch "$logDir/skipAllSuccessJobs$s.txt"; fi
        done ;;
    *)
        echo "=> Unrecognized choice '$x' -- keeping successful jobs (re-running failures only)." >&2
        touch "$logDir/skipAllSuccessJobs.txt" ;;
esac
exit 0
