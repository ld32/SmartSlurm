[&larr; SmartSlurm README](../README.md) &middot; [Docs index](README.md)

# Testing off-cluster (development_sandbox)

You can develop and test SmartSlurm **without a Slurm scheduler** using the
**development_sandbox** harness — a Slurm-free sandbox that stands in a mock scheduler so
`runAsPipeline`, `ssbatch`, `cleanUp.sh`, `checkRun`, `checkRunGrid`,
`diagnose.sh`, and resource estimation can be exercised on an ordinary machine.
SmartSlurm itself is **not modified**; the mocks actually execute each job's
payload, so the real cleanup trap and `.success`/`.failed` flags are produced
exactly as on a cluster.

development_sandbox is vendored into this repository at [`development_sandbox/`](../development_sandbox/), so
from a SmartSlurm checkout:

```bash
cd SmartSlurm
./development_sandbox/bootstrap.sh                 # prove the baseline first (clean_2step)
./development_sandbox/test/run_tests.sh --list     # see every test block and what it checks
./development_sandbox/test/run_tests.sh <block>    # run one block (the full suite is slow by design)
```

The harness resolves the enclosing SmartSlurm checkout automatically, so no path
setup is needed when it runs from `development_sandbox/`.

development_sandbox lives **in-tree** and is developed here, versioned with the engine.
(It was formerly the standalone repo `ntc-agnt/slurmless_smartSlurm_testing`, now
**archived** — do not develop or read from there.)
See [`development_sandbox/README.md`](../development_sandbox/README.md) for the full workflow: adding
a test fixture, injecting OOM/timeout/failure, and converting a pipeline to
`runAsPipeline` and validating it off-cluster.

---

[&larr; SmartSlurm README](../README.md) &middot; [Docs index](README.md)
