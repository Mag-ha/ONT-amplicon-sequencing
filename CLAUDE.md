# Working conventions for this pipeline

## Releases: bump the version in the same commit, then remind the user

The version in `nextflow.config`'s `manifest.version` is stamped into every
run's `pipeline_info/run_manifest.txt`. If it does not match the code, a result
folder claims a version it did not run — which is worse than no version at all.
This has drifted twice already.

So, whenever a change is made to `main.nf`, `nextflow.config` or anything under
`modules/`:

1. **Bump `manifest.version` in the same commit as the change.** Patch digit
   for fixes, minor for new behaviour or new outputs.
2. **End the reply with both actions the user has to take**, because neither
   can be done from a Claude Code session (the git proxy refuses tag pushes):

   ```
   git pull origin <branch>
   git tag -a vX.Y.Z -m "Release X.Y.Z"
   git push origin vX.Y.Z
   ```

Never let a reply that changed the pipeline end without that reminder.

## Verify before pushing

`nextflow lint .` must report no errors. The strict syntax is narrower than
Groovy — no C-style `for`, no `def` or `if` at config top level, no top-level
`workflow.onComplete`. Prefer running a real check over reasoning about tool
behaviour: Nextflow, cutadapt, seqkit, minimap2 and MultiQC can all be obtained
in the sandbox, and doing so has caught real bugs that review did not.

## Things that have bitten this project

- **Never edit `assets/sample_config.example.toml`.** It is tracked, so editing
  it in place makes every later `git pull` refuse to merge — and because a pull
  is all-or-nothing, that silently leaves the checkout on old code. Per-run
  configs belong in `configs/` (gitignored).
- **`params` are immutable once the workflow runs.** Assigning `params.x` inside
  `workflow {}` is accepted silently and changes nothing. `--sample_config`
  overrides therefore live in `nextflow.config`.
- **Never commit run output.** `results/`, `out/`, `pipeline_info/`, `work/` and
  `.conda-envs/` are ignored; check `git status --short` before committing.
