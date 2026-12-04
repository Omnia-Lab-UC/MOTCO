# refresh-tutorial-pipeline-spec

## Why

The `tutorial-pipeline` spec's README requirement predates two things. It says the quick start
must note that `motco simulate` requires R + InterSIM, which has not been true since the numpy
generator replaced the R bridge. And it describes the four-command toy pipeline (`motco plsr`,
`motco snf`, `motco de`, `motco simulate`) as "the complete MOTCO pipeline", while
`docs/api/analysis.md` tells users not to assemble `motco plsr` + `motco de` by hand: `motco
analyze` is the supported pipeline, and the building blocks differ from it (PC1 by default, no
rank floor, no recorded rank or null summary).

The README was rewritten on 2026-12-04 to lead with `motco analyze` and to keep the toy quick
start as building blocks. The spec should say what the README now does.

## What Changes

- The "README quick-start section" requirement of `tutorial-pipeline` is modified:
  - the README presents `motco analyze` as the supported pipeline before any other command;
  - the "Quick start" section stays, with the four building-block commands on the toy data,
    labelled as building blocks and not as the `motco analyze` measurement;
  - the README states that R and InterSIM are not needed at runtime, and keeps the InterSIM
    install instruction for regenerating the cached reference or the fidelity fixtures.
- No code changes. The README change is already made.

## Non-goals

- The notebook requirement of the same spec, which still describes the toy data as generated
  through R + InterSIM. The toy fixture and the notebook are roadmap open item 11: whether to
  regenerate the fixture with the numpy generator or keep it pinned is undecided, and this change
  does not decide it.
- A toy dataset that `motco analyze` can read. The toy blocks have no sample id column, so the
  README's `motco analyze` example uses placeholder file names.

## Impact

- Spec: `openspec/specs/tutorial-pipeline/spec.md`.
- Docs: `README.md` (already changed).
