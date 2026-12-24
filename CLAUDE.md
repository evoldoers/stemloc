# Conventions for this repository

## Documentation states what is true now

Write every document, comment and commit message as a description of the
code and the mathematics as they stand. Do not narrate past errors.

This means no sentences of the form "an earlier version did X, which was
wrong", "this used to be computed as Y", "the bug here was Z", or "source S
states this three different ways, and here is the reconciliation". A reader
needs to know what is true, not the route by which it was arrived at. The
history is in `git log`; that is what it is for, and a document that
duplicates it ages badly and doubles the surface that can go stale.

Two things this rule does **not** forbid.

- **Present-tense compatibility facts.** "`-rf` samples folds at random
  rather than taking the best ones; it needs no Outside pass" is about an
  option that exists today and what it is for. Keep it.
- **Reporting a defect that is still live.** A `FIXME` or a bug report
  exists to say what is currently wrong so that it can be fixed. Once it is
  fixed, the fix is described in the documentation as the way the code
  works, and the defect is not carried forward as a story.

When a correction is made to something derived from an outside source,
state the correct result and attribute the source. Do not set the source's
version against the corrected one in the text.

## Building and testing

- `make` builds `bin/stemloc`; `make test` runs the regression tests
  (`tests/README.md`). Run them with gcc and with clang
  (`make test VARIANT=clang CXX=clang++`), and under `SANITIZE=1`, before
  committing a change to `src/`.
- The sources compile without warnings under `-Wall -Wextra` with both
  compilers. Keep it that way.
- The tests compare output exactly. When a change to the output is
  intended, regenerate the expected files with `tests/run-tests.sh --update`
  and review `git diff tests/expected`.
- After adding, removing or retagging logging statements, run
  `make generate` to rebuild `src/util/logtags.h`, and commit the result.
