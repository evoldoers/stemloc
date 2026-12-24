# Tests

`make test` builds stemloc and runs every case in [`cases`](cases) against
it. `tests/run-tests.sh STEMLOC [CASE...]` runs them, or just the named
ones, against a binary of your choice; `make test DEBUG=1` and
`make test SANITIZE=1` test the debug and sanitizer builds.

## How a case works

Each line of `cases` gives a case's name and the arguments it passes to
stemloc. The arguments are read by the shell, with three variables set:
`$EXAMPLES` names [`examples/`](../examples), `$DATA` names
[`tests/data/`](data), and `$stemloc` names the program under test, for a
case that runs it more than once. The case runs in an empty directory of
its own, and passes if

- its standard output is the same as `expected/CASE/stdout`,
- its exit status is the same as `expected/CASE/status`,
- every file it writes in its directory is the same as the file of that
  name in `expected/CASE/`, and it writes no others, and
- if there is a file `expected/CASE/stderr.grep`, each of its lines appears
  in the case's standard error.

The comparison is exact. A score is a whole number of thousandths of a bit
(`src/util/score.h`), so the dynamic programming is mostly integer
arithmetic and table lookups, and gcc and clang builds on x86-64 Linux pass
the same expected files.

## What is covered

- pairwise alignment of two tRNAs under each of the envelope options (`-nf`,
  `-na`, `-rf`, `-ra`, `-band`, `-len`, `-mb`), local and global, with more
  than one hit (`-mh`, `-ms`) and with fewer hits to be had than `-mh`
  asks for, with a parameter set given (`-ps`), and with envelopes too
  tight to hold any alignment;
- alignments and structures given in Stockholm input, which constrain the
  alignment envelope, the fold envelopes or both (`-xbp` relaxes a given
  structure);
- progressive multiple alignment, liberal and conservative (`-p`,
  `--noshow-intermediates`, `-utr`, `-con`), and sequence annealing
  (`-ama`, `-cr`, `-gf`, `-ewt`, `-gui`); `--noshow-intermediates` with two
  sequences, whose pairwise alignment is the final one;
- the posterior probability matrices (`-paf`, `-pff`), including for
  sequence names that contain `/`;
- the version string (`-v`);
- saving and loading the grammar set (`-sg`, `-lg`), and training each of
  its three grammars (`-tf`, `-ta`, `-tc`); a parameter set (`-ps`) that
  the grammar set does not have;
- the grammar set written by hand in `examples/simple.eg`, used for
  pairwise alignment, local and global, with posterior matrices and
  fold envelopes limited by its single-sequence grammar, for multiple
  alignment, and saved and trained;
- the grammar file format: `data/syntax.eg`, which uses each part of it,
  read and written, and what `-sg` writes read and written again
  unchanged; and a parameter group written without its outer parentheses,
  which is refused.

`data/default.eg` is the default grammar set as `stemloc -to -sg` writes
it; the `save-gramset` case checks that it is still what stemloc writes.
`data/train.stk` is a small training set: the annotated alignments
`examples/dynalign.trna.aligned.folded`, `examples/k10-3utr.aligned` and
`examples/B12.mul`. `data/train-canonical.stk` holds the first two of
these with every base pair removed that is not AU, CG, GC, UA, GU or UG,
which `examples/simple.eg` does not allow.

## Changing the expected output

When a change to stemloc's output is intended, run

    tests/run-tests.sh --update bin/stemloc [CASE...]

and review the differences with `git diff tests/expected` before
committing them. `--update` keeps any `stderr.grep` files.
