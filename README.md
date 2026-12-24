# stemloc

stemloc aligns RNA sequences and predicts their shared secondary structure
at the same time. It scores alignments with pair stochastic context-free
grammars (pair SCFGs), and makes the dynamic programming tractable by
constraining it to *envelopes* of candidate structures and candidate
alignments. It builds pairwise alignments, local or global, and multiple
alignments, either progressively or by sequence annealing.

```
$ bin/stemloc -q examples/dynalign.trna -l
# STOCKHOLM 1.0
#=GR RD0260/26-67 SS ..<<<<<.......>>>>>.....(<<<<.......>>>>).
RD0260/26-67         UACUCCCCUGUCACGGGAGAGAAUGUGGGUUCAAAUCCCAUC
#=GC PS_cons         UAC..CCCUGUCACGG..G.GA..G.GGGUUC.AAUCCC..C
RD0500/26-66         UACGACCCUGUCACGGUCGUGA-CGCGGGUUCgAAUCCCGCC
#=GR RD0500/26-66 SS ..<<<<<.......>>>>>...-.<<<<<.......>>>>>.
#=GC SS_cons         ..<<<<<.......>>>>>.....<<<<<.......>>>>>.
#=GF SC              31.872
//
```

The [tutorial](doc/tutorial.md) works through stemloc's features by
example, and [`doc/grammar-format.md`](doc/grammar-format.md) describes the
file format for its grammars.

stemloc also runs in the browser, compiled to WebAssembly, at
<https://evoldoers.github.io/stemloc/>. The page draws the predicted
structures and the posterior probability matrices as dot plots; see
[`web/README.md`](web/README.md).

## Building

stemloc needs GNU make and a C++17 compiler. It has no other dependencies.

```
make            # builds bin/stemloc
make test       # builds it and runs the regression tests
```

`make DEBUG=1` builds an unoptimised binary with the standard library's
run-time checks (`build/debug/stemloc`), and `make SANITIZE=1` one with
AddressSanitizer and UndefinedBehaviorSanitizer (`build/sanitize/stemloc`).
`make test DEBUG=1` and `make test SANITIZE=1` test those builds. To build
with another compiler, name it and a build directory of its own, for
example `make CXX=clang++ VARIANT=clang`.

The sources compile without warnings under `-Wall -Wextra` with gcc and
clang, and the tests pass with both on x86-64 Linux.

With [Emscripten](https://emscripten.org/), `make WASM=1` builds stemloc
as a WebAssembly module for browsers (`build/wasm/stemloc.js` and
`stemloc.wasm`), `make site` assembles the web front end in `build/site`,
and `make test WASM=node` builds a command-line WebAssembly stemloc that
runs under node and tests it.

## Using stemloc

```
stemloc [options] <sequence file(s)>
```

The input is RNA or DNA sequence, in FASTA or Stockholm format. stemloc
compares every pair of sequences, writes each pairwise alignment it finds
to standard output, and then, by default, combines the pairwise alignments
into a multiple alignment. Its output is in Stockholm format: each
alignment gives the sequences with their co-ordinates, the secondary
structure of each (`#=GR ... SS`), the consensus sequence and structure
(`#=GC PS_cons`, `#=GC SS_cons`) and the score in bits (`#=GF SC`).

A Stockholm input constrains what stemloc considers. An alignment in the
input is kept as it is, and a structure given for a sequence (`#=GR NAME
SS`) is the only structure considered for it; `-xbp` allows basepairs to
be added to it.

Progress messages go to standard error; `-q` silences them.

The main options are below. `stemloc -h` lists them all, with their
defaults.

| Option | Effect |
|---|---|
| `-g`, `-l` | global (the default) or local alignment |
| `-p` | stop after the pairwise alignments |
| `-con` | conservative progressive multiple alignment (the default is liberal) |
| `-ama` | multiple alignment by sequence annealing |
| `-nf N` | build each fold envelope from the N best structures (-1: all structures) |
| `-na N` | build each alignment envelope from the N best alignments (-1: all alignments) |
| `-rf`, `-ra` | sample the N structures or alignments at random instead |
| `-len L` | consider only basepairs at most L residues apart |
| `-band B` | consider only alignments within B residues of the diagonal |
| `-mb M` | cut the alignment envelope down so the pair SCFG fits in M megabytes |
| `-mh N`, `-ms S` | report up to N hits per pair of sequences, scoring at least S bits |
| `-paf P`, `-pff P` | write posterior probability matrices to files named `P-...` |
| `-lg F`, `-sg F` | load or save the grammars and their parameters |
| `-tf F`, `-ta F`, `-tc F` | train the folding, alignment or comparison grammar on a Stockholm file |
| `-to` | train only; do not align |
| `-log TAG` | turn on diagnostic logging (`-loghelp` describes the syntax) |
| `-utr`, `-gene`, `-fast`, `-slow`, `-tedious` | shorthands for common combinations |

## How it works

Sankoff's algorithm folds and aligns sequences simultaneously, considering
every structure of each sequence together with every alignment. A pair
SCFG is a scoring scheme for it. For two sequences of length L it takes
time O(L^6) and memory O(L^4).

stemloc restricts the search in two ways, using two simpler grammars:

1. **Fold envelopes.** A single-sequence SCFG folds each sequence on its
   own, in time O(L^3), and the subsequences used by its best structures
   (`-nf`) form the sequence's fold envelope. By default (`-nf -1`) the
   fold envelope holds every subsequence, up to the length that `-len`
   allows.
2. **Alignment envelopes.** A pair hidden Markov model aligns the two
   sequences without regard to structure, in time O(L^2), and the cells
   used by its best alignments (`-na`, 100 by default) form the alignment
   envelope. The pair HMM has four parameterisations, for increasing
   levels of sequence identity; stemloc uses the one that scores the pair
   best, together with the matching pair SCFG (`-ps` chooses one).

The pair SCFG then aligns and folds the two sequences together, using only
structures within both fold envelopes and alignments within the alignment
envelope. Larger envelopes are more thorough and slower; with `-nf -1 -na
-1` stemloc runs the full Sankoff algorithm.

Multiple alignments are built from the pairwise ones. Progressive alignment
starts from the best-scoring pair and adds the other sequences one at a
time, each by its best match to a sequence already aligned, keeping the
structures found so far. The liberal strategy lets an aligned sequence's
structure extend beyond the region aligned so far; the conservative one
aligns new sequences to that region only. Sequence annealing (`-ama`)
takes the posterior probabilities of residue pairings from the pair SCFG
and, using AMAP, merges columns in order of how much each merge is
expected to improve the alignment metric accuracy.

The envelope method and stemloc's grammars are described in Holmes (2005);
the sequence-annealing mode in Bradley, Pachter and Holmes (2008).

## Grammars and training

The single-sequence SCFG (`Super_stem`), the four pair HMMs
(`Quick_align_1` to `_4`) and the four pair SCFGs (`Super_pair_1` to `_4`)
form a grammar set. `stemloc -to -sg FILE` writes the default set to FILE,
as an S-expression listing each grammar's states, transitions and
parameters, the parameters as negative log2 probabilities (bits);
`-lg FILE` loads a set. A loaded set can hold grammars of any design:
[`doc/grammar-format.md`](doc/grammar-format.md) describes the format, with
[`examples/simple.eg`](examples/simple.eg), a small grammar set written by
hand, as its example.

`-tf`, `-ta` and `-tc` train, by expectation maximisation, the folding,
alignment and comparison grammars on a Stockholm file of alignments
annotated with the structure of every sequence; `#=GF WT` lines weight the
alignments. Training runs before alignment, so `-tf FILE -to -sg OUT`
trains and saves a grammar set without aligning anything. The tutorial
describes the training options.

## Logging

`-log` turns on diagnostic messages by level (`-log 6` shows the progress
messages, lower levels show more) or by tag. `-logtags` lists the tags.
Some useful ones:

- `DOTPLOT` draws each fold and alignment envelope as a dotplot, in ANSI
  color;
- `POSTENV` shows the structures and alignments that make up each envelope;
- `CFGDP` reports the progress of the pair-SCFG dynamic programming;
- `ALLOC` reports large allocations before they are made;
- `CYK_EXPANDED_TRACE` breaks the score of each alignment down by state
  and transition.

`-logfile FILE` writes the messages to a file instead of standard error.

## Tests

`make test` runs the cases in [`tests/cases`](tests/cases) and compares
each one's output, exactly, with the files in `tests/expected/`.
[`tests/README.md`](tests/README.md) describes them, and how to update the
expected output when a change to it is intended.

## Layout

| Directory | Contents |
|---|---|
| `src/stemloc` | the program: options, the stemloc algorithm and its grammars |
| `src/scfg` | pair SCFGs: dynamic programming, fold envelopes, training, grammar-set I/O |
| `src/hmm` | pair hidden Markov models |
| `src/amap` | sequence annealing (AMAP) |
| `src/telegraph` | the parameter-string format of the built-in defaults |
| `src/seq` | sequences, alphabets, alignments, Stockholm format, parameter functions |
| `src/util` | strings, logging, option parsing, integer log-probability scores |
| `examples` | the example sequences, alignments and grammar set used in the tutorial, the documentation and the tests |
| `tests` | the regression tests |
| `web` | the web front end |
| `tools` | `make-logtags.pl`, which generates `src/util/logtags.h` |

## References

- Holmes I, Rubin GM. Pairwise RNA structure comparison with stochastic
  context-free grammars. *Pacific Symposium on Biocomputing* 2002:163–174.
  [doi:10.1142/9789812799623_0016](https://doi.org/10.1142/9789812799623_0016)
- Holmes I. Accelerated probabilistic inference of RNA structure
  evolution. *BMC Bioinformatics* 2005;6:73.
  [doi:10.1186/1471-2105-6-73](https://doi.org/10.1186/1471-2105-6-73)
- Bradley RK, Pachter L, Holmes I. Specific alignment of structured RNA:
  stochastic grammars and sequence annealing. *Bioinformatics*
  2008;24(23):2677–2683.
  [doi:10.1093/bioinformatics/btn495](https://doi.org/10.1093/bioinformatics/btn495)
- Schwartz AS, Pachter L. Multiple alignment by sequence annealing.
  *Bioinformatics* 2007;23(2):e24–e29.
  [doi:10.1093/bioinformatics/btl311](https://doi.org/10.1093/bioinformatics/btl311)
- Do CB, Mahabhashyam MSP, Brudno M, Batzoglou S. ProbCons: probabilistic
  consistency-based multiple sequence alignment. *Genome Research*
  2005;15(2):330–340.
  [doi:10.1101/gr.2821705](https://doi.org/10.1101/gr.2821705)

## License

stemloc is available under the GNU General Public License, version 2, or
the Apache License, version 2.0, at your option. Some files are by other
authors and carry their own terms; [`LICENSE`](LICENSE) lists them.
