# stemloc tutorial

This tutorial shows how to use stemloc by example. The examples use the
files in [`examples/`](../examples) and assume a built `bin/stemloc` (see
the [README](../README.md)); run them from the top of the repository. The
outputs shown are those of the current code. Most commands take well under
a second; the slower ones say so.

1. [A first alignment](#1-a-first-alignment)
2. [How stemloc works](#2-how-stemloc-works)
3. [Watching it work](#3-watching-it-work)
4. [Tuning the envelopes](#4-tuning-the-envelopes)
5. [Structures and alignments given in the input](#5-structures-and-alignments-given-in-the-input)
6. [Multiple alignment](#6-multiple-alignment)
7. [Posterior probabilities](#7-posterior-probabilities)
8. [Training the parameters](#8-training-the-parameters)
9. [Common problems](#9-common-problems)

## 1. A first alignment

`examples/dynalign.trna` holds two tRNAs for aspartic acid, from the
DYNALIGN test set:

```
$ bin/stemloc examples/dynalign.trna
```

stemloc writes its progress to standard error (section 3 describes it;
`-q` turns it off) and the alignment to standard output:

```
# STOCKHOLM 1.0
#=GR RD0260/1-77 SS <<<<<<<..................-------..<<<<<.......>>>>>.....(<<<<.......>>>>)>>>>>>>....
RD0260/1-77         GCGACCGGGGCUGGCUUGGUAAUGG-------UACUCCCCUGUCACGGGAGAGAAUGUGGGUUCAAAUCCCAUCGGUCGCGCCA
#=GC PS_cons        GC....G.GG........GUA.UGG.......UAC..CCCUGUCACGG..G.GA..G.GGGUUC.AAUCCC..C....GCGCCA
RD0500/1-76         GCCCGGGUGGU-------GUAGUGGCCCAUCAUACGACCCUGUCACGGUCGUGA-CGCGGGUUCgAAUCCCGCCUCGGGCGCCA
#=GR RD0500/1-76 SS <<<<<(<....-------................<<<<<.......>>>>>...-.<<<<<.......>>>>>>)>>>>>....
#=GC SS_cons        <<<<<<<...........................<<<<<.......>>>>>.....<<<<<.......>>>>>>>>>>>>....
#=GF SC             27.99
//
```

The output is in Stockholm format, the format of Rfam. It gives each
sequence's name and the co-ordinates of the aligned region, the alignment,
each sequence's secondary structure (`#=GR ... SS`), the consensus
structure (`#=GC SS_cons`), the consensus sequence (`#=GC PS_cons`, with
`.` where the sequences differ) and the log-odds score of the alignment in
bits (`#=GF SC`). `<` and `>` mark the two ends of a Watson-Crick
basepair (A-U or C-G), and `(` and `)` those of any other basepair, such as
G-U. `//` ends the alignment.

stemloc aligns globally by default, as here. `-l` asks for a local
alignment, the best-scoring alignment of any two subsequences:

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

The global alignment has three of the four stems of the tRNA cloverleaf:
the acceptor stem, the anticodon stem and the T stem. The D stem is
missing. For comparison, the structural alignment in the Bayreuth tRNA
database is in `examples/dynalign.trna.aligned.folded`:

```
RD0260         GCGACCGGGGCUGGCUUGGUA-AUGGUACUCCCCUGUCACGGGAGAGAAUGUGGGUUCAAAUCCCAUCGGUCGCGCCA
#=GR RD0260 SS <<<<<<<..<<<<........-.>>>><<<<<<.......>>>>>>....<<<<<.......>>>>>>>>>>>>....
RD0500         GCCCGGGUGGUGUAGU-GGCCCAUCAUACGACCCUGUCACGGUCGUGA-CGCGGGUUCGAAUCCCGCCUCGGGCGCCA
#=GR RD0500 SS <<<<<<<..<<<<...-......>>>><<<<<<.......>>>>>>..-.<<<<<.......>>>>>>>>>>>>....
```

Given an alignment, stemloc keeps it and predicts only the structure
(section 5). `examples/dynalign.trna.aligned` holds the database alignment
without its structure, and

```
$ bin/stemloc -q examples/dynalign.trna.aligned
```

scores it at 19.703 bits, less than the 27.99 bits of stemloc's own
alignment. Under stemloc's default parameters the database alignment is
not the best one; section 8 describes how to train the parameters on data
of your own.

`stemloc -h` lists every option.

## 2. How stemloc works

stemloc scores alignments with a *pair stochastic context-free grammar*
(pair SCFG): a probabilistic model that generates two RNA sequences
together, with their alignment and their secondary structures. Aligning
two sequences with a pair SCFG is a form of Sankoff's algorithm, which
folds and aligns at the same time and considers every structure of each
sequence together with every alignment of the two. That is thorough and
slow: for two sequences of length L it takes time O(L^6) and memory
O(L^4).

stemloc speeds this up by narrowing the search before the pair SCFG runs:

- It *pre-folds* each sequence on its own with a single-sequence SCFG,
  which takes time O(L^3), and keeps the subsequences used by the best
  structures: the sequence's **fold envelope**.
- It *pre-aligns* the two sequences with a pair hidden Markov model, which
  ignores structure and takes time O(L^2), and keeps the cells of the
  dynamic programming matrix used by the best alignments: the **alignment
  envelope**.

The pair SCFG then considers only the structures that lie within both fold
envelopes and the alignments that lie within the alignment envelope. Every
structure or alignment outside them is ruled out. The sizes of the
envelopes trade speed against thoroughness, and section 4 shows how to set
them.

The pair HMM and the pair SCFG each come in four parameterisations, for
increasing levels of sequence identity. stemloc pre-aligns the sequences
with each pair HMM and uses the parameterisation whose pair HMM scores
best; `-ps` chooses one instead.

## 3. Watching it work

The progress messages on standard error show each step of section 2:

```
Finding fold envelope for sequence 'RD0260'
Initialising full fold envelope for 77-base sequence: approx 3e+03 subsequences & 7.6e+04 bifurcations
Using banded fold envelope for sequence 'RD0260'
Fold envelope for RD0260 has 3081 subseqs
...
Finding alignment envelope for sequences 'RD0260' and 'RD0500'
Initialising full 78*77 pairwise alignment envelope
Pre-aligning 'RD0260' and 'RD0500'
...
Parameterisation 1 scored -31.21 bits
Parameterisation 2 scored -2.896 bits
Parameterisation 3 scored 1.665 bits
Parameterisation 4 scored -17.166 bits
Finding 100 best pairwise alignments for alignment envelope
Alignment envelope for 'RD0260' vs 'RD0500' has 443 cells
Using parameterisation 3
Aligning & folding 'RD0260' and 'RD0500'
```

These are log messages at level 6. `-log` turns on more: by level (the
lower the level, the more messages; `-log 6` is the default, `-log 9`, or
`-q`, is almost silent) or by tag. `-logtags` lists the tags, and
`-loghelp` describes the syntax. Several `-log` options can be given
together.

`-log DOTPLOT` draws the envelopes as dotplots in ANSI terminal color:

```
$ bin/stemloc examples/nanos-tiny.rna -nf 10 -log DOTPLOT 2>&1 | less -R
```

The two sequences are stem II of the translational control element (TCE)
in the 3′UTR of the *nanos* gene of two fruit flies. The dotplots are,
for each sequence, the folding pre-envelope (every subsequence the fold
envelope could hold) and the sampled fold envelope, whose subsequences
are colored by how early they entered it; then the same two for the
alignment envelope. The tags `STEMLOC_FOLDENV`, `STEMLOC_PAIRENV`,
`STEMLOC_SAMPLED_FOLDENV`, `STEMLOC_SAMPLED_PAIRENV` and their relatives
draw some of the dotplots and not others.

Other useful tags:

- `POSTENV` prints each structure and alignment as it is added to an
  envelope (section 9 has an example);
- `CFGDP` reports the progress of the pair-SCFG dynamic programming, which
  is reassuring on long runs (`-verbose` turns it on, with `ALLOC` and
  level 8);
- `ALLOC` reports large allocations before they are made, which is often
  the only warning of running out of memory;
- `CYK_EXPANDED_TRACE` breaks the score of the alignment down by state,
  transition and emission, in thousandths of a bit:

```
$ bin/stemloc -q examples/k10-3utr.aligned -log CYK_EXPANDED_TRACE
Expanded CYK parse tree:
State -1, xsubseq 0+44, ysubseq 0+44, score 46577.	Transition 5801 (-1=>16)
State 16, xsubseq 0+44, ysubseq 0+44, score 40776.	Transition 2 (16=>17)
State 17, xsubseq 0+44, ysubseq 0+44, score 40774.	Transition -416 (17=>17)	Emit 5455 (CGCG)
State 17, xsubseq 1+42, ysubseq 1+42, score 35735.	Transition -416 (17=>17)	Emit 4742 (UAUA)
...
```

`-logfile FILE` sends the messages to FILE instead of standard error, and
`-logcopy FILE` to both.

## 4. Tuning the envelopes

How well stemloc does often depends on the envelopes. Too small, and they
may leave out the structure or the alignment that matters; too large, and
the pair SCFG may need too much time or memory.

**Number of structures and alignments.** `-nf N` builds each fold
envelope from the N best structures, and `-na N` each alignment envelope
from the N best alignments. `-1` lifts the limit. The defaults are `-nf
-1`, under which the fold envelope holds every subsequence that `-len`
allows, and `-na 100`. `-fast` sets `-nf 100`, `-slow` `-nf 1000`. With

```
$ bin/stemloc examples/nanos-tiny.rna -nf -1 -na -1
```

stemloc runs the full Sankoff algorithm on the two short sequences of
`nanos-tiny.rna`. On the two tRNAs, `-na -1` takes about a minute and a
half and `-na 1000` about 50 seconds; both find the same alignment as the
default.

**Random envelopes.** By default the envelopes hold the best structures
and alignments: stemloc takes the highest-scoring structure through each
cell of the dynamic programming matrix, best first, until it has N. `-rf`
and `-ra` sample N structures or alignments at random from the posterior
distribution instead. That needs only the Inside algorithm, so it is
faster, but less predictable. `-rndseed` seeds the random number generator
(it has a fixed default seed, so a run is reproducible); `-rndtime` seeds
it from the clock.

**Distance limits.** Most alignments stay near the diagonal of the
dynamic programming matrix. `-band B` keeps the alignment envelope within
B residues of it. When looking for short structures in long sequences,
`-len L` keeps out basepairs more than L residues apart. Together they
make a search of the two *nanos* 3′UTRs, of 1000 and 950 bases, take a
couple of seconds:

```
$ bin/stemloc -q examples/Nanos-Drosophilae-virilis-melanogaster.fa -l -len 100 -band 50
# STOCKHOLM 1.0
#=GR DVU24695_3utr/8-63 SS  <(<<<<<.....>>>>>)>...<<<((<<<<<<...-....>>>>>>))>>>.....
DVU24695_3utr/8-63          agaagcucuggcagcuuuuuaagcguuuauauaaga-guuauauauaugcgcguucc
#=GC PS_cons                aga.gcucuggcagcuuuu..agcguuuauauaa.a.g..auauauau.cgc.uucc
DRONANOS_3utr/25-81         agaggcucuggcagcuuuugcagcguuuauauaacaugaaauauauauacgcauucc
#=GR DRONANOS_3utr/25-81 SS <(<(<<<.....>>>)>)>...<<<<(<<<<<<........>>>>>>)>>>>.....
#=GC SS_cons                <<<<<<<.....>>>>>>>...<<<<<<<<<<<........>>>>>>>>>>>.....
#=GF SC                     51.848
//
```

This finds stem II of the TCE (the stem-loop of `nanos-tiny.rna`) and the
stem-loop after it, but not the outer stem that closes the TCE's three-way
junction (section 5). `-utr` is shorthand for local multiple alignment
with `-len 100`.

**Memory.** `-mb M` cuts the alignment envelope down until the pair SCFG
fits in M megabytes.

**More than one hit.** `-mh N` reports up to N alignments for each pair
of sequences. After each one, its cells are blocked out of the alignment
envelope, in the manner of Waterman and Eggert, and stemloc looks again;
it stops when nothing fits in what is left. A global alignment uses the
first and last cells, so in global mode there is only ever one hit. `-ms
S` reports only hits that score at least S bits.

## 5. Structures and alignments given in the input

A Stockholm input file can give stemloc structures, alignments or both,
and stemloc keeps to them. There are three cases.

**A structure, but no alignment.** Put each sequence in an alignment of
its own, with its structure on a `#=GR NAME SS` line:

```
DVU24695_3utr         gaagcucuggcagcuuu
#=GR DVU24695_3utr SS <<<<<<.....>>>>>>
//
DRONANOS_3utr         gaggcucuggcagcuuu
#=GR DRONANOS_3utr SS <<<<<<.....>>>>>>
//
```

The given structure is then the only one considered for that sequence.
Sequences without one are pre-folded as usual, and they can come from a
FASTA file: stemloc takes any number of input files. `-xbp` lets stemloc
add basepairs to a given structure.

**An alignment, but no structures.** Give the sequences as one alignment:

```
DVU24695_3utr         gaagcucuggcagcuuu
DRONANOS_3utr         gaggcucuggcagcuuu
//
```

The alignment envelope is then just that alignment, and stemloc predicts
the structures.

**Both.** Give the alignment, with a structure for every sequence:

```
DVU24695_3utr         gaagcucuggcagcuuu
#=GR DVU24695_3utr SS <<<<<<.....>>>>>>
DRONANOS_3utr         gaggcucuggcagcuuu
#=GR DRONANOS_3utr SS <<<<<<.....>>>>>>
//
```

stemloc reads the structure of each sequence from its `#=GR ... SS` line.
A consensus structure (`#=GC SS_cons`) is not enough.

These cases help in understanding why stemloc gives the answer it does.
`examples/Nanos-Drosophilae-virilis-melanogaster.folded` holds the full
TCE structure of each *nanos* 3′UTR, and
`examples/Nanos-Drosophilae-virilis-melanogaster.aligned` an alignment of
the two:

```
$ bin/stemloc -q examples/Nanos-Drosophilae-virilis-melanogaster.folded -g -na -1
$ bin/stemloc -q examples/Nanos-Drosophilae-virilis-melanogaster.aligned -g
```

The first scores the best alignment that keeps to the given structures at
3.194 bits, and the second the best structures for the given alignment at
4.727 bits, both far below the 51.848 bits of the local alignment of
section 4. The full TCE is gappy, and the default parameters penalise it
heavily.

Each output row is named after its input row, with the co-ordinates of the
aligned region appended.

## 6. Multiple alignment

Given more than two sequences, stemloc aligns every pair and then combines
the pairwise alignments into a multiple alignment. By default it shows
each intermediate alignment as well; `--noshow-intermediates` shows only
the final one (for two sequences, their pairwise alignment), and `-p`
stops after the pairwise alignments.

**Progressive alignment** (`-m`, the default) starts from the
highest-scoring pairwise alignment and adds the remaining sequences to it
one at a time, each by its best pairwise match to a sequence already in
the alignment, keeping the structures the aligned sequences have so far.
`-mxs` and `-mxl` set the minimum score and the minimum overlap for such a
match, and `-ma` and `-mf` the envelopes used. There are two strategies:

- **liberal** (`-lib`, the default): an aligned sequence's structure may
  be extended beyond the region aligned so far;
- **conservative** (`-con`): the alignment holds only the regions aligned
  so far, and new sequences are aligned to those.

Five 3′UTRs of *Caenorhabditis elegans* histone genes share a stem-loop:

```
$ bin/stemloc -q examples/elegans-histone-utrs.rna -utr -fast --noshow-intermediates
# STOCKHOLM 1.0
#=GF SC                172.756
B0035.10/43-71         accgaacccaacggcccucuuuagggcc--a
#=GR B0035.10/43-71 SS ............<<<<<<....>>>>>>--.
F22B3.1/36-64          accgaacccaacggcccucuuuagggcc--a
#=GR F22B3.1/36-64 SS  ............<<<<<<....>>>>>>--.
T23D8.6/24-54          accgaacccaacggcccucuuuagagccaca
#=GR T23D8.6/24-54 SS  ............<<<(<<....>>)>>>...
T10C6.11/38-53         ------------ggcccucuuuagggcc---
#=GR T10C6.11/38-53 SS ------------<<<<<<....>>>>>>---
F45F2.3/44-57          -------------gcccucuuuagggc----
#=GR F45F2.3/44-57 SS  -------------<<<<<....>>>>>----
#=GC SS_cons           ............<<<<<<....>>>>>>...
//
```

`-utr` is shorthand for `--multiple --local --liberal --maxstemlen 100`,
and `-gene` for `--multiple --global`.

**Sequence annealing** (`-ama`) builds the multiple alignment from the
posterior probabilities that the pair SCFG gives each pair of residues
being aligned, rather than from the single best alignments. It starts with
every residue in a column of its own, and merges columns in order of how
much each merge is expected to improve the alignment metric accuracy
(AMA), using AMAP:

```
$ bin/stemloc -q examples/tRNA.rna -fast -ama --noshow-intermediates
# STOCKHOLM 1.0
RD0260                 GCGACCGG------GGCUGGCU-UGGUAAUGGUACUCCCCUGUCACGGGAGAG----------AA--------------UGUGGGUUCAAAUCCCAUCGGUCGCGCCA
RD0500                 GCCCGGGUGGUGU--AGUGGCCC-----AUCAUACGACCCUGUCACGGUCGUG-----------A--------------CGCGGGUUCgAAUCCCGCCUCGGGCGCCA
AP000063.1/59179-59095 GCGGGGGUGCCCGAGCCUGGCCA-----AAGG--------------GGUCGGGCUCAGGACCCG-AUGGCGUAGGCCUGCGUGGGUUCAAAUCCCACCCCCCGC---A
#=GC Match_Accuracy    9999666599621-402336249-----0131999999999999996666661----------22--------------26996999996999699969699699996
//
```

The `Match_Accuracy` line gives, for each column, the expected accuracy of
its matches, from 0 to 9. `-gf` sets the gap factor (1, the default,
maximises the expected AMA; larger values favour fewer, more reliable
matches), `-ewt` the minimum weight of a merge, and `-cr` the number of
ProbCons-style consistency transformations applied to the posterior
probabilities first. `-gui` writes every step of the annealing, for AMAP's
interactive Java viewer.

## 7. Posterior probabilities

`-paf PREFIX` writes, for each pair of sequences X and Y, the posterior
probability that each residue of X is aligned to each residue of Y, to the
file `PREFIX-X-Y`. `-pff PREFIX` writes, for each sequence X, the posterior
probability that each pair of its residues forms a basepair, to the file
`PREFIX-X`. A `/` in a sequence name becomes `_` in the file name. The
probabilities sum over the structures and alignments in the envelopes.
A sequence's basepair probabilities depend on the sequence it is compared
with; with more than two sequences, `PREFIX-X` holds those from the last
pair that X is in.

```
$ bin/stemloc -q examples/nanos-tiny.rna -paf align -pff fold
$ ls align-* fold-*
align-DVU24695_3utr-DRONANOS_3utr  fold-DRONANOS_3utr  fold-DVU24695_3utr
```

Each file is a matrix with a header line. In `align-X-Y` the columns are
the residues of X and the rows those of Y; in `fold-X` the row is the 5′
residue of a basepair and the column the 3′ residue. The probabilities are
computed with integer log-probability scores (thousandths of a bit), so
they carry a rounding error of a fraction of a percent, and a probability
near 1 can come out slightly above it.

## 8. Training the parameters

stemloc's grammars are probabilistic models, so their parameters can be
estimated from data, by maximising the likelihood of a training set with
the expectation-maximisation (EM) algorithm (Inside-Outside, for an SCFG).
The default parameters will not suit every kind of RNA; training on data
like your own can help.

The stem-loop in the K10 3′UTR of *Drosophila* is an example. Searched
for locally in 200 bases of each of two species' 3′UTRs, it is found in a
second:

```
$ bin/stemloc -q examples/k10-3utr.dna -l
# STOCKHOLM 1.0
#=GR k10_dmel_utr3_601to800/80-181 SS <<<(<<<...<<<<<<<........>>>>>>>.....>>>)>>>......................
k10_dmel_utr3_601to800/80-181         CTTGATTGTATTTTTAAATTAATTCTTAAAAACTACAAATTAAGATCACTCTGTGAACGTG-TGCT...
...
#=GF SC                               55.798
//
```

But the structure is not the known one, which `examples/k10-3utr.aligned`
gives:

```
#=GR k10_dmel_utr3/681-733 SS <<<<<<<<<<<<<<<<<........>>>>>>>.>>>>.>>>>>>
k10_dmel_utr3/681-733         CUUGAUUGUAUUUUUAAAUUAAUUCUUAAAAACUACAAAUUAAG
k10_dpse_utr3/681-733         CUUGAUUGUAUUUUUAGGUUCACUCUUAGAAAUCACAAAUUAAG
```

Given just these 44 bases of each sequence, stemloc finds the same
structure as above and scores it at 49.519 bits, while it scores the known
alignment (`bin/stemloc examples/k10-3utr.aligned`) at 46.577 bits: the
default parameters prefer an interior loop to the known structure's two
single-base bulges. `-log CYK_EXPANDED_TRACE` (section 3)
shows where the score of an alignment comes from.

stemloc has three kinds of grammar:

- **F**, the single-sequence SCFG that builds the fold envelopes
  (`Super_stem`), used only when `-nf` limits them;
- **A**, the pair HMMs that build the alignment envelopes
  (`Quick_align_1` to `_4`);
- **C**, the pair SCFGs that compare the sequences (`Super_pair_1` to
  `_4`).

Together they form a grammar set. `-sg FILE` saves it and `-lg FILE` loads
it; `stemloc -to -sg default.eg` writes the default set. The file is an
S-expression that gives each grammar's states, transitions and parameters,
each parameter as a negative log2 probability, in bits:

```
(model-set
 (single-scfg
  (name Super_stem)
  (null-emit
   ((nullEmitA 1.951)
    (nullEmitC 2.13)
    (nullEmitG 1.861)
    (nullEmitU 2.072))
   )  ;; end null-emit
  ...
 (model-pair
  (name 1)
  (pair-hmm
  ...
  (pair-scfg
  ...
```

Because the file gives the grammars' states and rules as well as their
parameters, `-lg` can load grammars of a different design.
[`grammar-format.md`](grammar-format.md) describes the format, with a small
grammar set written by hand, `examples/simple.eg`, as its example:

```
$ bin/stemloc -lg examples/simple.eg examples/dynalign.trna
```

`-tf FILE`, `-ta FILE` and `-tc FILE` train grammar F, A or C on the
alignments in FILE, which must be in Stockholm format with the structure
of every sequence given:

```
#=GF WT 1.0
DVU24695_3utr         gaagcucuggcagcuuu
#=GR DVU24695_3utr SS <<<<<<.....>>>>>>
DRONANOS_3utr         gaggcucuggcagcuuu
#=GR DRONANOS_3utr SS <<<<<<.....>>>>>>
//
#=GF WT 0.5
k10_dmel_utr3         CUUGAUUGUAUUUUUAAAUUAAUUCUUAAAAACUACAAAUUAAG
#=GR k10_dmel_utr3 SS <<<<<<<<<<<<<<<<<........>>>>>>>.>>>>.>>>>>>
k10_dpse_utr3         CUUGAUUGUAUUUUUAGGUUCACUCUUAGAAAUCACAAAUUAAG
#=GR k10_dpse_utr3 SS <<<<<<<<<<<<<<<<<........>>>>>>>.>>>>.>>>>>>
//
```

The optional `#=GF WT` line weights an alignment: here the first counts
twice as much as the second, as if it appeared twice. Training A and C
needs `-ps` to say which of the four parameterisations to train.

stemloc loads (`-lg`), then trains, then saves (`-sg`), then aligns.
Training can take a while, so the usual pattern is to train once with
`-to`, which stops before aligning, and load the result afterwards:

```
$ bin/stemloc -to -tf training.stk -sg trained.eg
$ bin/stemloc -lg trained.eg sequences.rna
```

`-mr` limits the number of rounds of EM, `-mi` sets the smallest
fractional increase in log-likelihood that counts as progress, and `-f`
how many rounds without progress to allow before stopping.

Beware of overtraining. The folding grammar alone has about three hundred
parameters, most of them the 256 probabilities of stacking one basepair on
another, and a training set needs enough examples of each of them.

## 9. Common problems

**A score of -infinity.** When the envelopes are too tight, no alignment
may lie within them all:

```
$ bin/stemloc examples/dynalign.trna -na 1 -nf 1
Warning: alignment score for 'RD0260' and 'RD0500' is -infinity; skipping.
 (this usually means there is no valid alignment of the sequences, which often means that the precomputed structures or alignments are too restrictive;
  try setting -nf or -na higher?)
```

`-log POSTENV` shows why:

```
$ bin/stemloc examples/dynalign.trna -na 1 -nf 1 -log POSTENV
...
Finding 1 best RNA secondary structures for fold envelope
Sequence   GCGACCGGGGCUGGCUUGGUAAUGGUACUCCCCUGUCACGGGAGAGAAUGUGGGUUCAAAUCCCAUCGGUCGCGCCA
Fold     1 <<<<<<<<<<...................................................>>>..>>>>>>>.... (score -1.194 bits)
...
Finding 1 best RNA secondary structures for fold envelope
Sequence   GCCCGGGUGGUGUAGUGGCCCAUCAUACGACCCUGUCACGGUCGUGACGCGGGUUCgAAUCCCGCCUCGGGCGCCA
Fold     1 <<<<<<<(<<((<(((((<<<(((((<<<<<<.......>>>>>>)))))>>>)))))>))>>)>>.>>>>>.... (score 2.425 bits)
...
Finding 1 best pairwise alignments for alignment envelope
...
Alignment 1 (score 1.665 bits):
RD0260 gcgaccggggcuggcuugguaaugguacuccccugucacgggagagaauguggguucaaaucccaucggucgcgcca
RD0500 gc--ccggg--ugguguaguggcccaucauacgacccugucacggucgug-acgcggguucgaaucccgccucgggcgcca
...
```

The one structure of each tRNA cannot be aligned to the other's within
the one alignment, so the pair SCFG has nothing to score. Larger values
of `-nf` and `-na` fix it.

**Running out of memory.** The pair SCFG's memory grows with the product
of the two fold envelopes and the alignment envelope. Smaller envelopes
(`-nf`, `-na`, `-len`, `-band`) or a memory limit (`-mb`) help, and `-log
ALLOC` warns of large allocations before they are made.

## References

- Sankoff D. Simultaneous solution of the RNA folding, alignment and
  protosequence problems. *SIAM Journal on Applied Mathematics*
  1985;45(5):810–825.
- Holmes I, Rubin GM. Pairwise RNA structure comparison with stochastic
  context-free grammars. *Pacific Symposium on Biocomputing* 2002:163–174.
- Holmes I. Accelerated probabilistic inference of RNA structure
  evolution. *BMC Bioinformatics* 2005;6:73.
- Bradley RK, Pachter L, Holmes I. Specific alignment of structured RNA:
  stochastic grammars and sequence annealing. *Bioinformatics*
  2008;24(23):2677–2683.
- Schwartz AS, Pachter L. Multiple alignment by sequence annealing.
  *Bioinformatics* 2007;23(2):e24–e29.
- Durbin R, Eddy SR, Krogh A, Mitchison G. *Biological Sequence Analysis:
  Probabilistic Models of Proteins and Nucleic Acids.* Cambridge
  University Press, 1998.
