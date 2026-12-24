# Grammar files

stemloc's grammars are not built into its algorithms. `-lg FILE` loads a
complete set of grammars from FILE (their states, rules and parameters),
and `-sg FILE` saves the set in use. `stemloc -to -sg default.eg` writes the
built-in set, so that file and [`examples/simple.eg`](../examples/simple.eg),
a small grammar set written by hand for this document, are both examples
of the format.

1. [What a grammar set holds](#1-what-a-grammar-set-holds)
2. [Syntax](#2-syntax)
3. [Parameters](#3-parameters)
4. [Probability expressions](#4-probability-expressions)
5. [States](#5-states)
6. [Transitions](#6-transitions)
7. [What a grammar's probabilities mean](#7-what-a-grammars-probabilities-mean)
8. [Rules a grammar must follow](#8-rules-a-grammar-must-follow)
9. [Training](#9-training)
10. [The example grammar set](#10-the-example-grammar-set)

## 1. What a grammar set holds

A grammar set has three kinds of grammar (see Holmes 2005, and sections 2
and 8 of the [tutorial](tutorial.md)):

| keyword | how many | name in the tutorial | what stemloc uses it for |
|---|---|---|---|
| `single-scfg` | one | F | folds one sequence at a time, to choose the fold envelopes when `-nf` limits them |
| `pair-hmm` | one per model pair | A | aligns two sequences without their structure, to choose the alignment envelope when `-na` limits it |
| `pair-scfg` | one per model pair | C | aligns and folds two sequences together, within the envelopes |

A pair HMM and a pair SCFG together make a model pair. A file is laid out
like this:

```
(model-set
 (single-scfg ...)
 (model-pair
  (name NAME)
  (pair-hmm ...)
  (pair-scfg ...))
 (model-pair ...)
 ...)
```

There must be at least one model pair. `-ps NAME` chooses one. Without
`-ps`, stemloc scores each pair of sequences with the pair HMM of every
model pair and uses the model pair whose pair HMM scores them higher. The
built-in set has four model pairs, named `1` to `4`.

## 2. Syntax

The file is an S-expression: lists in parentheses, whose elements are
atoms or other lists, separated by white space. A `;` starts a comment that
runs to the end of the line. Within a grammar, the elements described below
can come in any order.

Each grammar is a list headed by its keyword (`single-scfg`, `pair-hmm` or
`pair-scfg`) and holds:

- `(name NAME)`, optional, which `-sg` writes back;
- the parameter declarations (section 3);
- the states, each a list headed by `state` (section 5);
- the transitions, each a list headed by `transition` (section 6).

The sequences are RNA: emissions are written with the bases `a`, `c`, `g`
and `u`.

## 3. Parameters

Each grammar declares its own parameters, and its probability expressions
can name only those. Two grammars can use the same name for different
parameters. Parameters come in groups:

```
(bgroup
 ((more 0.152) (last 3.322))
 ((pair 3.322) (unpaired 0.152)))
```

Each group is a list of `(name value)` pairs. A value is in bits: the value
*v* stands for the probability 2<sup>−*v*</sup>, so `0` is probability 1,
`1` is ½, and `infinite` is zero. A name is any atom that is not a number
or one of the symbols `+`, `*`, `/`, `^` and `const`, and no two parameters
of a grammar may share it. A group of one is written `((name value))`.

There are four kinds of group, each a list headed by its keyword:

| keyword | what it holds |
|---|---|
| `bgroup` | any number of groups, which training re-estimates (section 9) |
| `const-bgroup` | any number of groups, which training leaves alone |
| `null-emit` | one group of four, the null model's probabilities of `a`, `c`, `g` and `u`, in that order |
| `null-extend` | one group of two, the null model's probabilities that a sequence ends (first) or goes on for another base (second); single and pair SCFGs only |

The null model is the one against which stemloc's scores are odds ratios
(section 7). Its parameters are not trained, but stemloc sets them:

- before training a grammar, it sets the grammar's `null-emit` and
  `null-extend` to the base composition and mean length of the training
  sequences;
- every time it runs, it sets each pair HMM's `null-emit` to the base
  composition of the input sequences (uniform, with `-to`), so the values
  a file gives for it are not used.

A grammar that declares no `null-emit` or `null-extend` is given one, with
parameters named `A`, `C`, `G`, `U` or `N`, `Y` and probability zero, and
`-sg` writes it out.

Values are used as they are given: stemloc does not check that a group, or
the transitions out of a state, sum to one.

## 4. Probability expressions

Every emission and transition has a probability, written `(prob EXPR)`.
EXPR is a number, a parameter's name, or a sequence of them combined by
these rules:

| written | means |
|---|---|
| `a b` or `a * b` | product |
| `a / b` | `a` divided by `b`; the division applies to the one factor that follows, so `a / b c` is (*a*/*b*)·*c* |
| `a + b` | sum; products are formed first |
| `( ... )` | a subexpression |
| `(f ^ 2)` | `f` raised to a numerical power; the list must have exactly these three elements |
| `const a` | the value of `a`, which training treats as a constant in this expression (section 9) |

Numbers are not negative, are written in decimal or scientific notation
(`0.5`, `1e-05`), and are probabilities, not bits. Some expressions from the example:

```
(prob 1)
(prob same / nullA)
(prob different / 3 / nullC)
(prob local + global * stay)
(prob pairCG * pairDifferent / 5 / nullC / nullG / nullG / nullC)
```

`-sg` writes each expression in a standard form: `a b` becomes `a * b`,
`const a` becomes `(const a)` and `(a ^ 2)` becomes `((a) ^ 2)`. A file
that `-sg` wrote reads back to the same grammar.

## 5. States

```
(state
 (name PairMatch)
 (type (x l r) (y l r))
 (emit (x c g) (y g c) (prob ...))
 ...)
```

Each state has a name, unique in its grammar; `start` and `end` are
reserved (section 6). Its type is one of these:

| type | the state |
|---|---|
| `(null)` | emits nothing |
| `(x ...)`, `(y ...)` or both | emits bases: `l` for the next base at the left end of that sequence's subsequence, `r` for the next at the right end |
| `(bifurcation (left A) (right B))` | splits the subsequences in two: state `A` generates the left parts and state `B` the right parts |

So `(type (x l))` emits one base of sequence x, `(type (x l) (y l))` emits
one base of each, aligned, and `(type (x l r) (y l r))` emits a base pair
in each. `left`, `right` and `pair` are other names for `l`, `r` and both.
In the single SCFG only `x` may appear, and in a pair HMM only `l`.

An emitting state lists its emissions, each with the bases it emits in
each sequence, left before right:

```
(emit (x c g) (y g c) (prob pairCG * pairDifferent / 5 / nullC / nullG / nullG / nullC))
```

Here x's subsequence starts with `c` and ends with `g`, and y's starts with
`g` and ends with `c`. Any combination of bases that a state does not list
has probability zero.

A bifurcation state considers every place to split the subsequences that
the envelopes allow. It has no transitions of its own: any written for it
are ignored.

`(padding)`, given in a state of a pair HMM, leaves that state out of the
alignment envelope. The built-in pair HMMs, and the example, use it for
the states that emit the flanks of a local alignment, so that the envelope
covers only the aligned part.

## 6. Transitions

```
(transition (from F) (to PairMatch) (prob stack))
```

A parse begins with a transition from `start`, and a state that has
emitted moves on by one of its transitions. `end` finishes the parse of a
subsequence: a state can move to `end` only when nothing is left of its
subsequences to emit, whether that is the end of the sequences or of the
part that a bifurcation gave to its child. A transition that a grammar
does not list has probability zero.

## 7. What a grammar's probabilities mean

**Scores.** The score that stemloc reports for a pairwise alignment
(`#=GF SC`) is in bits: the base-2 logarithm of the probability that the
pair SCFG gives the alignment and its structure, as the file writes it.
For the score to be a log-odds ratio against the null model, as in the
built-in grammars, divide each emission by the null model's probability of
each base it emits, as in `same / nullA`. The built-in grammars also
divide each transition into an emitting state by the second `null-extend`
parameter once for each base the state emits, and each transition from
`start` by the first; the example grammar leaves `null-extend` out.

**Local alignment.** With `-l` (or `-utr`), the pair SCFG's parse can
start at any pair of subsequences within the envelopes, so the sequence
around the aligned part is not generated at all: it contributes
probability 1, which is the null model's probability for it when the
grammar is written as an odds ratio. The pair HMM has no such freedom, and
models the flanks itself, with states marked `(padding)`. stemloc sets
the pair HMM parameters named `local` and `global`: `local` to 1 and
`global` to 0 with `-l`, and the reverse with `-g`, so expressions can
switch the flanking states on and off.

**Alignment columns.** In the alignment that stemloc prints, each state
contributes a column on the left, from the bases it emits at the left,
and one on the right. A state that emits in both sequences aligns their
bases in one column. A state that emits in one sequence aligns its bases
to gaps.

**Structure.** A state that emits both left and right in a sequence makes
the two bases a base pair: `<` and `>` in the printed structure when they
are A–U or C–G, and `(` and `)` otherwise, G–U included.

## 8. Rules a grammar must follow

- **No cycles of null states.** Transitions among null states must not
  form a cycle. stemloc warns of one, `found null cycle(s) during
  topological sort. Some parses may be missed!`, and the parses through
  it are lost.
- **A bifurcation's children must emit.** Every route from a
  bifurcation's left or right state to `end` should pass through an
  emitting state. The dynamic programming does not always count a parse in
  which a child generates nothing.
- **The right kinds of state.** The single SCFG emits in x only, and a
  pair HMM only at the left; stemloc refuses a grammar that does
  otherwise.
- **Every name declared.** stemloc refuses a file that uses a state or
  parameter it does not declare, and says which.
- **Room for the input.** A structure given in the input (section 5 of the
  tutorial), or a training alignment (section 9), that the grammar gives
  probability zero cannot be aligned or trained on: stemloc warns that
  the score is `-infinity`, and skips that alignment.

## 9. Training

`-tf FILE` trains the single SCFG, and `-ta FILE` and `-tc FILE` train the
pair HMM and pair SCFG of the model pair that `-ps` names, on the
alignments in a Stockholm file (section 8 of the tutorial). Training
re-estimates the parameters of every `bgroup` by expectation maximization,
with a pseudocount of 0.1 for each parameter, so that each group sums to
one afterwards. A group of one is set to probability 1.

Training credits each use of an expression *f* to each parameter *p* in
it by ∂log *f* / ∂log *p*: a factor of a product is credited with one use,
a divisor with minus one, and a sum shares its credit among its terms in
proportion to their values. In `pairCG * pairSame / nullC / nullG ...`,
`pairCG` and `pairSame` are each credited with one use. A parameter marked
`const` in an expression is not credited from that expression.

stemloc loads (`-lg`), then trains, then saves (`-sg`), then aligns.

## 10. The example grammar set

[`examples/simple.eg`](../examples/simple.eg) is a complete grammar set,
small enough to read. Its base pairs are the canonical ones (A–U, C–G, G–U
and their reverses), which keeps the pair SCFG's table of pair emissions
to 6 × 6 entries; any other base pair has probability zero.

**The single SCFG** has the rules of Knudsen and Hein (1999):

```
S → L S | L        L → a F a' | a        F → a F a' | L S
```

Each nonterminal is a null state, and each alternative is a transition.
`L S` becomes a bifurcation state, `SBif` (or `FBif` from `F`), whose
children are `L` and `S`; `a` is the state `Unpaired`, which emits one
base and ends; and `a F a'` is the state `Pair`, which emits a base pair
and moves to `F`:

```
(state (name S) (type (null)))
(state (name SBif) (type (bifurcation (left L) (right S))))
...
(state
 (name Pair)
 (type (x l r))
 (emit (x a u) (prob pairAU / nullA / nullU))
 ...)
...
(transition (from S) (to SBif) (prob more))
(transition (from S) (to L) (prob last))
```

Unpaired bases are emitted with probability 1, so they follow the null
model's base composition.

**The pair HMM** has the states `Match`, `InsertX` and `InsertY`, which
align a base of each sequence or emit a base of one, and four padding
states for the flanks of a local alignment. Its `Match` state models y's
base given x's:

```
(emit (x a) (y a) (prob same / nullA))
(emit (x a) (y c) (prob different / 3 / nullC))
```

Its transitions from `start` use `local` and `global`, so that with `-g`
the alignment must start at the first base of both sequences, and with
`-l` it can start after padding:

```
(transition (from start) (to LeftPadX) (prob local))
(transition (from start) (to Match) (prob local + global * stay))
(transition (from start) (to InsertX) (prob global * open / 2))
```

**The pair SCFG** is the single SCFG made pairwise. Each emitting state
becomes several, for a base or base pair emitted in both sequences
(`Match`, `PairMatch`) or in one (`InsertX`, `InsertY`, `PairInsertX`,
`PairInsertY`). Its `PairMatch` state models y's base pair given x's,
including the compensating changes that are the evidence for a conserved
structure:

```
(emit (x c g) (y c g) (prob pairCG * pairSame / nullC / nullG / nullC / nullG))
(emit (x c g) (y g c) (prob pairCG * pairDifferent / 5 / nullC / nullG / nullG / nullC))
```

To align two tRNAs with it:

```
$ bin/stemloc -lg examples/simple.eg examples/dynalign.trna
# STOCKHOLM 1.0
#=GR RD0260/1-77 SS <<<<<<<....................<<<<<.......>>>>>......<<<<.......>>>>.>>>>>>>....
RD0260/1-77         GCGACCGGGGCUGGCUUGGUAAUGGUACUCCCCUGUCACGGGAGAGAAUGUGGGUUCAAAUCCCAUCGGUCGCGCCA
#=GC PS_cons        GC....G.GG.....U.G...AU..UAC..CCCUGUCACGG..G.G.A.G.GGGUUC.AAUCCC..C....GCGCCA
RD0500/1-76         GCCCGGGUGGUGUAGUGGCCCAUCAUACGACCCUGUCACGGUCGUG-ACGCGGGUUCgAAUCCCGCCUCGGGCGCCA
#=GR RD0500/1-76 SS <<<<<(<....................<<<<<.......>>>>>..-...<<<<.......>>>>.>)>>>>>....
#=GC SS_cons        <<<<<<<....................<<<<<.......>>>>>......<<<<.......>>>>.>>>>>>>....
#=GF SC             27.337
//
```

The `(` and `)` mark a G–U pair. Every option that works with the
built-in grammars works with these: `-l`, `-nf`, multiple alignment, the
posterior matrices.

To train all three grammars and save the result:

```
$ bin/stemloc -to -lg examples/simple.eg -ps simple -tf tests/data/train-canonical.stk \
    -ta tests/data/train-canonical.stk -tc tests/data/train-canonical.stk -sg trained.eg
```

`tests/data/train-canonical.stk` holds two of the alignments of
`tests/data/train.stk` without their non-canonical base pairs, which this
grammar cannot generate.

**Larger grammars.** The format has no shorthand for families of similar
emissions: a pair SCFG that allows all sixteen base pairs needs 256
emissions in a state like `PairMatch`, and the built-in grammars, which
stack base pairs on base pairs, need more. Such files are best written by a
program, as the built-in grammars are (in
[`src/stemloc`](../src/stemloc): `superstem.cc`, `quickalign.cc` and
`superpair.cc`). Save one with `-sg` and edit it, or write a script.

## References

- Holmes I. Accelerated probabilistic inference of RNA structure
  evolution. *BMC Bioinformatics* 2005;6:73.
- Knudsen B, Hein J. RNA secondary structure prediction using stochastic
  context-free grammars and evolutionary history. *Bioinformatics*
  1999;15(6):446–454.
