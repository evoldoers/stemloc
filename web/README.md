# Web front end

This directory holds a web page that runs stemloc in the browser, compiled
to WebAssembly, and draws what it finds. The page is published at
<https://evoldoers.github.io/stemloc/>.

## What it shows

Given sequences in FASTA or Stockholm format, and options set in the form
or typed as on the command line, the page runs stemloc and shows

- each alignment stemloc reports, with its structure lines;
- a drawing of each sequence's predicted secondary structure, from its
  `#=GR SS` line, with basepairs shaded by their posterior probability.
  Loops are regular polygons and helices ladders, as in the layout of
  Bruccoleri and Heinrich (1988), and the exterior loop is a straight line;
- the posterior probability matrices that `-paf` and `-pff` write, as dot
  plots: for each pair of sequences, the probability that two residues are
  aligned, with stemloc's alignment drawn over it; for each sequence, the
  probability that two bases pair (upper triangle), with the predicted
  structure in the lower triangle;
- stemloc's log and its Stockholm output, which can be downloaded.

Moving the pointer over a dot plot, a base or a basepair gives its
positions and probability.

stemloc runs in a Web Worker, in a fresh WebAssembly instance for each run,
with the input and the matrices in an in-memory file system. Nothing is
sent to a server. The browser gives a WebAssembly module at most 4 GB of
memory, which limits the size of problem the page can solve; the envelope
options (`-nf`, `-na`, `-len`, `-band`) make large problems smaller.

## Files

| File | Contents |
| --- | --- |
| `index.html` | the page |
| `style.css` | its styles |
| `app.js` | the form, the examples, and the drawing of alignments and dot plots |
| `structure.js` | parsing and drawing secondary structures |
| `worker.js` | the Web Worker that runs `stemloc.wasm` |

## Building

With [Emscripten](https://emscripten.org/) installed and its environment
set up (`source emsdk_env.sh`),

```
make site
```

builds `build/wasm/stemloc.js` and `build/wasm/stemloc.wasm`, and assembles
the site, with the examples it offers, in `build/site`. To try it, serve
that directory over HTTP, for example with

```
python3 -m http.server -d build/site
```

and open <http://localhost:8000/>. (Browsers do not run Web Workers or
WebAssembly from `file:` URLs.)

`make test WASM=node` builds a command-line stemloc that runs under node
and runs the tests in [`tests/`](../tests) on it; it passes the same
expected files as the native builds.

The workflow in [`.github/workflows/pages.yml`](../.github/workflows/pages.yml)
does both on each push to `main` and publishes `build/site` to GitHub Pages.
