// stemloc in the browser: runs stemloc.wasm in a worker and draws what it
// finds: the alignments, the structures, and the posterior probability
// matrices.

'use strict';

// Posterior probabilities as colors: white (0) to dark blue (1).
const Probability = (() => {
  const STOPS = [
    [0.0, [255, 255, 255]],
    [0.1, [222, 235, 247]],
    [0.3, [158, 202, 225]],
    [0.6, [66, 146, 198]],
    [1.0, [8, 48, 107]],
  ];
  function rgb(p) {
    p = Math.max(0, Math.min(1, p));
    for (let k = 1; k < STOPS.length; k++) {
      const [p1, c1] = STOPS[k];
      if (p <= p1) {
        const [p0, c0] = STOPS[k - 1];
        const t = (p - p0) / (p1 - p0);
        return c0.map((c, i) => Math.round(c + t * (c1[i] - c)));
      }
    }
    return STOPS[STOPS.length - 1][1];
  }
  const color = (p) => `rgb(${rgb(p).join(',')})`;
  return { rgb, color };
})();

const EXAMPLES = [
  { file: 'dynalign.trna', label: 'Two tRNAs', opts: {} },
  { file: 'nanos-tiny.rna', label: 'nanos TCE stem II (two 17-mers)', opts: {} },
  { file: 'k10-3utr.dna', label: 'K10 3′UTR stem-loop (local)', opts: { mode: 'local', nf: '1000' } },
  { file: 'tRNA.rna', label: 'Three tRNAs, progressive', opts: { nf: '100' } },
  { file: 'tRNA.rna', label: 'Three tRNAs, sequence annealing', opts: { nf: '100', multi: 'ama' } },
  { file: 'elegans-histone-utrs.rna', label: 'Five histone 3′UTRs (local)', opts: { mode: 'local', nf: '100', len: '100' } },
  { file: 'dynalign.trna.aligned', label: 'Two tRNAs, alignment given', opts: {} },
  { file: 'Nanos-Drosophilae-virilis-melanogaster.folded', label: 'nanos TCE, structures given', opts: { na: '-1' } },
];

const $ = (id) => document.getElementById(id);

// ---------------------------------------------------------------------------
// Parsing

// Names of the sequences in a FASTA or Stockholm input.
function inputNames(text) {
  const names = new Set();
  const lines = text.split(/\r?\n/);
  if (lines.some((l) => l.startsWith('>'))) {
    for (const l of lines) if (l.startsWith('>')) names.add(l.slice(1).trim().split(/\s+/)[0]);
  } else {
    for (const l of lines) {
      if (!l.trim() || l.startsWith('#') || l.startsWith('//')) continue;
      names.add(l.trim().split(/\s+/)[0]);
    }
  }
  return names;
}

// Stockholm alignments: [{rows: [{name, seq, ss}], ssCons, psCons, score}]
function parseStockholm(text) {
  const blocks = [];
  let block = null;
  const start = () => { block = { rows: [], byName: {}, ssCons: '', psCons: '', score: null, other: [] }; };
  start();
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('//')) {
      if (block.rows.length) blocks.push(block);
      start();
      continue;
    }
    if (!line.trim() || line.startsWith('# STOCKHOLM')) continue;
    const f = line.trim().split(/\s+/);
    if (f[0] === '#=GR' && f[2] === 'SS') {
      const row = rowOf(block, f[1]);
      row.ss += f[3] || '';
    } else if (f[0] === '#=GC' && f[1] === 'SS_cons') block.ssCons += f[2] || '';
    else if (f[0] === '#=GC' && f[1] === 'PS_cons') block.psCons += f[2] || '';
    else if (f[0] === '#=GF' && f[1] === 'SC') block.score = parseFloat(f[2]);
    else if (f[0].startsWith('#')) block.other.push(line);
    else rowOf(block, f[0]).seq += f[1] || '';
  }
  if (block.rows.length) blocks.push(block);
  return blocks;
}
function rowOf(block, name) {
  if (!block.byName[name]) {
    block.byName[name] = { name, seq: '', ss: '' };
    block.rows.push(block.byName[name]);
  }
  return block.byName[name];
}

// The input sequence a row comes from, and where in it the row starts.
// stemloc names a row NAME/START-END when it holds part of sequence NAME.
function rowSource(rowName, names) {
  if (names.has(rowName)) return { name: rowName, start: 1 };
  const m = rowName.match(/^(.*)\/(\d+)-(\d+)$/);
  if (m && names.has(m[1])) return { name: m[1], start: parseInt(m[2], 10) };
  return { name: rowName, start: 1 };
}

const isGap = (c) => c === '-' || c === '.';
const fileNamePart = (name) => name.replace(/\//g, '_');

// A posterior probability matrix written by -paf or -pff.
function parseMatrix(text) {
  const lines = text.trim().split(/\r?\n/);
  const xseq = lines[0].trim().split(/\s+/).slice(1);
  const yseq = [];
  const values = [];
  for (const line of lines.slice(1)) {
    const f = line.trim().split(/\s+/);
    yseq.push(f[0]);
    values.push(f.slice(1).map(Number));
  }
  return { xseq, yseq, values }; // values[y][x]
}

// ---------------------------------------------------------------------------
// Dot plots

// Draws matrix m (values[y][x]) as a heat map, with axes and a tooltip.
// overlay(ctx, cell) draws on top, where cell(x, y) gives the pixel
// rectangle of a cell. describe(x, y, p) gives the tooltip text.
function dotplot(m, { title, xLabel, yLabel, overlay, describe, mask }) {
  const nx = m.xseq.length, ny = m.yseq.length;
  const MAX = 520;
  const cellSize = Math.max(Math.min(MAX / Math.max(nx, ny), 24), 0.25);
  const showLetters = cellSize >= 9;
  const margin = { left: showLetters ? 18 : 40, top: showLetters ? 18 : 28 };
  const width = Math.ceil(nx * cellSize), height = Math.ceil(ny * cellSize);

  const figure = document.createElement('figure');
  figure.className = 'dotplot';
  const caption = document.createElement('figcaption');
  caption.textContent = title;
  figure.appendChild(caption);

  const box = document.createElement('div');
  box.className = 'plotbox';
  box.style.width = `${margin.left + width + 4}px`;
  box.style.height = `${margin.top + height + 4}px`;
  figure.appendChild(box);

  // heat map, one pixel per cell, scaled up
  const heat = document.createElement('canvas');
  heat.width = nx;
  heat.height = ny;
  heat.className = 'heat';
  Object.assign(heat.style, { left: `${margin.left}px`, top: `${margin.top}px`, width: `${width}px`, height: `${height}px` });
  const hctx = heat.getContext('2d');
  const img = hctx.createImageData(nx, ny);
  for (let y = 0; y < ny; y++)
    for (let x = 0; x < nx; x++) {
      const p = mask && !mask(x, y) ? 0 : m.values[y][x];
      const [r, g, b] = Probability.rgb(p);
      const k = 4 * (y * nx + x);
      img.data[k] = r; img.data[k + 1] = g; img.data[k + 2] = b; img.data[k + 3] = 255;
    }
  hctx.putImageData(img, 0, 0);
  box.appendChild(heat);

  // axes and overlay, at screen resolution
  const ov = document.createElement('canvas');
  const dpr = window.devicePixelRatio || 1;
  const ow = margin.left + width + 4, oh = margin.top + height + 4;
  ov.width = Math.ceil(ow * dpr);
  ov.height = Math.ceil(oh * dpr);
  Object.assign(ov.style, { width: `${ow}px`, height: `${oh}px` });
  ov.className = 'overlay';
  const ctx = ov.getContext('2d');
  ctx.scale(dpr, dpr);
  ctx.strokeStyle = '#999';
  ctx.lineWidth = 1;
  ctx.strokeRect(margin.left - 0.5, margin.top - 0.5, width + 1, height + 1);
  ctx.fillStyle = '#333';
  ctx.font = `${showLetters ? Math.min(cellSize - 1, 12) : 10}px ui-monospace, monospace`;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  if (showLetters) {
    for (let x = 0; x < nx; x++) ctx.fillText(m.xseq[x], margin.left + (x + 0.5) * cellSize, margin.top / 2);
    for (let y = 0; y < ny; y++) ctx.fillText(m.yseq[y], margin.left / 2, margin.top + (y + 0.5) * cellSize);
  } else {
    const step = [10, 20, 50, 100, 200, 500].find((s) => s * cellSize >= 28) || 1000;
    for (let x = step; x <= nx; x += step) ctx.fillText(x, margin.left + (x - 0.5) * cellSize, margin.top / 2);
    ctx.textAlign = 'right';
    for (let y = step; y <= ny; y += step) ctx.fillText(y, margin.left - 4, margin.top + (y - 0.5) * cellSize);
  }
  const cell = (x, y) => ({ x: margin.left + x * cellSize, y: margin.top + y * cellSize, size: cellSize });
  if (overlay) overlay(ctx, cell);
  box.appendChild(ov);

  const info = document.createElement('div');
  info.className = 'plotinfo';
  info.textContent = `${xLabel} → (${nx}), ${yLabel} ↓ (${ny})`;
  figure.appendChild(info);
  const idle = info.textContent;
  box.addEventListener('mousemove', (e) => {
    const r = box.getBoundingClientRect();
    const x = Math.floor((e.clientX - r.left - margin.left) / cellSize);
    const y = Math.floor((e.clientY - r.top - margin.top) / cellSize);
    if (x < 0 || y < 0 || x >= nx || y >= ny) { info.textContent = idle; return; }
    info.textContent = describe(x, y, m.values[y][x]);
  });
  box.addEventListener('mouseleave', () => { info.textContent = idle; });
  return figure;
}

// ---------------------------------------------------------------------------
// Results

function renderResults(result, names) {
  const out = $('results');
  out.innerHTML = '';
  const blocks = parseStockholm(result.stdout);
  const files = result.files;

  // matrices by file name
  const matrices = {};
  for (const name in files) matrices[name] = parseMatrix(files[name]);

  // the first structure and position found for each sequence
  const structureOf = {};
  for (const b of blocks)
    for (const row of b.rows) {
      const src = rowSource(row.name, names);
      if (!structureOf[src.name] && row.ss) structureOf[src.name] = { row, start: src.start };
    }

  // basepair probability lookup for a sequence, from its fold matrix
  const foldOf = (name) => matrices[`fold-${fileNamePart(name)}`];
  const pairProbFor = (name, offset) => {
    const m = foldOf(name);
    if (!m) return null;
    return (i, j) => {
      const a = offset + Math.min(i, j), b = offset + Math.max(i, j);
      return m.values[a] && m.values[a][b] != null ? Math.min(m.values[a][b], 1) : null;
    };
  };

  if (!blocks.length) {
    const p = document.createElement('p');
    p.className = 'empty';
    p.textContent = 'stemloc reported no alignment; the log above says why.';
    out.appendChild(p);
    $('logbox').open = true;
  }

  // alignments, each with the structures of its rows
  blocks.forEach((b, k) => {
    const sec = document.createElement('section');
    sec.className = 'alignment';
    const h = document.createElement('h3');
    const kind = b.rows.length > 2 ? 'Multiple alignment' : 'Alignment';
    h.textContent = `${kind} ${blocks.length > 1 ? k + 1 : ''}`.trim() +
      (b.score != null ? ` · ${b.score} bits` : '');
    sec.appendChild(h);
    sec.appendChild(alignmentView(b));

    const structs = document.createElement('div');
    structs.className = 'structures';
    for (const row of b.rows) {
      if (!row.ss || !/[<>()]/.test(row.ss)) continue;
      const src = rowSource(row.name, names);
      let seq = '', ss = '';
      for (let c = 0; c < row.seq.length; c++)
        if (!isGap(row.seq[c])) { seq += row.seq[c]; ss += row.ss[c] || '.'; }
      const fig = document.createElement('figure');
      fig.className = 'structure-figure';
      const cap = document.createElement('figcaption');
      cap.textContent = row.name;
      fig.appendChild(cap);
      fig.appendChild(Structure.draw(seq, ss, {
        offset: src.start - 1,
        pairProb: pairProbFor(src.name, src.start - 1),
        title: `${row.name}: ${ss}`,
      }));
      structs.appendChild(fig);
    }
    if (structs.children.length) {
      sec.appendChild(structs);
      const note = document.createElement('p');
      note.className = 'structure-note';
      note.innerHTML = Object.keys(files).some((f) => f.startsWith('fold-'))
        ? 'Basepairs are shaded by posterior probability, <span class="key pairramp"></span> 0 → 1. Hover over a base or pair for details.'
        : 'Hover over a base or pair for details. Turn on posterior dot plots to shade basepairs by their probability.';
      sec.appendChild(note);
    } else if (b.rows.length > 1 && !b.rows.some((r) => r.ss)) {
      const note = document.createElement('p');
      note.className = 'structure-note';
      note.textContent = 'This alignment has no structure: sequence annealing (-ama) aligns the sequences ' +
        'using the posterior probabilities, without predicting their structures.';
      sec.appendChild(note);
    }
    out.appendChild(sec);
  });

  // posterior dot plots, in the order of the sequences in the input
  const order = [...names].map(fileNamePart);
  const rank = (part) => { const k = order.indexOf(part); return k < 0 ? order.length : k; };
  const pairRank = (part) => {
    for (let a = 0; a < order.length; a++)
      if (part.startsWith(order[a] + '-')) return a * order.length + rank(part.slice(order[a].length + 1));
    return order.length * order.length;
  };
  const alignFiles = Object.keys(files).filter((f) => f.startsWith('align-'))
    .sort((a, b) => pairRank(a.slice(6)) - pairRank(b.slice(6)));
  const foldFiles = Object.keys(files).filter((f) => f.startsWith('fold-'))
    .sort((a, b) => rank(a.slice(5)) - rank(b.slice(5)));
  if (alignFiles.length || foldFiles.length) {
    const sec = document.createElement('section');
    sec.className = 'dotplots';
    const h = document.createElement('h3');
    h.textContent = 'Posterior probabilities';
    sec.appendChild(h);
    const legend = document.createElement('p');
    legend.className = 'legend';
    legend.innerHTML = 'Probability <span class="ramp"></span> 0 → 1. ' +
      'Alignment plots: the <span class="key path"></span> line is stemloc\'s alignment. ' +
      'Basepair plots: the upper triangle gives the probability that the two bases pair, ' +
      'the lower triangle (<span class="key fold"></span>) the predicted structure.' +
      (names.size > 2 ? ' A sequence\'s basepair probabilities depend on the sequence it is compared with; ' +
        'each basepair plot comes from the last pair of sequences that it is in.' : '');
    sec.appendChild(legend);
    const grid = document.createElement('div');
    grid.className = 'plotgrid';
    sec.appendChild(grid);

    const sources = [...names];
    const byFilePart = {};
    for (const n of sources) byFilePart[fileNamePart(n)] = n;

    for (const f of alignFiles) {
      const m = matrices[f];
      const [xName, yName] = splitPairFile(f.slice('align-'.length), byFilePart);
      const path = alignmentPath(blocks, names, xName, yName);
      grid.appendChild(dotplot(m, {
        title: `Alignment: ${xName} × ${yName}`,
        xLabel: xName, yLabel: yName,
        describe: (x, y, p) => `${xName} ${x + 1} ${m.xseq[x]} · ${yName} ${y + 1} ${m.yseq[y]} · p = ${p.toPrecision(3)}`,
        overlay: path && ((ctx, cell) => {
          ctx.strokeStyle = 'rgba(214, 39, 40, 0.85)';
          ctx.lineWidth = Math.max(1, Math.min(2, cell(0, 0).size / 3));
          ctx.beginPath();
          path.forEach(([x, y], i) => {
            const c = cell(x, y);
            const cx = c.x + c.size / 2, cy = c.y + c.size / 2;
            if (i === 0 || path[i - 1][2]) ctx.moveTo(cx, cy); else ctx.lineTo(cx, cy);
          });
          ctx.stroke();
        }),
      }));
    }

    for (const f of foldFiles) {
      const m = matrices[f];
      const filePart = f.slice('fold-'.length);
      const name = byFilePart[filePart] || filePart;
      const found = structureOf[name];
      grid.appendChild(dotplot(m, {
        title: `Basepairs: ${name}`,
        xLabel: name, yLabel: name,
        mask: (x, y) => x > y,
        describe: (x, y, p) => {
          const i = Math.min(x, y), j = Math.max(x, y);
          const q = m.values[i][j];
          return `${i + 1} ${m.xseq[i]} – ${j + 1} ${m.xseq[j]} · p = ${q.toPrecision(3)}`;
        },
        overlay: found && ((ctx, cell) => {
          const { row, start } = found;
          let seqPos = [], ss = '';
          let pos = start - 1;
          for (let c = 0; c < row.seq.length; c++)
            if (!isGap(row.seq[c])) { seqPos.push(pos++); ss += row.ss[c] || '.'; }
          const partner = Structure.partners(ss);
          ctx.fillStyle = 'rgba(214, 39, 40, 0.9)';
          for (let i = 0; i < partner.length; i++)
            if (partner[i] > i) {
              const c = cell(seqPos[i], seqPos[partner[i]]); // lower triangle: x = 5' base, y = 3' base
              const s = Math.max(c.size, 1.5);
              ctx.fillRect(c.x + (c.size - s) / 2, c.y + (c.size - s) / 2, s, s);
            }
        }),
      }));
    }
    out.appendChild(sec);
  }

  // raw output
  if (!result.stdout.trim()) return;
  const raw = document.createElement('details');
  raw.className = 'raw';
  const sum = document.createElement('summary');
  sum.textContent = 'Stockholm output';
  raw.appendChild(sum);
  const pre = document.createElement('pre');
  pre.textContent = result.stdout;
  raw.appendChild(pre);
  const dl = document.createElement('a');
  dl.textContent = 'Download';
  dl.href = URL.createObjectURL(new Blob([result.stdout + '\n'], { type: 'text/plain' }));
  dl.download = 'stemloc.stk';
  raw.appendChild(dl);
  out.appendChild(raw);
}

// The two sequence names in the file name part X-Y of an alignment matrix.
function splitPairFile(part, byFilePart) {
  for (const x in byFilePart)
    if (part.startsWith(x + '-') && byFilePart[part.slice(x.length + 1)] !== undefined)
      return [byFilePart[x], byFilePart[part.slice(x.length + 1)]];
  const i = part.indexOf('-');
  return [part.slice(0, i), part.slice(i + 1)];
}

// Cells [x, y, breakBefore] of the first alignment that aligns xName with yName.
function alignmentPath(blocks, names, xName, yName) {
  for (const b of blocks) {
    let rx = null, ry = null;
    for (const row of b.rows) {
      const src = rowSource(row.name, names);
      if (src.name === xName && !rx) rx = { row, start: src.start };
      else if (src.name === yName && !ry) ry = { row, start: src.start };
    }
    if (!rx || !ry) continue;
    const path = [];
    let x = rx.start - 1, y = ry.start - 1, broken = true;
    for (let c = 0; c < rx.row.seq.length; c++) {
      const gx = isGap(rx.row.seq[c]), gy = isGap(ry.row.seq[c]);
      if (!gx && !gy) { path.push([x, y, broken]); broken = false; }
      if (!gx) x++;
      if (!gy) y++;
    }
    return path;
  }
  return null;
}

// An alignment, with basepaired columns colored.
function alignmentView(b) {
  const width = Math.max(...b.rows.map((r) => r.name.length), 8) + 2;
  const pre = document.createElement('pre');
  pre.className = 'aln';
  const line = (label, text, cls) => {
    const div = document.createElement('div');
    if (cls) div.className = cls;
    const l = document.createElement('span');
    l.className = 'label';
    l.textContent = label.padEnd(width);
    div.appendChild(l);
    for (const ch of text) {
      const s = document.createElement('span');
      s.textContent = ch;
      if ('<('.includes(ch)) s.className = 'open';
      else if ('>)'.includes(ch)) s.className = 'close';
      else if (cls === 'seq' && 'ACGUTacgut'.includes(ch)) s.className = 'b' + ch.toUpperCase().replace('T', 'U');
      div.appendChild(s);
    }
    pre.appendChild(div);
  };
  for (const row of b.rows) {
    line(row.name, row.seq, 'seq');
    if (row.ss) line('  SS', row.ss, 'ss');
  }
  if (b.psCons) line('PS_cons', b.psCons, 'cons');
  if (b.ssCons) line('SS_cons', b.ssCons, 'cons');
  for (const o of b.other) {
    const div = document.createElement('div');
    div.className = 'cons';
    div.textContent = o;
    pre.appendChild(div);
  }
  return pre;
}

// ---------------------------------------------------------------------------
// Running stemloc

let worker = null;
let started = 0;

function newWorker() {
  if (worker) worker.terminate();
  worker = new Worker('worker.js');
  worker.onmessage = onWorkerMessage;
  worker.onerror = (e) => finish(`Error: ${e.message}`);
}

function argsFromForm() {
  const args = [];
  args.push($('mode').value === 'local' ? '-l' : '-g');
  const multi = $('multi').value;
  if (multi === 'pairwise') args.push('-p');
  else if (multi === 'conservative') args.push('-con');
  else if (multi === 'ama') args.push('-ama');
  if (multi !== 'pairwise' && !$('intermediates').checked) args.push('--noshow-intermediates');
  for (const [id, opt] of [['nf', '-nf'], ['na', '-na'], ['len', '-len'], ['band', '-band'], ['mh', '-mh']]) {
    const v = $(id).value.trim();
    if (v !== '') args.push(opt, v);
  }
  if ($('posteriors').checked) args.push('-paf', 'align', '-pff', 'fold');
  const extra = $('extra').value.trim();
  if (extra) args.push(...extra.split(/\s+/));
  return args;
}

function run() {
  const input = $('input').value;
  if (!input.trim()) { $('status').textContent = 'Paste or load some sequences first.'; return; }
  if (inputNames(input).size < 2) { $('status').textContent = 'stemloc aligns two or more sequences; the input has fewer.'; return; }
  const filename = /^\s*# STOCKHOLM/.test(input) || /^\/\//m.test(input) ? 'input.stk' : 'input.fa';
  const args = argsFromForm();
  $('command').textContent = `stemloc ${args.join(' ')} ${filename}`;
  $('log').textContent = '';
  $('results').innerHTML = '';
  $('run').disabled = true;
  $('stop').disabled = false;
  $('status').textContent = 'Running…';
  started = performance.now();
  if (!worker) newWorker();
  worker.names = inputNames(input);
  worker.postMessage({ input, filename, args });
}

function finish(message) {
  $('run').disabled = false;
  $('stop').disabled = true;
  $('status').textContent = message;
}

const MAX_LOG_LINES = 2000;
let logLines = 0;
function onWorkerMessage(e) {
  const msg = e.data;
  if (msg.type === 'log') {
    if (logLines++ < MAX_LOG_LINES) $('log').textContent += msg.text + '\n';
    const last = msg.text.trim();
    if (last) $('status').textContent = `Running… ${last.slice(0, 120)}`;
  } else if (msg.type === 'done') {
    logLines = 0;
    const secs = ((performance.now() - started) / 1000).toFixed(1);
    finish(msg.status === 0 ? `Finished in ${secs} s.` : `stemloc stopped with status ${msg.status} after ${secs} s; see the log.`);
    if (msg.status !== 0) $('logbox').open = true;
    renderResults(msg, worker.names);
  } else if (msg.type === 'error') {
    logLines = 0;
    finish(`Error: ${msg.message}`);
    $('logbox').open = true;
    newWorker();
  }
}

function stop() {
  newWorker();
  finish('Stopped.');
}

// ---------------------------------------------------------------------------
// Examples and set-up

const DEFAULTS = { mode: 'global', multi: 'liberal', nf: '', na: '', len: '', band: '', mh: '', extra: '', posteriors: true };

function applyOptions(opts) {
  const o = { ...DEFAULTS, ...opts };
  for (const id of ['mode', 'multi', 'nf', 'na', 'len', 'band', 'mh', 'extra']) $(id).value = o[id];
  $('posteriors').checked = o.posteriors;
}

async function loadExample(index) {
  const ex = EXAMPLES[index];
  const resp = await fetch(`examples/${ex.file}`);
  $('input').value = await resp.text();
  applyOptions(ex.opts);
}

function init() {
  const sel = $('example');
  EXAMPLES.forEach((ex, i) => {
    const o = document.createElement('option');
    o.value = i;
    o.textContent = ex.label;
    sel.appendChild(o);
  });
  sel.addEventListener('change', () => { if (sel.value !== '') loadExample(+sel.value); });
  $('file').addEventListener('change', async (e) => {
    const f = e.target.files[0];
    if (f) { $('input').value = await f.text(); sel.value = ''; }
  });
  $('run').addEventListener('click', run);
  $('stop').addEventListener('click', stop);
  $('reset').addEventListener('click', () => applyOptions({}));
  newWorker();
  sel.value = '0';
  loadExample(0);
}

document.addEventListener('DOMContentLoaded', init);
