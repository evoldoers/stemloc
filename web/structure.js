// RNA secondary structure: parsing and drawing.
//
// Structures are strings in the notation of stemloc's Stockholm output:
// '<' and '>' (or '(' and ')') mark the two ends of a basepair, any other
// character an unpaired base.

'use strict';

const Structure = (() => {
  const OPEN = '<({[';
  const CLOSE = '>)}]';

  // Pairs of a structure string: partner[i] is the index paired with i, or -1.
  function partners(ss) {
    const partner = new Array(ss.length).fill(-1);
    const stacks = [[], [], [], []];
    for (let i = 0; i < ss.length; i++) {
      const o = OPEN.indexOf(ss[i]);
      const c = CLOSE.indexOf(ss[i]);
      // '<' and '(' both come from stemloc's single nested structure
      if (o >= 0) stacks[o < 2 ? 0 : o].push(i);
      else if (c >= 0) {
        const stack = stacks[c < 2 ? 0 : c];
        if (stack.length) {
          const j = stack.pop();
          partner[i] = j;
          partner[j] = i;
        }
      }
    }
    return partner;
  }

  // Coordinates for drawing a structure: [{x, y}] for each base, one unit
  // between neighbouring bases and between paired bases. Every loop is a
  // regular polygon with unit sides and every helix a ladder, as in the
  // layout of Bruccoleri and Heinrich (1988); the exterior loop is a
  // straight line, with its helices standing on it.
  function layout(partner) {
    const n = partner.length;
    const pos = new Array(n);

    // Places the helix that starts with pair (k, l), whose bases are at pk
    // and pl, growing in direction d (a unit vector), and everything it
    // encloses.
    function helix(k, l, pk, pl, d) {
      pos[k] = pk;
      pos[l] = pl;
      while (k + 1 < l - 1 && partner[k + 1] === l - 1) {
        k++; l--;
        pk = { x: pk.x + d.x, y: pk.y + d.y };
        pl = { x: pl.x + d.x, y: pl.y + d.y };
        pos[k] = pk;
        pos[l] = pl;
      }
      // the loop that pair (k, l) closes: its vertices are k, then its
      // unpaired bases and the two ends of each helix leaving it, in
      // sequence order, then l
      const vertices = [k];
      for (let m = k + 1; m < l; m++) {
        vertices.push(m);
        if (partner[m] > m) { vertices.push(partner[m]); m = partner[m]; }
      }
      vertices.push(l);
      const N = vertices.length;
      if (N < 3) return;
      const R = 0.5 / Math.sin(Math.PI / N);
      const h = Math.sqrt(Math.max(R * R - 0.25, 0));
      const c = { x: (pk.x + pl.x) / 2 + d.x * h, y: (pk.y + pl.y) / 2 + d.y * h };
      const a0 = Math.atan2(pk.y - c.y, pk.x - c.x);
      // step round the polygon away from l, so that l comes last
      const al = Math.atan2(pl.y - c.y, pl.x - c.x);
      let short = al - a0;
      while (short > Math.PI) short -= 2 * Math.PI;
      while (short < -Math.PI) short += 2 * Math.PI;
      const step = (short < 0 ? 1 : -1) * 2 * Math.PI / N;
      const at = (t) => ({ x: c.x + R * Math.cos(a0 + t * step), y: c.y + R * Math.sin(a0 + t * step) });
      for (let t = 1; t < N - 1; t++) {
        const m = vertices[t];
        if (partner[m] > m) {
          const pa = at(t), pb = at(t + 1);
          const mx = (pa.x + pb.x) / 2 - c.x, my = (pa.y + pb.y) / 2 - c.y;
          const len = Math.hypot(mx, my) || 1;
          helix(m, partner[m], pa, pb, { x: mx / len, y: my / len });
          t++;
        } else {
          pos[m] = at(t);
        }
      }
    }

    // the exterior loop, left to right, with helices growing upwards
    // (towards negative y). A helix is laid out in place, then moved right,
    // so that its 5' base is right of the base before it and its drawing
    // clears that of the helix before it. A run of unpaired bases goes on
    // the line, clear of any part of the helix before it that comes down to
    // the line; if the run is the 3' end and there is such a part, the run
    // hangs straight down from the last base of the helix instead.
    let lineX = 0;              // x of the next base on the line
    let clearX = -Infinity;     // right edge of the drawing so far, plus one
    let lowX = -Infinity;       // right edge of the last helix's parts near the line
    for (let i = 0; i < n; ) {
      if (partner[i] > i) {
        const j = partner[i];
        helix(i, j, { x: 0, y: 0 }, { x: 1, y: 0 }, { x: 0, y: -1 });
        let minX = Infinity, maxX = -Infinity;
        for (let m = i; m <= j; m++) { minX = Math.min(minX, pos[m].x); maxX = Math.max(maxX, pos[m].x); }
        const dx = Math.max(lineX, clearX - minX);
        lowX = -Infinity;
        for (let m = i; m <= j; m++) {
          pos[m] = { x: pos[m].x + dx, y: pos[m].y };
          if (m !== i && m !== j && pos[m].y > -1) lowX = Math.max(lowX, pos[m].x);
        }
        lineX = dx + 2;
        clearX = maxX + dx + 1;
        i = j + 1;
      } else {
        let r = i;
        while (r < n && !(partner[r] > r)) r++;
        if (r === n && i > 0 && lowX > lineX - 1.5) {
          const top = pos[i - 1];
          for (let m = i; m < r; m++) pos[m] = { x: top.x, y: top.y + (m - i + 1) };
        } else {
          let x = Math.max(lineX, lowX + 1);
          for (let m = i; m < r; m++) pos[m] = { x: x++, y: 0 };
          lineX = x;
        }
        i = r;
      }
    }
    return pos;
  }

  const BASE_COLOR = { A: '#e8a33d', C: '#4c9be8', G: '#4caf6a', U: '#e05d5d', T: '#e05d5d' };

  // Color of a basepair line: light grey for posterior probability 0, dark
  // blue for 1, mid grey if the probability is unknown.
  const PAIR_LOW = [200, 200, 200], PAIR_HIGH = [8, 48, 107];
  function pairColor(p) {
    if (p == null) return '#777';
    const t = Math.max(0, Math.min(1, p));
    return `rgb(${PAIR_LOW.map((c, i) => Math.round(c + t * (PAIR_HIGH[i] - c))).join(',')})`;
  }

  const SVG_NS = 'http://www.w3.org/2000/svg';
  function el(name, attrs, parent) {
    const e = document.createElementNS(SVG_NS, name);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }

  // An SVG drawing of sequence seq with structure ss. pairProb(i, j), if
  // given, returns the posterior probability of the pair (i, j).
  // offset is the position of seq[0] in the full sequence, for numbering.
  function draw(seq, ss, { pairProb = null, offset = 0, title = '' } = {}) {
    const partner = partners(ss);
    const pos = layout(partner).map((p) => ({ x: p.x, y: p.y }));
    const n = seq.length;
    const UNIT = 19, R = 6.5, PAD = 26;
    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (const p of pos) {
      p.x *= UNIT; p.y *= UNIT;
      minX = Math.min(minX, p.x); maxX = Math.max(maxX, p.x);
      minY = Math.min(minY, p.y); maxY = Math.max(maxY, p.y);
    }
    const w = maxX - minX + 2 * PAD, h = maxY - minY + 2 * PAD;
    // drawn at a fixed scale, so that structures can be compared; CSS
    // shrinks a drawing that is too wide for its box
    const svg = el('svg', {
      viewBox: `${minX - PAD} ${minY - PAD} ${w} ${h}`,
      width: Math.ceil(w),
      height: Math.ceil(h),
      class: 'structure',
      role: 'img',
    });
    if (title) el('title', {}, svg).textContent = title;

    // backbone
    el('polyline', {
      points: pos.map((p) => `${p.x.toFixed(1)},${p.y.toFixed(1)}`).join(' '),
      class: 'backbone',
    }, svg);

    // basepairs
    for (let i = 0; i < n; i++) {
      const j = partner[i];
      if (j > i) {
        const p = pairProb ? pairProb(i, j) : null;
        const line = el('line', {
          x1: pos[i].x, y1: pos[i].y, x2: pos[j].x, y2: pos[j].y,
          class: 'pair', stroke: pairColor(p),
        }, svg);
        const label = `${offset + i + 1} ${seq[i]} – ${offset + j + 1} ${seq[j]}` +
          (p == null ? '' : `: p = ${p.toFixed(3)}`);
        el('title', {}, line).textContent = label;
      }
    }

    // bases
    for (let i = 0; i < n; i++) {
      const base = seq[i].toUpperCase();
      const g = el('g', { class: 'base' }, svg);
      el('circle', { cx: pos[i].x, cy: pos[i].y, r: R, fill: BASE_COLOR[base] || '#bbb' }, g);
      el('text', { x: pos[i].x, y: pos[i].y }, g).textContent = seq[i];
      el('title', {}, g).textContent = `${offset + i + 1} ${seq[i]}`;
    }

    // numbering, every tenth base and the 5' end, pointing away from the structure
    for (let i = 0; i < n; i++) {
      const num = offset + i + 1;
      if (i !== 0 && num % 10 !== 0) continue;
      let dx, dy;
      if (partner[i] >= 0) {
        dx = pos[i].x - pos[partner[i]].x;
        dy = pos[i].y - pos[partner[i]].y;
      } else {
        const a = pos[Math.max(i - 1, 0)], b = pos[Math.min(i + 1, n - 1)];
        dx = pos[i].x - (a.x + b.x) / 2;
        dy = pos[i].y - (a.y + b.y) / 2;
        if (Math.hypot(dx, dy) < 1e-6) { dx = -(b.y - a.y); dy = b.x - a.x; }
      }
      const len = Math.hypot(dx, dy) || 1;
      const lx = pos[i].x + (dx / len) * 17, ly = pos[i].y + (dy / len) * 17;
      el('line', {
        x1: pos[i].x + (dx / len) * R, y1: pos[i].y + (dy / len) * R,
        x2: pos[i].x + (dx / len) * 11, y2: pos[i].y + (dy / len) * 11,
        class: 'tick',
      }, svg);
      el('text', { x: lx, y: ly, class: 'number' }, svg).textContent = i === 0 ? `5′ ${num}` : num;
    }
    return svg;
  }

  return { partners, layout, draw, pairColor };
})();
