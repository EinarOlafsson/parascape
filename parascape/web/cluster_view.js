/* The "Clusters" view -- the browser form of parascape/cluster_view.py (read its docstring for the
   method). It must give the same answers as the Python: tests/test_cluster_view.py runs both and
   compares layout (bit for bit), enrichment (p, q to 1e-9), layers, category lists and histograms.
   Any change goes into BOTH files.

   Bit-identical layout: only sorting with exact tie-breaks and +, -, *, /, sqrt (rounded the same
   by IEEE 754 everywhere) are used; angles are diamond angles, not atan2; lattice distances are
   integers. Expressions are written in the same order as in the Python.

   API (arrays may be plain arrays or typed arrays; matrices are flat, row-major clusters x values):
     cvLayout(cl, x, y)                    -> {u, v, ids, n, cx, cy, r}
     cvEnrichment(cl, known, nv)           -> {ids, n, k, Kv, K, nv, a, fold, p, q, conf}
     cvLayer(cl, enr, v, minFold, minConf, minKnown=3)       -> Int32Array of gene indices
     cvCombine(plus, minus)                -> Int32Array (in every plus layer, in no minus layer)
     cvEnrichedCategories(enr, minFold, minConf, minKnown=3) -> {count, best_fold}
     cvHistograms(enr, v, foldEdges=CV_FOLD_EDGES, confEdges=CV_CONF_EDGES) -> {fold, conf}
     cvHypergeomSf(a, K, Kv, k)            -> P(X >= a), X ~ Hypergeometric(K, Kv, k) */
/*CLUSTERVIEW-BEGIN*/
const CV_SQ3H = 0.8660254037844386, CV_GAP = 1.0;
const CV_FOLD_EDGES = Array.from({length: 17}, (_, i) => -3.0 + 0.5 * i);
const CV_CONF_EDGES = Array.from({length: 21}, (_, i) => i / 20.0);

function cvPangle(dx, dy) {
  const s = Math.abs(dx) + Math.abs(dy);
  const p = s > 0 ? dy / s : 0.0;
  return dx < 0 ? 2.0 - p : (dy < 0 ? 4.0 + p : p);
}

function cvAnchors(n) {
  const L = Math.floor(Math.sqrt(n)) + 4;   // = isqrt(n) + 4 for the integers used here
  const xs = [], ys = [], norm = [], ang = [];
  for (let j = -L; j <= L; j++) for (let i = -L; i <= L; i++) {
    const x = i + j * 0.5, y = j * CV_SQ3H;
    xs.push(x); ys.push(y); norm.push(i * i + i * j + j * j); ang.push(cvPangle(x, y));
  }
  const order = xs.map((_, k) => k);
  order.sort((a, b) => (norm[a] - norm[b]) || (ang[a] < ang[b] ? -1 : ang[a] > ang[b] ? 1 : a - b));
  const N = norm[order[n - 1]];
  const sel = [], shell = [];
  for (const k of order) { if (norm[k] < N) sel.push(k); else if (norm[k] === N) shell.push(k); }
  const r = n - sel.length, m = shell.length;
  for (let k = 0; k < r; k++) sel.push(shell[Math.floor(k * m / r)]);
  return {x: sel.map(k => xs[k]), y: sel.map(k => ys[k]), N};
}

function cvKdMatch(G, A, gx, gy, ax, ay, out) {
  // G: gene indices (global), A: anchor ordinals; gx/gy indexed by gene, ax/ay by anchor.
  const n = G.length;
  if (n === 1) { out.set(G[0], A[0]); return; }
  let amin = Infinity, amax = -Infinity, bmin = Infinity, bmax = -Infinity;
  for (const a of A) { if (ax[a] < amin) amin = ax[a]; if (ax[a] > amax) amax = ax[a];
    if (ay[a] < bmin) bmin = ay[a]; if (ay[a] > bmax) bmax = ay[a]; }
  const ex = amax - amin, ey = bmax - bmin;
  const [p1, p2, q1, q2] = ey > ex ? [gy, gx, ay, ax] : [gx, gy, ax, ay];
  const cmp = (P, Q) => (a, b) => P[a] < P[b] ? -1 : P[a] > P[b] ? 1 : Q[a] < Q[b] ? -1 : Q[a] > Q[b] ? 1 : a - b;
  const go = G.slice().sort(cmp(p1, p2)), ao = A.slice().sort(cmp(q1, q2));
  const h = n >> 1;
  cvKdMatch(go.slice(0, h), ao.slice(0, h), gx, gy, ax, ay, out);
  cvKdMatch(go.slice(h), ao.slice(h), gx, gy, ax, ay, out);
}

function cvPack(P) {
  const k = P.length, cx = new Float64Array(k), cy = new Float64Array(k);
  for (let t = 1; t < k; t++) {
    const r = P[t];
    if (t === 1) { cx[1] = P[0] + r; continue; }
    let best = Infinity, bx_ = 0, by_ = 0;
    for (let I = 0; I < t; I++) for (let J = I + 1; J < t; J++) {
      const da = P[I] + r, db = P[J] + r;
      const ex = cx[J] - cx[I], ey = cy[J] - cy[I];
      const d = Math.sqrt(ex * ex + ey * ey);
      if (!(d > 0 && d <= da + db && d >= Math.abs(da - db))) continue;
      const a = (da * da - db * db + d * d) / (2 * d);
      const h2 = da * da - a * a;
      if (!(h2 >= 0)) continue;
      const hh = Math.sqrt(h2), ux = ex / d, uy = ey / d;
      const bx = cx[I] + a * ux, by = cy[I] + a * uy;
      const cand = [[bx - hh * uy, by + hh * ux], [bx + hh * uy, by - hh * ux]];
      for (const [qx, qy] of cand) {
        let free = true;
        for (let s = 0; s < t; s++) {
          const ddx = qx - cx[s], ddy = qy - cy[s], rr = r + P[s];
          if (!(ddx * ddx + ddy * ddy >= rr * rr * (1 - 1e-9))) { free = false; break; }
        }
        if (!free) continue;
        const dist = qx * qx + qy * qy;
        if (dist < best) { best = dist; bx_ = qx; by_ = qy; }
      }
    }
    if (best < Infinity) { cx[t] = bx_; cy[t] = by_; }
    else {
      let ext = -Infinity;
      for (let s = 0; s < t; s++) ext = Math.max(ext, Math.sqrt(cx[s] * cx[s] + cy[s] * cy[s]) + P[s]);
      cx[t] = ext + r; cy[t] = 0.0;
    }
  }
  return {cx, cy};
}

function cvLayout(cl, x, y) {
  const G = cl.length, u = new Float64Array(G).fill(NaN), v = new Float64Array(G).fill(NaN);
  const groups = new Map();
  for (let g = 0; g < G; g++) {
    if (cl[g] < 0 || !Number.isFinite(x[g]) || !Number.isFinite(y[g])) continue;
    if (!groups.has(cl[g])) groups.set(cl[g], []);
    groups.get(cl[g]).push(g);
  }
  const ids = Int32Array.from([...groups.keys()].sort((a, b) => a - b)), C = ids.length;
  const out = {u, v, ids, n: new Int32Array(C), cx: new Float64Array(C), cy: new Float64Array(C),
               r: new Float64Array(C)};
  if (!C) return out;
  const offs = [];
  for (let c = 0; c < C; c++) {
    const idx = groups.get(ids[c]), n = idx.length, A = cvAnchors(n);
    const m = new Map();
    cvKdMatch(idx, Array.from({length: n}, (_, k) => k), x, y, A.x, A.y, m);
    offs.push(idx.map(g => m.get(g)).map(a => [A.x[a], A.y[a]]));
    out.n[c] = n;
    out.r[c] = Math.max(Math.sqrt(n * CV_SQ3H / Math.PI), Math.sqrt(A.N));
  }
  const order = Array.from({length: C}, (_, c) => c).sort((a, b) => (out.n[b] - out.n[a]) || (ids[a] - ids[b]));
  const pk = cvPack(order.map(c => out.r[c] + 0.5 + CV_GAP / 2));
  order.forEach((c, t) => { out.cx[c] = pk.cx[t]; out.cy[c] = pk.cy[t]; });
  for (let c = 0; c < C; c++) {
    const idx = groups.get(ids[c]);
    idx.forEach((g, k) => { u[g] = out.cx[c] + offs[c][k][0]; v[g] = out.cy[c] + offs[c][k][1]; });
  }
  return out;
}

const cvLogFactCache = [];
function cvLogFact(n) {
  if (cvLogFactCache[n] !== undefined) return cvLogFactCache[n];
  let r;
  if (n <= 18) { let p = 1; for (let i = 2; i <= n; i++) p *= i; r = Math.log(p); }
  else {        // Stirling series for lgamma(n + 1); truncation error < 2e-15 for n >= 19
    const z = n + 1, z2 = z * z;
    r = (z - 0.5) * Math.log(z) - z + 0.9189385332046728
      + (1 / 12 - (1 / 360 - (1 / 1260 - 1 / (1680 * z2)) / z2) / z2) / z;
  }
  cvLogFactCache[n] = r;
  return r;
}
function cvLogChoose(n, k) { return cvLogFact(n) - cvLogFact(k) - cvLogFact(n - k); }

function cvHypergeomSf(a, K, Kv, k) {
  // P(X >= a) for X ~ Hypergeometric(population K, successes Kv, draws k); = scipy hypergeom.sf(a-1, K, Kv, k)
  const lo = Math.max(0, k - (K - Kv)), hi = Math.min(k, Kv);
  if (a <= lo) return 1.0;
  if (a > hi) return 0.0;
  const lpmf = x => cvLogChoose(Kv, x) + cvLogChoose(K - Kv, k - x) - cvLogChoose(K, k);
  const mode = Math.floor((k + 1) * (Kv + 1) / (K + 2));
  if (a > mode) {             // upper tail directly, terms falling from x = a
    let t = Math.exp(lpmf(a)), s = 0;
    for (let x = a; x <= hi; x++) {
      s += t;
      if (t < 1e-18 * s) break;
      t *= (Kv - x) * (k - x) / ((x + 1) * (K - Kv - k + x + 1));
    }
    return Math.min(1, s);
  }
  let t = Math.exp(lpmf(a - 1)), s = 0;   // 1 - lower tail, terms falling from x = a - 1
  for (let x = a - 1; x >= lo; x--) {
    s += t;
    if (t < 1e-18 * s) break;
    t *= x * (K - Kv - k + x) / ((Kv - x + 1) * (k - x + 1));
  }
  return Math.min(1, Math.max(0, 1 - s));
}

function cvEnrichment(cl, known, nv) {
  const G = cl.length;
  const ids = Int32Array.from([...new Set(Array.from(cl).filter(c => c >= 0))].sort((a, b) => a - b));
  const C = ids.length, pos = new Map(Array.from(ids, (c, i) => [c, i]));
  const n = new Int32Array(C), k = new Int32Array(C), Kv = new Int32Array(nv), a = new Int32Array(C * nv);
  for (let g = 0; g < G; g++) {
    if (cl[g] < 0) continue;
    const c = pos.get(cl[g]); n[c]++;
    if (known[g] >= 0 && known[g] < nv) { k[c]++; a[c * nv + known[g]]++; Kv[known[g]]++; }
  }
  let K = 0; for (let c = 0; c < C; c++) K += k[c];
  const fold = new Float64Array(C * nv), p = new Float64Array(C * nv).fill(1), q = new Float64Array(C * nv).fill(1);
  const tested = [];
  for (let c = 0; c < C; c++) for (let v = 0; v < nv; v++) {
    if (!(k[c] > 0 && Kv[v] > 0)) continue;
    const i = c * nv + v;
    tested.push(i);
    fold[i] = (a[i] / k[c]) / (Kv[v] / K);
    p[i] = Math.min(1, Math.max(0, cvHypergeomSf(a[i], K, Kv[v], k[c])));
  }
  const m = tested.length;   // Benjamini-Hochberg over the tested pairs
  if (m) {
    const o = tested.slice().sort((x, y) => p[x] - p[y]);   // stable, like numpy kind="stable"
    const qs = o.map((i, r) => p[i] * m / (r + 1));
    for (let r = m - 2; r >= 0; r--) qs[r] = Math.min(qs[r], qs[r + 1]);
    o.forEach((i, r) => { q[i] = Math.min(qs[r], 1.0); });
  }
  const conf = q.map(x => 1.0 - x);
  return {ids, n, k, Kv, K, nv, a, fold, p, q, conf};
}

function cvPassing(enr, v, minFold, minConf, minKnown) {
  const out = [];
  for (let c = 0; c < enr.ids.length; c++) {
    const i = c * enr.nv + v;
    if (enr.fold[i] >= minFold && enr.conf[i] >= minConf && enr.k[c] >= minKnown) out.push(c);
  }
  return out;
}

function cvLayer(cl, enr, v, minFold, minConf, minKnown = 3) {
  const ok = new Set(cvPassing(enr, v, minFold, minConf, minKnown).map(c => enr.ids[c]));
  const out = [];
  for (let g = 0; g < cl.length; g++) if (cl[g] >= 0 && ok.has(cl[g])) out.push(g);
  return Int32Array.from(out);
}

function cvCombine(plus, minus = []) {
  if (!plus.length) return new Int32Array(0);
  let s = new Set(plus[0]);
  for (const L of plus.slice(1)) { const t = new Set(L); s = new Set([...s].filter(g => t.has(g))); }
  for (const L of minus) for (const g of L) s.delete(g);
  return Int32Array.from([...s].sort((a, b) => a - b));
}

function cvEnrichedCategories(enr, minFold, minConf, minKnown = 3) {
  const count = new Int32Array(enr.nv), best = new Float64Array(enr.nv);
  for (let v = 0; v < enr.nv; v++) {
    const ok = cvPassing(enr, v, minFold, minConf, minKnown);
    count[v] = ok.length;
    for (const c of ok) best[v] = Math.max(best[v], enr.fold[c * enr.nv + v]);
  }
  return {count, best_fold: best};
}

function cvBin(vals, edges) {
  const nb = edges.length - 1, h = new Int32Array(nb);
  for (let x of vals) {
    x = Math.min(edges[nb], Math.max(edges[0], x));
    let b = -1; for (let e = 0; e <= nb; e++) if (edges[e] <= x) b = e;   // searchsorted, side="right", - 1
    h[Math.min(nb - 1, Math.max(0, b))]++;
  }
  return h;
}

function cvHistograms(enr, v, foldEdges = CV_FOLD_EDGES, confEdges = CV_CONF_EDGES) {
  const lf = [], cf = [];
  for (let c = 0; c < enr.ids.length; c++) {
    if (!(enr.k[c] > 0)) continue;
    const f = enr.fold[c * enr.nv + v];
    lf.push(f > 0 ? Math.log2(f) : -Infinity);
    cf.push(enr.conf[c * enr.nv + v]);
  }
  return {fold: cvBin(lf, foldEdges), conf: cvBin(cf, confEdges)};
}
/*CLUSTERVIEW-END*/
if (typeof module !== "undefined") module.exports = {cvLayout, cvEnrichment, cvLayer, cvCombine,
  cvEnrichedCategories, cvHistograms, cvHypergeomSf, cvAnchors, CV_FOLD_EDGES, CV_CONF_EDGES};
