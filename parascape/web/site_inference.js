/* Label inference from a clustering -- the browser form of parascape/site_inference.py.
   It must give the same calls and confidences as the Python (tests/test_site_inference_js.py
   runs both on the real data and compares them gene by gene). Any change goes into BOTH files.
   known: Int32Array/array of value index per gene (-1 unknown); nv: number of values;
   cl: cluster per gene (-1 none). Returns {inf: Int32Array, conf: Float64Array (NaN), status}. */
/*INFER-BEGIN*/
function siIsotonic(x, y) {
  // sklearn IsotonicRegression(y_min=0, y_max=1, increasing=True, out_of_bounds="clip"):
  // sort by (x, y), average y over equal x (weights = counts), weighted PAV, clip, linear interpolation.
  const n = x.length, o = Array.from({length: n}, (_, i) => i);
  o.sort((a, b) => x[a] - x[b] || y[a] - y[b]);
  const ux = [], uy = [], uw = [];
  for (const i of o) {
    const k = ux.length - 1;
    if (k >= 0 && ux[k] === x[i]) { uy[k] += y[i]; uw[k] += 1; }
    else { ux.push(x[i]); uy.push(y[i]); uw.push(1); }
  }
  for (let k = 0; k < uy.length; k++) uy[k] /= uw[k];
  // pool adjacent violators, weighted
  const bv = [], bw = [], bn = [];
  for (let k = 0; k < uy.length; k++) {
    bv.push(uy[k]); bw.push(uw[k]); bn.push(1);
    while (bv.length > 1 && bv[bv.length - 2] > bv[bv.length - 1]) {
      const w = bw[bw.length - 2] + bw[bw.length - 1];
      const v = (bv[bv.length - 2] * bw[bw.length - 2] + bv[bv.length - 1] * bw[bw.length - 1]) / w;
      const c = bn[bn.length - 2] + bn[bn.length - 1];
      bv.splice(-2, 2, v); bw.splice(-2, 2, w); bn.splice(-2, 2, c);
    }
  }
  const fy = [];
  for (let b = 0; b < bv.length; b++) for (let j = 0; j < bn[b]; j++) fy.push(Math.min(1, Math.max(0, bv[b])));
  const x0 = ux[0], x1 = ux[ux.length - 1];
  return function (t) {
    t = Math.min(x1, Math.max(x0, t));
    if (ux.length === 1) return fy[0];
    let lo = 0, hi = ux.length - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (ux[m] <= t) lo = m; else hi = m; }
    if (t <= ux[lo]) return fy[lo];
    if (t >= ux[hi]) return fy[hi];
    return fy[lo] + (fy[hi] - fy[lo]) * (t - ux[lo]) / (ux[hi] - ux[lo]);
  };
}
function siInfer(cl, known, nv, opt) {
  opt = opt || {};
  const minKnown = opt.min_known ?? 3, minCal = opt.min_calibration ?? 20, enrich = opt.enrich ?? 3.0;
  const n = cl.length, inf = new Int32Array(n).fill(-1), conf = new Float64Array(n).fill(NaN);
  const out = {inf, conf, status: "no inference", hidden_calls: 0, hidden_right: 0};
  if (nv === 0) return out;
  const ids = [...new Set(Array.from(cl).filter(c => c >= 0))].sort((a, b) => a - b);
  if (!ids.length) return out;
  const pos = new Map(ids.map((c, i) => [c, i])), m = ids.length;
  const ci = new Int32Array(n); for (let i = 0; i < n; i++) ci[i] = cl[i] >= 0 ? pos.get(cl[i]) : -1;
  if (nv === 1) {
    const P = new Float64Array(m), N = new Float64Array(m);
    for (let i = 0; i < n; i++) if (ci[i] >= 0) { N[ci[i]]++; if (known[i] === 0) P[ci[i]]++; }
    const xs = [], ys = [];
    for (let i = 0; i < n; i++) { if (ci[i] < 0) continue; const d = N[ci[i]] - 1; if (d <= 0) continue;
      const p = known[i] === 0 ? 1 : 0; xs.push((P[ci[i]] - p) / d); ys.push(p); }
    let rs = 0; for (const v of ys) rs += v;
    out.hidden_calls = xs.length; out.hidden_right = rs;
    if (rs < minCal) { out.status = "fewer than " + minCal + " known positives in clusters"; return out; }
    const base = rs / ys.length, iso = siIsotonic(xs, ys);
    for (let i = 0; i < n; i++) { if (ci[i] < 0 || known[i] >= 0) continue; const s = P[ci[i]] / N[ci[i]];
      if (s >= enrich * base) { inf[i] = 0; conf[i] = iso(s); } }
    out.status = "calibrated (positive-only)"; out.base_rate = base; return out;
  }
  const C = new Int32Array(m * nv), tot = new Int32Array(m);
  for (let i = 0; i < n; i++) if (ci[i] >= 0 && known[i] >= 0) { C[ci[i] * nv + known[i]]++; tot[ci[i]]++; }
  const xs = [], ys = [];
  for (let i = 0; i < n; i++) {
    if (ci[i] < 0 || known[i] < 0) continue;
    const r = ci[i] * nv, tl = tot[ci[i]] - 1; if (tl < minKnown) continue;
    let best = -1, arg = 0;
    for (let v = 0; v < nv; v++) { const c = C[r + v] - (v === known[i] ? 1 : 0); if (c > best) { best = c; arg = v; } }
    xs.push(best / tl); ys.push(arg === known[i] ? 1 : 0);
  }
  out.hidden_calls = xs.length; out.hidden_right = ys.reduce((a, b) => a + b, 0);
  if (xs.length < minCal) { out.status = "fewer than " + minCal + " hidden-gene calls"; return out; }
  const iso = siIsotonic(xs, ys);
  for (let i = 0; i < n; i++) {
    if (ci[i] < 0 || known[i] >= 0 || tot[ci[i]] < minKnown) continue;
    const r = ci[i] * nv; let best = -1, arg = 0;
    for (let v = 0; v < nv; v++) if (C[r + v] > best) { best = C[r + v]; arg = v; }
    inf[i] = arg; conf[i] = iso(best / tot[ci[i]]);
  }
  out.status = "calibrated"; out.base_accuracy = out.hidden_right / xs.length; return out;
}
/*INFER-END*/
if (typeof module !== "undefined") module.exports = {siInfer, siIsotonic};
