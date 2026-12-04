/* Browser form of parascape/gene_set_search.py: where does a set of genes sit most tightly together?
   tests/test_gene_set_search.py holds it equal to the Python. Any change goes into BOTH files. */
function gsRefPairs(n, k) {
  k = k || 5000; const out = [];
  for (let i = 0; i < k; i++) { const a = Number((BigInt(i) * 104729n) % BigInt(n)), b = Number((BigInt(i) * 1299709n + 7n) % BigInt(n));
    if (a !== b) out.push([a, b]); }
  return out;
}
function gsMedian(v) { if (!v.length) return NaN; const s = Float64Array.from(v).sort(), m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; }
const gsRefCache = new Map();
function gsMapSpread(x, y, idx) {
  const p = idx.filter(i => x[i] != null && y[i] != null && isFinite(x[i]) && isFinite(y[i]));
  if (p.length < 3) return {placed: p.length, spread: null};
  const d = [];
  for (let i = 0; i < p.length; i++) for (let j = i + 1; j < p.length; j++) d.push(Math.hypot(x[p[i]] - x[p[j]], y[p[i]] - y[p[j]]));
  if (!gsRefCache.has(x.length)) gsRefCache.set(x.length, gsRefPairs(x.length));
  const dr = [];
  for (const [a, b] of gsRefCache.get(x.length)) {
    if (x[a] == null || x[b] == null || !isFinite(x[a]) || !isFinite(x[b])) continue;
    dr.push(Math.hypot(x[a] - x[b], y[a] - y[b]));
  }
  return {placed: p.length, spread: gsMedian(d) / gsMedian(dr)};
}
function gsClusteringTogether(cl, idx) {
  const n = idx.length;
  if (n < 2) return {placed: idx.filter(i => cl[i] >= 0).length, together: null, chance: null, fold: null};
  const cnt = new Map(); let placed = 0;
  for (const i of idx) if (cl[i] >= 0) { placed++; cnt.set(cl[i], (cnt.get(cl[i]) || 0) + 1); }
  let same = 0; for (const k of cnt.values()) same += k * (k - 1) / 2;
  const sz = new Map(); for (let i = 0; i < cl.length; i++) if (cl[i] >= 0) sz.set(cl[i], (sz.get(cl[i]) || 0) + 1);
  let N = 0, s2 = 0; for (const k of sz.values()) { N += k; s2 += k * (k - 1); }
  const chance = N > 1 ? s2 / (N * (N - 1)) : NaN, together = same / (n * (n - 1) / 2);
  return {placed, together, chance, fold: chance > 0 ? together / chance : null};
}
if (typeof module !== "undefined") module.exports = {gsRefPairs, gsMapSpread, gsClusteringTogether, gsMedian};
