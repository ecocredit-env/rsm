// Automated tests for the RSM Studio statistics engine.
// Run with:  npm test   (Node.js 18 or newer; no dependencies)
//
// Reference values come from validation/reference/*.json, generated independently
// with statsmodels and SciPy by validation/generate_reference.py, and from
// published results (textbook CCD example and a Design-Expert ANOVA table).

const test = require('node:test');
const assert = require('node:assert/strict');
const path = require('node:path');
const RSM = require('../engine.js');

const ref = f => require(path.join(__dirname, '..', 'validation', 'reference', f));
const REL = 1e-7; // relative tolerance against statsmodels/SciPy

function close(actual, expected, tol = REL, label = '') {
  if (expected === null || expected === undefined) {
    assert.ok(actual === null || actual === undefined || !Number.isFinite(actual), `${label}: expected not estimable, got ${actual}`);
    return;
  }
  const err = Math.abs(actual - expected), scale = Math.max(1, Math.abs(expected));
  assert.ok(err <= tol * scale, `${label}: expected ${expected}, got ${actual} (diff ${err.toExponential(2)})`);
}
const closeArr = (a, e, tol, label) => { assert.equal(a.length, e.length, `${label}: length`); e.forEach((v, i) => close(a[i], v, tol, `${label}[${i}]`)); };

// Compare a full engine fit with a statsmodels reference fit.
function checkFit(f, r, label) {
  assert.ok(f, `${label}: fit returned null`);
  assert.equal(f.p, r.p, `${label}: number of terms`);
  assert.equal(f.dfE, r.dfE, `${label}: residual df`);
  closeArr(f.coef.map(c => c.b), r.coef, REL, `${label} coefficients`);
  closeArr(f.coef.map(c => c.se), r.se, REL, `${label} standard errors`);
  closeArr(f.coef.map(c => c.t), r.t, REL, `${label} t-values`);
  closeArr(f.coef.map(c => c.p), r.pvalue, 1e-6, `${label} coefficient p-values`);
  closeArr(f.coef.map(c => c.ss), r.ss_typeIII, 1e-6, `${label} Type III SS`);
  f.coef.forEach((c, j) => { if (j > 0) close(c.vif, r.vif[j], 1e-6, `${label} VIF[${j}]`); });
  for (const k of ['SST', 'SSE', 'SSM', 'MSE', 'fM', 'R2', 'adjR2', 'PRESS', 'predR2', 'sd', 'mean', 'cv', 'adeq', 'SSpe', 'SSLOF'])
    close(f[k], r[k], 1e-6, `${label} ${k}`);
  close(f.pM, r.pM, 1e-6, `${label} model p`);
  assert.equal(f.dfpe, r.dfpe, `${label} pure-error df`);
  assert.equal(f.dfLOF, r.dfLOF, `${label} lack-of-fit df`);
  close(f.fLOF, r.fLOF, 1e-6, `${label} lack-of-fit F`);
  close(f.pLOF, r.pLOF, 1e-6, `${label} lack-of-fit p`);
  closeArr(f.yhat, r.yhat, REL, `${label} fitted values`);
  closeArr(f.h, r.leverage, 1e-6, `${label} leverage`);
  closeArr(f.stud, r.stud, 1e-6, `${label} studentised residuals`);
  closeArr(f.cooks, r.cooks, 1e-6, `${label} Cook's distance`);
  // 95% confidence intervals for coefficients
  const tc = RSM.tInv(0.05, f.dfE);
  closeArr(f.coef.map(c => c.b - tc * c.se), r.ci_low, 1e-6, `${label} CI low`);
  closeArr(f.coef.map(c => c.b + tc * c.se), r.ci_high, 1e-6, `${label} CI high`);
}

// ---------------------------------------------------------------- distributions
test('distributions: F upper-tail probabilities match SciPy', () => {
  for (const r of ref('distributions.json').F) close(RSM.fP(r.F, r.d1, r.d2), r.p, 1e-8, `F(${r.F};${r.d1},${r.d2})`);
});
test('distributions: two-sided t probabilities match SciPy', () => {
  for (const r of ref('distributions.json').t) close(RSM.tP(r.t, r.df), r.p, 1e-8, `t(${r.t};${r.df})`);
});
test('distributions: inverse t (critical values) match SciPy', () => {
  for (const r of ref('distributions.json').tinv) close(RSM.tInv(r.p, r.df), r.t, 1e-7, `tinv(${r.p};${r.df})`);
});
test('distributions: inverse normal matches SciPy', () => {
  for (const r of ref('distributions.json').norm) close(RSM.normInv(r.p), r.z, 1e-8, `z(${r.p})`);
});

// ---------------------------------------------------------------- designs
test('designs: CCD run counts and axial distance', () => {
  for (const k of [2, 3, 4, 5]) {
    const d = RSM.design('ccd', k, 5, 'rotatable');
    assert.equal(d.length, 2 ** k + 2 * k + 5, `CCD k=${k} runs`);
    const ax = d.filter(r => r.type === 'Axial');
    assert.equal(ax.length, 2 * k);
    ax.forEach(r => close(Math.max(...r.x.map(Math.abs)), Math.pow(2 ** k, 0.25), 1e-12, 'rotatable alpha'));
    assert.equal(d.filter(r => r.type === 'Centre').length, 5);
  }
  const fc = RSM.design('ccd', 3, 6, 'face');
  assert.ok(fc.filter(r => r.type === 'Axial').every(r => Math.max(...r.x.map(Math.abs)) === 1), 'face-centred alpha = 1');
});
test('designs: Box-Behnken run counts and structure', () => {
  const expected = { 3: 12, 4: 24, 5: 40, 6: 60 };
  for (const [k, n] of Object.entries(expected)) {
    const d = RSM.design('bbd', +k, 3);
    assert.equal(d.length, n + 3, `BBD k=${k}`);
    d.filter(r => r.type === 'Edge').forEach(r => {
      assert.equal(r.x.filter(v => v === 0).length, +k - 2, 'two non-zero factors per edge run');
      assert.ok(r.x.every(v => [-1, 0, 1].includes(v)));
    });
  }
});
test('designs: Box-Behnken standard order matches the briquette study table', () => {
  const d = RSM.design('bbd', 3, 3);
  const X = ref('briquette_bbd.json').X;
  d.forEach((r, i) => r.x.forEach((v, j) => close(v, X[i][j], 1e-12, `run ${i + 1}`)));
});
test('designs: factorial designs', () => {
  assert.equal(RSM.design('ff2', 4, 0).length, 16);
  assert.equal(RSM.design('ff3', 3, 1).length, 27);
  const corners = RSM.design('ff2', 3, 0).map(r => r.x.join());
  assert.equal(new Set(corners).size, 8, 'all 2^3 combinations distinct');
});

// ---------------------------------------------------------------- model terms
test('terms: counts for linear, 2FI, quadratic and cubic models', () => {
  for (const k of [2, 3, 4, 5]) {
    assert.equal(RSM.terms(k, 1).length, 1 + k);
    assert.equal(RSM.terms(k, 2).length, 1 + k + k * (k - 1) / 2);
    assert.equal(RSM.terms(k, 3).length, (k + 1) * (k + 2) / 2);
  }
  assert.equal(RSM.terms(3, 4).length, 20, 'full cubic in 3 factors');
});

// ---------------------------------------------------------------- fitting against statsmodels
test('fit: textbook CCD, quadratic model, all statistics match statsmodels', () => {
  const r = ref('montgomery_ccd.json');
  checkFit(RSM.fit(r.X, r.y, RSM.terms(2, 3)), r.quadratic, 'Montgomery quadratic');
});
test('fit: textbook CCD, linear model, all statistics match statsmodels', () => {
  const r = ref('montgomery_ccd.json');
  checkFit(RSM.fit(r.X, r.y, RSM.terms(2, 1)), r.linear, 'Montgomery linear');
});
test('fit: synthetic rotatable CCD (3 factors), quadratic and 2FI models', () => {
  const r = ref('synthetic_ccd3.json');
  checkFit(RSM.fit(r.X, r.y, RSM.terms(3, 3)), r.quadratic, 'synthetic quadratic');
  checkFit(RSM.fit(r.X, r.y, RSM.terms(3, 2)), r.twofi, 'synthetic 2FI');
});
test('fit: briquette Box-Behnken, all six responses, quadratic models', () => {
  const r = ref('briquette_bbd.json');
  for (const [name, v] of Object.entries(r.responses)) checkFit(RSM.fit(r.X, v.y, RSM.terms(3, 3)), v.quadratic, name);
});
test('fit summary: sequential F-tests match nested-model ANOVA', () => {
  const sets = [['montgomery_ccd.json', null], ['synthetic_ccd3.json', null]];
  for (const [file] of sets) {
    const r = ref(file), k = r.X[0].length, fs = RSM.fitSummary(r.X, r.y, k);
    r.sequential.forEach((s, i) => {
      assert.equal(fs.rows[i].name, s.model);
      close(fs.rows[i].seqF, s.F, 1e-6, `${file} ${s.model} sequential F`);
      close(fs.rows[i].seqP, s.p, 1e-6, `${file} ${s.model} sequential p`);
    });
    assert.equal(fs.suggested, 'Quadratic', `${file}: suggested model`);
  }
});

// ---------------------------------------------------------------- confirmation runs (prediction intervals)
test('prediction and confidence intervals match statsmodels, inside and outside the design', () => {
  const r = ref('montgomery_ccd.json'), f = RSM.fit(r.X, r.y, RSM.terms(2, 3)), P = r.quadratic.prediction;
  P.points.forEach((x, i) => {
    const iv = f.interval(x, 0.05);
    close(iv.fit, P.mean[i], 1e-9, `fit at ${x}`);
    close(iv.lo, P.obs_lo[i], 1e-7, `95% PI low at ${x}`);
    close(iv.hi, P.obs_hi[i], 1e-7, `95% PI high at ${x}`);
    close(iv.loMean, P.mean_lo[i], 1e-7, `95% CI low at ${x}`);
    close(iv.hiMean, P.mean_hi[i], 1e-7, `95% CI high at ${x}`);
  });
  // an extrapolated point has a higher leverage than every design point
  const hMax = Math.max(...f.h);
  assert.ok(f.interval([-3, 0.5]).h0 > hMax && f.interval([0, 0]).h0 <= hMax);
});

// ---------------------------------------------------------------- published results
test('published: textbook CCD coefficients (79.94, 0.995, 0.515, 0.25, -1.376, -1.001)', () => {
  const r = ref('montgomery_ccd.json'), f = RSM.fit(r.X, r.y, RSM.terms(2, 3));
  const pub = [79.94, 0.995, 0.515, 0.25, -1.376, -1.001];
  f.coef.forEach((c, i) => assert.ok(Math.abs(c.b - pub[i]) < 0.0006, `coefficient ${i}: ${c.b} vs published ${pub[i]}`));
});
test('published: Design-Expert ANOVA summary for the briquette study (4 responses)', () => {
  // Values as printed in the published table (model F, lack-of-fit F and p, R2, adjusted R2).
  const pub = {
    'Moisture content (%)': [121.85, 0.5436, 0.6990, 0.9955, 0.9873],
    'Ash content (%)': [425.23, 0.4132, 0.7633, 0.9987, 0.9963],
    'Fixed carbon (%)': [833.14, 1.22, 0.4796, 0.9993, 0.9981],
    'Calorific value (cal/g)': [138.60, 1.2000, 0.4850, 0.9960, 0.9888],
  };
  const r = ref('briquette_bbd.json');
  for (const [name, [F, lofF, lofP, R2, adj]] of Object.entries(pub)) {
    const f = RSM.fit(r.X, r.responses[name].y, RSM.terms(3, 3));
    assert.ok(Math.abs(f.fM - F) < 0.006, `${name} model F ${f.fM} vs ${F}`);
    assert.ok(Math.abs(f.fLOF - lofF) < 0.006, `${name} LOF F ${f.fLOF} vs ${lofF}`);
    assert.ok(Math.abs(f.pLOF - lofP) < 0.00011, `${name} LOF p ${f.pLOF} vs ${lofP}`);
    assert.ok(Math.abs(f.R2 - R2) < 0.00006, `${name} R2`);
    assert.ok(Math.abs(f.adjR2 - adj) < 0.00006, `${name} adjusted R2`);
    assert.ok(f.pM < 0.0001, `${name} model p < 0.0001`);
  }
});

// ---------------------------------------------------------------- incomplete data and aliasing
test('aliasing: incomplete CCD keeps only estimable terms, in hierarchical order', () => {
  // Pyrolysis CCD with 11 of 20 runs done: 6 distinct design points.
  const X = [[-1, -1, -1], [1, -1, -1], [-1, 1, -1], [1, 1, 1], [0, 1, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]];
  const y = [62.19, 39.83, 67.13, 28.96, 57.875, 42.19, 43.15, 41.89, 42.64, 42.002, 43.07];
  const f = RSM.fit(X, y, RSM.terms(3, 3));
  assert.equal(f.p, 6, 'six estimable terms for six distinct points');
  assert.equal(f.p + f.aliased.length, 10);
  assert.deepEqual(f.keep.map(e => RSM.tname(e)), ['Intercept', 'A', 'B', 'C', 'AB', 'AC']);
  assert.equal(f.dfE, 5);
  assert.equal(f.dfLOF, 0, 'saturated on distinct points: no lack-of-fit df');
  assert.ok(f.yhat.every((v, i) => i < 5 ? Math.abs(v - y[i]) < 1e-9 : true), 'passes through non-replicated points');
});
test('aliasing: too few points returns a smaller model, never a singular fit', () => {
  const f = RSM.fit([[-1, -1], [1, 1], [0, 0]], [1, 2, 3], RSM.terms(2, 3));
  assert.ok(f && f.p <= 3);
});

// ---------------------------------------------------------------- backward elimination
test('backward elimination keeps model hierarchy', () => {
  const r = ref('synthetic_ccd3.json');
  const f = RSM.reduce(r.X, r.y, RSM.terms(3, 3), 0.1);
  for (const e of f.keep) {
    if (RSM.tdeg(e) < 2) continue;
    // every parent of a kept higher-order term must also be kept
    e.forEach((v, i) => { if (v) { const parent = e.slice(); parent[i]--; if (RSM.tdeg(parent) > 0) assert.ok(f.keep.some(k => k.join() === parent.join()), `parent ${RSM.tname(parent)} of ${RSM.tname(e)} kept`); } });
  }
  f.coef.forEach(c => { if (RSM.tdeg(c.e) > 0 && !f.keep.some(k => k !== c.e && k.every((v, i) => v >= c.e[i]) && RSM.tdeg(k) > RSM.tdeg(c.e))) assert.ok(c.p <= 0.1, `${RSM.tname(c.e)} p=${c.p}`); });
});

// ---------------------------------------------------------------- equations in actual units
test('coded to actual equation conversion gives identical predictions', () => {
  const r = ref('synthetic_ccd3.json'), f = RSM.fit(r.X, r.y, RSM.terms(3, 3));
  const m = [400, 15, 82.5], h = [100, 5, 37.5];
  const act = RSM.toActual(f.keep, f.beta, m, h);
  const evalA = x => act.reduce((s, t) => s + t.c * t.e.reduce((p, v, i) => p * x[i] ** v, 1), 0);
  for (const c of [[0, 0, 0], [1, -1, 0.5], [-1.5, 0.3, 1.2], [0.7, 0.7, -0.7]]) {
    const xa = c.map((v, i) => m[i] + v * h[i]);
    close(evalA(xa), f.predict(c), 1e-9, `point ${c}`);
  }
});

// ---------------------------------------------------------------- desirability and optimisation
test('desirability functions (Derringer-Suich)', () => {
  close(RSM.dOne(5, { goal: 'max', lo: 0, hi: 10 }), 0.5);
  close(RSM.dOne(5, { goal: 'max', lo: 0, hi: 10, w: 2 }), 0.25);
  close(RSM.dOne(12, { goal: 'max', lo: 0, hi: 10 }), 1);
  close(RSM.dOne(-1, { goal: 'max', lo: 0, hi: 10 }), 0);
  close(RSM.dOne(2.5, { goal: 'min', lo: 0, hi: 10 }), 0.75);
  close(RSM.dOne(7, { goal: 'target', lo: 0, hi: 10, target: 5 }), 0.6);
  close(RSM.dOne(4, { goal: 'target', lo: 0, hi: 10, target: 5 }), 0.8);
  close(RSM.dOne(11, { goal: 'range', lo: 0, hi: 10 }), 0);
});
test('optimiser finds the maximum of a known quadratic surface', () => {
  // y = 10 - (A-0.4)^2 - 2(B+0.3)^2, maximum at A=0.4, B=-0.3
  const model = { predict: x => 10 - (x[0] - 0.4) ** 2 - 2 * (x[1] + 0.3) ** 2 };
  const o = RSM.optimize([model], [{ goal: 'max', lo: 5, hi: 10, imp: 3 }], 2, 1);
  assert.ok(Math.abs(o.best[0].x[0] - 0.4) < 0.01 && Math.abs(o.best[0].x[1] + 0.3) < 0.01, `found ${o.best[0].x}`);
  assert.ok(o.best[0].D > 0.999);
});

// ---------------------------------------------------------------- packaging
test('index.html contains an identical copy of engine.js', () => {
  const fs = require('node:fs');
  const engine = fs.readFileSync(path.join(__dirname, '..', 'engine.js'), 'utf8').replace("if(typeof module!=='undefined') module.exports=RSM;", '');
  const html = fs.readFileSync(path.join(__dirname, '..', 'index.html'), 'utf8');
  assert.ok(html.includes(engine), 'the engine block in index.html differs from engine.js');
});
