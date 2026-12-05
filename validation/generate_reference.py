"""
Generate independent reference results for the RSM Studio test suite.

The reference values are computed with statsmodels and SciPy, which share no
code with engine.js. Each model is fitted from its own design matrix, and every
statistic is derived from statsmodels' own output: OLS estimates, influence
measures, nested-model F-tests and variance inflation factors.

Usage:
    pip install numpy scipy statsmodels
    python validation/generate_reference.py

Writes JSON files to validation/reference/.
"""
import csv
import json
import os

import numpy as np
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.anova import anova_lm
from statsmodels.stats.outliers_influence import variance_inflation_factor

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "reference")
DATA = os.path.join(HERE, "datasets")
LETTERS = "ABCDEF"


def terms(k, order):
    """Model terms as exponent tuples, in the same order engine.js uses."""
    t = [tuple([0] * k)]
    e = lambda *ix: tuple(sum(1 for i in ix if i == j) for j in range(k))
    t += [e(i) for i in range(k)]
    if order >= 2:
        t += [e(i, j) for i in range(k) for j in range(i + 1, k)]
    if order >= 3:
        t += [e(i, i) for i in range(k)]
    return t


def name(e):
    if sum(e) == 0:
        return "Intercept"
    return "".join(LETTERS[i] + ("^2" if v == 2 else "") for i, v in enumerate(e) if v)


def matrix(X, T):
    X = np.asarray(X, float)
    return np.column_stack([np.prod(X ** np.array(e), axis=1) for e in T])


def lack_of_fit(X, y, sse, p):
    groups = {}
    for x, v in zip(map(tuple, np.round(X, 6)), y):
        groups.setdefault(x, []).append(v)
    sspe = sum(((np.array(g) - np.mean(g)) ** 2).sum() for g in groups.values())
    dfpe = len(y) - len(groups)
    dflof = len(groups) - p
    sslof = sse - sspe
    if dflof > 0 and dfpe > 0 and sspe > 0:
        F = (sslof / dflof) / (sspe / dfpe)
        return dict(SSpe=sspe, dfpe=dfpe, SSLOF=sslof, dfLOF=dflof, fLOF=F, pLOF=stats.f.sf(F, dflof, dfpe))
    return dict(SSpe=sspe, dfpe=dfpe, SSLOF=sslof, dfLOF=dflof, fLOF=None, pLOF=None)


def reference_fit(X, y, order, pred_points=None):
    k = len(X[0])
    T = terms(k, order)
    M = matrix(X, T)
    y = np.asarray(y, float)
    res = sm.OLS(y, M).fit()
    infl = res.get_influence()
    n, p = M.shape
    sst = ((y - y.mean()) ** 2).sum()
    sse = res.ssr
    press = (infl.resid_press ** 2).sum()
    # Type III (partial) SS: increase in SSE when one term is dropped
    ss3 = []
    for j in range(p):
        red = sm.OLS(y, np.delete(M, j, axis=1)).fit()
        ss3.append(red.ssr - sse)
    vif = [None] + [variance_inflation_factor(M, j) for j in range(1, p)]
    tcrit = stats.t.isf(0.025, res.df_resid)
    yhat = res.fittedvalues
    adeq = (yhat.max() - yhat.min()) / np.sqrt(p * res.mse_resid / n)
    out = dict(
        terms=[name(e) for e in T], exponents=[list(e) for e in T], n=n, p=p,
        coef=res.params.tolist(), se=res.bse.tolist(), t=res.tvalues.tolist(), pvalue=res.pvalues.tolist(),
        ci_low=(res.params - tcrit * res.bse).tolist(), ci_high=(res.params + tcrit * res.bse).tolist(),
        ss_typeIII=ss3, vif=vif,
        SST=sst, SSE=sse, SSM=sst - sse, dfM=p - 1, dfE=int(res.df_resid), MSE=res.mse_resid,
        fM=res.fvalue, pM=res.f_pvalue, R2=res.rsquared, adjR2=res.rsquared_adj,
        PRESS=press, predR2=1 - press / sst, sd=np.sqrt(res.mse_resid), mean=y.mean(),
        cv=100 * np.sqrt(res.mse_resid) / abs(y.mean()), adeq=adeq,
        yhat=yhat.tolist(), leverage=infl.hat_matrix_diag.tolist(),
        stud=infl.resid_studentized_internal.tolist(), cooks=infl.cooks_distance[0].tolist(),
    )
    out.update(lack_of_fit(X, y, sse, p))
    if pred_points is not None:
        sf = res.get_prediction(matrix(pred_points, T)).summary_frame(alpha=0.05)
        out["prediction"] = dict(points=[list(map(float, q)) for q in pred_points], mean=sf["mean"].tolist(),
                                 mean_lo=sf["mean_ci_lower"].tolist(), mean_hi=sf["mean_ci_upper"].tolist(),
                                 obs_lo=sf["obs_ci_lower"].tolist(), obs_hi=sf["obs_ci_upper"].tolist())
    return out


def sequential(X, y):
    """Sequential (extra sum of squares) F-tests for mean -> linear -> 2FI -> quadratic."""
    k = len(X[0])
    y = np.asarray(y, float)
    fits = [sm.OLS(y, matrix(X, terms(k, 0)[:1])).fit()] + [sm.OLS(y, matrix(X, terms(k, o))).fit() for o in (1, 2, 3)]
    rows = []
    for o in (1, 2, 3):
        a = anova_lm(fits[o - 1], fits[o])
        rows.append(dict(model=["Linear", "2FI", "Quadratic"][o - 1], F=float(a["F"][1]), p=float(a["Pr(>F)"][1]),
                         adjR2=fits[o].rsquared_adj))
    return rows


def read_csv(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def dump(name_, obj):
    def fix(o):
        if isinstance(o, dict):
            return {k: fix(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [fix(v) for v in o]
        if isinstance(o, (np.floating, float)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, np.integer):
            return int(o)
        return o
    with open(os.path.join(OUT, name_), "w") as f:
        json.dump(fix(obj), f, indent=1)
    print("wrote", name_)


def main():
    os.makedirs(OUT, exist_ok=True)

    # 1. Textbook two-factor CCD (chemical process yield; Montgomery, Design and Analysis of Experiments)
    rows = read_csv(os.path.join(DATA, "montgomery_ccd.csv"))
    X = [[float(r["x1"]), float(r["x2"])] for r in rows]
    y = [float(r["Yield (%)"]) for r in rows]
    # prediction intervals at design points and outside the design (extrapolation)
    pts = [[0, 0], [1, -1], [2, 2], [-3, 0.5]]
    dump("montgomery_ccd.json", dict(X=X, y=y, quadratic=reference_fit(X, y, 3, pts), linear=reference_fit(X, y, 1),
                                     sequential=sequential(X, y)))

    # 2. Briquette Box-Behnken design: 3 factors, 15 runs, 6 responses
    rows = read_csv(os.path.join(DATA, "briquette_bbd.csv"))
    head = list(rows[0].keys())
    fcols, rcols = head[3:6], head[6:]
    lo_hi = [(150, 850), (10, 20), (0, 6)]
    X = [[(float(r[c]) - (lo + hi) / 2) / ((hi - lo) / 2) for c, (lo, hi) in zip(fcols, lo_hi)] for r in rows]
    resp = {}
    for c in rcols:
        y = [float(r[c]) for r in rows]
        resp[c] = dict(y=y, quadratic=reference_fit(X, y, 3), sequential=sequential(X, y))
    dump("briquette_bbd.json", dict(X=X, responses=resp))

    # 3. Synthetic rotatable CCD, 3 factors, 6 centre points, known model plus seeded noise
    a = 2 ** 0.75
    X = [[sx, sy, sz] for sz in (-1, 1) for sy in (-1, 1) for sx in (-1, 1)]
    for i in range(3):
        for s in (-a, a):
            v = [0.0, 0.0, 0.0]; v[i] = s; X.append(v)
    X += [[0.0, 0.0, 0.0]] * 6
    Xa = np.array(X)
    rng = np.random.default_rng(20261202)
    A, B, C = Xa.T
    y = 50 - 10 * A + 3 * B - 6 * C + 2 * A * B - 1.5 * B * C - 4 * A ** 2 + 5 * B ** 2 + 0.8 * C ** 2 + rng.normal(0, 1.2, len(X))
    with open(os.path.join(DATA, "synthetic_ccd3.csv"), "w") as f:
        f.write("A,B,C,y\n" + "".join(f"{p[0]:.10g},{p[1]:.10g},{p[2]:.10g},{v:.10f}\n" for p, v in zip(X, y)))
    y = [float(f"{v:.10f}") for v in y]
    dump("synthetic_ccd3.json", dict(X=X, y=y, quadratic=reference_fit(X, y, 3), twofi=reference_fit(X, y, 2),
                                     sequential=sequential(X, y)))

    # 4. Distribution functions used for p-values, confidence intervals and normal plots
    F = [dict(F=f, d1=d1, d2=d2, p=stats.f.sf(f, d1, d2)) for f in (0.05, 0.5, 1, 2.5, 7.3, 40, 400)
         for d1, d2 in ((1, 1), (1, 5), (2, 10), (5, 3), (9, 10), (12, 30))]
    T = [dict(t=t, df=df, p=2 * stats.t.sf(t, df)) for t in (0.1, 1, 1.96, 2.5, 4, 8) for df in (1, 2, 5, 10, 30, 120)]
    TI = [dict(p=p, df=df, t=stats.t.isf(p / 2, df)) for p in (0.10, 0.05, 0.01, 0.001) for df in (1, 3, 5, 10, 25, 100)]
    N = [dict(p=p, z=stats.norm.ppf(p)) for p in (0.001, 0.01, 0.025, 0.1, 0.3, 0.5, 0.7, 0.9, 0.975, 0.99, 0.999)]
    dump("distributions.json", dict(F=F, t=T, tinv=TI, norm=N))


if __name__ == "__main__":
    main()
