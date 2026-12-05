# Statistical methods

This document defines every calculation RSM Studio performs, with the formulas used in `engine.js` and `index.html`. Notation:

- $n$: number of runs with a response value
- $p$: number of estimable model terms, including the intercept
- $k$: number of factors
- $\mathbf{X}$: the $n \times p$ model matrix
- $\mathbf{y}$: the response vector

## 1. Experimental designs

### 1.1 Factor coding

Each factor $i$ with low level $L_i$ and high level $H_i$ is coded as

$$x_i = \frac{\xi_i - m_i}{h_i}, \qquad m_i = \frac{L_i + H_i}{2}, \qquad h_i = \frac{H_i - L_i}{2}$$

so that the low level is $-1$, the centre is $0$ and the high level is $+1$. All models are fitted in coded units.

### 1.2 Central composite design (CCD)

The design has three parts:
- $2^k$ factorial points at $(\pm1, \dots, \pm1)$, in standard order (first factor changes fastest)
- $2k$ axial points at $(\pm\alpha, 0, \dots, 0), \dots, (0, \dots, \pm\alpha)$
- $n_c$ centre points

The axial distance $\alpha$ is one of:

| Option | $\alpha$ |
|---|---|
| Face-centred | $1$ |
| Rotatable | $(2^k)^{1/4}$ |
| Custom | user-defined |

### 1.3 Box–Behnken design (BBD)

For every pair of factors $(i, j)$, $i < j$, there is a $2^2$ factorial $(x_i, x_j) \in \{\pm1\}^2$ with all other factors at $0$, followed by $n_c$ centre points. For $k = 3, 4, 5, 6$ this gives 12, 24, 40 and 60 non-centre runs.

### 1.4 Factorial designs

- **Three-level full factorial:** all $3^k$ combinations of $\{-1, 0, +1\}$. The single all-zero point is replaced by $n_c$ centre points.
- **Two-level factorial:** all $2^k$ combinations of $\{-1, +1\}$, plus $n_c$ centre points.

### 1.5 Run order

Randomisation uses a Fisher–Yates shuffle of run numbers. The standard order (Std) is kept for reference.

## 2. Polynomial models

| Model | Terms |
|---|---|
| Linear | $1, x_1, \dots, x_k$ |
| 2FI | Linear $+\; x_i x_j\ (i<j)$ |
| Quadratic | 2FI $+\; x_i^2$ |
| Cubic | Quadratic $+\; x_ix_jx_l,\ x_i^2x_j,\ x_i^3$ |

Terms are ordered hierarchically: intercept, main effects, two-factor interactions, then squares.

### 2.1 Estimability (aliasing) with incomplete data

Columns of $\mathbf{X}$ are added in hierarchical order using modified Gram–Schmidt orthogonalisation. A term is kept when the norm of its residual, after projection onto the columns already kept, exceeds $10^{-7}$ times its original norm. Terms failing this test are linearly dependent on earlier terms for the runs available. They are reported as *aliased* and removed. This lets a model be fitted while only some runs of a design are complete.

### 2.2 Response transformations

Optional transforms $y' = g(y)$:
- natural log
- base-10 log
- square root
- inverse

Models are fitted to $y'$. Predictions are back-transformed with $g^{-1}$ for graphs and optimisation.

## 3. Least-squares estimation

$$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}, \qquad \hat{\mathbf{y}} = \mathbf{X}\hat{\boldsymbol\beta}, \qquad \mathbf{e} = \mathbf{y} - \hat{\mathbf{y}}$$

$(\mathbf{X}^\top\mathbf{X})^{-1} = \mathbf{C}$ is computed by Gauss–Jordan elimination with partial pivoting.

| Quantity | Formula |
|---|---|
| Residual sum of squares | $SS_E = \mathbf{e}^\top\mathbf{e}$, with $df_E = n - p$ |
| Mean square error | $MS_E = SS_E / df_E$ |
| Standard error of $\hat\beta_j$ | $se_j = \sqrt{MS_E\, C_{jj}}$ |
| $t$-value | $t_j = \hat\beta_j / se_j$, with two-sided $p$ from $t_{df_E}$ |
| 95 % confidence interval | $\hat\beta_j \pm t_{0.025,\,df_E}\, se_j$ |
| Leverage | $h_{ii} = \mathbf{x}_i^\top\mathbf{C}\,\mathbf{x}_i$ |
| Standard error of a prediction at $\mathbf{x}_0$ | $\sqrt{MS_E\, \mathbf{x}_0^\top\mathbf{C}\,\mathbf{x}_0}$ |

## 4. Analysis of variance

| Source | Sum of squares | df |
|---|---|---|
| Model | $SS_M = SS_T - SS_E$ | $p - 1$ |
| Term $j$ (Type III, partial) | $SS_j = \hat\beta_j^2 / C_{jj}$ | 1 |
| Residual | $SS_E$ | $n - p$ |
| Lack of fit | $SS_{LOF} = SS_E - SS_{PE}$ | $m - p$ |
| Pure error | $SS_{PE} = \sum_{g}\sum_{i \in g}(y_i - \bar y_g)^2$ | $n - m$ |
| Corrected total | $SS_T = \sum (y_i - \bar y)^2$ | $n - 1$ |

Here $m$ is the number of distinct design points and $g$ runs over the groups of replicated points.

$SS_j = \hat\beta_j^2 / C_{jj}$ equals the increase in $SS_E$ when term $j$ alone is removed, which is the Type III (partial) sum of squares.

**F-tests:**
- Model: $F = MS_M / MS_E$
- Term $j$: $F_j = SS_j / MS_E$, which equals $t_j^2$
- Lack of fit: $F = (SS_{LOF}/df_{LOF}) / (SS_{PE}/df_{PE})$, computed only when both degrees of freedom are positive

All p-values are upper-tail probabilities of the F distribution. A model is called *significant* when $p < 0.05$. Lack of fit is *not significant* when $p \ge 0.05$, which supports model adequacy.

## 5. Fit statistics

| Statistic | Formula |
|---|---|
| Std. Dev. | $s = \sqrt{MS_E}$ |
| Mean | $\bar y$ |
| C.V. % | $100\, s / \lvert\bar y\rvert$ |
| R² | $SS_M / SS_T$ |
| Adjusted R² | $1 - \dfrac{SS_E/(n-p)}{SS_T/(n-1)}$ |
| PRESS | $\sum_i \left(\dfrac{e_i}{1 - h_{ii}}\right)^2$ |
| Predicted R² | $1 - \text{PRESS}/SS_T$ |
| Adequate precision | $\dfrac{\max\hat y - \min\hat y}{\sqrt{p\, MS_E / n}}$ |

PRESS uses the leave-one-out identity, so no refitting is needed. PRESS is not defined when any $h_{ii} = 1$, and is then reported as "—".

Rules of thumb shown in the interpretation text:
- predicted R² within 0.2 of adjusted R²
- adequate precision greater than 4

## 6. Model selection (fit summary)

Linear, 2FI, quadratic and cubic models are fitted in sequence. The sequential (extra sum of squares) F-test for adding the terms of model $b$ to model $a$ is

$$F = \frac{(SS_{E,a} - SS_{E,b}) / (p_b - p_a)}{MS_{E,b}}$$

The **suggested** model is the highest-order model that has a sequential $p < 0.05$ and no aliased terms. A model is marked **Aliased** when any of its terms cannot be estimated with the available runs.

## 7. Backward elimination (optional)

The term with the largest p-value above $\alpha_{out} = 0.10$ is removed, and the model is refitted. This repeats until no removable term exceeds $\alpha_{out}$. Hierarchy is preserved: a term is removable only if no remaining higher-order term contains it. For example, $A$ stays while $AB$ or $A^2$ remains.

## 8. Variance inflation factors

With $\mathbf{R}$ the correlation matrix of the non-intercept model columns (each centred and scaled to unit length):

$$VIF_j = (\mathbf{R}^{-1})_{jj}$$

This equals $1/(1-R_j^2)$, where $R_j^2$ comes from regressing column $j$ on the other columns.

## 9. Diagnostics

| Diagnostic | Formula |
|---|---|
| Internally studentised residual | $r_i = \dfrac{e_i}{\sqrt{MS_E(1-h_{ii})}}$ |
| Cook's distance | $D_i = \dfrac{r_i^2}{p}\,\dfrac{h_{ii}}{1-h_{ii}}$, with reference line at 1 |
| Normal probability plot | sorted $r_{(i)}$ against $\Phi^{-1}\!\left(\dfrac{i - 0.375}{n + 0.25}\right)$ (Blom plotting positions), with a reference line through mean and standard deviation |
| Residuals vs predicted / run | $r_i$ with limits at $\pm 3$ |
| Pareto chart of effects | $\lvert t_j \rvert$ for each term, with the $t_{0.025,df_E}$ limit and the Bonferroni limit $t_{0.025/q,\,df_E}$ for $q$ terms; $\lvert\hat\beta_j\rvert$ when $df_E = 0$ |
| Perturbation plot | each factor varied from $-1$ to $+1$ with all others held at the reference point |

## 10. Equations

- **Coded equation:** $\hat y = \sum_j \hat\beta_j \prod_i x_i^{e_{ij}}$.
- **Actual-unit equation:** substitute $x_i = (\xi_i - m_i)/h_i$ and expand the polynomial exactly. Coefficients of equal monomials are collected, so both equations give identical predictions.

## 11. Optimisation (desirability)

**Individual desirabilities** (Derringer and Suich, 1980), with lower limit $L$, upper limit $U$, target $T$ and weight $w$ (default 1):

| Goal | $d(y)$ |
|---|---|
| Maximise | $0$ if $y \le L$; $\left(\dfrac{y-L}{U-L}\right)^w$ if $L<y<U$; $1$ if $y \ge U$ |
| Minimise | $1$ if $y \le L$; $\left(\dfrac{U-y}{U-L}\right)^w$ if $L<y<U$; $0$ if $y \ge U$ |
| Target | $\left(\dfrac{y-L}{T-L}\right)^w$ for $L \le y \le T$; $\left(\dfrac{U-y}{U-T}\right)^w$ for $T < y \le U$; $0$ outside |
| In range | $1$ if $L \le y \le U$, otherwise $0$ |

**Overall desirability** with importances $r_i \in \{1, \dots, 5\}$:

$$D = \left(\prod_i d_i^{\,r_i}\right)^{1/\sum r_i}$$

**Search:**
1. 4 000 random points are drawn uniformly in the coded region ($\pm1$, or $\pm\alpha$ when axial range is allowed).
2. The 12 best points are refined by compass (pattern) search, halving the step from $0.25$ down to $10^{-4}$.
3. Duplicate optima (within 0.02 coded units) are merged, and solutions are ranked by $D$.

## 12. Confirmation runs (test cases)

A test case is a setting $\mathbf{x}_0$, inside or outside the studied region, at which the experiment was run and a response $y_0$ measured.

| Quantity | Formula |
|---|---|
| Prediction | $\hat y_0 = \mathbf{x}_0^\top\hat{\boldsymbol\beta}$ (back-transformed if a transform was used) |
| Leverage of the test point | $h_0 = \mathbf{x}_0^\top\mathbf{C}\,\mathbf{x}_0$ |
| 95 % prediction interval | $\hat y_0 \pm t_{0.025,\,df_E}\sqrt{MS_E\,(1 + h_0)}$ |
| 95 % confidence interval of the mean | $\hat y_0 \pm t_{0.025,\,df_E}\sqrt{MS_E\,h_0}$ |
| Error | $100\,\lvert y_0 - \hat y_0\rvert / \lvert y_0\rvert$ % |

With a transform, the interval is computed on the transformed scale and both limits are back-transformed (and reordered for the inverse transform).

A test case is **confirmed** when $y_0$ lies inside the 95 % prediction interval.

A test case is reported as **extrapolated** when any factor lies outside the range spanned by the design runs. Its leverage is also compared with the largest design-point leverage, $h_0 / \max_i h_{ii}$. A ratio above 1 with every factor inside its range shows *hidden extrapolation*: a combination of levels the design does not support. Predictions and intervals are still given for extrapolated points, but the model was not fitted there.

## 13. Numerical routines

| Routine | Method |
|---|---|
| F and t probabilities | Regularised incomplete beta function $I_x(a,b)$, evaluated by Lentz's continued fraction with the symmetry relation for convergence, and log-gamma by the Lanczos approximation. $P(F > f) = I_{d_2/(d_2+d_1 f)}(d_2/2, d_1/2)$; two-sided $P(\lvert T\rvert > t) = I_{\nu/(\nu+t^2)}(\nu/2, 1/2)$ |
| t critical values | Bisection on the two-sided t probability (200 iterations) |
| Normal quantiles | Acklam's rational approximation (relative error below $1.2 \times 10^{-9}$) |

Accuracy against SciPy is reported in [`validation/VALIDATION.md`](../validation/VALIDATION.md).

## References

- Box, G. E. P., & Behnken, D. W. (1960). Some new three level designs for the study of quantitative variables. *Technometrics*, 2(4), 455–475.
- Box, G. E. P., & Wilson, K. B. (1951). On the experimental attainment of optimum conditions. *Journal of the Royal Statistical Society, Series B*, 13(1), 1–45.
- Derringer, G., & Suich, R. (1980). Simultaneous optimization of several response variables. *Journal of Quality Technology*, 12(4), 214–219.
- Montgomery, D. C. *Design and Analysis of Experiments*. Wiley.
- Myers, R. H., Montgomery, D. C., & Anderson-Cook, C. M. *Response Surface Methodology: Process and Product Optimization Using Designed Experiments*. Wiley.
- Lenth, R. V. (2009). Response-surface methods in R, using rsm. *Journal of Statistical Software*, 32(7), 1–17.
