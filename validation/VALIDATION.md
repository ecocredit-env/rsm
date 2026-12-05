# Validation report: RSM Studio v1.0.0

This report documents how the statistical results of RSM Studio were verified. Every check can be reproduced from this repository.

| Check | Reference | Result |
|---|---|---|
| A. All model statistics on 10 fitted models | statsmodels 0.15 / SciPy 1.18 (independent code) | Agree to ≤ 2 × 10⁻¹¹ relative error |
| B. Distribution functions (F, t, normal) | SciPy | Agree to ≤ 1 × 10⁻⁹ |
| C. Published textbook CCD example | Printed regression coefficients | All 6 coefficients reproduced |
| D. Published Design-Expert ANOVA table | Printed table (briquette Box–Behnken study) | 4 of 6 responses reproduced (one lack-of-fit F differs by 0.002); discrepancies explained below |
| E. Design generation | Standard design definitions | CCD, Box–Behnken and factorial designs verified |
| F. R `rsm` package | `validation/r/validate_rsm.R` | Script provided; see section F |

All checks A–E run automatically in the test suite (`npm test`, 24 tests) on every push to GitHub, on Node.js 18, 20 and 22.

---

## A. Agreement with statsmodels

`validation/generate_reference.py` fits each model with **statsmodels** OLS, built independently from the same design matrix. Type III sums of squares come from dropping each term in turn. Leverage, studentised residuals, Cook's distance and PRESS come from statsmodels' influence measures, sequential F-tests from nested-model ANOVA (`anova_lm`), and VIF from `variance_inflation_factor`. Lack of fit is computed from replicate groups.

**Models compared (10):**
- textbook two-factor CCD (quadratic and linear)
- synthetic three-factor rotatable CCD with known coefficients and seeded noise (quadratic and 2FI)
- briquette Box–Behnken study, six responses (quadratic)

**Largest relative difference across all models:**

| Quantity | Max. relative difference |
|---|---|
| Coefficients | 1.9 × 10⁻¹³ |
| Standard errors | 1.1 × 10⁻¹⁴ |
| Coefficient p-values | 5.6 × 10⁻¹⁴ |
| 95 % confidence limits | 1.1 × 10⁻¹³ |
| Type III sums of squares | 2.1 × 10⁻¹¹ |
| VIF | 8.7 × 10⁻¹⁶ |
| Model F-value | 5.5 × 10⁻¹⁴ |
| Model p-value | 8.0 × 10⁻¹⁶ |
| R² | 1.1 × 10⁻¹⁶ |
| Adjusted R² | 2.2 × 10⁻¹⁶ |
| Predicted R² (PRESS) | 1.5 × 10⁻¹⁴ |
| Lack-of-fit F-value | 8.5 × 10⁻¹⁴ |
| Lack-of-fit p-value | 2.2 × 10⁻¹⁴ |
| Adequate precision | 3.0 × 10⁻¹⁴ |
| C.V. % | 8.3 × 10⁻¹⁵ |
| Fitted values | 5.9 × 10⁻¹⁵ |
| Leverage | 1.0 × 10⁻¹⁵ |
| Studentised residuals | 6.0 × 10⁻¹³ |
| Cook's distance | 4.8 × 10⁻¹³ |

These differences are at the level of floating-point rounding: the results are numerically identical.

Prediction and confidence intervals (used for confirmation runs) were also compared with statsmodels `get_prediction` at two design points and two extrapolated points, and agree to 10⁻⁷ or better.

The fit-summary sequential F-tests (Linear vs mean, 2FI vs Linear, Quadratic vs 2FI) also agree to 10⁻⁶ or better, and the suggested model is *Quadratic* for both CCD datasets.

## B. Distribution functions

p-values, confidence intervals and normal probability plots depend on the F, t and normal distributions, which RSM Studio implements itself (regularised incomplete beta function, bisection for t quantiles, Acklam's rational approximation for normal quantiles). They were compared with SciPy on a grid:

| Function | Grid | Max. relative difference |
|---|---|---|
| F upper-tail probability | 42 points, df from (1,1) to (12,30) | 4.1 × 10⁻¹² |
| Two-sided t probability | 36 points, df from 1 to 120 | 3.2 × 10⁻¹³ |
| t critical values | α = 0.10 to 0.001, df from 1 to 100 | 1.9 × 10⁻¹² |
| Normal quantiles | p = 0.001 to 0.999 | 1.1 × 10⁻⁹ |

## C. Published textbook example

The two-factor central composite design for chemical process yield (reaction time and temperature, 13 runs, 5 centre points, α = 1.414) from Montgomery, *Design and Analysis of Experiments*, gives the published second-order model:

ŷ = 79.94 + 0.995 x₁ + 0.515 x₂ + 0.25 x₁x₂ − 1.376 x₁² − 1.001 x₂²

| Term | Published | RSM Studio |
|---|---|---|
| Intercept | 79.94 | 79.9400 |
| x₁ | 0.995 | 0.9951 |
| x₂ | 0.515 | 0.5152 |
| x₁x₂ | 0.25 | 0.2500 |
| x₁² | −1.376 | −1.3764 |
| x₂² | −1.001 | −1.0013 |

Dataset: `validation/datasets/montgomery_ccd.csv`.

## D. Published Design-Expert ANOVA table (briquette study)

A Box–Behnken design (3 factors: particle size 150–850 µm, adhesive concentration 10–20 %, immersion time 0–6 min; 15 runs with 3 centre points; 6 responses) was analysed in Design-Expert in the source publication, with quadratic models. The run table is in `validation/datasets/briquette_bbd.csv`.

| Response | | Model F | LOF F | LOF p | R² | Adj. R² | Pred. R² |
|---|---|---|---|---|---|---|---|
| Moisture content | Published | 121.85 | 0.5436 | 0.6990 | 0.9955 | 0.9873 | 0.7175 |
| | RSM Studio | **121.85** | **0.5436** | **0.6990** | **0.9955** | **0.9873** | 0.9618 |
| Ash content | Published | 425.23 | 0.4132 | 0.7633 | 0.9987 | 0.9963 | 0.8327 |
| | RSM Studio | **425.23** | **0.4132** | **0.7633** | **0.9987** | **0.9963** | 0.9902 |
| Fixed carbon | Published | 833.14 | 1.22 | 0.4796 | 0.9993 | 0.9981 | 0.9926 |
| | RSM Studio | **833.14** | **1.2218** | **0.4796** | **0.9993** | **0.9981** | **0.9926** |
| Calorific value | Published | 138.60 | 1.2000 | 0.4850 | 0.9960 | 0.9888 | 0.9144 |
| | RSM Studio | **138.60** | 1.1979 | 0.4851 | **0.9960** | **0.9888** | 0.9558 |
| Volatile matter | Published | 170.39 | 3.87 | 0.2182 | 0.9942 | 0.9884 | 0.9682 |
| | RSM Studio | 162.04 | 3.4966 | 0.2303 | 0.9966 | 0.9904 | 0.9529 |
| Compressive strength | Published | 88.06 | 0.1507 | 0.8690 | 0.9955 | 0.9842 | 0.8327 |
| | RSM Studio | 4.87 | 11745 | < 0.0001 | 0.8976 | 0.7134 | −0.6378 |

Bold values agree with the published table at its printed precision.

**Findings**

1. **Moisture, ash, fixed carbon and calorific value**: model F, lack-of-fit F and p, R² and adjusted R² match the published values at their printed precision, except the calorific-value lack-of-fit F and p (1.1979 and 0.4851 vs published 1.2000 and 0.4850).
2. **Predicted R²**: RSM Studio's values equal statsmodels' PRESS-based values for all six responses (section A), and match the published value for fixed carbon. The published predicted R² values for moisture, ash and calorific value cannot be reproduced from the tabulated data by either program. The published value for ash (0.8327) is also identical to the one for compressive strength, which suggests a transcription error in the published table.
3. **Volatile matter** is close but not identical, which is consistent with one tabulated observation differing from the value that was analysed.
4. **Compressive strength** cannot be reproduced with the tabulated data. RSM Studio and statsmodels agree with each other; no response transformation (ln, log₁₀, √, inverse, inverse √) or backward elimination recovers the published statistics. The three centre-point values (2.96, 2.85, 2.97) are nearly identical, so the tabulated spread (up to 38.17) produces a very large lack-of-fit F. The published statistics were therefore most likely computed from different strength data.

In every case RSM Studio and the independent statsmodels calculation give identical results. The remaining differences lie between the published table and its own tabulated data.

## E. Design generation

| Design | Verified |
|---|---|
| Central composite (k = 2–5) | 2ᵏ factorial + 2k axial + centre runs; rotatable α = (2ᵏ)^¼; face-centred α = 1 |
| Box–Behnken (k = 3–6) | 12, 24, 40, 60 edge runs; each run has exactly two factors at ±1 and the rest at 0; standard order identical to the published briquette design |
| 3-level full factorial | 3ᵏ − 1 non-centre runs + centres |
| 2-level factorial | 2ᵏ distinct corner runs |

Other behaviour covered by the test suite:
- aliasing detection with incomplete data (an 11-run partial CCD keeps exactly the 6 estimable terms in hierarchical order)
- hierarchy preservation in backward elimination
- exact equivalence of coded and actual-unit equations
- Derringer–Suich desirability functions
- convergence of the optimiser to a known maximum

## F. R `rsm` package

`validation/r/validate_rsm.R` fits the textbook CCD and the briquette study with the R package `rsm` (Lenth) and compares the coefficients, R², adjusted R², model F and lack-of-fit F with the reference values in `validation/reference/`. R was not available in the environment used to prepare this release, so this comparison has not yet been run. To run it:

```r
install.packages(c("rsm", "jsonlite"))
source("validation/r/validate_rsm.R")
```

Every line should print `PASS`. Please record the output and R version in this section and open a *Validation discrepancy* issue if any line prints `FAIL`.

## Reproducing this report

```bash
pip install numpy scipy statsmodels
python validation/generate_reference.py   # regenerate reference values
npm test                                   # run the 24 automated tests
```
