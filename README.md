# RSM Studio

[![tests](https://github.com/ecocredit-env/rsm/actions/workflows/tests.yml/badge.svg)](https://github.com/ecocredit-env/rsm/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24739495.svg)](https://doi.org/10.5281/zenodo.24739495)
[![version](https://img.shields.io/badge/version-1.0.0-informational.svg)](CHANGELOG.md)

A browser-based tool for **Response Surface Methodology (RSM)**: design an experiment, enter results as runs are completed, analyse the models, plot rotatable 3D response surfaces, optimise, and export manuscript-ready tables and figures to Word and PowerPoint.

Everything runs in the browser in one HTML file. There is no server and no install, and your data stays on your machine.

## Features

**Design of experiments**
- Central composite design (face-centred, rotatable or custom α)
- Box–Behnken design
- 3-level full factorial and 2-level factorial designs
- 2–6 factors, adjustable centre points, multiple responses
- Rotatable 3D view of the design space

**Data entry**
- Run sheet with standard and randomised run order
- Works with incomplete data: leave unfinished runs blank
- Paste blocks straight from Excel, or import a CSV
- Factor levels are editable for historical or custom runs
- **Open run sheet (CSV)** from the project menu to start a new project from any CSV: factor and response columns, design type (CCD, Box–Behnken or factorial), levels and centre points are detected automatically, then confirmed before opening

**Analysis**
- Fit summary across linear, 2FI, quadratic and cubic models (sequential p-value, lack of fit, adjusted and predicted R²), with a suggested model
- ANOVA with Type III sums of squares, lack of fit and pure error
- Fit statistics: Std. Dev., Mean, C.V. %, R², Adjusted R², Predicted R², PRESS and Adeq Precision
- Coefficients with standard errors, 95% confidence intervals and VIF
- Final equations in coded and actual units
- Auto-generated interpretation text
- Response transforms (ln, log₁₀, √, inverse) and hierarchical backward elimination
- Automatic detection of terms that the available runs can't estimate (aliased terms)
- A summary table for all responses (Model F/p, Lack-of-fit F/p, R², Adj. R², Pred. R²)

**Graphs** (white background, publication style)
- 3D response surface (rotatable) with optional contour projection and design points
- Contour plot, interaction plot, perturbation plot
- Predicted vs actual, normal probability plot, residuals vs predicted, residuals vs run, Cook's distance, Pareto chart of effects
- Sliders to set the levels of the factors not shown on the plot

**Optimisation**
- Derringer–Suich desirability with maximise, minimise, target or in-range goals and an importance for each response
- Rotatable 3D desirability surface

**Confirmation runs (test cases)**
- Enter any test setting, inside or outside the design, with its measured result
- Prediction, 95% prediction interval, error (%) and a confirmed / not-confirmed verdict
- Extrapolation flagged per factor, with the test point's leverage relative to the design

**Export**
- Full Word report (.docx) and PowerPoint deck (.pptx) with booktabs-style tables and 300 dpi figures
- Copy any table straight into Word or PowerPoint, or download it as CSV or .docx
- Every figure as a 300 dpi PNG or an SVG
- Save and load projects as JSON (work is also auto-saved in the browser)

## Usage

Use it online at **https://rsmstudio.org**, or open `index.html` in a modern browser (Chrome, Edge, Firefox or Safari). An internet connection is needed the first time, to load the plotting and export libraries from public CDNs.

To host your own copy, enable **GitHub Pages** (Settings → Pages → deploy from the `main` branch).

## Files

| Path | Purpose |
|---|---|
| `index.html` | The complete application (interface and statistics engine) |
| `engine.js` | The statistics engine on its own, usable from Node.js (`require('./engine.js')`) |
| `docs/METHODS.md` | Every formula used, with references |
| `validation/` | Validation report, reference datasets and results, reference generator, R `rsm` cross-check |
| `tests/` | Automated test suite |
| `examples/` | Ready-to-open example studies |

## Examples

The `examples/` folder holds ready-to-open datasets:

| File | Design | How to open |
|---|---|---|
| `briquette-bbd-runs.csv` | Box–Behnken, 3 factors (particle size, adhesive concentration, immersion time), 15 runs, 6 responses | Profile menu → Open run sheet (CSV)… |
| `briquette-bbd.rsm.json` | Same study as a saved project | Profile menu → Load project… |
| `pyrolysis-ccd-runs.csv` | Face-centred CCD, 3 factors, 20 runs, partly completed | Profile menu → Open run sheet (CSV)… |

## Validation

RSM Studio's results have been verified in three ways (full details in [validation/VALIDATION.md](validation/VALIDATION.md)):

- **Independent software.** Coefficients, standard errors, p-values, confidence intervals, Type III sums of squares, ANOVA, lack of fit, R², adjusted and predicted R², PRESS, VIF, leverage, studentised residuals and Cook's distance were compared with **statsmodels/SciPy** on 10 models. The largest relative difference is 2 × 10⁻¹¹, i.e. floating-point rounding.
- **Published results.** A textbook central composite design example reproduces the published coefficients. A Box–Behnken study analysed in Design-Expert reproduces the published model F, R² and adjusted R² for four responses, and their lack-of-fit statistics to within 0.002. Remaining differences are traced to the published table itself.
- **R `rsm` package.** A cross-check script is provided in `validation/r/`.

The formulas are documented in [docs/METHODS.md](docs/METHODS.md).

## Testing

```bash
npm test
```

This runs 24 automated tests with Node.js 18 or newer, with no dependencies. The tests run on every push through GitHub Actions. Reference values are regenerated with `python validation/generate_reference.py` (requires numpy, scipy and statsmodels).

## Citing RSM Studio

If you use RSM Studio in published work, please cite the version you used:

> Mahapatra, R. (2026). *RSM Studio: browser-based response surface methodology* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24739495

Citation metadata is in [CITATION.cff](CITATION.cff). GitHub's **Cite this repository** button gives APA and BibTeX formats. Version 1.0.0 is archived on Zenodo: [doi.org/10.5281/zenodo.24739495](https://doi.org/10.5281/zenodo.24739495). Each later release gets its own DOI.

## Contributing

Bug reports, validation checks against other software, and pull requests are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md).

## License

[MIT](LICENSE) © 2026 Rintu Mahapatra

## Libraries

[Plotly.js](https://plotly.com/javascript/) for graphs, [docx](https://docx.js.org/) for Word export, and [PptxGenJS](https://gitbrent.github.io/PptxGenJS/) for PowerPoint export.
