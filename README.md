# RSM Studio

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

**Export**
- Full Word report (.docx) and PowerPoint deck (.pptx) with booktabs-style tables and 300 dpi figures
- Copy any table straight into Word or PowerPoint, or download it as CSV or .docx
- Every figure as a 300 dpi PNG or an SVG
- Save and load projects as JSON (work is also auto-saved in the browser)

## Usage

Open `index.html` in a modern browser (Chrome, Edge, Firefox or Safari). An internet connection is needed the first time, to load the plotting and export libraries from public CDNs.

To host it, enable **GitHub Pages** for this repository (Settings → Pages → deploy from the `main` branch). The tool will then be available at `https://ecocredit-env.github.io/rsm/`.

## Files

| File | Purpose |
|---|---|
| `index.html` | The complete application (interface and statistics engine) |
| `engine.js` | The statistics engine on its own: designs, least-squares fitting, ANOVA, diagnostics and desirability. It can be used from Node.js (`require('./engine.js')`) |

## Examples

The `examples/` folder holds ready-to-open datasets:

| File | Design | How to open |
|---|---|---|
| `briquette-bbd-runs.csv` | Box–Behnken, 3 factors (particle size, adhesive concentration, immersion time), 15 runs, 6 responses | Profile menu → Open run sheet (CSV)… |
| `briquette-bbd.rsm.json` | Same study as a saved project | Profile menu → Load project… |
| `pyrolysis-ccd-runs.csv` | Face-centred CCD, 3 factors, 20 runs, partly completed | Profile menu → Open run sheet (CSV)… |

## Validation

The regression coefficients, standard errors, p-values, model F-value and predicted R² were checked against NumPy/SciPy on a full CCD dataset and match to machine precision.

## Libraries

[Plotly.js](https://plotly.com/javascript/) for graphs, [docx](https://docx.js.org/) for Word export, and [PptxGenJS](https://gitbrent.github.io/PptxGenJS/) for PowerPoint export.
