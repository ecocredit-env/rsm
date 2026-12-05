# Changelog

All notable changes to RSM Studio are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [1.1.0] – 2026-12-05

### Added
- Confirmation runs (test cases): enter a test setting, inside or outside the design, and its measured response to get the prediction, 95% prediction interval, error (%) and a confirmed / not-confirmed result. Extrapolated settings are flagged per factor and by leverage. The table is included in Word and PowerPoint reports.
- Engine: `fit().interval(x, alpha)` returns prediction and confidence intervals and the leverage of any point.
- Test comparing prediction and confidence intervals with statsmodels, at design points and at extrapolated points.

## [1.0.0] – 2026-12-02

First public release.

### Added
- Experimental designs: central composite (face-centred, rotatable, custom α), Box–Behnken, three-level and two-level factorial; 2–6 factors; centre points; randomised run order.
- Run sheet with support for incomplete data, pasting from Excel, CSV import, and opening a CSV run sheet as a new project with automatic detection of factors, responses and design type.
- Analysis: fit summary with suggested model; ANOVA with Type III sums of squares, lack of fit and pure error; fit statistics (R², adjusted and predicted R², PRESS, adequate precision, C.V.); coefficients with standard errors, 95 % confidence intervals and VIF; coded and actual equations; interpretation text; response transforms; hierarchical backward elimination; automatic handling of aliased terms.
- Graphs: rotatable 3D response surfaces, contour, interaction, perturbation, predicted vs actual, normal probability, residual and Cook's distance plots, Pareto chart of effects, rotatable 3D design space.
- Desirability optimisation with rotatable 3D desirability surface.
- Export: Word and PowerPoint reports, CSV, PNG (300 dpi) and SVG figures, copy-to-clipboard tables and figures, project save and load.
- Automated test suite (23 tests) against statsmodels/SciPy and published results; validation report; R `rsm` cross-check script; methods documentation.

[Unreleased]: https://github.com/ecocredit-env/rsm/compare/v1.1.0...HEAD
[1.1.0]: https://github.com/ecocredit-env/rsm/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/ecocredit-env/rsm/releases/tag/v1.0.0
