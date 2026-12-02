# Contributing to RSM Studio

Thank you for helping improve RSM Studio. Bug reports, validation checks against other software, new features and documentation fixes are all welcome.

## Ways to contribute

- **Report a bug.** Open an issue with the *Bug report* template. Include the design, the data (or a project `.json` / run-sheet `.csv`) and what you expected.
- **Report a validation discrepancy.** If a result differs from Design-Expert, Minitab, R `rsm`, JMP or a published table, use the *Validation discrepancy* template. Attach the data and the other program's output. These reports are the most valuable contributions: they directly improve the reliability of results used in research.
- **Suggest a feature.** Use the *Feature request* template.
- **Submit code or documentation** through a pull request (see below).

## Project layout

| Path | Contents |
|---|---|
| `engine.js` | Statistics engine: designs, model fitting, ANOVA, diagnostics, desirability. No dependencies; runs in browsers and Node.js |
| `index.html` | The web application. Contains a copy of `engine.js` inlined in a `<script>` block |
| `tests/engine.test.js` | Automated tests (Node.js built-in test runner) |
| `validation/` | Reference datasets, the reference generator (`generate_reference.py`), reference results, the R cross-check and the validation report |
| `docs/METHODS.md` | Every formula the software uses |
| `examples/` | Example projects and run sheets |

## Development setup

No build step or package installation is needed.

```bash
git clone https://github.com/ecocredit-env/rsm.git
cd rsm
npm test                 # runs the test suite (Node.js 18 or newer)
```

Open `index.html` in a browser to use the app. If you change `engine.js`, copy the same change into the engine block of `index.html` so both stay identical.

To regenerate the independent reference values:

```bash
pip install numpy scipy statsmodels
python validation/generate_reference.py
```

## Pull requests

1. Fork the repository and create a branch from `main`.
2. Keep each pull request focused on one change.
3. For any change to a calculation:
   - add or update a test in `tests/engine.test.js` that checks the result against an independent reference (statsmodels/SciPy, R, or a published value)
   - update `docs/METHODS.md` if a formula changes
   - update `validation/VALIDATION.md` if validation results change
4. Make sure `npm test` passes. GitHub Actions runs it on every pull request.
5. Add a line under *Unreleased* in `CHANGELOG.md`.
6. Describe what changed and why in the pull request, and link any related issue.

## Coding style

- Plain JavaScript (ES2020) with no runtime dependencies in `engine.js`.
- Keep numerical code readable: name quantities as in `docs/METHODS.md` (`SSE`, `MSE`, `dfE`, `PRESS`, …).
- Values typed by users or read from files are text, never HTML: use `textContent` or the `esc()` helper.

## Versioning and releases

RSM Studio follows [Semantic Versioning](https://semver.org/). Every GitHub release is archived on Zenodo with its own DOI, so each version used in a publication can be cited exactly.

## Code of conduct

By taking part you agree to follow the [Code of Conduct](CODE_OF_CONDUCT.md).
