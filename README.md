# jsN: JavaScript Tools for Sample Size Calculation in Clinical Studies

[![npm](https://img.shields.io/npm/v/@nshi-stat/jsn.svg)](https://www.npmjs.com/package/@nshi-stat/jsn)
[![tests](https://github.com/nshi-stat/jsN/actions/workflows/test.yml/badge.svg)](https://github.com/nshi-stat/jsN/actions/workflows/test.yml)
[![License: GPL v3+](https://img.shields.io/badge/License-GPL%20v3%2B-blue.svg)](COPYING.txt)

jsN computes sample sizes and statistical power for clinical and medical studies **in the web browser**. It is the
calculation engine of the free web apps at **https://nshi.jp/jsn/** (40 sample size and power apps, 15 languages), which have been available online since 2012.
No data are sent to a server, and no installation is required. For Node.js, jsN is available on npm as
[`@nshi-stat/jsn`](https://www.npmjs.com/package/@nshi-stat/jsn).

- `statlib.js` — numerical routines: distribution functions (normal, t, chi-square, F, beta, gamma, binomial, Poisson,
  ...), root finding, numerical integration, matrix routines and multivariate normal probabilities (`jsn.qnorm`,
  `jsn.pt`, `jsn.pmvnorm`, `jsn.uniroot`, ...).
- `jsn.js` — 28 sample size and power functions (`jsn.twoBin`, `jsn.twoCont`, `jsn.twoSurv`,
  `jsn.nTwoStageDesign`, ...).

## Use in a web page

Load `statlib.js` **before** `jsn.js`. Only the global object `jsn` is defined.

```html
<script src="https://cdn.jsdelivr.net/gh/nshi-stat/jsN@v20261116/statlib.js"></script>
<script src="https://cdn.jsdelivr.net/gh/nshi-stat/jsN@v20261116/jsn.js"></script>
<script>
  // two proportions, 0.3 vs 0.5, allocation 1:1, two-sided alpha = 0.05, power = 0.8 (beta = 0.2)
  var r = jsn.twoBin(0.3, 0.5, 1, 0.05, 0.2, 1);
  // r = { n: 186, n1: 93, n2: 93, power: 0.8000... }
</script>
```

Always pin a release tag (as above) so that results do not change unexpectedly. You can also download the two files and
serve them yourself. `raw.githubusercontent.com` cannot be used in `<script src>`; use jsDelivr or your own server.
A working example is the page https://nshi.jp/jsn/embed/ (using jsN in your own web page).

## Use in Node.js

Install the package from npm (Node.js 18 or later; no dependencies):

```sh
npm install @nshi-stat/jsn
```

```js
const jsn = require("@nshi-stat/jsn");        // or: import jsn from "@nshi-stat/jsn";
console.log(jsn.twoCont(0.5, 1, 1, 0.05, 0.2, 1)); // { n1: 64, n2: 64, power: 0.8014... }
```

The npm package contains the same, unmodified `statlib.js` and `jsn.js`; its entry point `index.js` runs them in a shared
context (as a browser does) and exports the `jsn` object. The npm version `YYYY.M.D` corresponds to the release tag
`vYYYYMMDD` (for example, 2026.11.16 = v20261116). The browser files of an npm version are also available from
jsDelivr, e.g. `https://cdn.jsdelivr.net/npm/@nshi-stat/jsn@2026.11.16/jsn.js`.

Without npm, the two files can be run directly in a shared context:

```js
const fs = require("fs"), vm = require("vm");
const ctx = vm.createContext({});
for (const f of ["statlib.js", "jsn.js"]) vm.runInContext(fs.readFileSync(f, "utf8"), ctx);
console.log(ctx.jsn.twoCont(0.5, 1, 1, 0.05, 0.2, 1)); // { n1: 64, n2: 64, power: 0.8014... }
```

## Functions

| Outcome / design | Sample size | Power | Method |
|---|---|---|---|
| One mean (one-sample t test) | `oneCont` | `oneContPow` | non-central t |
| Paired means (paired t test) | `pairCont` | `pairContPow` | non-central t |
| Two means (two-sample t test) | `twoCont` | `twoContPow` | non-central t |
| Two means, non-inferiority | `twoContNI` | `twoContNIPow` | non-central t |
| One proportion (z tests, exact binomial test) | `oneBin` | `oneBinPow` | normal approximation / exact |
| One proportion, confidence interval width | `oneBinPrecision` | | Wilson, Agresti–Coull, Jeffreys, Clopper–Pearson |
| Paired proportions (McNemar test) | `pairBin` | `pairBinPow` | Connett et al. (1987) |
| Two proportions | `twoBin` | `twoBinPow` | normal approximation |
| Two proportions, non-inferiority (risk difference) | `twoBinNI` | `twoBinNIPow` | Farrington & Manning (1990) |
| Two proportions, non-inferiority (risk ratio) | `twoBinRRNI` | `twoBinRRNIPow` | Farrington & Manning (1990) |
| Single-arm survival | `oneSurv` | `oneSurvPow` | transformed Kaplan–Meier estimators (Nagashima et al., 2021) |
| Two survival curves (log-rank, Gehan, Tarone–Ware) | `twoSurv` | `twoSurvPow` | Lakatos (1988) |
| Two survival curves, non-inferiority | `twoSurvNI` | `twoSurvNIPow` | Jung & Chow (2012) |
| Mixed model for repeated measures | `twoMmrm` | | Lu, Luo & Chen (2008) |
| Simon's two-stage design (optimal / minimax) | `nTwoStageDesign` | | Simon (1989) |
| Randomized phase II selection design | `nSelectionDesign` | | Simon, Wittes & Ellenberg (1985) |

Sample size and power functions return labelled objects: `n` (total), `n1` / `n2` (per group), `power` (achieved or
computed power), `events1` / `events2` (expected numbers of events). Probabilities are given on the 0–1 scale, `beta`
is the type II error rate (power = 1 − `beta`), and `alloc` is the allocation ratio n2 / n1. `side` selects the
hypothesis (for most functions 1 = two-sided, 2 and 3 = one-sided); `method` selects the test or interval. The
parameters, codes and references of each function are documented in English in the JSDoc comment above it in the
source (`@brief`, `@details`, `@param`, `@returns`, `@see`). Each web app at https://nshi.jp/jsn/ shows the corresponding
method, formulas and references.

Inputs are expected to be valid (the web apps check them before calling the functions); for example, a one-sided
hypothesis must point in the direction of the assumed effect.

## Testing

```sh
npm test        # or: node --test tests/*.test.js   (Node.js 18 or later, no dependencies)
```

The tests compare the results with published values (for example Simon, 1989) and closed-form results, and with
reference values recorded from the web apps for every function. They run automatically on every push and pull request
(GitHub Actions). When the code was consolidated into this library in 2026, the outputs of all web apps were confirmed
to be identical to those of the previous code (8,000 random input sets).

## Citation

If you use jsN, please cite it (see also [`CITATION.cff`](CITATION.cff)):

> Nagashima K. jsN: JavaScript Tools for Sample Size Calculation in Clinical Studies [Internet]. 2026 Nov 15 [cited YYYY Mon DD]; Available from: https://nshi.jp/jsn/.

For the single-arm survival methods, please also cite Nagashima K, Noma H, Sato Y, Gosho M. Sample size calculations
for single-arm survival studies using transformations of the Kaplan–Meier estimator. *Pharmaceutical Statistics*
2021;20(3):499–511. doi:10.1002/pst.2090.

## Contributing and support

Bug reports, questions and suggestions are welcome as [issues](https://github.com/nshi-stat/jsN/issues). See
[CONTRIBUTING.md](CONTRIBUTING.md) for how to contribute code and tests, and [CHANGELOG.md](CHANGELOG.md) for the history
of changes since 2012.

## License

Copyright (c) 2012-present Kengo Nagashima. The JavaScript code is free software under the GNU General Public License
version 3 or later ([`COPYING.txt`](COPYING.txt)). Parts are derived from other open-source code and published algorithms;
see [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
