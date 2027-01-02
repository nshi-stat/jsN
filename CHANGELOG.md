# Changelog

All notable changes to jsN are documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Versions are named by release date (`vYYYYMMDD`).

## [Unreleased]

### Fixed
- `betain`, `pbeta` and `pbetaExt`: return NaN for NaN arguments instead of not terminating (#1).
- `lgamma`: for z <= 0, return log|Gamma(z)| as in R (+Infinity at z = 0, -1, -2, ...; reflection formula
  otherwise) instead of 0, and NaN for NaN (#1).
- `qt`: refine the Hill (1970) approximation with Taylor/Newton steps as in R's `qt()`. Before, the result was the
  Hill approximation only, with relative errors up to about 3e-6 (e.g. df = 3) (#3).
- `pt` (noncentral): follow R's `pnt()` (series stopped at an absolute error of 1e-12, up to 1000 terms, normal
  approximation for very large df or ncp) (#3).
- `pt` (central), `dt` and `lbeta`: R's algorithms (`pt.c`, Loader's saddle-point form in `dt.c`, `lbeta.c`), which
  are accurate in the far tails and for large df (#3).
- `dt`, `pt` and `qt`: NaN for invalid arguments (NaN, df <= 0, p outside [0, 1]); `qt(0)` = -Inf and `qt(1)` = Inf;
  `df = Inf` gives the normal distribution (#3).
- Because the web apps use these functions, power and continuous sample sizes change slightly (relative change up
  to about 4e-7 over 22,300 checked inputs; at most 1.9e-7 in `tests/reference.json`). No rounded-up sample size
  changed. `tests/reference.json` was regenerated with `npm run update-reference` (#3).
- `tests/update-reference.js`: keep the 2-space indentation of `tests/reference.json`.
- `pnorm`: R's algorithm (`pnorm.c`, Cody 1969) instead of Hart et al. (1968) Algorithm 5666. Before, the relative
  error in the lower tail was up to about 1e-8 (z around -7.5), the upper tail was computed as 1 - p, and the
  result was 0 below z = -37 (#2).
- `qnorm`: R's algorithm (`qnorm.c`, AS 241 by Wichura 1988) instead of Acklam's approximation, whose relative
  error was up to about 1.2e-9 (#2).
- `dnorm`: R's algorithm (`dnorm.c`), with full relative accuracy for |x| >= 5 (#2).
- `dnorm`, `pnorm` and `qnorm`: NaN for invalid arguments (NaN, sd < 0, p outside [0, 1]); sd = 0 gives a point mass
  at the mean; `qnorm(0)` = -Inf and `qnorm(1)` = Inf, as in R (#2).
- Because the web apps use these functions, power and continuous sample sizes change slightly (relative change up
  to about 4e-8 over 36,000 checked inputs; at most 4.7e-9 in `tests/reference.json`). Rounded-up sample sizes
  changed only for extreme inputs where the sample size was in the millions or more (e.g. 18,711,270 to 18,711,269
  in `pairBin`). `tests/reference.json` was regenerated (#2).
- `dgamma`, `pgamma` and `qgamma`: R's algorithms (`dgamma.c` and `dpois.c` [Loader], `pgamma.c` [Welinder],
  `qgamma.c` [AS 91]). Before, `qgamma` returned 0 for small shapes and probabilities (e.g. shape = 0.1, p = 0.001:
  0 instead of 1.2e-30); in the usual range the old functions agreed with R to about 2e-13 (#4).
- `dchisq`, `pchisq` and `qchisq` (central): computed through the new gamma functions, as in R (#4).
- `pchisq` (noncentral): R's `pnchisq()` (Poisson mixture of up to 110 terms for ncp < 80, AS 275 by Ding 1992
  otherwise). The old mixture, summed outwards from the mode, stopped too early far below the mean (e.g.
  `pchisq(0.01, 30, 100)` was 2.4e-75 instead of 4.6e-69) (#4).
- `dchisq` (noncentral): R's `dnchisq()`; the old mixture had the same problem (e.g. `dchisq(0.01, 30, 100)` was
  4.3e-72 instead of 6.8e-66) (#4).
- `qchisq` (noncentral): R's `qnchisq()` (bisection on `pchisq`). Before, small quantiles were wrong (e.g. df = 0.1,
  ncp = 5, p = 0.01: 6.5e-15 instead of 6.1e-19) (#4).
- Gamma and chi-squared functions: NaN for invalid arguments (NaN, shape, df or ncp < 0, rate < 0, p outside
  [0, 1]); shape = 0 or df = 0 is a point mass at 0; `qgamma(0)` = 0 and `qgamma(1)` = Inf, as in R. As in R, an
  explicit `ncp` (even 0) uses the noncentral algorithms (#4).
- As in R, noncentral chi-squared densities and upper tail probabilities below about 1e-10 are accurate in absolute
  rather than relative terms (#4).
- The web apps (`jsn.js`) do not use the gamma or chi-squared functions, so their results do not change (#4).
- `pf`: 1 for q = Inf and 0 for q < 0 (before: NaN); NaN for NaN arguments, df1 <= 0, df2 <= 0 or ncp < 0;
  df1 or df2 = Inf as in R (#5).
- `pf` (noncentral): the Poisson mixture now stops only when a bound on the remaining terms is negligible. Before,
  it stopped when the Poisson weights became small, so far below the mean the terms that matter were dropped (e.g.
  `pf(1e-6, 1, 1, 150)` was 8.0e-106 instead of 1.7e-36); relative errors in the usual range were up to about
  3e-10 (#5).
- `pf` (central and noncentral): y = df1 q / (df1 q + df2) and 1 - y are passed separately to the incomplete beta
  function, as in R. The central lower tail changes at most by about 1e-16 (#5).
- `df` (central): R's algorithm (`df.c`, Loader's saddle-point form via `dbinom_raw`) and NaN for invalid arguments
  (NaN, df1 <= 0, df2 <= 0); values change by less than about 1e-13 in relative terms (#5).
- The web apps (`jsn.js`) do not use the F distribution functions, so their results do not change (#5).
- `qf`: solves `pf(x) = p` to a relative accuracy of about 1e-15 (Newton's method on the log scale). Before, the
  absolute tolerance 1e-14 made small quantiles inaccurate (e.g. `qf(0.001, 0.5, 4, 0.5)` had a relative error of
  4e-5, and `qf(1e-10, 1, 1)` was 0 instead of 2.5e-20) (#6).
- `qf`: NaN for invalid arguments (NaN, df1 <= 0, df2 <= 0, ncp < 0, p outside [0, 1]); `qf(0)` = 0 and
  `qf(1)` = Inf; very large or infinite df1 or df2 as in R (#6).
- `pf`: no longer NaN for q close to the largest double (df1 q overflowed) (#6).
- The web apps (`jsn.js`) do not use `qf`, so their results do not change (#6).
- `THIRD_PARTY_NOTICES.md` and the header of `statlib.js`: list the parts now ported from R's nmath library
  (normal, t, gamma, chi-squared and F distributions, `lbeta`) (#2, #3, #4, #5).

### Added
- `tests/special-functions.test.js` and `tests/reference/special_functions.R`: special functions compared with
  reference values computed in R (#1).
- `jsn.pt(q, df, ncp, lowerTail)` and `jsn.qt(p, df, ncp, lowerTail)`: optional `lowerTail` argument (default
  `true`), as `lower.tail` in R (#3).
- `jsn.dt(x, df, ncp)`: noncentral t density (R's `dnt()`); `jsn.qt` with `ncp` follows R's `qnt()` (#3).
- `tests/t-distribution.test.js` and `tests/reference/t_distribution.R`: central and noncentral t density,
  distribution and quantile functions compared with R (#3).
- `jsn.pnorm(q, mean, sd, lowerTail)` and `jsn.qnorm(p, mean, sd, lowerTail)`: optional `lowerTail` argument
  (default `true`), as `lower.tail` in R (#2).
- `tests/normal-distribution.test.js` and `tests/reference/normal_distribution.R`: normal density, distribution and
  quantile functions compared with R (#2).
- `jsn.qgamma(p, shape, rate, lowerTail)` and `jsn.qchisq(p, df, ncp, lowerTail)`: optional `lowerTail` argument
  (default `true`), as `lower.tail` in R (#4).
- `tests/gamma-chisq-distribution.test.js` and `tests/reference/gamma_chisq_distribution.R`: gamma, chi-squared and
  noncentral chi-squared density, distribution and quantile functions compared with R (#4).
- `jsn.df(x, df1, df2, ncp)`: noncentral F density (R's `dnf()`, through the noncentral beta density `dnbeta()`) (#5).
- `jsn.pf(q, df1, df2, ncp, lowerTail)`: optional `lowerTail` argument (default `true`), as `lower.tail` in R. Upper
  tail probabilities (central and noncentral) are computed directly, not as 1 - lower tail, so they keep their
  relative accuracy far in the tail (e.g. `pf(1e5, 1, 10, undefined, false)` = 2.5e-21; before, 1 - `pf` gave 0)
  (#5).
- `tests/f-distribution.test.js`: consistency checks for the F distribution (lower + upper tail = 1, the density
  integrates to the distribution function, ncp -> 0 gives the central values, boundary and invalid inputs) (#5).
- `jsn.qf(p, df1, df2, ncp, lowerTail)`: optional `lowerTail` argument (default `true`), as `lower.tail` in R. Upper
  tail probabilities are matched directly, so far upper quantiles keep their relative accuracy (#6).
- `tests/reference/f_distribution.R` and comparisons with R in `tests/f-distribution.test.js`: central and
  noncentral F density, distribution and quantile functions (#6). R's noncentral F probabilities (`pnbeta()`) are
  accurate to about 1e-9 in absolute terms, so the noncentral distribution and quantile functions are compared with
  this absolute tolerance on the probability scale.
- `jsn.pbeta(x, a, b, lowerTail)`: optional `lowerTail` argument (default `true`), as `lower.tail` in R. Above the
  mean, AS 63 sums its series for the upper tail I_{1-x}(b, a), and this series is now returned directly as the upper
  tail, so small upper tail probabilities have no cancellation (e.g. `pbeta(1 - 1e-10, 5, 3, false)` = 3.5e-29;
  1 - `pbeta` gives 0). Calls without `lowerTail` give exactly the same results as before, so the web apps do not
  change (#7).
- `tests/beta-distribution.test.js`: consistency checks for `pbeta` (lower + upper tail = 1, closed forms for
  Beta(1, b) and Beta(a, 1), binomial sums for integer shapes, boundary and invalid inputs) (#7).

## [v20261116] - 2026-11-16

### Added
- npm package `@nshi-stat/jsn` (version 2026.11.16): `npm install @nshi-stat/jsn`, then
  `const jsn = require("@nshi-stat/jsn")`. The new entry point `index.js` runs the unmodified `statlib.js` and
  `jsn.js` in a shared context and exports the `jsn` object.
- `tests/package.test.js`: checks that the package entry point gives the same results as the browser scripts.

### Changed
- `package.json`: package metadata for publication on npm. npm versions `YYYY.M.D` correspond to release tags
  `vYYYYMMDD`.
- No change to the calculations: `statlib.js` and `jsn.js` are identical to v20261115.

## [v20261115] - 2026-11-15

First public release of the source code (GitHub). The calculations themselves are unchanged: for every sample size and power web app the
outputs of the new code were confirmed to be identical to those of the previous page-specific code (fixed inputs and
100 random input sets per page, 8,000 comparisons in total).

### Added
- `jsn.js`: the sample size and power calculations of the web apps, consolidated into 28 documented functions with
  a systematic naming scheme (`one`/`pair`/`two` + `Cont`/`Bin`/`Surv` + `NI` + `Pow`).
- `statlib.js`: shared numerical routines (distribution functions, root finding, numerical integration, matrix
  routines, multivariate normal probabilities) used by `jsn.js`.
- Automated tests (`tests/`) and continuous integration (GitHub Actions).
- Web apps: calculations run in a Web Worker (with a cancel button for long searches and a synchronous fallback);
  user interface in 15 languages (Japanese and English written by the author, 13 languages machine-translated).

### Changed
- All functions live in a single global namespace `jsn` (for example `jsn.twoBin`, `jsn.qnorm`).
- Sample size and power functions return labelled objects (for example `{ n, n1, n2, power }`) instead of arrays.
- The web apps moved to <https://nshi.jp/jsn/> (old URLs redirect).

### License
- The JavaScript code is distributed under the GNU General Public License v3.0 or later (see `COPYING.txt` and
  `THIRD_PARTY_NOTICES.md`).

## Web app history before the public repository (2012–2026)

Before the source code was published on GitHub, jsN was developed as a collection of web apps on the author's website
(originally <https://nshi.jp/contents/js/>). The entries below are compiled from the update histories shown on each
app page. App identifiers correspond to the page URLs (`https://nshi.jp/jsn/en/<app>/`); see the
[list of apps](#apps) at the end of this file.

### 2026

**2026-04-04**

- Released the power calculation web application: `twofreqnipow`, `twofreqrrnipow`, `twomean12nipow`, `twosurvhrnipow`, `twosurvhrpow`, `twosurvmstnipow`, `twosurvmstpow`, `twosurvyrnipow`, `twosurvyrpow`

### 2025

**2025-10-15**

- Corrected the citation information and improved the documentation: `mmrm`, `onebinom`, `onebinomci`, `onemean`, `onesurvmst`, `onesurvyr`, `pairedmean`, `selection`, `simon2stage`, `twofreq`, `twofreqni`, `twofreqrrni`, `twomean`, `twomean12`, `twomean12ni`, `twosurvhr`, `twosurvhrni`, `twosurvmst`, `twosurvmstni`, `twosurvyr`, `twosurvyrni`
- Released the power calculation web application: `twofreqpow`, `twomean12pow`, `twomeanpow`

**2025-10-13**

- Released: `pairedfreq`, `pairedfreqpow`

**2025-10-10**

- Released the power calculation web application: `onebinompow`, `onemeanpow`, `pairedmeanpow`

**2025-10-09**

- Released the power calculation web application: `onesurvmstpow`, `onesurvyrpow`

### 2021

**2021-04-29**

- Corrected the notation (thanks to Dr. Wonsuk Yoo): `simon2stage`

**2021-03-05**

- Released: `twofreqrrni`
- Changed the formula to the score-test-based method of Farrington & Manning (1990): `twofreqni`

### 2020

**2020-12-22**

- Fixed the selection box of transformation: `onesurvmst`, `onesurvyr`

**2020-12-08**

- Added a citation: `onesurvmst`, `onesurvyr`

### 2019

**2019-11-28**

- Corrected a misstatement in the citation information (thanks to Dr. Isao Yokota): `onemean`

**2019-07-31**

- Improved so that the sample sizes with unequal allocation come as close as possible to the specified allocation ratio (thanks to Dr. Masayuki Yamada): `twofreq`, `twofreqni`, `twomean`, `twomean12`, `twomean12ni`, `twosurvhr`, `twosurvhrni`, `twosurvmst`, `twosurvmstni`, `twosurvyr`, `twosurvyrni`

### 2018

**2018-10-11**

- Updated following a revision of the accompanying manuscript: `onesurvmst`, `onesurvyr`

### 2017

**2017-12-25**

- Added the English version: `simon2stage`

**2017-12-01**

- Added the English version; changed to also output the annual survival probability corresponding to the non-inferiority margin: `twosurvyrni`
- Added the English version: `twosurvhr`, `twosurvmst`, `twosurvyr`
- Added the English version; changed to also output the MST corresponding to the non-inferiority margin: `twosurvhrni`, `twosurvmstni`

**2017-03-23**

- Fixed a bug that froze the page when diff − Δ = 0 (thanks to Dr. Akihiro Hirakawa): `twomean12ni`
- Fixed a bug that froze the page when p2 − p1 = Δ (thanks to Dr. Akihiro Hirakawa): `twofreqni`

### 2016

**2016-09-15**

- Revised the captions for r1 and r: `simon2stage`

**2016-07-14**

- Improved to allow specifying the allocation ratio: `twomean`, `twomean12`, `twomean12ni`

**2016-06-23**

- Released a test version: `simon2stage`

**2016-04-06**

- Added the English version: `onesurvmst`, `onesurvyr`

**2016-03-21**

- Released a test version: `onesurvmst`, `onesurvyr`

**2016-02-24**

- Released a test version (thanks to Dr. Kojiro Miki): `twomean12ni`

### 2015

**2015-05-27**

- Released a test version: `twosurvhrni`, `twosurvmstni`, `twosurvyrni`

**2015-05-22**

- Added the description and references: `selection`

**2015-03-05**

- Fixed the handling of the allocation ratio (thanks to Dr. Masayuki Yamada): `twosurvhr`, `twosurvmst`, `twosurvyr`

### 2014

**2014-12-24**

- Added a SAS/IML program: `mmrm`

**2014-12-18**

- Added the English version: `mmrm`

**2014-12-17**

- Added the English version: `onebinom`
- Added R script output for the z test: `mmrm`

**2014-12-12**

- Added the t test: `mmrm`

**2014-12-11**

- Released a test version: `mmrm`

**2014-08-21**

- Released a test version: `twofreqni`

### 2013

**2013-06-24**

- Released a test version: `twofreq`
- Fixed a typo (in the hypothesis part): `pairedmean`

**2013-06-19**

- Fixed a typo (in the hypothesis part) and improved the search algorithm: `twomean`, `twomean12`
- Released a test version: `onemean`, `pairedmean`

**2013-06-17**

- Released a test version: `twomean`, `twomean12`

**2013-05-22**

- Released a test version (thanks to Junki Mizusawa): `twosurvyr`

**2013-05-16**

- Released a test version: `selection`

### 2012

**2012-12-07**

- Added the expected numbers of events to the output (thanks to Junki Mizusawa): `twosurvhr`, `twosurvmst`, `twosurvyr`

**2012-07-17**

- Released a test version: `onebinom`

**2012-07-13**

- Fixed the behavior of the reset button: `onebinomci`

**2012-03-30**

- Released a test version: `onebinomci`

**2012-03-26**

- Released a test version: `twosurvhr`, `twosurvmst`, `twosurvyr`

## Apps

| App | Title |
|---|---|
| `mmrm` | Sample size determination for MMRM |
| `onebinom` | Sample size determination for binomial test |
| `onebinomci` | Sample size determination based on the confidence interval of a binomial probability |
| `onebinompow` | Power calculation for the hypothesis test of a binomial probability |
| `onemean` | Sample size determination for the hypothesis test of a population mean (one-sample t test) |
| `onemeanpow` | Power calculation for the hypothesis test of a population mean (one-sample t test) |
| `onesurvmst` | Sample size calculation for one sample non-parametric survival (MST) |
| `onesurvmstpow` | Power calculation for the test of a single-arm survival function (from MST) |
| `onesurvyr` | Sample size calculation for one sample non-parametric survival (survival proportion) |
| `onesurvyrpow` | Power calculation for the test of a single-arm survival function (from annual survival probability) |
| `pairedfreq` | Sample size determination for the hypothesis test of paired proportions (McNemar test) |
| `pairedfreqpow` | Power calculation for the hypothesis test of paired proportions (McNemar test) |
| `pairedmean` | Sample size determination for the difference of paired population means (Paired t test) |
| `pairedmeanpow` | Power calculation for the difference of paired population means (Paired t test) |
| `selection` | Sample size determination for the randomized phase II selection design |
| `simon2stage` | Simon's two-stage design |
| `twofreq` | Sample size determination for the chi-square test of a 2 x 2 contingency table |
| `twofreqni` | Sample size determination for the score test of the risk difference of a 2 x 2 contingency table (non-inferiority) |
| `twofreqnipow` | Power calculation for the score test of the risk difference of a 2 x 2 contingency table (non-inferiority) |
| `twofreqpow` | Power calculation for the chi-square test of a 2 x 2 contingency table |
| `twofreqrrni` | Sample size determination for the score test of the risk ratio of a 2 x 2 contingency table (non-inferiority) |
| `twofreqrrnipow` | Power calculation for the score test of the risk ratio of a 2 x 2 contingency table (non-inferiority) |
| `twomean` | Sample size determination for the difference of two population means (independent two-sample t test) |
| `twomean12` | Sample size determination for the difference of two population means (independent two-sample t test) |
| `twomean12ni` | Sample size determination for the difference of two population means (independent two-sample t test, non-inferiority) |
| `twomean12nipow` | Power calculation for the difference of two population means (independent two-sample t test, non-inferiority) |
| `twomean12pow` | Power calculation for the difference of two population means (independent two-sample t test) |
| `twomeanpow` | Power calculation for the difference of two population means (independent two-sample t test) |
| `twosurvhr` | Sample size determination for two sample survival rank tests (HR + MST) |
| `twosurvhrni` | Sample size determination for the log-rank test of non-inferiority (HR + MST) |
| `twosurvhrnipow` | Power calculation for the log-rank test of a non-inferiority hypothesis (from MST and HR) |
| `twosurvhrpow` | Power calculation for the test of two survival functions (from MST and HR) |
| `twosurvmst` | Sample size determination for two sample survival rank tests (MST) |
| `twosurvmstni` | Sample size determination for the log-rank test of non-inferiority (MST) |
| `twosurvmstnipow` | Power calculation for the log-rank test of a non-inferiority hypothesis (from MST) |
| `twosurvmstpow` | Power calculation for the test of two survival functions (from MST) |
| `twosurvyr` | Sample size determination for two sample survival rank tests (annual survival probabilities) |
| `twosurvyrni` | Sample size determination for the log-rank test of non-inferiority (annual survival probabilities) |
| `twosurvyrnipow` | Power calculation for the log-rank test of a non-inferiority hypothesis (from annual survival probability) |
| `twosurvyrpow` | Power calculation for the test of two survival functions (from annual survival probability) |

[Unreleased]: https://github.com/nshi-stat/jsN/compare/v20261116...HEAD
[v20261116]: https://github.com/nshi-stat/jsN/releases/tag/v20261116
[v20261115]: https://github.com/nshi-stat/jsN/releases/tag/v20261115
