# Copyright and Third-Party Notices

Applies to `statlib.js` and `jsn.js` in this repository.

## Main work

Copyright (c) 2012-present Kengo Nagashima

The JavaScript files listed above are distributed under the GNU General Public License, version 3 or (at your option) any later version (GPL-3.0-or-later). The full text is in `COPYING.txt` in the same folder (<https://www.gnu.org/licenses/gpl-3.0.html>).

## Parts derived from third-party works or algorithms

| File and function | Origin | Licence | Compatible with GPL-3 |
|---|---|---|---|
| statlib.js `bvnu`, `pmvnorm` | JavaScript port of Alan Genz's BVNU / MVNDST (MATLAB versions `bvnl.m`, `qsimvnv.m`) | BSD-style (full text below) | Yes (the notice must be retained) |
| statlib.js `dnorm`, `pnorm`, `qnorm`, `dt`, `pt`, `qt` (central and noncentral), `lbeta`, `dgamma`, `pgamma`, `qgamma`, `dchisq`, `pchisq`, `qchisq`, `df` (central and noncentral) and their helpers (`stirlerr`, `bd0`, `ebd0`, `lgamma1p`, ...) | JavaScript ports of R's `nmath` library (`dnorm.c`, `pnorm.c` [Cody 1969], `qnorm.c` [AS 241, Wichura 1988], `dt.c`, `pt.c`, `pnt.c` [AS 243, Lenth 1989], `qt.c` [Hill 1970], `qnt.c`, `dnt.c`, `lbeta.c`, `dgamma.c` and `dpois.c` [Catherine Loader], `bd0.c` [`ebd0` by Morten Welinder], `pgamma.c` [Morten Welinder], `qgamma.c` [AS 91, Best & Roberts 1975], `dnchisq.c`, `pnchisq.c` [AS 275, Ding 1992; original (C) 1992 Royal Statistical Society], `qnchisq.c`, `df.c`, `dbinom.c` and `dbeta.c` [Catherine Loader], `dnf.c` [Peter Ruckdeschel], `dnbeta.c`) (Copyright (C) 1998 Ross Ihaka; Copyright (C) 2000– The R Core Team; Copyright (C) 2003– The R Foundation; Copyright (C) 2005–6 Morten Welinder) | GPL-2.0-or-later | Yes |
| jsn.js `nTwoStageDesign` | Modified port of `ph2simon` in the R package clinfun (Venkatraman E. Seshan, Karissa Whiting) | GPL-2 \| GPL-3 | Yes (this is why the main work is GPL-3) |
| statlib.js `betain` (used by `pbeta`, `pbetaExt`, `pf` and `qbeta`) | Algorithm AS 63 (Majumder & Bhattacharjee, 1973), based on John Burkardt's C version asa063 | MIT (Burkardt's current release; earlier releases were GNU LGPL) | Yes |
| statlib.js `qbeta` | Algorithm AS 109 (Cran, Martin & Thomas, 1977), based on John Burkardt's C version asa109 | As above | Yes |
| statlib.js `lgamma` | Lanczos (1964) approximation (g = 7, 9 terms) | Approximation published in the literature | Yes |

The other routines (Brent's method in `uniroot`, Gauss–Kronrod quadrature in `integrate`, the series and Lentz continued fraction for the incomplete gamma function, the Poisson mixture for the noncentral F distribution function, Clopper–Pearson and Wilson confidence intervals, LU and Cholesky decompositions, and so on) are standard methods from textbooks and papers, newly written by the author.

### Licence of Alan Genz's code (the same text is also included in statlib.js)

```
Copyright (C) 2013, Alan Genz,  All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided the following conditions are met:
  1. Redistributions of source code must retain the above copyright
     notice, this list of conditions and the following disclaimer.
  2. Redistributions in binary form must reproduce the above copyright
     notice, this list of conditions and the following disclaimer in
     the documentation and/or other materials provided with the
     distribution.
  3. The contributor name(s) may not be used to endorse or promote
     products derived from this software without specific prior
     written permission.
THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS
OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## References

- Best DJ, Roberts DE (1975). Algorithm AS 91: The percentage points of the χ² distribution. Applied Statistics 24, 385–388.
- Cody WJ (1969). Rational Chebyshev approximations for the error function. Math Comput 23, 631–637.
- Cran GW, Martin KJ, Thomas GE (1977). Remark AS R19 and Algorithm AS 109. Applied Statistics 26, 111–114.
- Ding CG (1992). Algorithm AS 275: Computing the non-central χ² distribution function. Applied Statistics 41, 478–482.
- Genz A (1992). Numerical computation of multivariate normal probabilities. J Comput Graph Stat 1, 141–150.
- Genz A (2004). Numerical computation of rectangular bivariate and trivariate normal and t probabilities. Stat Comput 14, 251–260.
- Hill GW (1970). Algorithm 396: Student's t-quantiles. Commun ACM 13, 619–620.
- Lanczos C (1964). A precision approximation of the gamma function. SIAM J Numer Anal B 1, 86–96.
- Lenth RV (1989). Algorithm AS 243. Applied Statistics 38, 185–189.
- Maechler M (2022). Asymptotic tail formulas for gaussian quantiles. Vignette of the R package DPQ.
- Loader C (2000). Fast and accurate computation of binomial probabilities. Technical report, Bell Laboratories.
- Majumder KL, Bhattacharjee GP (1973). Algorithm AS 63. Applied Statistics 22, 409–411.
- R Core Team. R: A language and environment for statistical computing (`src/nmath`). https://www.R-project.org/
- Simon R (1989). Optimal two-stage designs for phase II clinical trials. Control Clin Trials 10, 1–10.
- Wichura MJ (1988). Algorithm AS 241. Applied Statistics 37, 477–484.
