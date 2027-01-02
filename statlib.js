// Copyright (c) 2012-present Kengo Nagashima
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://www.gnu.org/licenses/>.
//
// statlib.js: numerical routines for jsN (distributions, root finding, integration, matrices).
//
// Load this file before jsn.js. It is a classic script written in ECMAScript 5 that defines only one
// global object, jsn; every function is called as jsn.<name>(...). It also runs in Node.js.
//
// Names and argument order follow R where possible: d = density or probability mass function,
// p = distribution function (lower tail), q = quantile. The exported pnorm, qnorm, dnorm, pt, qt and pf
// also accept R-style optional arguments (mean and standard deviation, non-centrality parameter);
// see publicOverrides near the end of this file.
// Arguments are not validated unless stated otherwise.
//
// Parts derived from third-party code or published algorithms (details in the comment of each
// function and in THIRD_PARTY_NOTICES.md; the full text of the GPL is in COPYING.txt):
//   dnorm, pnorm, qnorm, dt, pt, qt (central and noncentral), lbeta, dgamma, pgamma, qgamma, dchisq, pchisq,
//   qchisq, df (central and noncentral)
//                  ports of R's nmath library (dnorm.c, pnorm.c [Cody 1969], qnorm.c [AS 241, Wichura 1988],
//                  dt.c, pt.c, pnt.c [AS 243, Lenth 1989], qt.c [Hill 1970], qnt.c, dnt.c, lbeta.c,
//                  dgamma.c, dpois.c [Catherine Loader], pgamma.c [Morten Welinder], qgamma.c [AS 91, Best and
//                  Roberts 1975], dnchisq.c, pnchisq.c [AS 275, Ding 1992], qnchisq.c, bd0.c, df.c, dbinom.c and
//                  dbeta.c [Catherine Loader], dnf.c [Peter Ruckdeschel], dnbeta.c and their helpers;
//                  Copyright (C) 1998 Ross Ihaka; Copyright (C) 2000- The R Core Team; Copyright (C) 2005-6
//                  Morten Welinder; GNU GPL version 2 or later)
//   lgamma         Lanczos approximation (g = 7, 9 terms)
//   betain         Algorithm AS 63 (Majumder and Bhattacharjee, 1973), based on John Burkardt's C version
//                  (MIT licence; earlier versions GNU LGPL)
//   qbeta          Algorithm AS 109 (Cran, Martin and Thomas, 1977), as above
//   bvnu, pmvnorm  Alan Genz's BVNU / MVNDST (BSD-style licence; the full text is given before bvnu)
// All of these licences are compatible with the GNU GPL version 3, under which this file is distributed.

var jsn = jsn || {};

(function (jsn) {
  /**************************************/
  // Utilities
  /**************************************/

  /**
   * @brief Machine epsilon, found by repeated halving.
   * @returns {number} The smallest power of 2, eps, for which 1 + eps / 2 differs from 1 (2^-52 in IEEE double precision).
   */
  function mEps() {
    var machEps = 1.0;

    do {
      machEps /= 2.0;
    } while (1.0 + machEps / 2.0 != 1.0);

    return machEps;
  }

  var DBL_EPS = mEps();

  /**
   * @brief Rounds a number to n decimal places.
   * @param {number} num Number to round.
   * @param {number} n Number of decimal places.
   * @returns {number} Rounded value.
   */
  function round(num, n) {
    var tmp = Math.pow(10, n);
    return Math.round(num * tmp) / tmp;
  }

  /**************************************/
  // Special functions
  /**************************************/

  /**
   * @brief Logarithm of the gamma function.
   * @details Lanczos approximation with g = 7 and 9 coefficients.
   * For z <= 0 the reflection formula gives log|Gamma(z)|, as in R: +Infinity at the poles
   * (z = 0, -1, -2, ...) and NaN for NaN.
   * @param {number} z Argument.
   * @returns {number} log|Gamma(z)|.
   * @see Lanczos C (1964). A precision approximation of the gamma function. SIAM Journal on Numerical Analysis Ser. B 1, 86-96.
   */
  function lgamma(z) {
    var value;

    if (isNaN(z)) {
      value = NaN;
    } else if (z === Infinity || z === -Infinity) {
      value = Infinity;
    } else if (z <= 0.0) {
      // Reflection formula: Gamma(z) Gamma(1 - z) = pi / sin(pi z)
      if (z === Math.floor(z)) {
        value = Infinity;
      } else {
        value = Math.log(Math.PI / Math.abs(Math.sin(Math.PI * z))) - lgamma(1.0 - z);
      }
    } else {
      value =
        Math.log(
          0.1659470187408462e-6 / (z + 7.0) +
            0.9934937113930748e-5 / (z + 6.0) -
            0.1385710331296526 / (z + 5.0) +
            12.50734324009056 / (z + 4.0) -
            176.6150291498386 / (z + 3.0) +
            771.3234287757674 / (z + 2.0) -
            1259.139216722289 / (z + 1.0) +
            676.5203681218835 / z +
            0.9999999999995183
        ) +
        0.9189385332046727 -
        (z + 6.5) +
        (z - 0.5) * Math.log(z + 6.5);
    }

    return value;
  }

 // 2^-52 = 2.220446049250313e-16 (Number.EPSILON is not available in ECMAScript 5)
  /**
   * @brief Logarithm of the beta function.
   * @param {number} a First argument.
   * @param {number} b Second argument.
   * @returns {number} log B(a, b).
   */
  function lbeta(a, b) {
    // As in R's nmath/lbeta.c: for large arguments the Stirling corrections (lgammacor) avoid the
    // cancellation in lgamma(a) + lgamma(b) - lgamma(a + b).
    var p = Math.min(a, b),
      q = Math.max(a, b),
      corr;
    if (isNaN(a) || isNaN(b)) return NaN;
    if (p < 0) return NaN;
    if (p === 0) return Infinity;
    if (!isFinite(q)) return -Infinity;
    if (p >= 10) {
      corr = lgammacor(p) + lgammacor(q) - lgammacor(p + q);
      return (
        Math.log(q) * -0.5 +
        0.918938533204672741780329736406 +
        corr +
        (p - 0.5) * Math.log(p / (p + q)) +
        q * log1pBeta(-p / (p + q))
      );
    } else if (q >= 10) {
      corr = lgammacor(q) - lgammacor(p + q);
      return lgamma(p) + corr + p - p * Math.log(p + q) + (q - 0.5) * log1pBeta(-p / (p + q));
    }
    return lgamma(p) + lgamma(q) - lgamma(p + q);
  }

  /**
   * @private
   * @brief log(1 + x) for lbeta (Math.log1p is not available in ECMAScript 5).
   * @param {number} x Argument (x > -1).
   * @returns {number} log(1 + x).
   */
  function log1pBeta(x) {
    var u = 1 + x;
    if (u === 1) return x;
    return (Math.log(u) * x) / (u - 1);
  }

  /**
   * @private
   * @brief Stirling correction lgamma(x) - ((x - 0.5) log(x) - x + log(sqrt(2 pi))) for x >= 10.
   * @details Asymptotic series with Bernoulli numbers B_2, ..., B_16 (absolute error < 1e-17 for x >= 10).
   * @param {number} x Argument (x >= 10).
   * @returns {number} Correction term.
   */
  function lgammacor(x) {
    var x2;
    if (x > 1e8) return 1 / (12 * x);
    x2 = 1 / (x * x);
    return (
      (1 / 12 +
        x2 *
          (-1 / 360 +
            x2 *
              (1 / 1260 +
                x2 * (-1 / 1680 + x2 * (1 / 1188 + x2 * (-691 / 360360 + x2 * (1 / 156 + x2 * (-3617 / 122400)))))))) /
      x
    );
  }

  /**
   * @brief Binomial coefficient C(n, x), computed with lgamma.
   * @param {number} n Number of items.
   * @param {number} x Number chosen.
   * @returns {number} C(n, x), or NaN for invalid arguments (non-finite values, x > n).
   */
  function choose(n, x) {
    var d;

    if (!isFinite(x) | !isFinite(n) | (x > n)) {
      d = NaN;
    } else {
      d = Math.exp(lgamma(n + 1) - lgamma(n - x + 1) - lgamma(x + 1));
    }

    return d;
  }

  /**
   * @brief Logarithm of the binomial coefficient.
   * @param {number} n Number of items.
   * @param {number} k Number chosen.
   * @returns {number} log C(n, k).
   */
  function lchoose(n, k) {
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
  }

  /**
   * @brief Regularized incomplete beta function I_x(p, q), given log B(p, q).
   * @details Algorithm AS 63, based on John Burkardt's C version asa063 (MIT licence).
   * @param {number} x Upper limit of integration (0 <= x <= 1).
   * @param {number} p First shape parameter (p > 0).
   * @param {number} q Second shape parameter (q > 0).
   * @param {number} beta log B(p, q).
   * @returns {number} I_x(p, q), or NaN for invalid arguments.
   * @see Majumder KL, Bhattacharjee GP (1973). Algorithm AS 63: The incomplete beta integral. Applied Statistics 22, 409-411.
   */
  function betain(x, p, q, beta) {
    var acu = 0.1e-14;
    var ai, betain, cx, indx, ns, pp, psq, qq, rx, temp, term, value, xx;

    // Check the input arguments
    if (!(p > 0.0) || !(q > 0.0) || !(x >= 0.0) || 1.0 < x) {
      return NaN;
    }
    if ((x == 0.0) | (x == 1.0)) {
      return x;
    }

    // Change tail if necessary and determine S
    psq = p + q;
    cx = 1.0 - x;

    if (p < psq * x) {
      xx = cx;
      cx = x;
      pp = q;
      qq = p;
      indx = true;
    } else {
      xx = x;
      pp = p;
      qq = q;
      indx = false;
    }

    term = 1.0;
    ai = 1.0;
    value = 1.0;
    ns = Math.floor(qq + cx * psq);

    // Use the Soper reduction formula
    rx = xx / cx;
    temp = qq - ai;
    if (ns == 0) {
      rx = xx;
    }

    for (;;) {
      term = (term * temp * rx) / (pp + ai);
      value = value + term;
      temp = Math.abs(term);

      if ((temp <= acu) & (temp <= acu * value)) {
        value = (value * Math.exp(pp * Math.log(xx) + (qq - 1.0) * Math.log(cx) - beta)) / pp;
        if (indx) {
          value = 1.0 - value;
        }
        break;
      }

      ai = ai + 1.0;
      ns = ns - 1;

      if (0 <= ns) {
        temp = qq - ai;
        if (ns == 0) {
          rx = xx;
        }
      } else {
        temp = psq;
        psq = psq + 1.0;
      }
    }

    return value;
  }

  /**
   * @private
   * @brief Regularized incomplete gamma functions P(a, x) (lower) and Q(a, x) = 1 - P (upper) without cancellation.
   * @details Series expansion for x < a + 1, otherwise a continued fraction.
   * @param {number} a Shape parameter.
   * @param {number} x Argument.
   * @returns {{p: number, q: number}} Lower and upper regularized incomplete gamma functions.
   */
  function gammaPQ(a, x) {
    if (!(a > 0) || isNaN(x)) return { p: NaN, q: NaN };
    if (x <= 0) return { p: 0, q: 1 };
    if (x === Infinity) return { p: 1, q: 0 };
    var lnPre = a * Math.log(x) - x - lgamma(a);
    var maxit = 100000;
    if (x < a + 1) {
      var ap = a,
        del = 1 / a,
        sum = del;
      for (var n = 0; n < maxit; n++) {
        ap += 1;
        del *= x / ap;
        sum += del;
        if (Math.abs(del) < Math.abs(sum) * 1e-16) break;
      }
      var p = sum * Math.exp(lnPre);
      return { p: Math.min(1, p), q: Math.max(0, 1 - p) };
    }
    // Continued fraction (modified Lentz method)
    var tiny = 1e-300,
      b = x + 1 - a,
      c = 1 / tiny,
      d = 1 / b,
      h = d;
    for (var i = 1; i < maxit; i++) {
      var an = -i * (i - a);
      b += 2;
      d = an * d + b;
      if (Math.abs(d) < tiny) d = tiny;
      c = b + an / c;
      if (Math.abs(c) < tiny) c = tiny;
      d = 1 / d;
      var dl = d * c;
      h *= dl;
      if (Math.abs(dl - 1) < 1e-16) break;
    }
    var q = Math.exp(lnPre) * h;
    return { p: Math.max(0, 1 - q), q: Math.min(1, q) };
  }

  /**************************************/
  // Normal distribution
  // dnorm, pnorm and qnorm follow R's nmath/dnorm.c, pnorm.c and qnorm.c (Copyright (C) 1998 Ross Ihaka;
  // Copyright (C) 2000- The R Core Team; GNU GPL version 2 or later).
  /**************************************/

  var M_LN_SQRT_2PI = 0.918938533204672741780329736406; // log(sqrt(2 * pi))
  var M_LN_SQRT_PI = 0.572364942924700087071713675677; // log(sqrt(pi))
  var M_1_SQRT_2PI = 0.398942280401432677939946059934; // 1 / sqrt(2 * pi)
  var M_SQRT_2DPI = 0.797884560802865355879892119869; // sqrt(2 / pi)
  var M_SQRT_32 = 5.656854249492380195206754896838; // sqrt(32)
  var DBL_MIN = 2.2250738585072014e-308;
  var DBL_MAX = 1.7976931348623157e308;
  // dnorm(x) underflows to 0 for |x| > sqrt(-2 log(2) (DBL_MIN_EXP + 1 - DBL_MANT_DIG)) = 38.567...
  var DNORM_UNDERFLOW = Math.sqrt(2 * Math.LN2 * 1073);

  /**
   * @brief Density of the standard normal distribution.
   * @details As in R's nmath/dnorm.c: for |x| >= 5, x is split as x1 + x2 (x1 with 16 fractional bits)
   * so that exp(-x^2 / 2) keeps full relative accuracy. Exported as jsn.dnorm(x, mean = 0, sd = 1).
   * @param {number} x Standardized quantile (x - mean) / sd.
   * @param {number} [sigma=1] Standard deviation (the density is divided by it).
   * @returns {number} Density (0 for x = +-Infinity, NaN for NaN).
   */
  function dnorm(x, sigma) {
    var s = sigma === undefined ? 1 : sigma;
    if (isNaN(x)) return NaN;
    x = Math.abs(x);
    if (x < 5) return (M_1_SQRT_2PI * Math.exp(-0.5 * x * x)) / s;
    if (x > DNORM_UNDERFLOW) return 0;
    var x1 = Math.round(x * 65536) / 65536;
    var x2 = x - x1;
    return (M_1_SQRT_2PI / s) * (Math.exp(-0.5 * x1 * x1) * Math.exp((-0.5 * x2 - x1) * x2));
  }

  // Coefficients of Cody (1969) used in R's nmath/pnorm.c
  var PNORM_A = [
    2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249, 0.065682337918207449113
  ];
  var PNORM_B = [47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956];
  var PNORM_C = [
    0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226, 2494.5375852903726711,
    6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218, 1.0765576773720192317e-8
  ];
  var PNORM_D = [
    22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755, 18615.571640885098091,
    34900.952721145977266, 38912.003286093271411, 19685.429676859990727
  ];
  var PNORM_P = [
    0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466, 2.9112874951168792e-5,
    0.02307344176494017303
  ];
  var PNORM_Q = [
    1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244, 7.29751555083966205e-5
  ];

  /**
   * @brief Distribution function of the standard normal distribution.
   * @details As in R's nmath/pnorm.c (pnorm_both): Cody (1969) rational Chebyshev approximations, with
   * exp(-x^2 / 2) split as in dnorm for full relative accuracy in the tails. Exported as
   * jsn.pnorm(q, mean = 0, sd = 1, lowerTail = true).
   * @param {number} x Quantile.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(Z <= x), or P(Z > x) if lowerTail is false (NaN for NaN).
   * @see Cody WJ (1969). Rational Chebyshev approximations for the error function. Mathematics of Computation 23, 631-637.
   */
  function pnorm(x, lowerTail) {
    var lower = lowerTail !== false;
    var cum, ccum, xnum, xden, xsq, del, temp, i;
    if (isNaN(x)) return NaN;
    var y = Math.abs(x);
    if (y <= 0.67448975) {
      // |x| <= qnorm(3/4)
      if (y > DBL_EPS * 0.5) {
        xsq = x * x;
        xnum = PNORM_A[4] * xsq;
        xden = xsq;
        for (i = 0; i < 3; i++) {
          xnum = (xnum + PNORM_A[i]) * xsq;
          xden = (xden + PNORM_B[i]) * xsq;
        }
      } else {
        xnum = xden = 0.0;
      }
      temp = (x * (xnum + PNORM_A[3])) / (xden + PNORM_B[3]);
      return lower ? 0.5 + temp : 0.5 - temp;
    }
    if (y <= M_SQRT_32) {
      // qnorm(3/4) < |x| <= sqrt(32)
      xnum = PNORM_C[8] * y;
      xden = y;
      for (i = 0; i < 7; i++) {
        xnum = (xnum + PNORM_C[i]) * y;
        xden = (xden + PNORM_D[i]) * y;
      }
      temp = (xnum + PNORM_C[7]) / (xden + PNORM_D[7]);
    } else if ((lower && -38.4674 < x && x < 8.2924) || (!lower && -8.2924 < x && x < 38.4674)) {
      // sqrt(32) < |x| < 38.4674 (the boundary of R >= 4.5.0; 37.5193 up to R 4.4.x): asymptotic form
      xsq = 1.0 / (x * x);
      xnum = PNORM_P[5] * xsq;
      xden = xsq;
      for (i = 0; i < 4; i++) {
        xnum = (xnum + PNORM_P[i]) * xsq;
        xden = (xden + PNORM_Q[i]) * xsq;
      }
      temp = (xsq * (xnum + PNORM_P[4])) / (xden + PNORM_Q[4]);
      temp = (M_1_SQRT_2PI - temp) / y;
    } else {
      // the probability is 0 or 1 in double precision
      return x > 0 === lower ? 1 : 0;
    }
    xsq = Math.floor(y * 16) / 16;
    del = (y - xsq) * (y + xsq);
    cum = Math.exp(-xsq * xsq * 0.5) * Math.exp(-del * 0.5) * temp; // P(Z <= -|x|)
    ccum = 1.0 - cum;
    if (x > 0) {
      temp = cum;
      cum = ccum;
      ccum = temp;
    }
    return lower ? cum : ccum;
  }

  /**
   * @brief Quantile of the standard normal distribution.
   * @details As in R's nmath/qnorm.c: Algorithm AS 241 (Wichura 1988, PPND16), relative accuracy about 1e-16,
   * and for subnormal p the asymptotic formula of Maechler (2022).
   * Exported as jsn.qnorm(p, mean = 0, sd = 1, lowerTail = true).
   * @param {number} p Probability.
   * @param {boolean} [lowerTail=true] false: p is an upper tail probability.
   * @returns {number} Quantile; -Infinity / Infinity for p = 0 / 1 (reversed if lowerTail is false), NaN for p
   * outside [0, 1] or NaN.
   * @see Wichura MJ (1988). Algorithm AS 241: The percentage points of the normal distribution. Applied Statistics 37, 477-484.
   * Maechler M (2022). Asymptotic tail formulas for gaussian quantiles. https://CRAN.R-project.org/package=DPQ/vignettes/qnorm-asymp.pdf
   */
  function qnorm(p, lowerTail) {
    var lower = lowerTail !== false;
    var q, r, val;
    if (isNaN(p) || p < 0 || p > 1) return NaN;
    if (p === 0) return lower ? -Infinity : Infinity;
    if (p === 1) return lower ? Infinity : -Infinity;
    var pLower = lower ? p : 0.5 - p + 0.5; // lower tail probability
    q = pLower - 0.5;
    if (Math.abs(q) <= 0.425) {
      // 0.075 <= p <= 0.925
      r = 0.180625 - q * q;
      return (
        (q *
          (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r +
            45921.953931549871457) *
            r +
            13731.693765509461125) *
            r +
            1971.5909503065514427) *
            r +
            133.14166789178437745) *
            r +
            3.387132872796366608)) /
        (((((((r * 5226.495278852854561 + 28729.085735721942674) * r + 39307.89580009271061) * r +
          21213.794301586595867) *
          r +
          5394.1960214247511077) *
          r +
          687.1870074920579083) *
          r +
          42.313330701600911252) *
          r +
          1.0)
      );
    }
    // r = sqrt(-log(min(p, 1 - p))), where the smaller tail probability is taken from the argument directly
    var pSmall = q > 0 ? (lower ? 0.5 - p + 0.5 : p) : pLower;
    var lp = Math.log(pSmall);
    r = Math.sqrt(-lp);
    if (r <= 5.0) {
      // min(p, 1 - p) >= exp(-25)
      r -= 1.6;
      val =
        (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r +
          1.27045825245236838258) *
          r +
          3.64784832476320460504) *
          r +
          5.7694972214606914055) *
          r +
          4.6303378461565452959) *
          r +
          1.42343711074968357734) /
        (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r +
          0.14810397642748007459) *
          r +
          0.68976733498510000455) *
          r +
          1.6763848301838038494) *
          r +
          2.05319162663775882187) *
          r +
          1.0);
    } else if (r <= 27) {
      // exp(-729) <= min(p, 1 - p) < exp(-25)
      r -= 5.0;
      val =
        (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r +
          0.026532189526576123093) *
          r +
          0.29656057182850489123) *
          r +
          1.7848265399172913358) *
          r +
          5.4637849111641143699) *
          r +
          6.6579046435011037772) /
        (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r +
          7.868691311456132591e-4) *
          r +
          0.0148753612908506148525) *
          r +
          0.13692988092273580531) *
          r +
          0.59983220655588793769) *
          r +
          1.0);
    } else {
      // min(p, 1 - p) < exp(-729) (subnormal p): asymptotic expansion of Maechler (2022) as in R >= 4.3.0
      var s2 = -2 * lp;
      var x2 = s2 - Math.log(2 * Math.PI * s2);
      x2 = s2 - Math.log(2 * Math.PI * x2) - 2 / (2 + x2);
      x2 = s2 - Math.log(2 * Math.PI * x2) + 2 * log1p(-(1 - 1 / (4 + x2)) / (2 + x2));
      x2 = s2 - Math.log(2 * Math.PI * x2) + 2 * log1p(-(1 - (1 - 5 / (6 + x2)) / (4 + x2)) / (2 + x2));
      x2 =
        s2 - Math.log(2 * Math.PI * x2) + 2 * log1p(-(1 - (1 - (5 - 9 / (8 + x2)) / (6 + x2)) / (4 + x2)) / (2 + x2));
      val = Math.sqrt(x2);
    }
    return q < 0.0 ? -val : val;
  }

  /**
   * @brief Normal density with mean and standard deviation, with R's handling of special values.
   * @param {number} x Quantile.
   * @param {number} mean Mean.
   * @param {number} sd Standard deviation (sd < 0 gives NaN; sd = 0 gives a point mass at mean).
   * @returns {number} Density.
   */
  function dnormGeneral(x, mean, sd) {
    if (isNaN(x) || isNaN(mean) || isNaN(sd)) return NaN;
    if (sd < 0) return NaN;
    if (!isFinite(sd)) return 0;
    if (!isFinite(x) && mean === x) return NaN;
    if (sd === 0) return x === mean ? Infinity : 0;
    var z = (x - mean) / sd;
    if (!isFinite(z)) return 0;
    return dnorm(z, sd);
  }

  /**
   * @brief Normal distribution function with mean and standard deviation, with R's handling of special values.
   * @param {number} q Quantile.
   * @param {number} mean Mean.
   * @param {number} sd Standard deviation (sd < 0 gives NaN; sd = 0 gives a point mass at mean).
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} Probability.
   */
  function pnormGeneral(q, mean, sd, lowerTail) {
    var lower = lowerTail !== false;
    if (isNaN(q) || isNaN(mean) || isNaN(sd)) return NaN;
    if (!isFinite(q) && mean === q) return NaN;
    if (sd < 0) return NaN;
    if (sd === 0) return q < mean === lower ? 0 : 1;
    var z = (q - mean) / sd;
    if (!isFinite(z)) return q < mean === lower ? 0 : 1;
    return pnorm(z, lower);
  }

  /**
   * @brief Normal quantile with mean and standard deviation, with R's handling of special values.
   * @param {number} p Probability.
   * @param {number} mean Mean.
   * @param {number} sd Standard deviation (sd < 0 gives NaN; sd = 0 gives mean).
   * @param {boolean} [lowerTail=true] false: p is an upper tail probability.
   * @returns {number} Quantile.
   */
  function qnormGeneral(p, mean, sd, lowerTail) {
    if (isNaN(p) || isNaN(mean) || isNaN(sd)) return NaN;
    if (p < 0 || p > 1) return NaN;
    if (p === 0 || p === 1) return qnorm(p, lowerTail);
    if (sd < 0) return NaN;
    if (sd === 0) return mean;
    return mean + sd * qnorm(p, lowerTail);
  }

  /**************************************/
  // t distribution
  /**************************************/

  /**
   * @private
   * @brief log(1 + x), accurate also for small |x| (Math.log1p is not available in ECMAScript 5).
   * @param {number} x Argument (x > -1).
   * @returns {number} log(1 + x).
   */
  function log1p(x) {
    var u = 1 + x;
    if (u === 1) return x;
    if (u === Infinity) return Infinity;
    return (Math.log(u) * x) / (u - 1);
  }

  /**
   * @private
   * @brief exp(x) - 1, accurate also for small |x| (Math.expm1 is not available in ECMAScript 5).
   * @param {number} x Argument.
   * @returns {number} exp(x) - 1.
   */
  function expm1(x) {
    var u = Math.exp(x);
    if (u === 1) return x;
    if (u - 1 === -1) return -1;
    if (u === Infinity) return Infinity;
    return ((u - 1) * x) / Math.log(u);
  }

  // stirlerr(n) for n = 0, 0.5, 1, ..., 15 (index 2n), from R's nmath/stirlerr.c
  var SFERR_HALVES = [
    0.0, 0.1534264097200273452913848, 0.0810614667953272582196702, 0.0548141210519176538961390,
    0.0413406959554092940938221, 0.03316287351993628748511048, 0.02767792568499833914878929,
    0.02374616365629749597132920, 0.02079067210376509311152277, 0.01848845053267318523077934,
    0.01664469118982119216319487, 0.01513497322191737887351255, 0.01387612882307074799874573,
    0.01281046524292022692424986, 0.01189670994589177009505572, 0.01110455975820691732662991,
    0.010411265261972096497478567, 0.009799416126158803298389475, 0.009255462182712732917728637,
    0.008768700134139385462952823, 0.008330563433362871256469318, 0.007934114564314020547248100,
    0.007573675487951840794972024, 0.007244554301320383179543912, 0.006942840107209529865664152,
    0.006665247032707682442354394, 0.006408994188004207068439631, 0.006171712263039457647532867,
    0.005951370112758847735624416, 0.005746216513010115682023589, 0.005554733551962801371038690
  ];
  /**
   * @private
   * @brief Error term of Stirling's approximation, log(n!) - log(sqrt(2 pi n) (n / e)^n).
   * @details As in R's nmath/stirlerr.c (exact values for n = 0.5, 1, ..., 15; series for n > 15).
   * @param {number} n Argument (n > 0).
   * @returns {number} Stirling error.
   */
  function stirlerr(n) {
    var S0 = 0.083333333333333333333, // 1/12
      S1 = 0.00277777777777777777778, // 1/360
      S2 = 0.00079365079365079365079365, // 1/1260
      S3 = 0.000595238095238095238095238, // 1/1680
      S4 = 0.0008417508417508417508417508; // 1/1188
    var nn;
    if (n <= 15.0) {
      nn = n + n;
      if (nn === Math.floor(nn)) return SFERR_HALVES[nn];
      return lgamma(n + 1.0) - (n + 0.5) * Math.log(n) + n - M_LN_SQRT_2PI;
    }
    nn = n * n;
    if (n > 500) return (S0 - S1 / nn) / n;
    if (n > 80) return (S0 - (S1 - S2 / nn) / nn) / n;
    if (n > 35) return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
    return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
  }

  /**
   * @private
   * @brief Deviance term x log(x / np) + np - x, computed without cancellation (R's nmath/bd0.c).
   * @param {number} x First argument.
   * @param {number} np Second argument (np > 0).
   * @returns {number} Deviance term.
   */
  function bd0(x, np) {
    var v, s, s1, ej, j;
    if (!isFinite(x) || !isFinite(np) || np === 0.0) return NaN;
    if (Math.abs(x - np) < 0.1 * (x + np)) {
      v = (x - np) / (x + np);
      s = (x - np) * v;
      if (Math.abs(s) < DBL_MIN) return s;
      ej = 2 * x * v;
      v *= v;
      for (j = 1; j < 1000; j++) {
        ej *= v;
        s1 = s;
        s += ej / (2 * j + 1);
        if (s === s1) return s;
      }
    }
    return x * Math.log(x / np) + np - x;
  }

  /**
   * @brief Density of the (central) t distribution.
   * @details As in R's nmath/dt.c (Loader's saddle point form with stirlerr and bd0, accurate for large df).
   * Exported as jsn.dt(x, df, ncp).
   * @param {number} x Quantile.
   * @param {number} df Degrees of freedom (df > 0; Infinity gives the standard normal density).
   * @returns {number} Density, or NaN for NaN arguments and df <= 0.
   */
  function dt(x, df) {
    var n = df;
    if (isNaN(x) || isNaN(n) || n <= 0) return NaN;
    if (!isFinite(x)) return 0;
    if (!isFinite(n)) return dnorm(x);
    var t = -bd0(n / 2.0, (n + 1) / 2.0) + stirlerr((n + 1) / 2.0) - stirlerr(n / 2.0);
    var x2n = (x * x) / n,
      ax = 0,
      lx2n,
      u;
    var lrg = x2n > 1.0 / DBL_EPS;
    if (lrg) {
      ax = Math.abs(x);
      lx2n = Math.log(ax) - Math.log(n) / 2.0;
      u = n * lx2n;
    } else if (x2n > 0.2) {
      lx2n = Math.log(1 + x2n) / 2.0;
      u = n * lx2n;
    } else {
      lx2n = log1p(x2n) / 2.0;
      u = -bd0(n / 2.0, (n + x * x) / 2.0) + (x * x) / 2.0;
    }
    return Math.exp(t - u) * M_1_SQRT_2PI * (lrg ? Math.sqrt(n) / ax : Math.exp(-lx2n));
  }

  /**
   * @private
   * @brief Regularized incomplete beta function I_x(a, b) for the t distribution, given x and 1 - x.
   * @details Continued fraction (modified Lentz), evaluated on the side where it converges quickly; the
   * prefactor x^a (1 - x)^b / B(a, b) uses log(x) and log(1 - x) supplied by the caller, so that both
   * tails stay accurate and large a or b (large df) need few iterations.
   * @param {number} x Argument in [0, 1].
   * @param {number} cx 1 - x, computed accurately by the caller.
   * @param {number} lx log(x).
   * @param {number} lcx log(1 - x).
   * @param {number} a First shape parameter (a > 0).
   * @param {number} b Second shape parameter (b > 0).
   * @returns {number} I_x(a, b).
   */
  function ibetaT(x, cx, lx, lcx, a, b) {
    var swap, t, front, f, c, d, m, m2, aa, del;
    var TINY = 1e-300;
    if (x <= 0) return 0;
    if (cx <= 0) return 1;
    swap = x > (a + 1) / (a + b + 2);
    if (swap) {
      t = x;
      x = cx;
      cx = t;
      t = lx;
      lx = lcx;
      lcx = t;
      t = a;
      a = b;
      b = t;
    }
    front = Math.exp(a * lx + b * lcx - lbeta(a, b)) / a;
    c = 1;
    d = 1 - ((a + b) * x) / (a + 1);
    if (Math.abs(d) < TINY) d = TINY;
    d = 1 / d;
    f = d;
    for (m = 1; m <= 100000; m++) {
      m2 = 2 * m;
      aa = (m * (b - m) * x) / ((a + m2 - 1) * (a + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < TINY) d = TINY;
      c = 1 + aa / c;
      if (Math.abs(c) < TINY) c = TINY;
      d = 1 / d;
      f *= d * c;
      aa = (-(a + m) * (a + b + m) * x) / ((a + m2) * (a + m2 + 1));
      d = 1 + aa * d;
      if (Math.abs(d) < TINY) d = TINY;
      c = 1 + aa / c;
      if (Math.abs(c) < TINY) c = TINY;
      d = 1 / d;
      del = d * c;
      f *= del;
      if (Math.abs(del - 1) < 1e-16) break;
    }
    t = front * f;
    return swap ? 1 - t : t;
  }

  /**
   * @private
   * @brief Upper tail probability P(T > t) of the central t distribution for large df, by quadrature.
   * @details Double exponential (exp-sinh) rule for the integral of dt() over (t, Infinity): v = exp(pi/2 sinh(s)),
   * step 1/16 (about 100 evaluations of the density; relative error below 1e-13 for df > 1e4 in checks against
   * 60-digit values).
   * @param {number} t Quantile (t >= 0).
   * @param {number} n Degrees of freedom.
   * @returns {number} P(T > t).
   */
  function ptTailQuad(t, n) {
    var h = 1 / 16,
      K = 72, // 4.5 / h
      s = 0,
      k,
      u,
      v,
      f;
    for (k = -K; k <= K; k++) {
      u = k * h;
      v = Math.exp((Math.PI / 2) * sinh(u));
      f = dt(t + v, n);
      if (f === 0 && k > 0) break;
      s += f * v * (Math.PI / 2) * cosh(u);
    }
    return s * h;
  }

  /**
   * @private
   * @brief Hyperbolic sine and cosine (Math.sinh / Math.cosh are not available in ECMAScript 5).
   * @param {number} x Argument.
   * @returns {number} sinh(x) or cosh(x).
   */
  function sinh(x) {
    return Math.abs(x) < 1e-5 ? x + (x * x * x) / 6 : (Math.exp(x) - Math.exp(-x)) / 2;
  }
  function cosh(x) {
    return (Math.exp(x) + Math.exp(-x)) / 2;
  }

  /**
   * @private
   * @brief Distribution function of the central t distribution.
   * @details As in R's nmath/pt.c: the tail probability is computed from the incomplete beta function
   * without forming 1 - p, so that both tails are accurate.
   * @param {number} x Quantile.
   * @param {number} n Degrees of freedom (n > 0; Infinity gives the standard normal distribution).
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(T <= x), or P(T > x) if lowerTail is false.
   */
  function ptCentral(x, n, lowerTail) {
    var lower = lowerTail !== false;
    var val, nx;
    if (isNaN(x) || isNaN(n) || n <= 0) return NaN;
    if (!isFinite(x)) return x < 0 ? (lower ? 0 : 1) : lower ? 1 : 0;
    if (!isFinite(n)) return lower ? pnorm(x) : pnorm(-x);
    nx = 1 + (x / n) * x;
    if (nx > 1e100) {
      val = Math.exp(-0.5 * n * (2 * Math.log(Math.abs(x)) - Math.log(n)) - lbeta(0.5 * n, 0.5) - Math.log(0.5 * n));
    } else {
      // P(|T| > |x|) = I_{n / (n + x^2)}(n/2, 1/2), with y = x^2 / (n + x^2) and 1 - y = 1 / nx
      var x2 = x * x,
        y = x2 / (n + x2),
        ly = 2 * Math.log(Math.abs(x)) - Math.log(n + x2),
        lcy = -log1p(x2 / n);
      if (x2 < (3 * n) / (n + 2)) {
        // here P(|T| > |x|) > 0.08: 1 - I_y(1/2, n/2) has no cancellation
        val = 1 - ibetaT(y, 1 / nx, ly, lcy, 0.5, n / 2.0);
      } else if (n > 1e4) {
        // the continued fraction loses accuracy for large n (x close to 1): integrate the density instead
        val = 2 * ptTailQuad(Math.abs(x), n);
      } else {
        val = ibetaT(1 / nx, y, lcy, ly, n / 2.0, 0.5);
      }
    }
    if (x <= 0) lower = !lower;
    val /= 2.0;
    return lower ? 0.5 - val + 0.5 : val;
  }

  /**
   * @private
   * @brief Distribution function of the non-central t distribution.
   * @details Algorithm AS 243 (Lenth 1989) with the changes in R's nmath/pnt.c: error bound 1e-12,
   * at most 1000 iterations, and the normal approximation of Abramowitz and Stegun 26.7.10 for df > 4e5 or
   * |ncp| > 37.62. ncp = 0 gives the central t distribution.
   * @param {number} t Quantile.
   * @param {number} df Degrees of freedom (df > 0).
   * @param {number} ncp Non-centrality parameter.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(T <= t), or P(T > t) if lowerTail is false.
   * @see Lenth RV (1989). Algorithm AS 243: Cumulative distribution function of the non-central t distribution. Applied Statistics 38, 185-189.
   */
  function pnt(t, df, ncp, lowerTail) {
    var lower = lowerTail !== false;
    var albeta, a, b, del, errbd, lambda, rxb, tt, x, geven, godd, p, q, s, tnc, xeven, xodd, it, negdel, s2;
    var itrmax = 1000,
      errmax = 1.0e-12;

    if (isNaN(t) || isNaN(df) || isNaN(ncp) || df <= 0.0) return NaN;
    if (ncp === 0.0) return ptCentral(t, df, lower);
    if (!isFinite(t)) return t < 0 ? (lower ? 0 : 1) : lower ? 1 : 0;

    if (t >= 0.0) {
      negdel = false;
      tt = t;
      del = ncp;
    } else {
      // pt(t, df, ncp) <= pt(0, df, ncp) = pnorm(-ncp)
      if (ncp > 40 && lower) return 0;
      negdel = true;
      tt = -t;
      del = -ncp;
    }

    if (df > 4e5 || del * del > 2 * Math.LN2 * 1021) {
      // Abramowitz and Stegun 26.7.10
      s = 1.0 / (4.0 * df);
      var z = (tt * (1.0 - s) - del) / Math.sqrt(1.0 + tt * tt * 2.0 * s);
      return lower !== negdel ? pnorm(z) : pnorm(-z);
    }

    // Twin series (Guenther 1978)
    x = t * t;
    rxb = df / (x + df); // 1 - x, accurately
    var lx = 2 * Math.log(Math.abs(t)) - Math.log(x + df),
      lrxb = -log1p(x / df);
    x = x / (x + df); // in [0, 1)
    if (x > 0.0) {
      lambda = del * del;
      p = 0.5 * Math.exp(-0.5 * lambda);
      if (p === 0.0) {
        // underflow
        return lower !== negdel ? 0 : 1;
      }
      q = M_SQRT_2DPI * p * del;
      s = 0.5 - p;
      if (s < 1e-7) s = -0.5 * expm1(-0.5 * lambda);
      a = 0.5;
      b = 0.5 * df;
      xodd = ibetaT(x, rxb, lx, lrxb, a, b);
      rxb = Math.exp(b * lrxb); // (1 - x)^b
      albeta = lbeta(0.5, b); // = log(sqrt(pi)) + lgamma(b) - lgamma(b + 1/2)
      godd = 2.0 * rxb * Math.exp(a * lx - albeta);
      tnc = b * x;
      xeven = tnc < DBL_EPS ? tnc : 1.0 - rxb;
      geven = tnc * rxb;
      tnc = p * xodd + q * xeven;
      for (it = 1; it <= itrmax; it++) {
        a += 1.0;
        xodd -= godd;
        xeven -= geven;
        godd *= (x * (a + b - 1.0)) / a;
        geven *= (x * (a + b - 0.5)) / (a + 0.5);
        p *= lambda / (2 * it);
        q *= lambda / (2 * it + 1);
        tnc += p * xodd + q * xeven;
        s -= p;
        if (s < -1.0e-10) break; // rounding error (full precision may not have been achieved)
        if (s <= 0 && it > 1) break;
        errbd = 2.0 * s * (xodd - godd);
        if (Math.abs(errbd) < errmax) break; // convergence
      }
    } else {
      tnc = 0.0;
    }
    tnc += pnorm(-del);

    lower = lower !== negdel;
    s2 = Math.min(tnc, 1.0);
    return lower ? s2 : 0.5 - s2 + 0.5;
  }

  /**
   * @brief Distribution function of the t distribution (central or non-central).
   * @details Exported as jsn.pt(q, df, ncp, lowerTail). Central (ncp omitted or 0): R's nmath/pt.c;
   * non-central: R's nmath/pnt.c (AS 243).
   * @param {number} q Quantile.
   * @param {number} df Degrees of freedom (df > 0).
   * @param {number} [ncp=0] Non-centrality parameter.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(T <= q), or P(T > q) if lowerTail is false; NaN for NaN arguments and df <= 0.
   */
  function pt(q, df, ncp, lowerTail) {
    if (ncp === undefined || ncp === 0) return ptCentral(q, df, lowerTail);
    return pnt(q, df, ncp, lowerTail);
  }

  /**
   * @private
   * @brief cot(pi x / 2)-type helper: 1 / tan(pi x) for 0 < x <= 1/2, accurate near x = 1/2.
   * @param {number} x Argument.
   * @returns {number} 1 / tan(pi x).
   */
  function cotpi(x) {
    return x < 0.25 ? 1.0 / Math.tan(Math.PI * x) : Math.tan(Math.PI * (0.5 - x));
  }

  /**
   * @brief Quantile of the (central) t distribution.
   * @details As in R's nmath/qt.c: Hill (1970) Algorithm 396 as a starting value, refined by Taylor
   * (2-term) / Newton steps on pt() (Hill 1981); exact formulas for df = 1 and 2; bisection for df < 1.
   * Exported as jsn.qt(p, df, ncp, lowerTail).
   * @param {number} p Probability.
   * @param {number} df Degrees of freedom (df > 0).
   * @param {boolean} [lowerTail=true] false: p is an upper tail probability.
   * @returns {number} Quantile; -Infinity / Infinity at p = 0 / 1; NaN for NaN, df <= 0 and p outside [0, 1].
   * @see Hill GW (1970). Algorithm 396: Student's t-quantiles. Communications of the ACM 13, 619-620.
   * Hill GW (1981). Remark on Algorithm 396. ACM Transactions on Mathematical Software 7, 250-251.
   */
  function qt(p, df, lowerTail) {
    var lower = lowerTail !== false;
    var eps = 1.0e-12;
    var ndf = df;
    var P, q, neg, it, x, y, a, b, c, d, pp, ux, lx, nx, iter, Pok;

    if (isNaN(p) || isNaN(ndf)) return NaN;
    if (p < 0 || p > 1) return NaN;
    if (ndf <= 0) return NaN;
    if (p === 0) return lower ? -Infinity : Infinity;
    if (p === 1) return lower ? Infinity : -Infinity;

    if (ndf < 1) {
      // Invert pt() by bisection (as in R)
      var accu = 1e-13,
        Eps = 1e-11;
      p = lower ? p : 0.5 - p + 0.5;
      if (p > 1 - DBL_EPS) return Infinity;
      pp = Math.min(1 - DBL_EPS, p * (1 + Eps));
      for (ux = 1.0; ux < DBL_MAX && ptCentral(ux, ndf, true) < pp; ux *= 2);
      pp = p * (1 - Eps);
      for (lx = -1.0; lx > -DBL_MAX && ptCentral(lx, ndf, true) > pp; lx *= 2);
      iter = 0;
      do {
        nx = 0.5 * (lx + ux);
        if (ptCentral(nx, ndf, true) > p) ux = nx;
        else lx = nx;
      } while ((ux - lx) / Math.abs(nx) > accu && ++iter < 1000);
      return 0.5 * (lx + ux);
    }

    if (ndf > 1e20) return lower ? qnorm(p) : -qnorm(p);

    neg = lower ? p < 0.5 : p > 0.5;
    // P = 2 * min(p, 1 - p)
    P = neg ? 2 * (lower ? p : 0.5 - p + 0.5) : 2 * (lower ? 0.5 - p + 0.5 : p);

    if (Math.abs(ndf - 2) < eps) {
      // df = 2
      if (P > DBL_MIN) {
        if (3 * P < DBL_EPS) q = 1 / Math.sqrt(P);
        else if (P > 0.9) q = (1 - P) * Math.sqrt(2 / (P * (2 - P)));
        else q = Math.sqrt(2 / (P * (2 - P)) - 2);
      } else {
        q = Infinity;
      }
    } else if (ndf < 1 + eps) {
      // df = 1: Cauchy
      if (P === 1) q = 0;
      else if (P > 0) q = cotpi(P / 2);
      else q = Infinity;
    } else {
      // usual case, including e.g. df = 1.1
      a = 1 / (ndf - 0.5);
      b = 48 / (a * a);
      c = (((20700 * a) / b - 98) * a - 16) * a + 96.36;
      d = ((94.5 / (b + c) - 3) / b + 1) * Math.sqrt((a * Math.PI) / 2) * ndf;
      y = Math.pow(d * P, 2.0 / ndf);
      Pok = y >= DBL_EPS;
      if (!Pok) {
        x = (Math.log(d) + Math.LN2 + Math.log(P / 2)) / ndf;
        y = Math.exp(2 * x);
      }
      if ((ndf < 2.1 && P > 0.5) || y > 0.05 + a) {
        // Asymptotic inverse expansion about the normal
        x = qnorm(0.5 * P);
        y = x * x;
        if (ndf < 5) c += 0.3 * (ndf - 4.5) * (x + 0.6);
        c = (((0.05 * d * x - 5) * x - 7) * x - 2) * x + b + c;
        y = (((((0.4 * y + 6.3) * y + 36) * y + 94.5) / c - y - 3) / b + 1) * x;
        y = expm1(a * y * y);
        q = Math.sqrt(ndf * y);
      } else if (!Pok && x < -Math.LN2 * 53) {
        q = Math.sqrt(ndf) * Math.exp(-x);
      } else {
        y =
          ((1 / (((ndf + 6) / (ndf * y) - 0.089 * d - 0.822) * (ndf + 2) * 3) + 0.5 / (ndf + 4)) * y - 1) *
            ((ndf + 1) / (ndf + 2)) +
          1 / y;
        q = Math.sqrt(ndf * y);
      }
      // 2-term Taylor expansion improvement (Hill 1981)
      it = 0;
      while (
        it++ < 10 &&
        (y = dt(q, ndf)) > 0 &&
        isFinite((x = (ptCentral(q, ndf, false) - P / 2) / y)) &&
        Math.abs(x) > 1e-14 * Math.abs(q)
      ) {
        q += x * (1 + (x * q * (ndf + 1)) / (2 * (q * q + ndf)));
      }
    }
    return neg ? -q : q;
  }

  /**
   * @private
   * @brief Quantile of the non-central t distribution.
   * @details As in R's nmath/qnt.c: bracketing and bisection on pnt() (relative accuracy 1e-13).
   * @param {number} p Probability.
   * @param {number} df Degrees of freedom (df > 0).
   * @param {number} ncp Non-centrality parameter.
   * @param {boolean} [lowerTail=true] false: p is an upper tail probability.
   * @returns {number} Quantile.
   */
  function qtNoncentral(p, df, ncp, lowerTail) {
    var lower = lowerTail !== false;
    var accu = 1e-13,
      Eps = 1e-11;
    var ux, lx, nx, pp;
    if (isNaN(p) || isNaN(df) || isNaN(ncp)) return NaN;
    if (df <= 0.0) return NaN;
    if (ncp === 0.0 && df >= 1.0) return qt(p, df, lower);
    if (p < 0 || p > 1) return NaN;
    if (p === 0) return lower ? -Infinity : Infinity;
    if (p === 1) return lower ? Infinity : -Infinity;
    if (!isFinite(df)) return ncp + (lower ? qnorm(p) : -qnorm(p));

    p = lower ? p : 0.5 - p + 0.5;
    if (p > 1 - DBL_EPS) return Infinity;
    pp = Math.min(1 - DBL_EPS, p * (1 + Eps));
    for (ux = Math.max(1.0, ncp); ux < DBL_MAX && pnt(ux, df, ncp, true) < pp; ux *= 2);
    pp = p * (1 - Eps);
    for (lx = Math.min(-1.0, -ncp); lx > -DBL_MAX && pnt(lx, df, ncp, true) > pp; lx *= 2);
    do {
      nx = 0.5 * (lx + ux);
      if (pnt(nx, df, ncp, true) > p) ux = nx;
      else lx = nx;
    } while (ux - lx > Math.max(Math.abs(lx), Math.abs(ux)) * accu);
    return 0.5 * (lx + ux);
  }

  /**
   * @private
   * @brief Density of the non-central t distribution.
   * @details As in R's nmath/dnt.c: computed from pnt() by the identity
   * f(x) = (df / |x|) |F_{df+2}(x sqrt((df + 2) / df)) - F_df(x)|; normal density for df > 1e8.
   * @param {number} x Quantile.
   * @param {number} df Degrees of freedom (df > 0).
   * @param {number} ncp Non-centrality parameter.
   * @returns {number} Density.
   */
  function dtNoncentral(x, df, ncp) {
    var u;
    if (isNaN(x) || isNaN(df) || isNaN(ncp)) return NaN;
    if (df <= 0.0) return NaN;
    if (ncp === 0.0) return dt(x, df);
    if (!isFinite(x)) return 0;
    if (!isFinite(df) || df > 1e8) return dnorm(x - ncp);
    if (Math.abs(x) > Math.sqrt(df * DBL_EPS)) {
      u =
        Math.log(df) -
        Math.log(Math.abs(x)) +
        Math.log(Math.abs(pnt(x * Math.sqrt((df + 2) / df), df + 2, ncp, true) - pnt(x, df, ncp, true)));
    } else {
      u = lgamma((df + 1) / 2) - lgamma(df / 2) - (M_LN_SQRT_PI + 0.5 * (Math.log(df) + ncp * ncp));
    }
    return Math.exp(u);
  }

  /**************************************/
  // Gamma and chi-squared distributions
  // dgamma, pgamma, qgamma, dchisq, pchisq and qchisq (central and noncentral) follow R's nmath/dgamma.c,
  // dpois.c (Catherine Loader), bd0.c (ebd0 by Morten Welinder), pgamma.c (Morten Welinder), qgamma.c (AS 91),
  // dnchisq.c, pnchisq.c (AS 275) and qnchisq.c (Copyright (C) 1998 Ross Ihaka; Copyright (C) 2000- The R Core
  // Team; Copyright (C) 2005-6 Morten Welinder; GNU GPL version 2 or later).
  /**************************************/

  var M_SQRT_2PI = 2.506628274631000502415765284811; // sqrt(2 * pi)
  var X_LRG = 2.86111748575702815380240589208115399625e307; // 2^1023 / pi
  var PG_SCALEFACTOR = Math.pow(2, 256);
  var PG_M_CUTOFF = (Math.LN2 * 1024) / DBL_EPS; // log(2) * DBL_MAX_EXP / DBL_EPSILON

  /**
   * @private
   * @brief x * 2^k without intermediate overflow or underflow of 2^k.
   * @param {number} x Number.
   * @param {number} k Integer exponent.
   * @returns {number} x * 2^k.
   */
  function ldexp(x, k) {
    while (k > 1000) {
      x *= Math.pow(2, 1000);
      k -= 1000;
    }
    while (k < -1000) {
      x *= Math.pow(2, -1000);
      k += 1000;
    }
    return x * Math.pow(2, k);
  }

  /**
   * @private
   * @brief Split a positive finite number as r * 2^e with r in [0.5, 1) (C's frexp).
   * @param {number} v Positive finite number.
   * @returns {number[]} [r, e].
   */
  function frexp(v) {
    var e = Math.floor(Math.log(v) / Math.LN2) + 1;
    var r = ldexp(v, -e);
    while (r < 0.5) {
      r *= 2;
      e--;
    }
    while (r >= 1) {
      r /= 2;
      e++;
    }
    return [r, e];
  }

  var BD0_SCALE = [
    [0.6931471824645996, -1.9046542121259336e-9, -8.78318373858934e-17, 3.061840738529369e-24],
    [0.6853040456771851, -4.2578264469739224e-8, -1.1723105396588968e-15, 6.20339263720161e-23],
    [0.6773988008499146, 2.274189014883632e-8, 1.4411920431605914e-15, 7.046384546650164e-23],
    [0.6699305772781372, -4.8293856025338755e-8, -8.664795531738382e-16, 7.049557660755325e-24],
    [0.6624060869216919, -4.791602492559832e-8, -2.161508226230938e-15, 7.092968360825275e-23],
    [0.6548244953155518, 6.237715233226027e-9, 1.1806699607549086e-16, 6.660323533535123e-25],
    [0.6471850872039795, -4.220866856030625e-8, -1.3817589176253094e-15, -1.1159932395766606e-23],
    [0.6400018930435181, -4.979170142860312e-8, 4.887013763907625e-16, 1.6847465694533583e-23],
    [0.6327667236328125, -5.406177194799966e-8, -2.7224545250006775e-15, -2.9070780223955397e-23],
    [0.6249561309814453, 3.285935434860221e-8, 1.201672936775467e-16, -8.668233185091897e-24],
    [0.6181373596191406, -6.406189467789147e-11, 3.550580962335878e-18, -3.623679406748965e-25],
    [0.6107416152954102, 4.229853800552519e-8, 1.548143293520366e-15, -5.446353118719766e-23],
    [0.6032907962799072, 5.515817491641428e-8, 2.1193636784238266e-15, 1.247109826410663e-22],
    [0.5963221788406372, 3.28135385530004e-9, -1.4033469816541837e-16, 5.544061982643074e-24],
    [0.5893045663833618, 4.307998580088679e-8, -3.2446651600595306e-15, -2.569782398567476e-23],
    [0.5822374820709229, -3.983067387025585e-8, 2.9387905513776885e-15, 1.6124430498687833e-22],
    [0.5751199722290039, 2.242384056216906e-9, -2.204516403537114e-17, 4.078543753751354e-25],
    [0.5685046911239624, 4.422870603093543e-8, 2.7879957109977287e-16, -9.741708794029408e-24],
    [0.5618454217910767, 2.147161382026752e-8, 1.3374919170106156e-15, -2.326922260336506e-23],
    [0.554580807685852, 4.57783499996367e-9, 2.633145912141026e-16, 2.070995903387998e-23],
    [0.5478278398513794, -7.667999568639061e-9, 6.199095327775322e-16, 6.341979011056023e-24],
    [0.5410289764404297, -3.7302321231891256e-8, -3.3801781496424835e-15, 1.4469198371142414e-22],
    [0.5347557067871094, 4.382891916066001e-8, -8.601820749692393e-16, -8.775950563978016e-24],
    [0.5278670787811279, 1.0839714903454478e-8, -4.480281248130319e-16, 3.8840996084516777e-23],
    [0.5215104818344116, 4.2031594205127476e-8, 1.211009992711288e-15, -2.3206744819671555e-23],
    [0.5145297050476074, -1.2322940889930578e-8, 2.820084495413274e-16, 1.880026562185923e-23],
    [0.5080875158309937, -1.2297126872340414e-8, -4.295835588700959e-16, -1.8036626177499945e-23],
    [0.5016034841537476, 5.9145378372704727e-8, 1.2728561033550608e-15, -5.824094430019416e-23],
    [0.4950772523880005, 1.4409851090135817e-8, -6.381910184083422e-17, -3.500509376717118e-25],
    [0.48910707235336304, 2.745798610703787e-8, -1.4470418644525664e-15, 4.211866896949939e-23],
    [0.4824984669685364, 1.762245460668055e-8, 4.128675224747099e-16, 2.6082691866392177e-23],
    [0.4764525294303894, -1.2470243504481004e-8, -9.162193924794196e-17, 3.765782542240376e-24],
    [0.469759464263916, -5.450353945946063e-9, -4.304846960468561e-16, 2.074710343707083e-25],
    [0.46363574266433716, -1.7013046527125653e-9, 7.601622738878589e-18, -2.0415879231895994e-25],
    [0.4574742913246155, 6.943684516258486e-10, -2.5461310777374286e-17, 5.5412533419976475e-25],
    [0.4512746334075928, 1.0731865174307131e-8, 6.374000219845047e-16, 3.901547318408994e-23],
    [0.44503629207611084, 2.8650656958006948e-8, -9.155352545558342e-16, -4.7365878254772817e-23],
    [0.43938833475112915, 2.6186132373595683e-8, 1.3619601577579505e-15, -5.2672794844240613e-23],
    [0.4330751895904541, 1.9065733880552216e-8, 1.014319201479946e-15, 1.0145670737413337e-22],
    [0.42735910415649414, -1.141359362577532e-8, 1.3242044582274781e-16, -1.0240055893684678e-23],
    [0.42096930742263794, -1.2778508917676845e-8, 6.143525731270704e-16, 1.419242178938019e-23],
    [0.4151833653450012, -7.767916088141646e-9, 5.955443124124071e-16, 2.732668133771502e-23],
    [0.4093637466430664, 1.8807551072086426e-9, 1.9153331349462894e-16, -5.6208063158075e-24],
    [0.40351009368896484, -2.0416603518924603e-8, -2.93405013148838e-16, 1.894346911970581e-24],
    [0.39762192964553833, 1.0016001361634608e-9, 2.2863242352463633e-17, 9.458133611770764e-25],
    [0.3916988968849182, 1.545909711353488e-8, 1.0962823446210085e-15, 3.108302239821126e-23],
    [0.3864043951034546, -2.076412375373593e-9, 1.5073464810114547e-16, 7.412449454375094e-24],
    [0.38041436672210693, -8.244395388601333e-9, 1.4866224964678982e-16, -3.927292740683968e-24],
    [0.3743882179260254, 9.158529934438775e-9, 5.656919067358501e-16, 3.4213474905617904e-23],
    [0.36900103092193604, -2.2253590969967263e-8, 6.231405399548338e-16, -2.1564751355837555e-23],
    [0.36358463764190674, -2.6778728567933285e-8, -9.943908455716573e-16, -4.704929732945495e-24],
    [0.35745590925216675, -2.033036139437172e-8, -1.5794492077344114e-15, 6.318678032068057e-23],
    [0.3519763946533203, 2.850385882879891e-8, -9.566434575519799e-16, -6.409595040255684e-24],
    [0.3464667797088623, -1.236265312343221e-8, -6.003368248279719e-16, -2.860901497105794e-24],
    [0.3409265875816345, -6.110413286464222e-10, 1.7467136243918857e-17, 1.9962587429804357e-25],
    [0.3353555202484131, 2.167272583619706e-8, -1.0918773497788125e-15, -3.047574780704126e-23],
    [0.33045530319213867, -1.608884048209802e-8, -3.833435008838916e-16, -7.683741875124221e-24],
    [0.3248254060745239, 2.801670362373443e-8, -2.0725720961098414e-16, 1.3160777896524739e-23],
    [0.3191636800765991, 2.6222629401218e-8, -1.3995222573204161e-15, 8.599883909680833e-23],
    [0.31418323516845703, 2.6826626253750874e-8, -9.792556373536439e-16, 2.2954960929108544e-23],
    [0.3084607720375061, 1.368350943664609e-8, 5.591995050742643e-16, -1.1938701403427125e-23],
    [0.3034266233444214, -8.629042369534545e-9, -5.222554219259392e-16, 3.228770766379237e-23],
    [0.2983669638633728, 8.688424202318856e-9, 2.764116793423446e-16, -1.0171858868428321e-23],
    [0.29255300760269165, -4.91631446664087e-9, 2.562284723960507e-16, -2.6341575505102177e-23],
    [0.28743791580200195, -1.3782395669181824e-8, 7.29039351877645e-16, -4.431977943282236e-24],
    [0.28229647874832153, 2.3770866164340987e-8, 6.449228392264254e-16, 3.417536976845211e-23],
    [0.27712851762771606, 1.4733029018998423e-8, 6.793364114448283e-16, 3.593898034032222e-24],
    [0.27193373441696167, -1.8933320689029642e-8, 7.77939410955583e-16, 2.591972424742619e-23],
    [0.2667117714881897, 1.4300387263244119e-11, -7.458876800955772e-19, 4.247418782257993e-26],
    [0.2622140049934387, 7.802219315067305e-9, 5.022431038767539e-16, -2.4063174816868367e-23],
    [0.25694090127944946, 2.9618050234603288e-8, 7.279528203645545e-16, 2.638556081145549e-23],
    [0.2516399025917053, -6.44787778725231e-9, 4.122028133693521e-16, 7.427559296153698e-24],
    [0.2470736801624298, -1.9981829524340355e-9, -1.0909757890855787e-16, 6.236552089808213e-24],
    [0.24171993136405945, 5.523085988556886e-9, -2.686547633696265e-16, -2.764495989170092e-24],
    [0.23710808157920837, 1.0085374313462125e-8, -4.775626813761317e-16, 2.330620598032363e-23],
    [0.231700599193573, -1.3946383603524737e-8, 1.0970921279709183e-17, 3.229909378627549e-25],
    [0.22704219818115234, -6.451284839670279e-9, -4.2529947798112047e-16, -1.0260254677162862e-23],
    [0.2223619818687439, 1.4110645096820917e-8, 6.025568981827254e-16, 1.9385180739531644e-23],
    [0.21765980124473572, -8.286782815503102e-9, 5.232363919579781e-16, 5.078443538654066e-23],
    [0.21214580535888672, -8.254218641923217e-9, 3.255553133321774e-16, 1.571430013634162e-23],
    [0.20739519596099854, -1.6149279691290985e-9, 2.1131592679643073e-17, 1.4275617427027514e-24],
    [0.20262190699577332, 8.597639933327628e-9, -3.3804619056798137e-16, 2.5623235609364303e-24],
    [0.19782572984695435, 1.348296585490516e-8, -3.2024568730231384e-16, -2.5712252251631252e-23],
    [0.1930064558982849, 9.956859781112826e-10, 9.001674563844606e-17, -3.754797654135173e-24],
    [0.1889725625514984, 4.2415360113068346e-9, 3.8086815297465933e-16, -2.1147402916208568e-23],
    [0.18411031365394592, 6.931054841174955e-9, -3.4784858522920016e-16, 2.4665943434547742e-23],
    [0.17922431230545044, 5.0739235035734964e-9, 3.2221329189922637e-16, -1.0379009008973928e-23],
    [0.17431432008743286, 3.794385250444066e-9, 3.190066898587176e-16, 2.0292714723890484e-23],
    [0.17020416259765625, 3.4223344158590407e-9, -1.8846416901959178e-16, 1.1415315069779235e-23],
    [0.16524958610534668, -1.3210039284672348e-8, -2.3213954359040806e-16, 3.043054213286757e-24],
    [0.1602703034877777, 6.007922159767531e-9, -7.521047737154288e-17, -1.2649106048711768e-25],
    [0.15610191226005554, -1.2301535790015805e-8, 3.0175617567361414e-16, -8.633806506327147e-24],
    [0.15191605687141418, -1.4845571882915465e-8, -3.265830289949929e-16, -1.5268151962784823e-23],
    [0.14686977863311768, -4.6748995785605985e-9, -4.294291341758996e-16, 1.328295982896899e-23],
    [0.142645001411438, 9.186472027522541e-9, -8.049373155998929e-16, 1.437998766909278e-23],
    [0.1384023129940033, 9.86511672351753e-9, -8.837306496940929e-16, 7.295324909194215e-24],
    [0.1332872211933136, 9.990350768873668e-10, 3.316946610734358e-17, 2.7351440526086287e-24],
    [0.129004567861557, -7.46120853989396e-9, -6.212113165383437e-16, 1.855187264989731e-24],
    [0.12470348179340363, -3.2924463155836747e-9, -7.404120132741752e-17, 1.3246955625609024e-24],
    [0.12038381397724152, 3.3791991427278845e-9, 1.6214981996371606e-16, -6.00070673940474e-24],
    [0.11604541540145874, 3.5638392237302696e-10, -7.354219635108878e-18, 7.794312440645008e-26],
    [0.11168810725212097, 3.136765958089427e-9, -8.994406293238225e-19, -7.920937558182207e-26],
    [0.10731174051761627, -4.728527791542092e-9, -4.2976339455270984e-16, 5.351143287258107e-24],
    [0.10291612148284912, 2.8332007850906393e-9, 4.925742757234052e-17, 2.794436810397303e-24],
    [0.09850110113620758, 4.970725164810119e-9, 4.130512756847049e-16, 6.313449560595865e-25],
    [0.09406651556491852, -6.525850970717784e-9, -1.3492816627243298e-16, -9.079650179574527e-24],
    [0.08961215615272522, 2.5369617517867482e-9, 1.6110664594961319e-16, -5.189504504486964e-24],
    [0.08603434264659882, -5.304795713811927e-9, 5.127575488441481e-17, 1.463615545692133e-24],
    [0.08154398202896118, 2.0112156384755053e-9, 8.065769331577608e-17, -3.0150319017810437e-24],
    [0.07703337073326111, 5.7495661565099e-9, -2.503851097302985e-16, -1.846143093040508e-23],
    [0.07250232994556427, 1.177662634077592e-9, -3.525476857925506e-17, 1.3164077898906505e-24],
    [0.0688626617193222, -7.043545302565235e-9, 2.49712406751501e-16, 1.0686882487619963e-23],
    [0.06429435312747955, -2.422082090447475e-9, -2.0555896149129847e-16, 8.602907613530545e-24],
    [0.0606246218085289, 7.905943261166115e-12, -8.270443345471096e-19, -2.3533820836754142e-26],
    [0.056018441915512085, -5.139745296034448e-10, -3.811651571366802e-17, 1.9072195442219776e-24],
    [0.052318163216114044, -3.5574325707443677e-9, 9.191155834145393e-17, -5.321463973420977e-24],
    [0.04767347127199173, -1.8026349302147082e-9, 1.0329634289704177e-16, -2.2283569301283993e-24],
    [0.04394212365150452, -1.795005699634089e-9, -5.3817402974104447e-17, -1.3996196977941442e-24],
    [0.040196798741817474, 3.8451930528538014e-10, -2.4485452721520977e-17, -7.386769024377949e-26],
    [0.0354953333735466, -3.5901653872016936e-10, -2.073207767866976e-17, -2.412097216555168e-26],
    [0.0317181795835495, 6.87235046648027e-10, -6.430478093749473e-18, 1.3508692031871337e-25],
    [0.02792670577764511, 7.568773385813188e-10, -4.22031585165944e-17, 2.534760563692782e-24],
    [0.02412080392241478, -1.1255707477175747e-9, 4.89700584100947e-17, 1.4172214525647275e-24],
    [0.01934296265244484, 1.9068610579431322e-10, -1.0635946218849709e-17, -5.300489542457734e-25],
    [0.015504186972975731, -4.3701048335620385e-10, 6.61106154763715e-18, 2.5398086818405174e-25],
    [0.01165061630308628, 9.168890091615367e-10, -1.5848697818454755e-17, -1.350491609984469e-24],
    [0.007782140746712685, -3.046577434773212e-10, 7.793435996762285e-18, 4.660100148208369e-25],
    [0.0038986406289041042, -2.1324678134426733e-10, 1.2541658163801307e-19, 8.745035431740123e-27],
    [0.0, 0.0, 0.0, 0.0]
  ];

  /**
   * @private
   * @brief x log(x / M) + M - x in two parts [yh, yl] (yh + yl), accurate also for large x and M (R's ebd0).
   * @param {number} x First argument (x >= 0).
   * @param {number} M Second argument (M >= 0).
   * @returns {number[]} [yh, yl].
   */
  function ebd0(x, M) {
    var yh = 0,
      yl = 0;
    function add1(d) {
      var d1 = Math.floor(d + 0.5);
      yh += d1;
      yl += d - d1;
    }
    if (x === M) return [0, 0];
    if (x === 0) return [M, 0];
    if (M === 0) return [Infinity, 0];
    if (M / x === Infinity) return [M, 0];
    var re = frexp(M / x),
      r = re[0],
      e = re[1];
    if (Math.LN2 * -e > 1 + DBL_MAX / x) return [Infinity, 0];
    var i = Math.floor((r - 0.5) * 256 + 0.5);
    var f = Math.floor(1024 / (0.5 + i / 256) + 0.5);
    var fg = ldexp(f, -(e + 10));
    if (fg === Infinity) return [Infinity, 0];
    add1(-x * log1pmx((M * fg - x) / x));
    if (fg === 1) return [yh, yl];
    for (var j = 0; j < 4; j++) {
      add1(x * BD0_SCALE[i][j]);
      add1(-x * BD0_SCALE[0][j] * e);
      if (!isFinite(yh)) return [Infinity, 0];
    }
    add1(M);
    add1(-M * fg);
    return [yh, yl];
  }

  /**
   * @private
   * @brief Continued fraction sum_{k >= 0} x^k / (i + k d) used by log1pmx and lgamma1p (R's logcf).
   */
  function logcf(x, i, d, eps) {
    var c1 = 2 * d,
      c2 = i + d,
      c4 = c2 + d,
      a1 = c2,
      b1 = i * (c2 - i * x),
      b2 = d * d * x,
      a2 = c4 * c2 - b2,
      c3;
    b2 = c4 * b1 - i * b2;
    while (Math.abs(a2 * b1 - a1 * b2) > Math.abs(eps * b1 * b2)) {
      c3 = c2 * c2 * x;
      c2 += d;
      c4 += d;
      a1 = c4 * a2 - c3 * a1;
      b1 = c4 * b2 - c3 * b1;
      c3 = c1 * c1 * x;
      c1 += d;
      c4 += d;
      a2 = c4 * a1 - c3 * a2;
      b2 = c4 * b1 - c3 * b2;
      if (Math.abs(b2) > PG_SCALEFACTOR) {
        a1 /= PG_SCALEFACTOR;
        b1 /= PG_SCALEFACTOR;
        a2 /= PG_SCALEFACTOR;
        b2 /= PG_SCALEFACTOR;
      } else if (Math.abs(b2) < 1 / PG_SCALEFACTOR) {
        a1 *= PG_SCALEFACTOR;
        b1 *= PG_SCALEFACTOR;
        a2 *= PG_SCALEFACTOR;
        b2 *= PG_SCALEFACTOR;
      }
    }
    return a2 / b2;
  }

  /**
   * @private
   * @brief log(1 + x) - x, accurate also for small |x| (R's log1pmx).
   */
  function log1pmx(x) {
    if (x > 1 || x < -0.79149064) return log1p(x) - x;
    var r = x / (2 + x),
      y = r * r;
    if (Math.abs(x) < 1e-2) {
      return r * ((((2 / 9) * y + 2 / 7) * y + 2 / 5) * y + 2 / 3) * y - r * x;
    }
    return r * (2 * y * logcf(y, 3, 2, 1e-14) - x);
  }

  // (zeta(i + 2) - 1) / (i + 2), i = 0, ..., 39 (R's lgamma1p)
  var LGAMMA1P_COEFFS = [
    0.3224670334241132182362075833230126, 0.6735230105319809513324605383715e-1, 0.2058080842778454787900092413529198e-1,
    0.7385551028673985266273097291406834e-2, 0.2890510330741523285752988298486755e-2,
    0.1192753911703260977113935692828109e-2, 0.5096695247430424223356548135815582e-3,
    0.2231547584535793797614188036013401e-3, 0.994575127818085337145958900319017e-4,
    0.4492623673813314170020750240635786e-4, 0.2050721277567069155316650397830591e-4,
    0.9439488275268395903987425104415055e-5, 0.4374866789907487804181793223952411e-5,
    0.2039215753801366236781900709670839e-5, 0.9551412130407419832857179772951265e-6,
    0.4492469198764566043294290331193655e-6, 0.2120718480555466586923135901077628e-6,
    0.1004322482396809960872083050053344e-6, 0.476981016936398056576019341724673e-7,
    0.2271109460894316491031998116062124e-7, 0.1083865921489695409107491757968159e-7,
    0.5183475041970046655121248647057669e-8, 0.2483674543802478317185008663991718e-8,
    0.119214014058609120744254820277464e-8, 0.5731367241678862013330194857961011e-9,
    0.2759522885124233145178149692816341e-9, 0.1330476437424448948149715720858008e-9,
    0.6422964563838100022082448087644648e-10, 0.3104424774732227276239215783404066e-10,
    0.1502138408075414217093301048780668e-10, 0.7275974480239079662504549924814047e-11,
    0.3527742476575915083615072228655483e-11, 0.1711991790559617908601084114443031e-11,
    0.8315385841420284819798357793954418e-12, 0.4042200525289440065536008957032895e-12,
    0.1966475631096616490411045679010286e-12, 0.9573630387838555763782200936508615e-13,
    0.4664076026428374224576492565974577e-13, 0.2273736960065972320633279596737272e-13,
    0.1109139947083452201658320007192334e-13
  ];

  /**
   * @private
   * @brief log(Gamma(1 + a)), accurate also for small |a| (R's lgamma1p).
   */
  function lgamma1p(a) {
    if (Math.abs(a) >= 0.5) return lgamma(a + 1);
    var lgam = 0.2273736845824652515226821577978691e-12 * logcf(-a / 2, 42, 1, 1e-14);
    for (var i = 39; i >= 0; i--) lgam = LGAMMA1P_COEFFS[i] - a * lgam;
    return (a * lgam - 0.5772156649015328606065120900824024) * a - log1pmx(a);
  }

  /**
   * @private
   * @brief log(1 - exp(x)) for x <= 0 without cancellation (R_Log1_Exp).
   */
  function log1mexp(x) {
    return x > -Math.LN2 ? Math.log(-expm1(x)) : log1p(-Math.exp(x));
  }

  /**
   * @private
   * @brief Poisson probability lambda^x exp(-lambda) / Gamma(x + 1) for real x >= 0 (R's dpois_raw).
   * @param {number} x Count (need not be an integer).
   * @param {number} lambda Mean.
   * @param {boolean} logp true returns the logarithm.
   * @returns {number} Probability or its logarithm.
   */
  function dpoisRaw(x, lambda, logp) {
    if (lambda === 0) return x === 0 ? (logp ? 0 : 1) : logp ? -Infinity : 0;
    if (!isFinite(lambda) || x < 0) return logp ? -Infinity : 0;
    if (x <= lambda * DBL_MIN) return logp ? -lambda : Math.exp(-lambda);
    if (lambda < x * DBL_MIN) {
      if (!isFinite(x)) return logp ? -Infinity : 0;
      var v = -lambda + x * Math.log(lambda) - lgamma(x + 1);
      return logp ? v : Math.exp(v);
    }
    var y = ebd0(x, lambda),
      yh = y[0],
      yl = y[1] + stirlerr(x);
    var lrg = x >= X_LRG;
    var r = lrg ? M_SQRT_2PI * Math.sqrt(x) : 2 * Math.PI * x;
    return logp
      ? -yl - yh - (lrg ? Math.log(r) : 0.5 * Math.log(r))
      : (Math.exp(-yl) * Math.exp(-yh)) / (lrg ? r : Math.sqrt(r));
  }

  /**
   * @private
   * @brief dpois(x_plus_1 - 1, lambda) for real arguments (R's dpois_wrap in pgamma.c).
   */
  function dpoisWrap(xPlus1, lambda, logp) {
    if (!isFinite(lambda)) return logp ? -Infinity : 0;
    if (xPlus1 > 1) return dpoisRaw(xPlus1 - 1, lambda, logp);
    if (lambda > Math.abs(xPlus1 - 1) * PG_M_CUTOFF) {
      var v = -lambda - lgamma(xPlus1);
      return logp ? v : Math.exp(v);
    }
    var d = dpoisRaw(xPlus1, lambda, logp);
    return logp ? d + Math.log(xPlus1 / lambda) : d * (xPlus1 / lambda);
  }

  /**
   * @private
   * @brief Incomplete gamma function for x < 1 (Abramowitz and Stegun 6.5.29; R's pgamma_smallx).
   */
  function pgammaSmallx(x, alph, lower, logp) {
    var sum = 0,
      c = alph,
      n = 0,
      term;
    do {
      n++;
      c *= -x / n;
      term = c / (alph + n);
      sum += term;
    } while (Math.abs(term) > DBL_EPS * Math.abs(sum));
    if (lower) {
      var f1 = logp ? log1p(sum) : 1 + sum;
      var f2;
      if (alph > 1) {
        f2 = dpoisRaw(alph, x, logp);
        f2 = logp ? f2 + x : f2 * Math.exp(x);
      } else if (logp) {
        f2 = alph * Math.log(x) - lgamma1p(alph);
      } else {
        f2 = Math.pow(x, alph) / Math.exp(lgamma1p(alph));
      }
      return logp ? f1 + f2 : f1 * f2;
    }
    var lf2 = alph * Math.log(x) - lgamma1p(alph);
    if (logp) return log1mexp(log1p(sum) + lf2);
    var f2m1 = expm1(lf2);
    return -(sum + f2m1 + sum * f2m1);
  }

  /** @private R's pd_upper_series: sum_{n >= 0} x^(n+1) / (y (y+1) ... (y+n)). */
  function pdUpperSeries(x, y, logp) {
    var term = x / y,
      sum = term;
    do {
      y++;
      term *= x / y;
      sum += term;
    } while (term > sum * DBL_EPS);
    return logp ? Math.log(sum) : sum;
  }

  /** @private R's pd_lower_cf: continued fraction for the scaled upper tail. */
  function pdLowerCf(y, d) {
    var f = 0,
      of,
      f0,
      i,
      c2,
      c3,
      c4,
      a1,
      b1,
      a2,
      b2;
    if (y === 0) return 0;
    f0 = y / d;
    if (Math.abs(y - 1) < Math.abs(d) * DBL_EPS) return f0;
    if (f0 > 1) f0 = 1;
    c2 = y;
    c4 = d;
    a1 = 0;
    b1 = 1;
    a2 = y;
    b2 = d;
    while (b2 > PG_SCALEFACTOR) {
      a1 /= PG_SCALEFACTOR;
      b1 /= PG_SCALEFACTOR;
      a2 /= PG_SCALEFACTOR;
      b2 /= PG_SCALEFACTOR;
    }
    i = 0;
    of = -1;
    while (i < 200000) {
      i++;
      c2--;
      c3 = i * c2;
      c4 += 2;
      a1 = c4 * a2 + c3 * a1;
      b1 = c4 * b2 + c3 * b1;
      i++;
      c2--;
      c3 = i * c2;
      c4 += 2;
      a2 = c4 * a1 + c3 * a2;
      b2 = c4 * b1 + c3 * b2;
      if (b2 > PG_SCALEFACTOR) {
        a1 /= PG_SCALEFACTOR;
        b1 /= PG_SCALEFACTOR;
        a2 /= PG_SCALEFACTOR;
        b2 /= PG_SCALEFACTOR;
      }
      if (b2 !== 0) {
        f = a2 / b2;
        if (Math.abs(f - of) <= DBL_EPS * Math.max(f0, Math.abs(f))) return f;
        of = f;
      }
    }
    return f;
  }

  /** @private R's pd_lower_series: sum_{n >= 0} y (y-1) ... (y-n) / lambda^(n+1). */
  function pdLowerSeries(lambda, y) {
    var term = 1,
      sum = 0;
    while (y >= 1 && term > sum * DBL_EPS) {
      term *= y / lambda;
      sum += term;
      y--;
    }
    if (y !== Math.floor(y)) sum += term * pdLowerCf(y, lambda + 1 - y);
    return sum;
  }

  /**
   * @private
   * @brief log P(Z <= x) (or log P(Z > x)) of the standard normal distribution (log_p branch of R's pnorm_both).
   * @param {number} x Quantile.
   * @param {boolean} [lowerTail=true] false gives the upper tail.
   * @returns {number} Log probability.
   */
  function pnormLog(x, lowerTail) {
    var lower = lowerTail !== false;
    var xnum, xden, xsq, del, temp, cum, ccum, i;
    if (isNaN(x)) return NaN;
    var y = Math.abs(x);
    if (y <= 0.67448975) {
      if (y > DBL_EPS * 0.5) {
        xsq = x * x;
        xnum = PNORM_A[4] * xsq;
        xden = xsq;
        for (i = 0; i < 3; i++) {
          xnum = (xnum + PNORM_A[i]) * xsq;
          xden = (xden + PNORM_B[i]) * xsq;
        }
      } else {
        xnum = xden = 0.0;
      }
      temp = (x * (xnum + PNORM_A[3])) / (xden + PNORM_B[3]);
      return Math.log(lower ? 0.5 + temp : 0.5 - temp);
    }
    if (y <= M_SQRT_32) {
      xnum = PNORM_C[8] * y;
      xden = y;
      for (i = 0; i < 7; i++) {
        xnum = (xnum + PNORM_C[i]) * y;
        xden = (xden + PNORM_D[i]) * y;
      }
      temp = (xnum + PNORM_C[7]) / (xden + PNORM_D[7]);
    } else if (y < 1e170) {
      xsq = 1.0 / (x * x);
      xnum = PNORM_P[5] * xsq;
      xden = xsq;
      for (i = 0; i < 4; i++) {
        xnum = (xnum + PNORM_P[i]) * xsq;
        xden = (xden + PNORM_Q[i]) * xsq;
      }
      temp = (xsq * (xnum + PNORM_P[4])) / (xden + PNORM_Q[4]);
      temp = (M_1_SQRT_2PI - temp) / y;
    } else {
      return x > 0 === lower ? 0 : -Infinity;
    }
    xsq = Math.floor(y * 16) / 16;
    del = (y - xsq) * (y + xsq);
    cum = -xsq * xsq * 0.5 - del * 0.5 + Math.log(temp); // log P(Z <= -|x|)
    ccum = log1p(-Math.exp(-xsq * xsq * 0.5) * Math.exp(-del * 0.5) * temp);
    if (x > 0) {
      temp = cum;
      cum = ccum;
      ccum = temp;
    }
    return lower ? cum : ccum;
  }

  /** @private R's dpnorm: dnorm(x) / pnorm(x, lower_tail) with lp = log pnorm(x, lower_tail). */
  function dpnorm(x, lower, lp) {
    if (x < 0) {
      x = -x;
      lower = !lower;
    }
    if (x > 10 && !lower) {
      var term = 1 / x,
        sum = term,
        x2 = x * x,
        i = 1;
      do {
        term *= -i / x2;
        sum += term;
        i += 2;
      } while (Math.abs(term) > DBL_EPS * sum);
      return 1 / sum;
    }
    return dnorm(x) / Math.exp(lp);
  }

  var PPOIS_A = [
    -1e99,
    2 / 3,
    -4 / 135,
    8 / 2835,
    16 / 8505,
    -8992 / 12629925,
    -334144 / 492567075,
    698752 / 1477701225
  ];
  var PPOIS_B = [
    -1e99,
    1 / 12,
    1 / 288,
    -139 / 51840,
    -571 / 2488320,
    163879 / 209018880,
    5246819 / 75246796800,
    -534703531 / 902961561600
  ];

  /** @private R's ppois_asymp: asymptotic expansion of the Poisson distribution function. */
  function ppoisAsymp(x, lambda, lower, logp) {
    var i;
    var dfm = lambda - x;
    var pt_ = -log1pmx(dfm / x);
    var s2pt = Math.sqrt(2 * x * pt_);
    if (dfm < 0) s2pt = -s2pt;
    var res12 = 0,
      res1_term = Math.sqrt(x),
      res1_ig = res1_term,
      res2_term = s2pt,
      res2_ig = s2pt;
    for (i = 1; i < 8; i++) {
      res12 += res1_ig * PPOIS_A[i];
      res12 += res2_ig * PPOIS_B[i];
      res1_term *= pt_ / i;
      res2_term *= (2 * pt_) / (2 * i + 1);
      res1_ig = res1_ig / x + res1_term;
      res2_ig = res2_ig / x + res2_term;
    }
    var elfb = x,
      elfb_term = 1;
    for (i = 1; i < 8; i++) {
      elfb += elfb_term * PPOIS_B[i];
      elfb_term /= x;
    }
    if (!lower) elfb = -elfb;
    var f = res12 / elfb;
    if (logp) {
      var np = pnormLog(s2pt, !lower);
      return np + log1p(f * dpnorm(s2pt, !lower, np));
    }
    return pnorm(s2pt, !lower) + f * dnorm(s2pt);
  }

  /**
   * @private
   * @brief Regularized incomplete gamma function P(alph, x) or Q(alph, x) (R's pgamma_raw, Morten Welinder).
   * @param {number} x Argument (scale 1).
   * @param {number} alph Shape (alph > 0).
   * @param {boolean} lower true for P (lower tail), false for Q.
   * @param {boolean} logp true returns the logarithm.
   * @returns {number} Probability or its logarithm.
   */
  function pgammaRaw(x, alph, lower, logp) {
    var res, sum, d;
    if (x <= 0) return lower ? (logp ? -Infinity : 0) : logp ? 0 : 1;
    if (x === Infinity) return lower ? (logp ? 0 : 1) : logp ? -Infinity : 0;
    if (x < 1) {
      res = pgammaSmallx(x, alph, lower, logp);
    } else if (x <= alph - 1 && x < 0.8 * (alph + 50)) {
      // large alph compared to x
      sum = pdUpperSeries(x, alph, logp);
      d = dpoisWrap(alph, x, logp);
      if (!lower) res = logp ? log1mexp(d + sum) : 1 - d * sum;
      else res = logp ? sum + d : sum * d;
    } else if (alph - 1 < x && alph < 0.8 * (x + 50)) {
      // large x compared to alph
      d = dpoisWrap(alph, x, logp);
      if (alph < 1) {
        if (x * DBL_EPS > 1 - alph) {
          sum = logp ? 0 : 1;
        } else {
          var f = (pdLowerCf(alph, x - (alph - 1)) * x) / alph;
          sum = logp ? Math.log(f) : f;
        }
      } else {
        sum = pdLowerSeries(x, alph - 1);
        sum = logp ? log1p(sum) : 1 + sum;
      }
      if (!lower) res = logp ? sum + d : sum * d;
      else res = logp ? log1mexp(d + sum) : 1 - d * sum;
    } else {
      // x >= 1 and x fairly near alph
      res = ppoisAsymp(alph - 1, x, !lower, logp);
    }
    // results close to DBL_MIN lose accuracy to underflow: redo in log scale
    if (!logp && res < DBL_MIN / DBL_EPS) return Math.exp(pgammaRaw(x, alph, lower, true));
    return res;
  }

  /**
   * @private
   * @brief Gamma density with shape and scale, optionally on the log scale (R's dgamma).
   */
  function dgammaScale(x, shape, scale, logp) {
    if (isNaN(x) || isNaN(shape) || isNaN(scale)) return NaN;
    if (shape < 0 || scale <= 0) return NaN;
    if (x < 0) return logp ? -Infinity : 0;
    if (shape === 0) return x === 0 ? Infinity : logp ? -Infinity : 0;
    if (x === 0) {
      if (shape < 1) return Infinity;
      if (shape > 1) return logp ? -Infinity : 0;
      return logp ? -Math.log(scale) : 1 / scale;
    }
    var pr;
    if (shape < 1) {
      pr = dpoisRaw(shape, x / scale, logp);
      return logp ? pr + (isFinite(shape / x) ? Math.log(shape / x) : Math.log(shape) - Math.log(x)) : (pr * shape) / x;
    }
    pr = dpoisRaw(shape - 1, x / scale, logp);
    return logp ? pr - Math.log(scale) : pr / scale;
  }

  /**
   * @private
   * @brief Gamma distribution function with shape and scale, optionally on the log scale (R's pgamma).
   */
  function pgammaScale(x, alph, scale, lower, logp) {
    if (isNaN(x) || isNaN(alph) || isNaN(scale)) return NaN;
    if (alph < 0 || scale <= 0) return NaN;
    x /= scale;
    if (isNaN(x)) return x;
    if (alph === 0) return x <= 0 === lower ? (logp ? -Infinity : 0) : logp ? 0 : 1;
    return pgammaRaw(x, alph, lower, logp);
  }

  /**
   * @private
   * @brief Starting value for qgamma (R's qchisq_appr, AS 91), for p on the probability scale.
   */
  function qchisqAppr(p, nu, g, lower, tol) {
    var alpha, a, c, ch, p1, p2, q, t, x;
    if (isNaN(p) || isNaN(nu)) return NaN;
    if (p < 0 || p > 1 || nu <= 0) return NaN;
    alpha = 0.5 * nu;
    c = alpha - 1;
    p1 = lower ? Math.log(p) : log1p(-p);
    if (nu < -1.24 * p1) {
      // small chi-squared
      var lgam1pa = alpha < 0.5 ? lgamma1p(alpha) : Math.log(alpha) + g;
      ch = Math.exp((lgam1pa + p1) / alpha + Math.LN2);
    } else if (nu > 0.32) {
      // Wilson and Hilferty
      x = qnorm(p, lower);
      p1 = 2 / (9 * nu);
      ch = nu * Math.pow(x * Math.sqrt(p1) + 1 - p1, 3);
      if (ch > 2.2 * nu + 6) ch = -2 * ((lower ? log1p(-p) : Math.log(p)) - c * Math.log(0.5 * ch) + g);
    } else {
      // small nu
      ch = 0.4;
      a = (lower ? log1p(-p) : Math.log(p)) + g + c * Math.LN2;
      do {
        q = ch;
        p1 = 1 / (1 + ch * (4.67 + ch));
        p2 = ch * (6.73 + ch * (6.66 + ch));
        t = -0.5 + (4.67 + 2 * ch) * p1 - (6.73 + ch * (13.32 + 3 * ch)) / p2;
        ch -= (1 - Math.exp(a + 0.5 * ch) * p2 * p1) / t;
      } while (Math.abs(q - ch) > tol * Math.abs(ch));
    }
    return ch;
  }

  /**
   * @private
   * @brief Gamma quantile with shape and scale (R's qgamma: AS 91 with a seven-term Taylor series, then Newton
   * steps on the log scale).
   */
  function qgammaScale(p, alpha, scale, lowerTail) {
    var lower = lowerTail !== false;
    var EPS1 = 1e-2,
      EPS2 = 5e-7,
      EPS_N = 1e-15,
      MAXIT = 1000,
      pMIN = 1e-100,
      pMAX = 1 - 1e-14;
    var i420 = 1 / 420,
      i2520 = 1 / 2520,
      i5040 = 1 / 5040;
    var p_, a, b, c, g, ch, ch0, p1, p2, q, s1, s2, s3, s4, s5, s6, t, x, i;
    var maxItNewton = 1;
    if (isNaN(p) || isNaN(alpha) || isNaN(scale)) return NaN;
    if (p < 0 || p > 1) return NaN;
    if (p === 0) return lower ? 0 : Infinity;
    if (p === 1) return lower ? Infinity : 0;
    if (alpha < 0 || scale <= 0) return NaN;
    if (alpha === 0) return 0;
    if (alpha < 1e-10) maxItNewton = 7;
    p_ = lower ? p : 0.5 - p + 0.5;
    g = lgamma(alpha);
    // Phase I: starting approximation
    ch = qchisqAppr(p, 2 * alpha, g, lower, EPS1);
    var phase2 = true;
    if (!isFinite(ch)) {
      maxItNewton = 0;
      phase2 = false;
    } else if (ch < EPS2) {
      maxItNewton = 20;
      phase2 = false;
    } else if (p_ > pMAX || p_ < pMIN) {
      maxItNewton = 20;
      phase2 = false;
    }
    if (phase2) {
      // Phase II: seven-term Taylor series
      c = alpha - 1;
      s6 = (120 + c * (346 + 127 * c)) * i5040;
      ch0 = ch;
      for (i = 1; i <= MAXIT; i++) {
        q = ch;
        p1 = 0.5 * ch;
        p2 = p_ - pgammaRaw(p1, alpha, true, false);
        if (!isFinite(p2) || ch <= 0) {
          ch = ch0;
          maxItNewton = 27;
          break;
        }
        t = p2 * Math.exp(alpha * Math.LN2 + g + p1 - c * Math.log(ch));
        b = t / ch;
        a = 0.5 * t - b * c;
        s1 = (210 + a * (140 + a * (105 + a * (84 + a * (70 + 60 * a))))) * i420;
        s2 = (420 + a * (735 + a * (966 + a * (1141 + 1278 * a)))) * i2520;
        s3 = (210 + a * (462 + a * (707 + 932 * a))) * i2520;
        s4 = (252 + a * (672 + 1182 * a) + c * (294 + a * (889 + 1740 * a))) * i5040;
        s5 = (84 + 2264 * a + c * (1175 + 606 * a)) * i2520;
        ch += t * (1 + 0.5 * t * s1 - b * c * (s1 - b * (s2 - b * (s3 - b * (s4 - b * (s5 - b * s6))))));
        if (Math.abs(q - ch) < EPS2 * ch) break;
        if (Math.abs(q - ch) > 0.1 * ch) {
          ch = ch < q ? 0.9 * q : 1.1 * q;
        }
      }
    }
    // Final Newton step(s) on the log scale
    x = 0.5 * scale * ch;
    if (maxItNewton) {
      var lp = Math.log(p);
      if (x === 0) {
        x = DBL_MIN;
        p_ = pgammaScale(x, alpha, scale, lower, true);
        if ((lower && p_ > lp * (1 + 1e-7)) || (!lower && p_ < lp * (1 - 1e-7))) return 0;
      } else {
        p_ = pgammaScale(x, alpha, scale, lower, true);
      }
      if (p_ === -Infinity) return 0;
      for (i = 1; i <= maxItNewton; i++) {
        p1 = p_ - lp;
        if (Math.abs(p1) < Math.abs(EPS_N * lp)) break;
        g = dgammaScale(x, alpha, scale, true);
        if (g === -Infinity) break;
        t = p1 * Math.exp(p_ - g);
        t = lower ? x - t : x + t;
        p_ = pgammaScale(t, alpha, scale, lower, true);
        if (Math.abs(p_ - lp) > Math.abs(p1) || (i > 1 && Math.abs(p_ - lp) === Math.abs(p1))) break;
        x = t;
      }
    }
    return x;
  }

  /**
   * @brief Density of the gamma distribution.
   * @details As in R's dgamma() (Loader's saddle point form via dpois_raw, ebd0 and stirlerr). Exported as
   * jsn.dgamma(x, shape, rate = 1).
   * @param {number} x Quantile.
   * @param {number} shape Shape parameter (shape >= 0; shape = 0 is a point mass at 0).
   * @param {number} [rate=1] Rate parameter (scale = 1 / rate).
   * @returns {number} Density; NaN for NaN arguments, shape < 0 or rate < 0.
   */
  function dgamma(x, shape, rate) {
    return dgammaScale(x, shape, 1 / (rate === undefined ? 1 : rate), false);
  }

  /**
   * @brief Distribution function of the gamma distribution.
   * @details As in R's pgamma() (algorithm of Morten Welinder). Exported as jsn.pgamma(q, shape, rate = 1,
   * lowerTail = true).
   * @param {number} q Quantile.
   * @param {number} shape Shape parameter.
   * @param {number} [rate=1] Rate parameter.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(X <= q), or P(X > q) if lowerTail is false.
   */
  function pgamma(q, shape, rate, lowerTail) {
    return pgammaScale(q, shape, 1 / (rate === undefined ? 1 : rate), lowerTail !== false, false);
  }

  /**
   * @brief Quantile of the gamma distribution.
   * @details As in R's qgamma(). Exported as jsn.qgamma(p, shape, rate = 1, lowerTail = true).
   * @param {number} p Probability.
   * @param {number} shape Shape parameter.
   * @param {number} [rate=1] Rate parameter.
   * @param {boolean} [lowerTail=true] false: p is an upper tail probability.
   * @returns {number} Quantile; 0 / Infinity for p = 0 / 1 (reversed if lowerTail is false), NaN for p outside
   * [0, 1].
   */
  function qgamma(p, shape, rate, lowerTail) {
    return qgammaScale(p, shape, 1 / (rate === undefined ? 1 : rate), lowerTail);
  }

  /**
   * @private
   * @brief Density of the noncentral chi-squared distribution (R's dnchisq).
   * @details Poisson mixture summed outwards from its largest term. As in R, the lower part of the sum stops at an
   * absolute error of about 5e-15, so densities below about 1e-12 have only a few correct digits.
   */
  function dnchisq(x, df, ncp) {
    var eps = 5e-15;
    var i, ncp2, q, mid, dfmid, imax, sum, term;
    if (isNaN(x) || isNaN(df) || isNaN(ncp)) return NaN;
    if (!isFinite(df) || !isFinite(ncp) || ncp < 0 || df < 0) return NaN;
    if (x < 0) return 0;
    if (x === 0 && df < 2) return Infinity;
    if (ncp === 0) return df > 0 ? dgammaScale(x, df / 2, 2, false) : 0;
    if (x === Infinity) return 0;
    ncp2 = 0.5 * ncp;
    imax = Math.ceil((-(2 + df) + Math.sqrt((2 - df) * (2 - df) + 4 * ncp * x)) / 4);
    if (imax < 0) imax = 0;
    if (isFinite(imax)) {
      dfmid = df + 2 * imax;
      mid = dpoisRaw(imax, ncp2, false) * dgammaScale(x, dfmid / 2, 2, false);
    } else {
      mid = 0;
    }
    if (mid === 0) {
      if (ncp > 1000) {
        var nl = df + ncp,
          ic = nl / (nl + ncp);
        return dgammaScale(x * ic, (nl * ic) / 2, 2, false);
      }
      return 0;
    }
    sum = mid;
    // upper tail
    term = mid;
    df = dfmid;
    i = imax;
    var x2 = x * ncp2;
    do {
      i++;
      q = x2 / i / df;
      df += 2;
      term *= q;
      sum += term;
    } while (q >= 1 || term * q > (1 - q) * eps || term > 1e-10 * sum);
    // lower tail
    term = mid;
    df = dfmid;
    i = imax;
    while (i !== 0) {
      df -= 2;
      q = (i * df) / x2;
      i--;
      term *= q;
      sum += term;
      if (q < 1 && term * q <= (1 - q) * eps) break;
    }
    return sum;
  }

  var DBL_MIN_EXP_LN = Math.LN2 * -1021; // M_LN2 * DBL_MIN_EXP in C (DBL_MIN_EXP = -1021)

  /**
   * @private
   * @brief log(exp(lx) + exp(ly)) (R's logspace_add).
   */
  function logspaceAdd(lx, ly) {
    return Math.max(lx, ly) + log1p(Math.exp(-Math.abs(lx - ly)));
  }

  /**
   * @private
   * @brief Noncentral chi-squared distribution function (R's pnchisq_raw, non-log scale).
   * @details For ncp < 80, a Poisson mixture of central chi-squared distribution functions (up to 110 terms,
   * renormalised; in log scale when every term would underflow). For ncp >= 80, Algorithm AS 275 (Ding 1992), which
   * computes the lower tail; the upper tail is then 1 - lower tail.
   * @param {number} x Quantile.
   * @param {number} f Degrees of freedom (>= 0).
   * @param {number} theta Non-centrality parameter (>= 0).
   * @param {number} errmax Absolute error bound for AS 275.
   * @param {number} reltol Relative error bound for AS 275.
   * @param {number} itrmax Maximum number of AS 275 terms.
   * @param {boolean} lower true for the lower tail.
   * @returns {number} Probability.
   * @see Ding CG (1992). Algorithm AS 275: Computing the non-central chi-squared distribution function. Applied
   * Statistics 41, 478-482.
   */
  function pnchisqRaw(x, f, theta, errmax, reltol, itrmax, lower) {
    var i, lambda, sum, sum2, pr;
    if (x <= 0) {
      if (x === 0 && f === 0) return lower ? Math.exp(-0.5 * theta) : -expm1(-0.5 * theta);
      return lower ? 0 : 1;
    }
    if (!isFinite(x)) return lower ? 1 : 0;

    if (theta < 80) {
      lambda = 0.5 * theta;
      if (lower && f > 0 && Math.log(x) < Math.LN2 + (2 / f) * (lgamma(f / 2 + 1) + DBL_MIN_EXP_LN)) {
        // all pchisq(x, f + 2 i), i = 0, ..., 109, would underflow to 0: work in log scale
        var logLam = Math.log(lambda);
        sum = sum2 = -Infinity;
        pr = -lambda;
        for (i = 0; i < 110; pr += logLam - Math.log(++i)) {
          sum2 = logspaceAdd(sum2, pr);
          sum = logspaceAdd(sum, pr + pgammaScale(x, f / 2 + i, 2, lower, true));
          if (sum2 >= -1e-15) break;
        }
        return Math.exp(sum - sum2);
      }
      sum = 0;
      sum2 = 0;
      pr = Math.exp(-lambda);
      for (i = 0; i < 110; pr *= lambda / ++i) {
        sum2 += pr;
        sum += pr * pgammaScale(x, f / 2 + i, 2, lower, false);
        if (sum2 >= 1 - 1e-15) break;
      }
      return sum / sum2;
    }

    // theta >= 80: AS 275 (lower tail)
    var lam = 0.5 * theta,
      lamSml = -lam < DBL_MIN_EXP_LN,
      u,
      lu = -1,
      lLam = -1,
      lX = -1,
      v,
      t,
      lt,
      term,
      ans,
      bound,
      n,
      f2n,
      fx2n;
    if (lamSml) {
      u = 0;
      lu = -lam;
      lLam = Math.log(lam);
    } else {
      u = Math.exp(-lam);
    }
    v = u;
    var x2 = 0.5 * x,
      f2 = 0.5 * f;
    fx2n = f - x;
    t = x2 - f2;
    if (f2 * DBL_EPS > 0.125 && Math.abs(t) < Math.sqrt(DBL_EPS) * f2) {
      // evade cancellation error
      lt = (1 - t) * (2 - t / (f2 + 1)) - M_LN_SQRT_2PI - 0.5 * Math.log(f2 + 1);
    } else {
      lt = f2 * Math.log(x2) - x2 - lgamma(f2 + 1);
    }
    var tSml = lt < DBL_MIN_EXP_LN;
    if (tSml) {
      if (x > f + theta + 5 * Math.sqrt(2 * (f + 2 * theta))) return lower ? 1 : 0; // x > E[X] + 5 sd(X)
      lX = Math.log(x);
      ans = term = 0;
      t = 0;
    } else {
      t = Math.exp(lt);
      ans = term = v * t;
    }
    for (n = 1, f2n = f + 2, fx2n += 2; n <= itrmax; n++, f2n += 2, fx2n += 2) {
      // f2n = f + 2 n; fx2n = f - x + 2 n > 0 <=> f + 2 n > x
      if (fx2n > 0) {
        // convergence only if both the absolute and the relative error are small enough
        bound = (t * x) / fx2n;
        if (bound <= errmax && term <= reltol * ans) break;
      }
      if (lamSml) {
        lu += lLam - Math.log(n);
        if (lu >= DBL_MIN_EXP_LN) {
          v = u = Math.exp(lu);
          lamSml = false;
        }
      } else {
        u *= lam / n;
        v += u;
      }
      if (tSml) {
        lt += lX - Math.log(f2n);
        if (lt >= DBL_MIN_EXP_LN) {
          t = Math.exp(lt);
          tSml = false;
        }
      } else {
        t *= x / f2n;
      }
      if (!lamSml && !tSml) {
        term = v * t;
        ans += term;
      }
    }
    return lower ? ans : 0.5 - ans + 0.5;
  }

  /**
   * @private
   * @brief Distribution function of the noncentral chi-squared distribution (R's pnchisq()).
   * @details As in R, the result is accurate in absolute rather than relative terms where the series are stopped
   * (upper tails below about 1e-10, and for ncp >= 80, where the upper tail is 1 - lower tail).
   */
  function pnchisq(x, df, ncp, lower) {
    if (isNaN(x) || isNaN(df) || isNaN(ncp)) return NaN;
    if (!isFinite(df) || !isFinite(ncp) || df < 0 || ncp < 0) return NaN;
    var ans = pnchisqRaw(x, df, ncp, 1e-12, 8 * DBL_EPS, 1000000, lower);
    if (x <= 0 || x === Infinity) return ans;
    if (ncp >= 80) {
      if (lower) ans = Math.min(ans, 1);
      else if (ans < 0) ans = 0; // the other tail was computed: cancellation is likely
    }
    return ans;
  }

  /**
   * @private
   * @brief Quantile of the noncentral chi-squared distribution (R's qnchisq: Pearson's approximation as a start,
   * then bracketing and bisection to a relative accuracy of 1e-13).
   */
  function qnchisq(p, df, ncp, lowerTail) {
    var lower = lowerTail !== false;
    var accu = 1e-13,
      racc = 4 * DBL_EPS,
      Eps = 1e-11,
      rEps = 1e-10;
    var ux, lx, ux0, nx, pp;
    if (isNaN(p) || isNaN(df) || isNaN(ncp)) return NaN;
    if (!isFinite(df) || df < 0 || ncp < 0) return NaN;
    if (p < 0 || p > 1) return NaN;
    if (p === 0) return lower ? 0 : Infinity;
    if (p === 1) return lower ? Infinity : 0;
    pp = p;
    if (pp > 1 - DBL_EPS) return lower ? Infinity : 0;
    // Pearson's (1959) approximation
    var b = (ncp * ncp) / (df + 3 * ncp),
      c = (df + 3 * ncp) / (df + 2 * ncp),
      ff = (df + 2 * ncp) / (c * c);
    ux = b + c * qgammaScale(p, 0.5 * ff, 2, lower);
    if (!(ux > 0)) ux = 1;
    ux0 = ux;
    if (!lower && ncp >= 80) {
      // as in R, which computes this case through the lower tail
      p = 0.5 - p + 0.5;
      lower = true;
    }
    // search loops with a lower accuracy (Eps, rEps), then interval halving (accu, racc), as in R
    var search = function (t) {
      return pnchisqRaw(t, df, ncp, Eps, rEps, 10000, lower);
    };
    var bisect = function (t) {
      return pnchisqRaw(t, df, ncp, accu, racc, 100000, lower);
    };
    pp = Math.min(1 - DBL_EPS, p * (1 + Eps));
    if (lower) {
      while (ux < DBL_MAX && search(ux) < pp) ux *= 2;
      pp = p * (1 - Eps);
      lx = Math.min(ux0, DBL_MAX);
      while (lx > DBL_MIN && search(lx) > pp) lx *= 0.5;
    } else {
      while (ux < DBL_MAX && search(ux) > pp) ux *= 2;
      pp = p * (1 - Eps);
      lx = Math.min(ux0, DBL_MAX);
      while (lx > DBL_MIN && search(lx) < pp) lx *= 0.5;
    }
    do {
      nx = 0.5 * (lx + ux);
      if (nx === lx || nx === ux) break;
      if (lower ? bisect(nx) > p : bisect(nx) < p) ux = nx;
      else lx = nx;
    } while ((ux - lx) / nx > accu);
    return 0.5 * (ux + lx);
  }

  /**
   * @brief Density of the (noncentral) chi-squared distribution.
   * @details Central: R's dchisq() (gamma density with shape df / 2 and scale 2); noncentral: R's dnchisq().
   * Exported as jsn.dchisq(x, df, ncp).
   * @param {number} x Quantile.
   * @param {number} df Degrees of freedom (df >= 0).
   * @param {number} [ncp] Noncentrality parameter (omitted: central distribution).
   * @returns {number} Density.
   */
  function dchisq(x, df, ncp) {
    if (ncp === undefined) return dgammaScale(x, df / 2, 2, false);
    return dnchisq(x, df, ncp);
  }

  /**
   * @brief Distribution function of the (noncentral) chi-squared distribution.
   * @details Central: R's pchisq() (via pgamma); noncentral: R's pnchisq() (Poisson mixture for ncp < 80,
   * AS 275 otherwise).
   * Exported as jsn.pchisq(q, df, ncp, lowerTail).
   * @param {number} q Quantile.
   * @param {number} df Degrees of freedom.
   * @param {number} [ncp] Noncentrality parameter (omitted: central distribution).
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(X <= q), or P(X > q) if lowerTail is false.
   */
  function pchisq(q, df, ncp, lowerTail) {
    if (ncp === undefined) return pgammaScale(q, df / 2, 2, lowerTail !== false, false);
    return pnchisq(q, df, ncp, lowerTail !== false);
  }

  /**
   * @brief Quantile of the (noncentral) chi-squared distribution.
   * @details Central: R's qchisq() (via qgamma); noncentral: R's qnchisq(). Exported as
   * jsn.qchisq(p, df, ncp, lowerTail).
   * @param {number} p Probability.
   * @param {number} df Degrees of freedom.
   * @param {number} [ncp] Noncentrality parameter (omitted: central distribution).
   * @param {boolean} [lowerTail=true] false: p is an upper tail probability.
   * @returns {number} Quantile.
   */
  function qchisq(p, df, ncp, lowerTail) {
    if (ncp === undefined) return qgammaScale(p, 0.5 * df, 2, lowerTail);
    return qnchisq(p, df, ncp, lowerTail);
  }

  /**************************************/
  // F distribution
  // The central density (df.c, Catherine Loader), the noncentral density (dnf.c, Peter Ruckdeschel; dnbeta.c) and
  // their helpers (dbinom_raw in dbinom.c, dbeta.c) follow R's nmath library (Copyright (C) 1998 Ross Ihaka;
  // Copyright (C) 2000- The R Core Team; GNU GPL version 2 or later). The noncentral distribution function is a
  // Poisson mixture of incomplete beta functions, with both tails computed directly.
  /**************************************/

  var M_LN_2PI = 1.837877066409345483560659472811; // log(2 * pi)

  /**
   * @private
   * @brief (1 + x)^y, accurate also for small |x| (R's pow1p).
   */
  function pow1p(x, y) {
    if (isNaN(y)) return x === 0 ? 1 : y;
    if (0 <= y && y === Math.floor(y) && y <= 4) {
      switch (y) {
        case 0:
          return 1;
        case 1:
          return x + 1;
        case 2:
          return x * (x + 2) + 1;
        case 3:
          return x * (x * (x + 3) + 3) + 1;
        case 4:
          return x * (x * (x * (x + 4) + 6) + 4) + 1;
      }
    }
    var xp1 = x + 1,
      x1 = xp1 - 1;
    if (x1 === x || Math.abs(x) > 0.5 || isNaN(x)) return Math.pow(xp1, y);
    return Math.exp(y * log1p(x));
  }

  /**
   * @private
   * @brief Binomial probability for real x and n, given p and q = 1 - p (R's dbinom_raw, Catherine Loader).
   * @param {number} x Number of successes (need not be an integer).
   * @param {number} n Number of trials (need not be an integer).
   * @param {number} p Success probability.
   * @param {number} q 1 - p (passed separately for accuracy).
   * @param {boolean} logp true returns the logarithm.
   * @returns {number} Probability or its logarithm.
   */
  function dbinomRaw(x, n, p, q, logp) {
    if (p === 0) return x === 0 ? (logp ? 0 : 1) : logp ? -Infinity : 0;
    if (q === 0) return x === n ? (logp ? 0 : 1) : logp ? -Infinity : 0;
    if (x === 0) {
      if (n === 0) return logp ? 0 : 1;
      if (p > q) return logp ? n * Math.log(q) : Math.pow(q, n);
      return logp ? n * log1p(-p) : pow1p(-p, n);
    }
    if (x === n) {
      if (p > q) return logp ? n * log1p(-q) : pow1p(-q, n);
      return logp ? n * Math.log(p) : Math.pow(p, n);
    }
    if (x < 0 || x > n) return logp ? -Infinity : 0;
    if (!isFinite(n)) {
      if (isFinite(x)) return logp ? -Infinity : 0;
      n = DBL_MAX;
    }
    var lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
    var lf = M_LN_2PI + Math.log(x) + log1p(-x / n);
    return logp ? lc - 0.5 * lf : Math.exp(lc - 0.5 * lf);
  }

  /**
   * @private
   * @brief Beta density (R's dbeta, used by the noncentral F density).
   * @param {number} x Quantile.
   * @param {number} a First shape parameter (a > 0).
   * @param {number} b Second shape parameter (b > 0).
   * @param {boolean} logp true returns the logarithm.
   * @returns {number} Density or its logarithm.
   */
  function dbetaRaw(x, a, b, logp) {
    if (x < 0 || x > 1) return logp ? -Infinity : 0;
    var v;
    if (x === 0 || x === 1) {
      var s = x === 0 ? a : b;
      v = s > 1 ? 0 : s < 1 ? Infinity : x === 0 ? b : a;
      return logp ? Math.log(v) : v;
    }
    var lval;
    if (a <= 2 || b <= 2) lval = (a - 1) * Math.log(x) + (b - 1) * log1p(-x) - lbeta(a, b);
    else lval = Math.log(a + b - 1) + dbinomRaw(a - 1, a + b - 2, x, 1 - x, true);
    return logp ? lval : Math.exp(lval);
  }

  /**
   * @private
   * @brief Density of the noncentral beta distribution (R's dnbeta).
   * @details Poisson mixture of beta densities, summed outwards from its largest term on a rescaled scale (relative
   * accuracy 1e-15).
   */
  function dnbeta(x, a, b, ncp) {
    var eps = 1e-15;
    if (x < 0 || x > 1) return 0;
    if (ncp === 0) return dbetaRaw(x, a, b, false);
    var ncp2 = 0.5 * ncp,
      dx2 = ncp2 * x,
      d = 0.5 * (dx2 - a - 1),
      D = d * d + dx2 * (a + b) - a,
      kMax;
    if (D <= 0) {
      kMax = 0;
    } else {
      D = Math.ceil(d + Math.sqrt(D));
      kMax = D > 0 ? D : 0;
    }
    var term = dbetaRaw(x, a + kMax, b, true),
      pK = dpoisRaw(kMax, ncp2, true);
    if (x === 0 || !isFinite(term) || !isFinite(pK)) return Math.exp(pK + term);
    pK += term; // log of the largest term, used at the end to rescale
    var sum = 1,
      q,
      k = kMax;
    term = 1;
    // middle to the left
    while (k > 0 && term > sum * eps) {
      k--;
      q = ((k + 1) * (k + a)) / (k + a + b) / dx2;
      term *= q;
      sum += term;
    }
    // middle to the right
    term = 1;
    k = kMax;
    do {
      q = (dx2 * (k + a + b)) / (k + a) / (k + 1);
      k++;
      term *= q;
      sum += term;
    } while (term > sum * eps);
    return Math.exp(pK + Math.log(sum));
  }

  /**
   * @private
   * @brief Density of the central F distribution (R's df, Catherine Loader).
   */
  function dfCentral(x, m, n) {
    if (isNaN(x) || isNaN(m) || isNaN(n)) return NaN;
    if (!(m > 0) || !(n > 0)) return NaN;
    if (x < 0) return 0;
    if (x === 0) return m > 2 ? 0 : m === 2 ? 1 : Infinity;
    if (!isFinite(m) && !isFinite(n)) return x === 1 ? Infinity : 0;
    if (!isFinite(n)) return dgammaScale(x, m / 2, 2 / m, false);
    if (m > 1e14) return dgammaScale(1 / x, n / 2, 2 / n, false) / (x * x);
    var f = 1 / (n + x * m),
      q = n * f,
      p = x * m * f,
      dens;
    if (m >= 2) {
      f = (m * q) / 2;
      dens = dbinomRaw((m - 2) / 2, (m + n - 2) / 2, p, q, false);
    } else {
      f = (m * m * q) / (2 * p * (m + n));
      dens = dbinomRaw(m / 2, (m + n) / 2, p, q, false);
    }
    return f * dens;
  }

  /**
   * @private
   * @brief Density of the noncentral F distribution (R's dnf, Peter Ruckdeschel).
   */
  function dnf(x, df1, df2, ncp) {
    if (isNaN(x) || isNaN(df1) || isNaN(df2) || isNaN(ncp)) return NaN;
    if (!(df1 > 0) || !(df2 > 0) || ncp < 0) return NaN;
    if (x < 0) return 0;
    if (!isFinite(ncp)) return NaN;
    if (!isFinite(df1) && !isFinite(df2)) return x === 1 ? Infinity : 0;
    if (!isFinite(df2)) return df1 * dnchisq(x * df1, df1, ncp);
    if (df1 > 1e14 && ncp < 1e7) {
      var f = 1 + ncp / df1;
      return dgammaScale(1 / x / f, df2 / 2, 2 / df2, false) / (x * x) / f;
    }
    var y = (df1 / df2) * x;
    return (dnbeta(y / (1 + y), df1 / 2, df2 / 2, ncp) * (df1 / df2)) / (1 + y) / (1 + y);
  }

  /**
   * @brief Density of the (noncentral) F distribution.
   * @details As in R's df(): without ncp, the central density (df.c); with ncp (also ncp = 0), the noncentral
   * density (dnf.c). Exported as jsn.df(x, df1, df2, ncp).
   * @param {number} x Quantile.
   * @param {number} df1 Numerator degrees of freedom (> 0; Infinity allowed).
   * @param {number} df2 Denominator degrees of freedom (> 0; Infinity allowed).
   * @param {number} [ncp] Noncentrality parameter (>= 0; omitted: central distribution).
   * @returns {number} Density; 0 for x < 0, NaN for NaN arguments, df1 <= 0, df2 <= 0 or ncp < 0.
   */
  function df(x, df1, df2, ncp) {
    if (ncp === undefined) return dfCentral(x, df1, df2);
    return dnf(x, df1, df2, ncp);
  }

  /**
   * @private
   * @brief Poisson mixture sum_j P(J = j) f(j), J ~ Poisson(lambda), for a monotone f with 0 <= f <= 1.
   * @details Terms are added from the mode of J outwards in both directions. Each direction stops when a bound on the
   * remaining terms (from the geometric decay of the Poisson weights and the monotonicity of f) is below 1e-16 times
   * the current sum, so terms far from the mode are not dropped when they dominate (e.g. in the far tails).
   * @param {number} lambda Poisson mean (>= 0).
   * @param {function(number): number} f Function of j, monotone in j with values in [0, 1].
   * @param {boolean} increasing true if f is nondecreasing in j, false if nonincreasing.
   * @returns {number} Mixture.
   */
  function poissonMixtureMonotone(lambda, f, increasing) {
    var eps = 1e-16;
    if (lambda === 0) return f(0);
    var m = Math.floor(lambda),
      wm = dpoisRaw(m, lambda, false),
      total = wm * f(m),
      w = wm,
      j,
      fj,
      r;
    // upward: for k > j > lambda the weights decrease at least geometrically with ratio r = lambda / (j + 1)
    for (j = m + 1; j < m + 1e6; j++) {
      w *= lambda / j;
      if (w === 0) break;
      fj = f(j);
      total += w * fj;
      r = lambda / (j + 1);
      if (((w * r) / (1 - r)) * (increasing ? 1 : fj) <= eps * total) break;
    }
    // downward: for k < j - 1 < lambda the weights decrease at least geometrically with ratio r = (j - 1) / lambda
    w = wm;
    for (j = m; j > 0; j--) {
      w *= j / lambda;
      if (w === 0) break;
      fj = f(j - 1);
      total += w * fj;
      r = (j - 1) / lambda;
      if (((w * r) / (1 - r)) * (increasing ? fj : 1) <= eps * total) break;
    }
    return total;
  }

  /**
   * @private
   * @brief Lower or upper tail of the beta distribution, I_y(a, b) or 1 - I_y(a, b), given y and yc = 1 - y.
   * @details AS 63 (pbeta) is evaluated on the side where it does not swap its arguments, so the argument that is
   * passed is the accurate one of y and yc; the tail that is then a probability beyond the mean of the beta
   * distribution is obtained as 1 - the other tail. This is the device used in R's pf().
   */
  function betaTail(y, yc, a, b, lower) {
    var v;
    if (a < (a + b) * y) {
      v = pbeta(yc, b, a); // upper tail, computed directly
      return lower ? 0.5 - v + 0.5 : v;
    }
    v = pbeta(y, a, b); // lower tail, computed directly
    return lower ? v : 0.5 - v + 0.5;
  }

  /**
   * @brief Distribution function of the (noncentral) F distribution.
   * @details Central: as in R's pf(), through the incomplete beta function (AS 63 in pbeta) with
   * y = df1 q / (df1 q + df2) and 1 - y = df2 / (df1 q + df2) computed separately; a small tail probability is
   * always computed directly, never as 1 - the other tail. Noncentral: Poisson mixture of these incomplete beta
   * functions (lower or upper tail); for df2 > 1e8 the noncentral chi-squared distribution of df1 q, as in R.
   * Exported as jsn.pf(q, df1, df2, ncp, lowerTail).
   * @param {number} q Quantile.
   * @param {number} df1 Numerator degrees of freedom (> 0; Infinity allowed).
   * @param {number} df2 Denominator degrees of freedom (> 0; Infinity allowed).
   * @param {number} [ncp] Noncentrality parameter (>= 0; omitted or 0: central distribution).
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(F <= q), or P(F > q) if lowerTail is false; 0 (lower) for q <= 0 and 1 for q = Infinity; NaN
   * for NaN arguments, df1 <= 0, df2 <= 0 or ncp < 0.
   */
  function pf(q, df1, df2, ncp, lowerTail) {
    var lower = lowerTail !== false;
    if (ncp === undefined || ncp === null) ncp = 0;
    if (isNaN(q) || isNaN(df1) || isNaN(df2) || isNaN(ncp)) return NaN;
    if (!(df1 > 0) || !(df2 > 0) || !(ncp >= 0) || !isFinite(ncp)) return NaN;
    if (q <= 0) return lower ? 0 : 1;
    if (q === Infinity) return lower ? 1 : 0;
    if (ncp === 0) {
      if (df2 === Infinity) {
        if (df1 === Infinity) return q < 1 ? (lower ? 0 : 1) : q === 1 ? 0.5 : lower ? 1 : 0;
        return pgammaScale(q * df1, df1 / 2, 2, lower, false);
      }
      if (df1 === Infinity) return pgammaScale(df2 / q, df2 / 2, 2, !lower, false);
    } else {
      if (df1 === Infinity && df2 === Infinity) return NaN;
      if (df2 > 1e8) return pnchisq(q * df1, df1, ncp, lower);
      if (df1 === Infinity) return NaN;
    }
    var a = df1 / 2,
      b = df2 / 2,
      dq = df1 * q,
      y = dq / (dq + df2), // P(F <= q) = I_y(a, b)
      yc = df2 / (dq + df2); // P(F > q) = I_yc(b, a)
    if (dq === Infinity) {
      // df1 q overflows (q close to the largest double)
      yc = df2 / df1 / q;
      y = 1 - yc;
    }
    if (ncp === 0) return betaTail(y, yc, a, b, lower);
    return poissonMixtureMonotone(
      ncp / 2,
      function (j) {
        return betaTail(y, yc, a + j, b, lower);
      },
      !lower
    );
  }

  /**
   * @brief Quantile of the (noncentral) F distribution.
   * @details Boundary cases as in R's qf() and qnf(): without ncp (or ncp = 0), df2 > 4e5 (with df1 <= df2) gives
   * qchisq(p, df1) / df1 and df1 > 4e5 gives df2 / qchisq(1 - p, df2); with ncp > 0, df2 > 1e8 gives
   * qchisq(p, df1, ncp) / df1 and df1 = Infinity gives NaN. Otherwise log(pf(x) / p) = 0 is solved by Newton's method
   * on the log scale (started from Paulson's normal approximation, with Patnaik's approximation for ncp > 0),
   * safeguarded by bisection on the log scale, to a relative accuracy of about 1e-15. A probability above 0.5 is
   * replaced by 1 - p of the other tail, so that the small tail probability is matched with full relative accuracy.
   * Exported as jsn.qf(p, df1, df2, ncp, lowerTail).
   * @param {number} p Probability.
   * @param {number} df1 Numerator degrees of freedom (> 0; Infinity allowed).
   * @param {number} df2 Denominator degrees of freedom (> 0; Infinity allowed).
   * @param {number} [ncp] Noncentrality parameter (>= 0; omitted or 0: central distribution).
   * @param {boolean} [lowerTail=true] false if p is the upper tail probability P(F > x).
   * @returns {number} Quantile; for the lower tail 0 for p = 0 and Infinity for p = 1 (reversed for the upper tail);
   * NaN for NaN arguments, p outside [0, 1], df1 <= 0, df2 <= 0 or ncp < 0.
   */
  function qf(p, df1, df2, ncp, lowerTail) {
    var lower = lowerTail !== false;
    if (ncp === undefined || ncp === null) ncp = 0;
    if (isNaN(p) || isNaN(df1) || isNaN(df2) || isNaN(ncp)) return NaN;
    if (!(df1 > 0) || !(df2 > 0) || !(ncp >= 0) || !isFinite(ncp) || p < 0 || p > 1) return NaN;
    if (p === 0) return lower ? 0 : Infinity;
    if (p === 1) return lower ? Infinity : 0;
    if (ncp === 0) {
      if (df1 <= df2 && df2 > 4e5) {
        if (df1 === Infinity) return 1;
        return qchisq(p, df1, undefined, lower) / df1;
      }
      if (df1 > 4e5) return df2 / qchisq(p, df2, undefined, !lower);
    } else {
      if (df1 === Infinity) return NaN;
      if (df2 > 1e8) return qchisq(p, df1, ncp, lower) / df1;
    }
    if (p > 0.5) {
      p = 1 - p; // exact for p >= 0.5
      lower = !lower;
    }
    var dens = ncp === 0 ? undefined : ncp;
    // starting value: Paulson's normal approximation, with Patnaik's central approximation if ncp > 0
    var nu = ncp === 0 ? df1 : ((df1 + ncp) * (df1 + ncp)) / (df1 + 2 * ncp),
      scale = ncp === 0 ? 1 : (df1 + ncp) / df1,
      z = qnorm(p, lower), // (1 - b) u - (1 - a) = z sqrt(b u^2 + a), u = (x / scale)^(1/3)
      a9 = 2 / (9 * nu),
      b9 = 2 / (9 * df2),
      qa = (1 - b9) * (1 - b9) - z * z * b9,
      qb = (1 - a9) * (1 - b9),
      qc = (1 - a9) * (1 - a9) - z * z * a9,
      u = (qb + (z > 0 ? 1 : -1) * Math.sqrt(qb * qb - qa * qc)) / qa,
      x = scale * u * u * u;
    if (!(x > 0 && x < Infinity)) x = 1;
    var xl = 0,
      xu = Infinity,
      fct = 4,
      k,
      P,
      g,
      fx,
      d,
      xn;
    // Newton's method for g(t) = log(P(x) / p), t = log(x), where P is the (lower or upper) tail of p; g is close to
    // linear in t in both tails, and the step is applied as x * exp(-step) to keep the relative accuracy of x. While
    // the root is not bracketed, unusable steps are replaced by multiplying or dividing x by 4, 16, 256, ... (capped
    // at 1e100); afterwards by bisection on the log scale.
    for (k = 0; k < 300; k++) {
      P = pf(x, df1, df2, ncp, lower);
      g = lower ? Math.log(P / p) : -Math.log(P / p); // increasing in x
      if (g === 0) return x;
      if (g < 0) xl = x;
      else xu = x;
      if (xu < Infinity && xu - xl <= 4e-16 * xu) break;
      fx = df(x, df1, df2, dens);
      d = (g * P) / (x * fx);
      xn = x * Math.exp(-d);
      if (!(fx > 0 && fx < Infinity && xn > xl && xn < xu)) {
        if (xu === Infinity) {
          if (x === DBL_MAX) return Infinity; // the quantile overflows
          xn = Math.min(x * fct, DBL_MAX);
          fct = Math.min(fct * fct, 1e100);
        } else if (xl === 0) {
          if (x === DBL_MIN) return 0; // the quantile underflows
          xn = Math.max(x / fct, DBL_MIN);
          fct = Math.min(fct * fct, 1e100);
        } else {
          xn = Math.sqrt(xl) * Math.sqrt(xu); // bisection on the log scale
          if (xn <= xl || xn >= xu) xn = xl + 0.5 * (xu - xl);
        }
      } else if (Math.abs(d) <= 1e-15) {
        return xn;
      }
      x = xn;
    }
    return x;
  }

  /**************************************/
  // Beta distribution
  /**************************************/

  /**
   * @brief Density of the beta distribution.
   * @param {number} x Quantile.
   * @param {number} a First shape parameter.
   * @param {number} b Second shape parameter.
   * @returns {number} Density.
   */
  function dbeta(x, a, b) {
    if (x < 0 || x > 1) return 0;
    if (x === 0) return a < 1 ? Infinity : a === 1 ? b : 0;
    if (x === 1) return b < 1 ? Infinity : b === 1 ? a : 0;
    return Math.exp((a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x) - lbeta(a, b));
  }

  /**
   * @brief Distribution function of the beta distribution (regularized incomplete beta function).
   * @details Same algorithm as betain (AS 63); log B(p, q) is computed internally. AS 63 sums its series for
   * I_x(p, q) or, if x > p / (p + q), for the upper tail I_{1-x}(q, p), which is then the tail computed directly.
   * The upper tail (lowerTail = false), as pbeta(x, p, q, lower.tail = FALSE) in R, is taken from the series
   * I_{1-x}(q, p) in the second case, so small upper tail probabilities have no cancellation; only a tail above
   * about 0.5 is obtained as 1 - the other tail. Without lowerTail the results are the same as before.
   * Exported as jsn.pbeta(x, p, q, lowerTail).
   * @param {number} x Quantile (0 <= x <= 1).
   * @param {number} p First shape parameter.
   * @param {number} q Second shape parameter.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(X <= x), or P(X > x) if lowerTail is false; NaN for invalid arguments.
   */
  function pbeta(x, p, q, lowerTail) {
    var lower = lowerTail !== false;
    var acu = 0.1e-14;
    var ai, betain, cx, indx, ns, pp, psq, qq, rx, temp, term, value, xx;

    var beta = lgamma(p) + lgamma(q) - lgamma(p + q);

    // Check the input arguments
    if (!(p > 0.0) || !(q > 0.0) || !(x >= 0.0) || 1.0 < x) {
      return NaN;
    }
    if ((x == 0.0) | (x == 1.0)) {
      return lower ? x : 1.0 - x;
    }

    // Change tail if necessary and determine S
    psq = p + q;
    cx = 1.0 - x;

    if (p < psq * x) {
      xx = cx;
      cx = x;
      pp = q;
      qq = p;
      indx = true;
    } else {
      xx = x;
      pp = p;
      qq = q;
      indx = false;
    }

    term = 1.0;
    ai = 1.0;
    value = 1.0;
    ns = Math.floor(qq + cx * psq);

    // Use the Soper reduction formula
    rx = xx / cx;
    temp = qq - ai;
    if (ns == 0) {
      rx = xx;
    }

    for (;;) {
      term = (term * temp * rx) / (pp + ai);
      value = value + term;
      temp = Math.abs(term);

      if ((temp <= acu) & (temp <= acu * value)) {
        value = (value * Math.exp(pp * Math.log(xx) + (qq - 1.0) * Math.log(cx) - beta)) / pp;
        // value is the lower tail I_x(p, q) if !indx, the upper tail I_{1-x}(q, p) if indx
        if (indx === lower) {
          value = 1.0 - value;
        }
        break;
      }

      ai = ai + 1.0;
      ns = ns - 1;

      if (0 <= ns) {
        temp = qq - ai;
        if (ns == 0) {
          rx = xx;
        }
      } else {
        temp = psq;
        psq = psq + 1.0;
      }
    }

    return value;
  }

  /**
   * @brief Distribution function of the beta distribution, with an extended boundary case.
   * @details Same as pbeta, except that it returns 1 instead of NaN when p = 0 (NaN for p < 0).
   * Used for the binomial probabilities of nTwoStageDesign and nSelectionDesign.
   * @param {number} x Quantile.
   * @param {number} p First shape parameter.
   * @param {number} q Second shape parameter.
   * @returns {number} P(X <= x).
   */
  function pbetaExt(x, p, q) {
    var acu = 0.1e-14;
    var ai, betain, cx, indx, ns, pp, psq, qq, rx, temp, term, value, xx;

    var beta = lgamma(p) + lgamma(q) - lgamma(p + q);

    // Check the input arguments
    if (!(p >= 0.0) || !(q > 0.0) || !(x >= 0.0) || 1.0 < x) {
      return NaN;
    }
    if (p == 0.0) {
      return 1.0;
    }
    if ((x == 0.0) | (x == 1.0)) {
      return x;
    }

    // Change tail if necessary and determine S
    psq = p + q;
    cx = 1.0 - x;

    if (p < psq * x) {
      xx = cx;
      cx = x;
      pp = q;
      qq = p;
      indx = true;
    } else {
      xx = x;
      pp = p;
      qq = q;
      indx = false;
    }

    term = 1.0;
    ai = 1.0;
    value = 1.0;
    ns = Math.floor(qq + cx * psq);

    // Use the Soper reduction formula
    rx = xx / cx;
    temp = qq - ai;
    if (ns == 0) {
      rx = xx;
    }

    for (;;) {
      term = (term * temp * rx) / (pp + ai);
      value = value + term;
      temp = Math.abs(term);

      if ((temp <= acu) & (temp <= acu * value)) {
        value = (value * Math.exp(pp * Math.log(xx) + (qq - 1.0) * Math.log(cx) - beta)) / pp;
        if (indx) {
          value = 1.0 - value;
        }
        break;
      }

      ai = ai + 1.0;
      ns = ns - 1;

      if (0 <= ns) {
        temp = qq - ai;
        if (ns == 0) {
          rx = xx;
        }
      } else {
        temp = psq;
        psq = psq + 1.0;
      }
    }

    return value;
  }

  /**
   * @brief Quantile of the beta distribution (inverse of the regularized incomplete beta function).
   * @details Algorithm AS 109 (modified Newton-Raphson method), based on John Burkardt's C version asa109 (MIT licence).
   * @param {number} alpha Lower tail probability.
   * @param {number} p First shape parameter.
   * @param {number} q Second shape parameter.
   * @returns {number} Quantile.
   * @see Cran GW, Martin KJ, Thomas GE (1977). Remark AS R19 and Algorithm AS 109: A Remark on Algorithms: AS 63: The Incomplete Beta Integral AS 64: Inverse of the Incomplete Beta Function Ratio. Applied Statistics 26, 111-114.
   */
  function qbeta(alpha, p, q) {
    var a, pp, qq, indx;
    var beta = lgamma(p) + lgamma(q) - lgamma(p + q);
    var value, r, y, s, t, h, w;
    var sae = -37.0;
    var fpu = Math.pow(10.0, sae);
    var yprev = 0.0;
    var sq = 1.0;
    var prev = 1.0;
    var iex, acu, adj, g, sq, tx, xin;

    // Check arguments
    if ((p <= 0.0) | (q <= 0.0) | (alpha < 0.0) | (1.0 < alpha)) {
      return NaN;
    }

    if ((alpha == 0.0) | (alpha == 1.0)) {
      return alpha;
    }

    // Change tail if necessary
    if (0.5 < alpha) {
      a = 1.0 - alpha;
      pp = q;
      qq = p;
      indx = true;
    } else {
      a = alpha;
      pp = p;
      qq = q;
      indx = false;
    }

    // Calculate the initial approximation
    r = Math.sqrt(-Math.log(a * a));
    y = r - (2.30753 + 0.27061 * r) / (1.0 + (0.99229 + 0.04481 * r) * r);

    if ((1.0 < pp) & (1.0 < qq)) {
      r = (y * y - 3.0) / 6.0;
      s = 1.0 / (pp + pp - 1.0);
      t = 1.0 / (qq + qq - 1.0);
      h = 2.0 / (s + t);
      w = (y * Math.sqrt(h + r)) / h - (t - s) * (r + 5.0 / 6.0 - 2.0 / (3.0 * h));
      value = pp / (pp + qq * Math.exp(w + w));
    } else {
      r = qq + qq;
      t = 1.0 / (9.0 * qq);
      t = r * Math.pow(1.0 - t + y * Math.sqrt(t), 3);

      if (t <= 0.0) {
        value = 1.0 - Math.exp((Math.log((1.0 - a) * qq) + beta) / qq);
      } else {
        t = (4.0 * pp + r - 2.0) / t;
        if (t <= 1.0) {
          value = Math.exp((Math.log(a * pp) + beta) / pp);
        } else {
          value = 1.0 - 2.0 / (t + 1.0);
        }
      }
    }

    // Solve for X by a modified Newton-Raphson method, using the function BETAIN
    r = 1.0 - pp;
    t = 1.0 - qq;

    if (value < 0.0001) {
      value = 0.0001;
    } else if (0.9999 < value) {
      value = 0.9999;
    }

    iex = Math.max(-5.0 / pp / pp - 1.0 / Math.pow(a, 0.2) - 13.0, sae);
    acu = Math.pow(10.0, iex);

    for (;;) {
      y = betain(value, pp, qq, beta);

      if (y == NaN) {
        return NaN;
      }

      xin = value;
      y = (y - a) * Math.exp(beta + r * Math.log(xin) + t * Math.log(1.0 - xin));

      if (y * yprev <= 0.0) {
        prev = Math.max(sq, fpu);
      }

      g = 1.0;

      for (;;) {
        for (;;) {
          adj = g * y;
          sq = adj * adj;

          if (sq < prev) {
            tx = value - adj;
            if ((0.0 <= tx) & (tx <= 1.0)) {
              break;
            }
          }
          g = g / 3.0;
        }

        if (prev <= acu) {
          if (indx) {
            value = 1.0 - value;
          }
          return value;
        }

        if (y * y <= acu) {
          if (indx) {
            value = 1.0 - value;
          }
          return value;
        }

        if ((tx != 0.0) & (tx != 1.0)) {
          break;
        }

        g = g / 3.0;
      }

      if (tx == value) {
        break;
      }

      value = tx;
      yprev = y;
    }

    if (indx) {
      value = 1.0 - value;
    }

    return value;
  }

  /**************************************/
  // Binomial distribution
  /**************************************/

  /**
   * @brief Probability mass function of the binomial distribution.
   * @param {number} x Number of successes.
   * @param {number} n Number of trials.
   * @param {number} p Success probability.
   * @returns {number} P(X = x), or NaN for invalid arguments.
   */
  function dbinom(x, n, p) {
    var d;

    if (!isFinite(x) | !isFinite(n) | !isFinite(p) | (p < 0.0) | (p > 1.0) | (x > n)) {
      d = NaN;
    } else {
      d = Math.exp(lgamma(n + 1) - lgamma(n - x + 1) - lgamma(x + 1) + x * Math.log(p) + (n - x) * Math.log(1 - p));
    }

    return d;
  }

  /**
   * @brief Distribution function of the binomial distribution.
   * @param {number} x Number of successes.
   * @param {number} n Number of trials.
   * @param {number} p Success probability.
   * @returns {number} P(X <= x).
   * @note For x < 0 or p = 0, 1 use pbinomExt.
   */
  function pbinom(x, n, p) {
    return pbeta(1.0 - p, n - x, x + 1);
  }

  /**
   * @brief Distribution function of the binomial distribution, with extended boundary cases.
   * @details Returns 0 for x < 0 and 1 for x = n; uses pbetaExt.
   * @param {number} x Number of successes.
   * @param {number} n Number of trials.
   * @param {number} p Success probability.
   * @returns {number} P(X <= x).
   */
  function pbinomExt(x, n, p) {
    if (x < 0) {
      return 0.0;
    } else {
      return pbetaExt(1.0 - p, n - x, x + 1);
    }
  }

  /**
   * @private
   * @brief Binomial distribution function that handles the boundary cases p = 0, 1, x < 0 and x >= n.
   * @param {number} x Number of successes.
   * @param {number} n Number of trials.
   * @param {number} p Success probability.
   * @returns {number} P(X <= x).
   */
  function pbinomSafe(x, n, p) {
    if (x < 0) return 0;
    if (x >= n) return 1;
    if (p <= 0) return 1;
    if (p >= 1) return 0;
    return pbeta(1 - p, n - x, x + 1);
  }

  /**
   * @brief Quantile of the binomial distribution: the smallest x with P(X <= x) >= p.
   * @param {number} p Probability.
   * @param {number} size Number of trials.
   * @param {number} prob Success probability.
   * @returns {number} Quantile.
   */
  function qbinom(p, size, prob) {
    var cdf = function (x) {
      return x >= size ? 1 : x < 0 ? 0 : pbinom(x, size, prob);
    };
    var mu = size * prob,
      sigma = Math.sqrt(size * prob * (1 - prob));
    return discreteQuantile(cdf, p, mu + sigma * qnorm(p), 0, size);
  }

  /**************************************/
  // Poisson distribution
  /**************************************/

  /**
   * @brief Probability mass function of the Poisson distribution.
   * @param {number} x Number of events.
   * @param {number} lambda Mean.
   * @returns {number} P(X = x).
   */
  function dpois(x, lambda) {
    if (x < 0 || Math.floor(x) !== x) return 0;
    if (lambda === 0) return x === 0 ? 1 : 0;
    return Math.exp(x * Math.log(lambda) - lambda - lgamma(x + 1));
  }

  /**
   * @brief Distribution function of the Poisson distribution.
   * @param {number} q Number of events.
   * @param {number} lambda Mean.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(X <= q), or P(X > q) if lowerTail is false.
   */
  function ppois(q, lambda, lowerTail) {
    var x = Math.floor(q + 1e-7);
    if (x < 0) return lowerTail === false ? 1 : 0;
    if (lambda === 0) return lowerTail === false ? 0 : 1;
    var r = gammaPQ(x + 1, lambda);
    return lowerTail === false ? r.p : r.q;
  }

  /**
   * @brief Quantile of the Poisson distribution.
   * @param {number} p Probability.
   * @param {number} lambda Mean.
   * @returns {number} Quantile.
   */
  function qpois(p, lambda) {
    return discreteQuantile(
      function (x) {
        return ppois(x, lambda);
      },
      p,
      lambda + Math.sqrt(lambda) * qnorm(p),
      0,
      Infinity
    );
  }

  /**************************************/
  // Negative binomial distribution
  /**************************************/

  /**
   * @brief Probability mass function of the negative binomial distribution.
   * @details X is the number of failures before the size-th success. For a mean mu, use prob = size / (size + mu).
   * @param {number} x Number of failures.
   * @param {number} size Target number of successes.
   * @param {number} prob Success probability.
   * @returns {number} P(X = x).
   */
  function dnbinom(x, size, prob) {
    if (x < 0 || Math.floor(x) !== x) return 0;
    return Math.exp(
      lgamma(x + size) - lgamma(size) - lgamma(x + 1) + size * Math.log(prob) + (x > 0 ? x * Math.log(1 - prob) : 0)
    );
  }

  /**
   * @brief Distribution function of the negative binomial distribution, P(X <= q) = I_prob(size, q + 1).
   * @param {number} q Number of failures.
   * @param {number} size Target number of successes.
   * @param {number} prob Success probability.
   * @returns {number} P(X <= q).
   */
  function pnbinom(q, size, prob) {
    var x = Math.floor(q + 1e-7);
    if (x < 0) return 0;
    if (prob === 1) return 1;
    return pbeta(prob, size, x + 1);
  }

  /**
   * @brief Quantile of the negative binomial distribution.
   * @param {number} p Probability.
   * @param {number} size Target number of successes.
   * @param {number} prob Success probability.
   * @returns {number} Quantile.
   */
  function qnbinom(p, size, prob) {
    var mu = (size * (1 - prob)) / prob,
      sigma = Math.sqrt(mu / prob);
    return discreteQuantile(
      function (x) {
        return pnbinom(x, size, prob);
      },
      p,
      mu + sigma * qnorm(p),
      0,
      Infinity
    );
  }

  /**************************************/
  // Hypergeometric distribution
  /**************************************/

  /**
   * @brief Probability mass function of the hypergeometric distribution (arguments as in R).
   * @details Number x of white balls when k balls are drawn from an urn with m white and n black balls.
   * @param {number} x Number of white balls drawn.
   * @param {number} m Number of white balls.
   * @param {number} n Number of black balls.
   * @param {number} k Number of balls drawn.
   * @returns {number} P(X = x).
   */
  function dhyper(x, m, n, k) {
    if (Math.floor(x) !== x || x < Math.max(0, k - n) || x > Math.min(k, m)) return 0;
    return Math.exp(lchoose(m, x) + lchoose(n, k - x) - lchoose(m + n, k));
  }

  /**
   * @brief Distribution function of the hypergeometric distribution.
   * @param {number} q Number of white balls drawn.
   * @param {number} m Number of white balls.
   * @param {number} n Number of black balls.
   * @param {number} k Number of balls drawn.
   * @returns {number} P(X <= q).
   */
  function phyper(q, m, n, k) {
    var x = Math.floor(q + 1e-7),
      lo = Math.max(0, k - n),
      s = 0;
    if (x < lo) return 0;
    if (x >= Math.min(k, m)) return 1;
    for (var i = lo; i <= x; i++) s += dhyper(i, m, n, k);
    return Math.min(1, s);
  }

  /**
   * @brief Quantile of the hypergeometric distribution.
   * @param {number} p Probability.
   * @param {number} m Number of white balls.
   * @param {number} n Number of black balls.
   * @param {number} k Number of balls drawn.
   * @returns {number} Quantile.
   */
  function qhyper(p, m, n, k) {
    return discreteQuantile(
      function (x) {
        return phyper(x, m, n, k);
      },
      p,
      Math.max(0, k - n),
      Math.max(0, k - n),
      Math.min(k, m)
    );
  }

  /**************************************/
  // Multivariate normal distribution
  /**************************************/

  // ---- bvnu and pmvnorm below (multivariate normal distribution) are JavaScript implementations of Alan Genz's
  // BVNU / MVNDST algorithms (MATLAB versions bvnl.m and qsimvnv.m) that use the same constants (Gauss-Legendre nodes
  // and weights, etc.). Alan Genz's copyright and the following licence apply to this part.
  //
  // Copyright (C) 2013, Alan Genz,  All rights reserved.
  //
  // Redistribution and use in source and binary forms, with or without
  // modification, are permitted provided the following conditions are met:
  //   1. Redistributions of source code must retain the above copyright
  //      notice, this list of conditions and the following disclaimer.
  //   2. Redistributions in binary form must reproduce the above copyright
  //      notice, this list of conditions and the following disclaimer in
  //      the documentation and/or other materials provided with the
  //      distribution.
  //   3. The contributor name(s) may not be used to endorse or promote
  //      products derived from this software without specific prior
  //      written permission.
  // THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
  // "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
  // LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
  // FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
  // COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
  // INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
  // BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS
  // OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
  // ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
  // OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
  // THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
  //
  // References: Genz, A. (2004). Numerical computation of rectangular bivariate and trivariate normal and t probabilities.
  //   Statistics and Computing, 14, 251-260. / Genz, A. (1992). Numerical computation of multivariate normal
  //   probabilities. Journal of Computational and Graphical Statistics, 1, 141-150.
  // ---- Begin: code derived from Alan Genz
  /**
   * @private
   * @brief Upper bivariate standard normal probability P(X > dh, Y > dk) with correlation r.
   * @details Alan Genz's BVNU (refinement of the Drezner-Wesolowsky method).
   * @param {number} dh Lower limit for X.
   * @param {number} dk Lower limit for Y.
   * @param {number} r Correlation.
   * @returns {number} Probability.
   * @see Genz A (2004). Numerical computation of rectangular bivariate and trivariate normal and t probabilities. Statistics and Computing 14, 251-260.
   */
  function bvnu(dh, dk, r) {
    if (dh === Infinity || dk === Infinity) return 0;
    if (dh === -Infinity) return dk === -Infinity ? 1 : pnorm(-dk);
    if (dk === -Infinity) return pnorm(-dh);
    var w, x, lg;
    if (Math.abs(r) < 0.3) {
      lg = 3;
      w = [0.1713244923791705, 0.3607615730481384, 0.4679139345726904];
      x = [0.9324695142031522, 0.6612093864662647, 0.238619186083197];
    } else if (Math.abs(r) < 0.75) {
      lg = 6;
      w = [
        0.04717533638651177, 0.1069393259953183, 0.1600783285433464, 0.2031674267230659, 0.2334925365383547,
        0.2491470458134029
      ];
      x = [
        0.9815606342467191, 0.904117256370475, 0.769902674194305, 0.5873179542866171, 0.3678314989981802,
        0.1252334085114692
      ];
    } else {
      lg = 10;
      w = [
        0.01761400713915212, 0.04060142980038694, 0.06267204833410906, 0.08327674157670475, 0.1019301198172404,
        0.1181945319615184, 0.1316886384491766, 0.1420961093183821, 0.1491729864726037, 0.1527533871307259
      ];
      x = [
        0.9931285991850949, 0.9639719272779138, 0.9122344282513259, 0.8391169718222188, 0.7463319064601508,
        0.636053680726515, 0.5108670019508271, 0.3737060887154196, 0.2277858511416451, 0.07652652113349733
      ];
    }
    var h = dh,
      k = dk,
      hk = h * k,
      bvn = 0,
      i,
      as,
      a,
      bs,
      c,
      d,
      asr,
      sn,
      xs,
      rs,
      b;
    if (Math.abs(r) < 0.925) {
      var hs = (h * h + k * k) / 2,
        asr0 = Math.asin(r);
      for (i = 0; i < lg; i++) {
        sn = Math.sin((asr0 * (1 - x[i])) / 2);
        bvn += w[i] * Math.exp((sn * hk - hs) / (1 - sn * sn));
        sn = Math.sin((asr0 * (1 + x[i])) / 2);
        bvn += w[i] * Math.exp((sn * hk - hs) / (1 - sn * sn));
      }
      bvn = (bvn * asr0) / (4 * Math.PI) + pnorm(-h) * pnorm(-k);
    } else {
      if (r < 0) {
        k = -k;
        hk = -hk;
      }
      if (Math.abs(r) < 1) {
        as = (1 - r) * (1 + r);
        a = Math.sqrt(as);
        bs = (h - k) * (h - k);
        c = (4 - hk) / 8;
        d = (12 - hk) / 16;
        asr = -(bs / as + hk) / 2;
        if (asr > -100)
          bvn = a * Math.exp(asr) * (1 - (c * (bs - as) * (1 - (d * bs) / 5)) / 3 + (c * d * as * as) / 5);
        if (-hk < 100) {
          b = Math.sqrt(bs);
          bvn -=
            Math.exp(-hk / 2) * Math.sqrt(2 * Math.PI) * pnorm(-b / a) * b * (1 - (c * bs * (1 - (d * bs) / 5)) / 3);
        }
        a /= 2;
        for (i = 0; i < lg; i++) {
          for (var sgn = -1; sgn <= 1; sgn += 2) {
            xs = Math.pow(a * (1 + sgn * x[i]), 2);
            rs = Math.sqrt(1 - xs);
            asr = -(bs / xs + hk) / 2;
            if (asr > -100) {
              bvn +=
                a *
                w[i] *
                Math.exp(asr) *
                (Math.exp((-hk * xs) / (2 * Math.pow(1 + rs, 2))) / rs - (1 + c * xs * (1 + d * xs)));
            }
          }
        }
        bvn = -bvn / (2 * Math.PI);
      }
      if (r > 0) {
        bvn += pnorm(-Math.max(h, k));
      } else {
        bvn = -bvn;
        if (k > h) bvn += pnorm(k) - pnorm(h);
      }
    }
    return Math.max(0, Math.min(1, bvn));
  }

  /**
   * @brief Rectangular probability P(lower < X < upper) of a multivariate normal distribution N(mean, sigma).
   * @details One- and two-dimensional probabilities are computed almost exactly. For three or more
   * dimensions, Genz's sequential conditioning (separation of variables) is integrated with a
   * randomized lattice rule (quasi-Monte Carlo); the random seed is fixed, so results are reproducible.
   * @param {number[]} lower Lower limits (-Infinity allowed).
   * @param {number[]} upper Upper limits (Infinity allowed).
   * @param {number[][]} sigma Covariance matrix (positive definite).
   * @param {Object} [opts] Options: mean (mean vector, default 0), abseps (target absolute error,
   *   default 1e-5), maxpts (maximum number of function evaluations, default 1e6), details (if true,
   *   return { value, error }).
   * @returns {number|{value: number, error: number}} Probability, or { value, error } if opts.details is true.
   * @throws {Error} If the dimension exceeds the supported maximum.
   * @see Genz A (1992). Numerical computation of multivariate normal probabilities. Journal of Computational and Graphical Statistics 1, 141-150.
   */
  function pmvnorm(lower, upper, sigma, opts) {
    opts = opts || {};
    var d = sigma.length,
      i,
      j;
    var mu = opts.mean || new Array(d).fill(0);
    var a = [],
      b = [];
    for (i = 0; i < d; i++) {
      a.push(lower[i] - mu[i]);
      b.push(upper[i] - mu[i]);
    }
    var out = function (v, e) {
      return opts.details ? { value: v, error: e } : v;
    };
    if (d === 1) {
      var s1 = Math.sqrt(sigma[0][0]);
      return out(pnorm(b[0] / s1) - pnorm(a[0] / s1), 0);
    }
    if (d === 2) {
      var sx = Math.sqrt(sigma[0][0]),
        sy = Math.sqrt(sigma[1][1]),
        r = sigma[0][1] / (sx * sy);
      var l1 = a[0] / sx,
        l2 = a[1] / sy,
        u1 = b[0] / sx,
        u2 = b[1] / sy;
      var v2 = bvnu(l1, l2, r) - bvnu(u1, l2, r) - bvnu(l1, u2, r) + bvnu(u1, u2, r);
      return out(Math.max(0, Math.min(1, v2)), 1e-15);
    }
    var L = chol(sigma);
    var primes = [
      2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107,
      109, 113
    ];
    if (d - 1 > primes.length) throw new Error("pmvnorm: too many dimensions (maximum " + (primes.length + 1) + ")");
    var z = [];
    for (i = 0; i < d - 1; i++) z.push(Math.sqrt(primes[i]) % 1);
    var seed = 12345;
    var rnd = function () {
      seed = (seed * 1103515245 + 12345) % 2147483648;
      return seed / 2147483648;
    };
    var y = new Array(d);
    var f = function (w) {
      var dd = pnorm(a[0] / L[0][0]),
        ee = pnorm(b[0] / L[0][0]),
        prod = ee - dd;
      for (var k = 1; k < d; k++) {
        var u = dd + w[k - 1] * (ee - dd);
        y[k - 1] = qnorm(Math.min(Math.max(u, 1e-300), 1 - 1e-16));
        var s = 0;
        for (var m = 0; m < k; m++) s += L[k][m] * y[m];
        dd = pnorm((a[k] - s) / L[k][k]);
        ee = pnorm((b[k] - s) / L[k][k]);
        prod *= ee - dd;
        if (prod === 0) break;
      }
      return prod;
    };
    var abseps = opts.abseps || 1e-5,
      maxpts = opts.maxpts || 1000000,
      M = 12,
      N = 500,
      used = 0;
    var value = 0,
      error = 1,
      w = new Array(d - 1),
      wa = new Array(d - 1);
    while (true) {
      var means = [];
      for (var rep = 0; rep < M; rep++) {
        var shift = [],
          sum = 0;
        for (i = 0; i < d - 1; i++) shift.push(rnd());
        for (j = 1; j <= N; j++) {
          for (i = 0; i < d - 1; i++) {
            var t = (j * z[i] + shift[i]) % 1;
            w[i] = Math.abs(2 * t - 1);
            wa[i] = 1 - w[i];
          }
          sum += (f(w) + f(wa)) / 2;
        }
        means.push(sum / N);
      }
      used += M * N * 2;
      var mbar = 0,
        v = 0;
      for (i = 0; i < M; i++) mbar += means[i] / M;
      for (i = 0; i < M; i++) v += Math.pow(means[i] - mbar, 2) / (M * (M - 1));
      value = mbar;
      error = 3.5 * Math.sqrt(v);
      if (error < abseps || used >= maxpts) break;
      N = Math.ceil(N * 1.5);
    }
    return out(Math.max(0, Math.min(1, value)), error);
  }
  // ---- End: code derived from Alan Genz

  /**************************************/
  // Confidence intervals for a proportion
  /**************************************/

  /**
   * @brief Exact (Clopper-Pearson) confidence interval for a binomial proportion.
   * @param {number} x Number of successes.
   * @param {number} n Number of trials.
   * @param {number} [conf=0.95] Confidence level.
   * @returns {{lower: number, upper: number}} Confidence limits.
   */
  function binomCIExact(x, n, conf) {
    if (conf === undefined) conf = 0.95;
    var a = 1 - conf;
    var cdfL = function (p) {
      return 1 - pbinomSafe(x - 1, n, p);
    }; // P(X >= x | p)
    var cdfU = function (p) {
      return pbinomSafe(x, n, p);
    }; // P(X <= x | p)
    var lower =
      x === 0
        ? 0
        : uniroot(
            function (p) {
              return cdfL(p) - a / 2;
            },
            0,
            1,
            { tol: 1e-14 }
          );
    var upper =
      x === n
        ? 1
        : uniroot(
            function (p) {
              return cdfU(p) - a / 2;
            },
            0,
            1,
            { tol: 1e-14 }
          );
    return { lower: lower, upper: upper };
  }

  /**
   * @brief Wilson score confidence interval for a binomial proportion.
   * @param {number} x Number of successes.
   * @param {number} n Number of trials.
   * @param {number} [conf=0.95] Confidence level.
   * @param {boolean} [correct=false] If true, with continuity correction (Newcombe, 1998, method 4).
   * @returns {{lower: number, upper: number}} Confidence limits.
   */
  function binomCIWilson(x, n, conf, correct) {
    if (conf === undefined) conf = 0.95;
    var z = qnorm(1 - (1 - conf) / 2),
      p = x / n,
      q = 1 - p,
      z2 = z * z,
      lower,
      upper;
    if (!correct) {
      var center = (p + z2 / (2 * n)) / (1 + z2 / n);
      var half = (z * Math.sqrt((p * q) / n + z2 / (4 * n * n))) / (1 + z2 / n);
      lower = center - half;
      upper = center + half;
    } else {
      lower = x === 0 ? 0 : (2 * n * p + z2 - 1 - z * Math.sqrt(z2 - 2 - 1 / n + 4 * p * (n * q + 1))) / (2 * (n + z2));
      upper = x === n ? 1 : (2 * n * p + z2 + 1 + z * Math.sqrt(z2 + 2 - 1 / n + 4 * p * (n * q - 1))) / (2 * (n + z2));
    }
    return { lower: Math.max(0, lower), upper: Math.min(1, upper) };
  }

  /**************************************/
  // Summary statistics
  /**************************************/

  /**
   * @brief Sum.
   * @param {number[]} x Data.
   * @returns {number} Sum.
   */
  function sum(x) {
    var s = 0;
    for (var i = 0; i < x.length; i++) s += x[i];
    return s;
  }

  /**
   * @brief Sample mean.
   * @param {number[]} dat1 Data.
   * @returns {number} Mean.
   */
  function mean(dat1) {
    var sum = 0.0;

    for (var i = 0; i < dat1.length; i++) {
      sum = sum + dat1[i];
    }

    return sum / dat1.length;
  }

  /**
   * @brief Unbiased sample variance (divisor n - 1).
   * @param {number[]} dat1 Data.
   * @returns {number} Variance.
   */
  function variance(dat1) {
    var ss = 0.0;
    var m = mean(dat1);

    for (var i = 0; i < dat1.length; i++) {
      ss = ss + Math.pow(dat1[i] - m, 2);
    }

    return ss / (dat1.length - 1.0);
  }

  /**
   * @brief Sample standard deviation (divisor n - 1).
   * @param {number[]} x Data.
   * @returns {number} Standard deviation.
   */
  function sd(x) {
    return Math.sqrt(variance(x));
  }

  /**
   * @brief Median.
   * @param {number[]} x Data.
   * @returns {number} Median.
   */
  function median(x) {
    return quantile(x, 0.5);
  }

  /**
   * @brief Sample quantiles (type 7, the default of R's quantile).
   * @param {number[]} x Data.
   * @param {number|number[]} probs Probability or array of probabilities.
   * @returns {number|number[]} Quantile(s).
   */
  function quantile(x, probs) {
    var s = x.slice().sort(function (u, v) {
        return u - v;
      }),
      n = s.length;
    var q1 = function (p) {
      var h = (n - 1) * p,
        lo = Math.floor(h),
        hi = Math.ceil(h);
      return s[lo] + (h - lo) * (s[hi] - s[lo]);
    };
    return Array.isArray(probs) ? probs.map(q1) : q1(probs);
  }

  /**
   * @brief Sample covariance (divisor n - 1).
   * @param {number[]} x First variable.
   * @param {number[]} y Second variable.
   * @returns {number} Covariance.
   */
  function cov(x, y) {
    var mx = mean(x),
      my = mean(y),
      s = 0;
    for (var i = 0; i < x.length; i++) s += (x[i] - mx) * (y[i] - my);
    return s / (x.length - 1);
  }

  /**
   * @brief Pearson correlation coefficient.
   * @param {number[]} x First variable.
   * @param {number[]} y Second variable.
   * @returns {number} Correlation.
   */
  function cor(x, y) {
    return cov(x, y) / Math.sqrt(variance(x) * variance(y));
  }

  /**************************************/
  // Root finding and numerical integration
  /**************************************/

  /**
   * @brief Root of f(x) = 0 in [lower, upper] by Brent's method (like R's uniroot).
   * @param {function(number): number} f Function; f(lower) and f(upper) must have opposite signs.
   * @param {number} lower Lower end of the interval.
   * @param {number} upper Upper end of the interval.
   * @param {Object} [opts] Options: tol (tolerance, default 1e-12), maxiter (maximum number of
   *   iterations, default 1000), details (if true, return { root, froot, iter }).
   * @returns {number|{root: number, froot: number, iter: number}} Root, or details if opts.details is true.
   * @throws {Error} If f(lower) and f(upper) have the same sign.
   */
  function uniroot(f, lower, upper, opts) {
    opts = opts || {};
    var tol = opts.tol || 1e-12,
      maxiter = opts.maxiter || 1000;
    var a = lower,
      b = upper,
      fa = f(a),
      fb = f(b),
      c = a,
      fc = fa,
      d = b - a,
      e = d,
      iter = 0;
    if (fa === 0) return opts.details ? { root: a, froot: 0, iter: 0 } : a;
    if (fb === 0) return opts.details ? { root: b, froot: 0, iter: 0 } : b;
    if (fa * fb > 0) throw new Error("uniroot: f(lower) and f(upper) have the same sign");
    for (iter = 1; iter <= maxiter; iter++) {
      if (Math.abs(fc) < Math.abs(fb)) {
        a = b;
        b = c;
        c = a;
        fa = fb;
        fb = fc;
        fc = fa;
      }
      var tol1 = 2 * DBL_EPS * Math.abs(b) + tol / 2,
        xm = (c - b) / 2;
      if (Math.abs(xm) <= tol1 || fb === 0) break;
      if (Math.abs(e) >= tol1 && Math.abs(fa) > Math.abs(fb)) {
        var s = fb / fa,
          p,
          q,
          r;
        if (a === c) {
          p = 2 * xm * s;
          q = 1 - s;
        } else {
          q = fa / fc;
          r = fb / fc;
          p = s * (2 * xm * q * (q - r) - (b - a) * (r - 1));
          q = (q - 1) * (r - 1) * (s - 1);
        }
        if (p > 0) q = -q;
        else p = -p;
        if (2 * p < Math.min(3 * xm * q - Math.abs(tol1 * q), Math.abs(e * q))) {
          e = d;
          d = p / q;
        } else {
          d = xm;
          e = d;
        }
      } else {
        d = xm;
        e = d;
      }
      a = b;
      fa = fb;
      b += Math.abs(d) > tol1 ? d : xm > 0 ? tol1 : -tol1;
      fb = f(b);
      if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
        c = a;
        fc = fa;
        d = b - a;
        e = d;
      }
    }
    return opts.details ? { root: b, froot: fb, iter: iter } : b;
  }

  /**
   * @private
   * @brief Quantile of a discrete distribution: the smallest integer x with cdf(x) >= p.
   * @details As in R, p is multiplied by 1 - 64 eps before the search.
   * @param {function(number): number} cdf Distribution function.
   * @param {number} p Probability.
   * @param {number} start Starting value of the search.
   * @param {number} minX Smallest possible value.
   * @param {number} maxX Largest possible value.
   * @returns {number} Quantile, or NaN if p is not in [0, 1].
   */
  function discreteQuantile(cdf, p, start, minX, maxX) {
    if (isNaN(p) || p < 0 || p > 1) return NaN;
    if (p === 0) return minX;
    if (p === 1) return maxX;
    p *= 1 - 64 * DBL_EPS;
    var x = Math.max(minX, Math.min(maxX, Math.floor(start)));
    if (!isFinite(x)) x = minX;
    if (cdf(x) >= p) {
      while (x > minX && cdf(x - 1) >= p) x--;
    } else {
      while (x < maxX && cdf(x) < p) x++;
    }
    return x;
  }

  var GK_X = [
    0.991455371120812639, 0.949107912342758525, 0.864864423359769073, 0.74153118559939444, 0.58608723546769113,
    0.405845151377397167, 0.207784955007898468, 0.0
  ];

  var GK_WK = [
    0.022935322010529225, 0.063092092629978553, 0.104790010322250184, 0.140653259715525919, 0.169004726639267903,
    0.19035057806478541, 0.204432940075298892, 0.209482141084727828
  ];

  var GK_WG = [0.129484966168869693, 0.279705391489276668, 0.381830050505118945, 0.417959183673469388];

  /**
   * @private
   * @brief 7-15 point Gauss-Kronrod rule on [a, b].
   * @param {function(number): number} f Integrand.
   * @param {number} a Lower limit.
   * @param {number} b Upper limit.
   * @returns {{value: number, error: number}} Kronrod estimate and error estimate.
   */
  function gk15(f, a, b) {
    var c = (a + b) / 2,
      h = (b - a) / 2,
      fc = f(c),
      rk = fc * GK_WK[7],
      rg = fc * GK_WG[3];
    for (var j = 0; j < 7; j++) {
      var dx = h * GK_X[j],
        f1 = f(c - dx),
        f2 = f(c + dx);
      rk += GK_WK[j] * (f1 + f2);
      if (j % 2 === 1) rg += GK_WG[(j - 1) / 2] * (f1 + f2);
    }
    return { value: rk * h, error: Math.abs((rk - rg) * h) };
  }

  /**
   * @brief Definite integral of f over [lower, upper] by adaptive 7-15 point Gauss-Kronrod quadrature (like R's integrate).
   * @details Infinite limits (-Infinity, Infinity) are allowed.
   * @param {function(number): number} f Integrand.
   * @param {number} lower Lower limit.
   * @param {number} upper Upper limit.
   * @param {Object} [opts] Options: relTol (relative tolerance, default 1e-10), absTol (absolute
   *   tolerance, default 1e-12), subdivisions (maximum number of subintervals, default 1000),
   *   details (if true, return { value, absError, subdivisions }).
   * @returns {number|{value: number, absError: number, subdivisions: number}} Integral, or details if opts.details is true.
   */
  function integrate(f, lower, upper, opts) {
    opts = opts || {};
    var relTol = opts.relTol || 1e-10,
      absTol = opts.absTol || 1e-12,
      maxSub = opts.subdivisions || 1000;
    var g = f,
      a = lower,
      b = upper,
      sign = 1;
    if (a > b) {
      a = upper;
      b = lower;
      sign = -1;
    }
    if (a === -Infinity && b === Infinity) {
      g = function (t) {
        var x = t / (1 - t * t);
        return (f(x) * (1 + t * t)) / Math.pow(1 - t * t, 2);
      };
      a = -1;
      b = 1;
    } else if (b === Infinity) {
      var a0 = a;
      g = function (t) {
        return f(a0 + t / (1 - t)) / Math.pow(1 - t, 2);
      };
      a = 0;
      b = 1;
    } else if (a === -Infinity) {
      var b0 = b;
      g = function (t) {
        return f(b0 - (1 - t) / t) / (t * t);
      };
      a = 0;
      b = 1;
    }
    var list = [{ a: a, b: b, r: gk15(g, a, b) }];
    var total = list[0].r.value,
      err = list[0].r.error;
    while (err > Math.max(absTol, relTol * Math.abs(total)) && list.length < maxSub) {
      var k = 0;
      for (var i = 1; i < list.length; i++) if (list[i].r.error > list[k].r.error) k = i;
      var it = list[k],
        m = (it.a + it.b) / 2;
      var r1 = gk15(g, it.a, m),
        r2 = gk15(g, m, it.b);
      list.splice(k, 1, { a: it.a, b: m, r: r1 }, { a: m, b: it.b, r: r2 });
      total = 0;
      err = 0;
      for (i = 0; i < list.length; i++) {
        total += list[i].r.value;
        err += list[i].r.error;
      }
    }
    return opts.details ? { value: sign * total, absError: err, subdivisions: list.length } : sign * total;
  }

  /**************************************/
  // Matrices
  /**************************************/

  /**
   * @brief n x n zero matrix.
   * @param {number} n Dimension.
   * @returns {number[][]} New matrix.
   */
  function nmat(n) {
    var nm = new Array(n);
    for (var i = 0; i < n; i++) {
      nm[i] = new Array(n);
      for (var j = 0; j < n; j++) {
        nm[i][j] = 0;
      }
    }
    return nm;
  }

  /**
   * @brief Transpose of a matrix.
   * @param {number[][]} m Matrix.
   * @returns {number[][]} New matrix.
   */
  function transpose(m) {
    var out = [];
    for (var j = 0; j < m[0].length; j++) {
      out.push([]);
      for (var i = 0; i < m.length; i++) out[j].push(m[i][j]);
    }
    return out;
  }

  /**
   * @brief Matrix product a %*% b.
   * @param {number[][]} a Left matrix.
   * @param {number[][]} b Right matrix.
   * @returns {number[][]} New matrix.
   */
  function matmul(a, b) {
    var out = [];
    for (var i = 0; i < a.length; i++) {
      out.push([]);
      for (var j = 0; j < b[0].length; j++) {
        var s = 0;
        for (var k = 0; k < b.length; k++) s += a[i][k] * b[k][j];
        out[i].push(s);
      }
    }
    return out;
  }

  /**
   * @brief Sum of two matrices.
   * @param {number[][]} mata First matrix.
   * @param {number[][]} matb Second matrix.
   * @returns {number[][]} New matrix mata + matb.
   */
  function summat(mata, matb) {
    var m = mata.length;
    var n = mata[0].length;
    var matc = [];
    for (var i = 0; i < m; i++) {
      matc[i] = [];
      for (var j = 0; j < n; j++) {
        matc[i][j] = mata[i][j] + matb[i][j];
      }
    }
    return matc;
  }

  /**
   * @brief Multiplies every element of a matrix by a scalar.
   * @param {number[][]} mat Matrix (modified in place).
   * @param {number} scalar Multiplier.
   * @returns {number[][]} mat.
   */
  function spmat(mat, scalar) {
    var m = mat.length;
    var n = mat[0].length;
    for (var i = 0; i < m; i++) {
      for (var j = 0; j < n; j++) {
        mat[i][j] = scalar * mat[i][j];
      }
    }
    return mat;
  }

  /**
   * @brief Extends an m x m matrix to n x n, filling the new elements with 0.
   * @param {number[][]} mat Matrix (modified in place).
   * @param {number} n New dimension.
   * @returns {number[][]} mat.
   */
  function exmat(mat, n) {
    var m = mat.length;
    for (var i = 0; i < n; i++) {
      if (i >= m) {
        mat[i] = [];
      }
      for (var j = 0; j < n; j++) {
        if ((i >= m) | (j >= m)) {
          mat[i][j] = 0;
        }
      }
    }
    return mat;
  }

  /**
   * @brief Deep copy of the upper-left n x n part of a matrix.
   * @param {number[][]} mat Matrix.
   * @param {number} n Dimension of the part.
   * @returns {number[][]} New matrix.
   */
  function dslice(mat, n) {
    var smat = new Array(n);
    for (var i = 0; i < n; i++) {
      smat[i] = new Array(n);
      for (var j = 0; j < n; j++) {
        smat[i][j] = mat[i][j];
      }
    }
    return smat;
  }

  /**
   * @brief Determinant of a square matrix.
   * @param {number[][]} m Matrix.
   * @returns {number} Determinant.
   */
  function det(m) {
    var r = luDecomp(m),
      v = r.sign;
    for (var i = 0; i < m.length; i++) v *= r.lu[i][i];
    return v;
  }

  /**
   * @private
   * @brief LU decomposition with partial pivoting.
   * @param {number[][]} m Square matrix (not modified).
   * @returns {{lu: number[][], perm: number[], sign: number}} Combined L and U factors, row permutation and its sign.
   */
  function luDecomp(m) {
    var n = m.length,
      lu = m.map(function (r) {
        return r.slice();
      }),
      perm = [],
      sign = 1,
      i,
      j,
      k;
    for (i = 0; i < n; i++) perm.push(i);
    for (k = 0; k < n; k++) {
      var p = k;
      for (i = k + 1; i < n; i++) if (Math.abs(lu[i][k]) > Math.abs(lu[p][k])) p = i;
      if (p !== k) {
        var tmp = lu[p];
        lu[p] = lu[k];
        lu[k] = tmp;
        tmp = perm[p];
        perm[p] = perm[k];
        perm[k] = tmp;
        sign = -sign;
      }
      if (lu[k][k] === 0) continue;
      for (i = k + 1; i < n; i++) {
        lu[i][k] /= lu[k][k];
        for (j = k + 1; j < n; j++) lu[i][j] -= lu[i][k] * lu[k][j];
      }
    }
    return { lu: lu, perm: perm, sign: sign };
  }

  /**
   * @brief Solves the linear system a x = b (LU decomposition with partial pivoting).
   * @param {number[][]} a Square matrix (not modified).
   * @param {number[]|number[][]} b Right-hand side, a vector or a matrix (not modified).
   * @returns {number[]|number[][]} Solution x.
   * @throws {Error} If a is singular.
   */
  function solve(a, b) {
    var n = a.length,
      r = luDecomp(a),
      isVec = !Array.isArray(b[0]);
    var B = isVec
        ? b.map(function (v) {
            return [v];
          })
        : b,
      out = [];
    for (var c = 0; c < B[0].length; c++) {
      var x = new Array(n),
        i,
        j;
      for (i = 0; i < n; i++) {
        var s = B[r.perm[i]][c];
        for (j = 0; j < i; j++) s -= r.lu[i][j] * x[j];
        x[i] = s;
      }
      for (i = n - 1; i >= 0; i--) {
        for (j = i + 1; j < n; j++) x[i] -= r.lu[i][j] * x[j];
        if (r.lu[i][i] === 0) throw new Error("solve: the matrix is singular");
        x[i] /= r.lu[i][i];
      }
      out.push(x);
    }
    return isVec ? out[0] : transpose(out);
  }

  /**
   * @brief Inverse of a matrix by Gauss-Jordan elimination without pivoting.
   * @param {number[][]} mat Matrix (modified in place).
   * @returns {number[][]} Inverse matrix.
   * @note Use solve for a pivoted, non-destructive alternative.
   */
  function inv(mat) {
    var p = mat.length;
    var imat = new Array();
    var buf;

    for (var i = 0; i < p; i++) {
      imat[i] = new Array(p);
      for (var j = 0; j < p; j++) {
        if (i == j) {
          imat[i][j] = 1;
        } else {
          imat[i][j] = 0;
        }
      }
    }

    for (var i = 0; i < p; i++) {
      buf = 1.0 / mat[i][i];
      for (j = 0; j < p; j++) {
        mat[i][j] *= buf;
        imat[i][j] *= buf;
      }

      for (var j = 0; j < p; j++) {
        if (i != j) {
          buf = mat[j][i];
          for (var k = 0; k < p; k++) {
            mat[j][k] -= mat[i][k] * buf;
            imat[j][k] -= imat[i][k] * buf;
          }
        }
      }
    }

    return imat;
  }

  /**
   * @brief Cholesky decomposition m = L L^T of a symmetric positive definite matrix.
   * @param {number[][]} m Matrix.
   * @returns {number[][]} Lower triangular matrix L (R's chol returns the upper triangular L^T).
   * @throws {Error} If m is not positive definite.
   */
  function chol(m) {
    var n = m.length,
      L = [],
      i,
      j,
      k;
    for (i = 0; i < n; i++) L.push(new Array(n).fill(0));
    for (j = 0; j < n; j++) {
      var s = m[j][j];
      for (k = 0; k < j; k++) s -= L[j][k] * L[j][k];
      if (!(s > 0)) throw new Error("chol: the matrix is not positive definite");
      L[j][j] = Math.sqrt(s);
      for (i = j + 1; i < n; i++) {
        var t = m[i][j];
        for (k = 0; k < j; k++) t -= L[i][k] * L[j][k];
        L[i][j] = t / L[j][j];
      }
    }
    return L;
  }

  /**************************************/
  // Parsing of input strings and helpers
  /**************************************/

  /**
   * @brief Parses a square matrix from text (rows separated by line breaks, columns by spaces).
   * @param {string} area Text.
   * @returns {number[][]} Matrix; element [0][0] is NaN if the matrix is not square or contains a non-numeric value.
   */
  function getMatrix(area) {
    var sMat = area.split("\n");
    var tMat = [];
    var dMat = [];
    var eMat = [];
    var tmp;
    var tmp1;

    for (var i = 0; i < sMat.length; i++) {
      tMat = sMat[i].split(" ");
      dMat[i] = [];
      for (var j = 0; j < tMat.length; j++) {
        if (sMat.length != tMat.length) {
          dMat[0][0] = NaN;
          return dMat;
        }
        tmp1 = new String(tMat[j]).replace(/(^\s+)|(\s+$)/g, "");
        if (tmp1.length != 0) {
          tmp = parseFloat(tmp1);
          if (!isFinite(tmp)) {
            dMat[0][0] = NaN;
            return dMat;
          }
          dMat[i][j] = tmp;
        }
      }
    }

    return dMat;
  }

  /**
   * @brief Parses numbers separated by spaces.
   * @param {string} area Text.
   * @returns {number[]} Numbers; element [0] is NaN if a value is not numeric.
   */
  function getArray(area) {
    var sArray = area.split(" ");
    var dArray = [];
    var tmp;
    var tmp1;

    for (var i = 0; i < sArray.length; i++) {
      tmp1 = new String(sArray[i]).replace(/(^\s+)|(\s+$)/g, "");
      if (tmp1.length != 0) {
        tmp = parseFloat(tmp1);
        if (!isFinite(tmp)) {
          dArray[0] = NaN;
          return dArray;
        }
        dArray[i] = tmp;
      }
    }

    return dArray;
  }

  /**
   * @brief Parses numbers given one per line.
   * @param {string} area Text.
   * @returns {number[]} Numbers; element [0] is NaN if a value is not numeric.
   */
  function getArrayLines(area) {
    var sArray = area.split("\n");
    var dArray = [];
    var tmp;
    var tmp1;

    for (var i = 0; i < sArray.length; i++) {
      tmp1 = new String(sArray[i]).replace(/(^\s+)|(\s+$)/g, "");
      if (tmp1.length != 0) {
        tmp = parseFloat(tmp1);
        if (!isFinite(tmp)) {
          dArray[0] = NaN;
          return dArray;
        }
        dArray[i] = tmp;
      }
    }

    return dArray;
  }

  /**
   * @brief Replaces every occurrence of a string.
   * @param {string} expression Text.
   * @param {string} org String to replace.
   * @param {string} dest Replacement.
   * @returns {string} New text.
   */
  function replaceAll(expression, org, dest) {
    return expression.split(org).join(dest);
  }

  /**
   * @brief Cartesian product of two arrays as strings "a, b" (a varies fastest).
   * @param {Array} a First array.
   * @param {Array} b Second array.
   * @returns {string[]} Combinations.
   */
  function arrProd(a, b) {
    var res = Array(a.length * b.length);
    for (var i = 0; i < a.length; i++) {
      for (var j = 0; j < b.length; j++) {
        res[i + j * a.length] = a[i] + ", " + b[j];
      }
    }
    return res;
  }

  /**************************************/
  // Wrappers that add R-style optional arguments to the exported functions
  // (R's defaults are used for omitted arguments)
  /**************************************/

  var publicOverrides = {
    /** jsn.pnorm(q, mean = 0, sd = 1, lowerTail = true): normal distribution function. */
    pnorm: function (q, mean, sd, lowerTail) {
      return pnormGeneral(q, mean == null ? 0 : mean, sd == null ? 1 : sd, lowerTail);
    },
    /** jsn.qnorm(p, mean = 0, sd = 1, lowerTail = true): normal quantile. */
    qnorm: function (p, mean, sd, lowerTail) {
      return qnormGeneral(p, mean == null ? 0 : mean, sd == null ? 1 : sd, lowerTail);
    },
    /** jsn.dnorm(x, mean = 0, sd = 1): normal density. */
    dnorm: function (x, mean, sd) {
      return dnormGeneral(x, mean == null ? 0 : mean, sd == null ? 1 : sd);
    },
    /** jsn.dt(x, df, ncp = 0): t density (central if ncp is omitted or 0). */
    dt: function (x, df, ncp) {
      if (ncp === undefined) return dt(x, df);
      return dtNoncentral(x, df, ncp);
    },
    /** jsn.pt(q, df, ncp = 0, lowerTail = true): t distribution function (central if ncp is omitted or 0). */
    pt: function (q, df, ncp, lowerTail) {
      return pt(q, df, ncp, lowerTail);
    },
    /** jsn.qt(p, df, ncp = 0, lowerTail = true): t quantile (central if ncp is omitted or 0). */
    qt: function (p, df, ncp, lowerTail) {
      if (ncp === undefined || (ncp === 0 && df >= 1)) return qt(p, df, lowerTail);
      return qtNoncentral(p, df, ncp, lowerTail);
    },
    /** jsn.pf(q, df1, df2, ncp = 0, lowerTail = true): F distribution function (central if ncp is omitted or 0). */
    pf: function (q, df1, df2, ncp, lowerTail) {
      return pf(q, df1, df2, ncp, lowerTail);
    }
  };

  // ---- Exports (called as jsn.<name>) ----
  jsn.mEps = mEps;
  jsn.round = round;
  jsn.lgamma = lgamma;
  jsn.lbeta = lbeta;
  jsn.choose = choose;
  jsn.lchoose = lchoose;
  jsn.betain = betain;
  jsn.dnorm = publicOverrides.dnorm;
  jsn.pnorm = publicOverrides.pnorm;
  jsn.qnorm = publicOverrides.qnorm;
  jsn.dt = publicOverrides.dt;
  jsn.pt = publicOverrides.pt;
  jsn.qt = publicOverrides.qt;
  jsn.dgamma = dgamma;
  jsn.pgamma = pgamma;
  jsn.qgamma = qgamma;
  jsn.dchisq = dchisq;
  jsn.pchisq = pchisq;
  jsn.qchisq = qchisq;
  jsn.df = df;
  jsn.pf = publicOverrides.pf;
  jsn.qf = qf;
  jsn.dbeta = dbeta;
  jsn.pbeta = pbeta;
  jsn.pbetaExt = pbetaExt;
  jsn.qbeta = qbeta;
  jsn.dbinom = dbinom;
  jsn.pbinom = pbinom;
  jsn.pbinomExt = pbinomExt;
  jsn.qbinom = qbinom;
  jsn.dpois = dpois;
  jsn.ppois = ppois;
  jsn.qpois = qpois;
  jsn.dnbinom = dnbinom;
  jsn.pnbinom = pnbinom;
  jsn.qnbinom = qnbinom;
  jsn.dhyper = dhyper;
  jsn.phyper = phyper;
  jsn.qhyper = qhyper;
  jsn.pmvnorm = pmvnorm;
  jsn.binomCIExact = binomCIExact;
  jsn.binomCIWilson = binomCIWilson;
  jsn.sum = sum;
  jsn.mean = mean;
  jsn.variance = variance;
  jsn.sd = sd;
  jsn.median = median;
  jsn.quantile = quantile;
  jsn.cov = cov;
  jsn.cor = cor;
  jsn.uniroot = uniroot;
  jsn.integrate = integrate;
  jsn.nmat = nmat;
  jsn.transpose = transpose;
  jsn.matmul = matmul;
  jsn.summat = summat;
  jsn.spmat = spmat;
  jsn.exmat = exmat;
  jsn.dslice = dslice;
  jsn.det = det;
  jsn.solve = solve;
  jsn.inv = inv;
  jsn.chol = chol;
  jsn.getMatrix = getMatrix;
  jsn.getArray = getArray;
  jsn.getArrayLines = getArrayLines;
  jsn.replaceAll = replaceAll;
  jsn.arrProd = arrProd;
})(jsn);
