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
//   qnorm          rational approximation by Peter J. Acklam (published for free use)
//   pnorm          Hart et al. (1968) Algorithm 5666 (West, 2005)
//   lgamma         Lanczos approximation (g = 7, 9 terms)
//   betain         Algorithm AS 63 (Majumder and Bhattacharjee, 1973), based on John Burkardt's C version
//                  (MIT licence; earlier versions GNU LGPL)
//   qbeta          Algorithm AS 109 (Cran, Martin and Thomas, 1977), as above
//   pt             Algorithm AS 243 (Lenth, 1989), as above
//   qt             Hill (1970) Algorithm 396, based on R's nmath/qt.c (Copyright (C) 1998 Ross Ihaka;
//                  Copyright (C) 2000- The R Core Team; GNU GPL version 2 or later)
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
    return lgamma(a) + lgamma(b) - lgamma(a + b);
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
  /**************************************/

  /**
   * @brief Density of the standard normal distribution.
   * @details Exported as jsn.dnorm(x, mean = 0, sd = 1).
   * @param {number} x Quantile.
   * @returns {number} Density.
   */
  function dnorm(x) {
    return Math.exp((-x * x) / 2.0) / Math.sqrt(2.0 * Math.PI);
  }

  /**
   * @brief Distribution function of the standard normal distribution.
   * @details Hart et al. (1968) Algorithm 5666 (double precision). Exported as jsn.pnorm(q, mean = 0, sd = 1).
   * @param {number} z Quantile.
   * @returns {number} Lower tail probability P(Z <= z).
   * @see Hart JF et al. (1968). Computer Approximations. Wiley. West G (2005). Better approximations to cumulative normal functions. Wilmott Magazine, 70-76.
   */
  function pnorm(z) {
    var zabs = Math.abs(z);
    var p = 0;

    if (z > 37.0) {
      return 1.0;
    } else if (z < -37.0) {
      return 0.0;
    } else {
      if (zabs < 7.071) {
        p =
          (Math.exp(-0.5 * zabs * zabs) *
            ((((((0.3526249659989109e-1 * zabs + 0.7003830644436881) * zabs + 6.37396220353165) * zabs +
              33.912866078383) *
              zabs +
              112.0792914978709) *
              zabs +
              221.2135961699311) *
              zabs +
              220.2068679123761)) /
          (((((((0.8838834764831844e-1 * zabs + 1.755667163182642) * zabs + 16.06417757920695) * zabs +
            86.78073220294608) *
            zabs +
            296.5642487796737) *
            zabs +
            637.3336333788311) *
            zabs +
            793.8265125199484) *
            zabs +
            440.4137358247522);
      } else {
        p =
          Math.exp(-0.5 * zabs * zabs) /
          2.506628274631001 /
          (zabs + 1.0 / (zabs + 2.0 / (zabs + 3.0 / (zabs + 4.0 / (zabs + 0.65)))));
      }

      if (z < 0.0) {
        return p;
      } else {
        return 1.0 - p;
      }
    }
  }

  /**
   * @brief Quantile of the standard normal distribution.
   * @details Rational approximation by Peter J. Acklam (relative error about 1.15e-9). Exported as
   * jsn.qnorm(p, mean = 0, sd = 1).
   * @param {number} p Lower tail probability.
   * @returns {number} Quantile.
   * @see Acklam PJ. An algorithm for computing the inverse normal cumulative distribution function.
   * Archived copy: https://web.archive.org/web/20151030215612/http://home.online.no/~pjacklam/notes/invnorm/
   * (the original page is no longer available).
   */
  function qnorm(p) {
    var q;

    // Rational approximation for lower region:
    if (p < 0.02425) {
      q = Math.sqrt(-2 * Math.log(p));
      return (
        (((((-7.784894002430293e-3 * q - 3.223964580411365e-1) * q - 2.400758277161838) * q - 2.549732539343734) * q +
          4.374664141464968) *
          q +
          2.938163982698783) /
        ((((7.784695709041462e-3 * q + 3.224671290700398e-1) * q + 2.445134137142996) * q + 3.754408661907416) * q + 1)
      );
    }

    // Rational approximation for upper region:
    if (p > 0.97575) {
      q = Math.sqrt(-2 * Math.log(1 - p));
      return (
        -(
          ((((-7.784894002430293e-3 * q - 3.223964580411365e-1) * q - 2.400758277161838) * q - 2.549732539343734) * q +
            4.374664141464968) *
            q +
          2.938163982698783
        ) /
        ((((7.784695709041462e-3 * q + 3.224671290700398e-1) * q + 2.445134137142996) * q + 3.754408661907416) * q + 1)
      );
    }

    // Rational approximation for central region:
    q = p - 0.5;
    var r = q * q;
    return (
      ((((((-3.969683028665376e1 * r + 2.209460984245205e2) * r - 2.759285104469687e2) * r + 1.38357751867269e2) * r -
        3.066479806614716e1) *
        r +
        2.506628277459239) *
        q) /
      (((((-5.447609879822406e1 * r + 1.615858368580409e2) * r - 1.556989798598866e2) * r + 6.680131188771972e1) * r -
        1.328068155288572e1) *
        r +
        1)
    );
  }

  /**************************************/
  // t distribution
  /**************************************/

  /**
   * @brief Density of the (central) t distribution.
   * @param {number} x Quantile.
   * @param {number} df Degrees of freedom.
   * @returns {number} Density.
   */
  function dt(x, df) {
    return Math.exp(
      lgamma((df + 1) / 2) - lgamma(df / 2) - 0.5 * Math.log(df * Math.PI) - ((df + 1) / 2) * Math.log(1 + (x * x) / df)
    );
  }

  /**
   * @brief Distribution function of the non-central t distribution.
   * @details Algorithm AS 243, based on John Burkardt's C version asa243 (MIT licence).
   * Exported as jsn.pt(q, df, ncp = 0).
   * @param {number} q Quantile.
   * @param {number} df Degrees of freedom.
   * @param {number} ncp Non-centrality parameter (0 for the central t distribution).
   * @returns {number} P(T <= q).
   * @see Lenth RV (1989). Algorithm AS 243: Cumulative distribution function of the non-central t distribution. Applied Statistics 38, 185-189.
   */
  function pt(q, df, ncp) {
    var a,
      albeta,
      b,
      del,
      en,
      errbd,
      geven,
      godd,
      half,
      lambda,
      negdel,
      one,
      p,
      r,
      rxb,
      s,
      tt,
      two,
      value,
      x,
      xeven,
      xodd,
      zero;
    var alnrpi = 0.57236494292470008707;
    var errmax = 1.0e-10;
    var itrmax = 100;
    var r2pi = 0.79788456080286535588;

    value = 0.0;

    if (df <= 0.0) {
      return value;
    }

    tt = q;
    del = ncp;
    negdel = 0;

    if (q < 0.0) {
      negdel = 1;
      tt = -tt;
      del = -del;
    }

    /* Initialize twin series */
    en = 1.0;
    x = (q * q) / (q * q + df);

    if (x <= 0.0) {
      value = value + pnorm(-del);

      if (negdel) {
        value = 1.0 - value;
      }
      return value;
    }

    lambda = del * del;
    p = 0.5 * Math.exp(-0.5 * lambda);
    r = r2pi * p * del;
    s = 0.5 - p;
    a = 0.5;
    b = 0.5 * df;
    rxb = Math.pow(1.0 - x, b);
    albeta = alnrpi + lgamma(b) - lgamma(a + b);
    xodd = betain(x, a, b, albeta);
    godd = 2.0 * rxb * Math.exp(a * Math.log(x) - albeta);
    xeven = 1.0 - rxb;
    geven = b * x * rxb;
    value = p * xodd + r * xeven;

    /* Repeat until convergence */
    for (;;) {
      a = a + 1.0;
      xodd = xodd - godd;
      xeven = xeven - geven;
      godd = (godd * x * (a + b - 1.0)) / a;
      geven = (geven * x * (a + b - 0.5)) / (a + 0.5);
      p = (p * lambda) / (2.0 * en);
      r = (r * lambda) / (2.0 * en + 1.0);
      s = s - p;
      en = en + 1.0;
      value = value + p * xodd + r * xeven;
      errbd = 2.0 * s * (xodd - godd);

      if (errbd <= errmax) {
        break;
      }

      if (itrmax < en) {
        break;
      }
    }

    value = value + pnorm(-del);

    if (negdel) {
      value = 1.0 - value;
    }

    return value;
  }

  /**
   * @brief Quantile of the (central) t distribution.
   * @details Hill (1970) Algorithm 396, based on R's nmath/qt.c (GNU GPL version 2 or later).
   * Exported as jsn.qt(p, df, ncp = 0).
   * @param {number} p Lower tail probability.
   * @param {number} df Degrees of freedom.
   * @returns {number} Quantile.
   * @see Hill GW (1970). Algorithm 396: Student's t-quantiles. Communications of the ACM 13, 619-620.
   */
  function qt(p, df) {
    var lower;
    if (p < 0.5) {
      lower = -1.0;
      p *= 2;
    } else {
      lower = 1.0;
      p = 2 * (1.0 - p);
    }

    var eps = mEps();
    var result = NaN;

    if (df < 1 || p > 1.0 || p < 0.0) {
      return NaN;
    } else if (Math.abs(df - 2.0) < eps * Math.max(2.0, df)) {
      return lower * Math.sqrt(2.0 / (p * (2.0 - p)) - 2.0);
    } else {
      var halfPI = 1.57079632679489661923132169164;
      if (Math.abs(df - 1.0) < eps * df) {
        var pp = p * halfPI;
        return (lower * Math.cos(pp)) / Math.sin(pp);
      } else {
        var a = 1.0 / (df - 0.5);
        var b = 48.0 / (a * a);
        var c = (((20700 * a) / b - 98) * a - 16) * a + 96.36;
        var d = ((94.5 / (b + c) - 3.0) / b + 1.0) * Math.sqrt(a * halfPI) * df;
        var x = d * p;
        var y = Math.pow(x, 2.0 / df);
        if (y > 0.05 + a) {
          /* Asymptotic inverse expansion about normal */
          x = qnorm(0.5 * p);
          y = x * x;
          if (df < 5) {
            c += 0.3 * (df - 4.5) * (x + 0.6);
          }
          c = (((0.05 * d * x - 5.0) * x - 7.0) * x - 2.0) * x + b + c;
          y = (((((0.4 * y + 6.3) * y + 36.0) * y + 94.5) / c - y - 3.0) / b + 1.0) * x;
          y = a * y * y;
          /* Correction of Hill (1981), Remark on Algorithm 396 (as in R's qt.c) */
          if (y > 0.1) y = Math.exp(y) - 1.0;
          else {
            y = (((y + 4.0) * y + 12.0) * y * y) / 24.0 + y;
          }
        } else {
          y =
            (((1.0 / (((df + 6.0) / (df * y) - 0.089 * d - 0.822) * (df + 2.0) * 3.0) + 0.5 / (df + 4.0)) * y - 1.0) *
              (df + 1.0)) /
              (df + 2.0) +
            1.0 / y;
        }
        return lower * Math.sqrt(df * y);
      }
    }
  }

  /**
   * @private
   * @brief Quantile of the non-central t distribution (solves pt(x) = p).
   * @param {number} p Lower tail probability.
   * @param {number} df Degrees of freedom.
   * @param {number} ncp Non-centrality parameter.
   * @returns {number} Quantile.
   */
  function qtNoncentral(p, df, ncp) {
    return invertCdf(
      function (t) {
        return pt(t, df, ncp);
      },
      p,
      ncp - 10,
      ncp + 10,
      ncp + qt(p, df)
    );
  }

  /**************************************/
  // Gamma and chi-squared distributions
  /**************************************/

  /**
   * @brief Density of the gamma distribution.
   * @param {number} x Quantile.
   * @param {number} shape Shape parameter.
   * @param {number} [rate=1] Rate parameter (scale = 1 / rate).
   * @returns {number} Density.
   */
  function dgamma(x, shape, rate) {
    if (rate === undefined) rate = 1;
    if (x < 0) return 0;
    if (x === 0) return shape < 1 ? Infinity : shape === 1 ? rate : 0;
    return Math.exp((shape - 1) * Math.log(x) - x * rate + shape * Math.log(rate) - lgamma(shape));
  }

  /**
   * @brief Distribution function of the gamma distribution.
   * @param {number} q Quantile.
   * @param {number} shape Shape parameter.
   * @param {number} [rate=1] Rate parameter.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(X <= q), or P(X > q) if lowerTail is false.
   */
  function pgamma(q, shape, rate, lowerTail) {
    if (rate === undefined) rate = 1;
    var r = gammaPQ(shape, q * rate);
    return lowerTail === false ? r.q : r.p;
  }

  /**
   * @brief Quantile of the gamma distribution.
   * @param {number} p Lower tail probability.
   * @param {number} shape Shape parameter.
   * @param {number} [rate=1] Rate parameter.
   * @returns {number} Quantile.
   */
  function qgamma(p, shape, rate) {
    if (rate === undefined) rate = 1;
    if (p === 0) return 0;
    if (p === 1) return Infinity;
    // Starting value: Wilson-Hilferty approximation
    var z = qnorm(p),
      c = 1 / (9 * shape);
    var x0 = shape * Math.pow(Math.max(1 - c + z * Math.sqrt(c), 1e-3), 3);
    var x = invertCdf(
      function (t) {
        return t <= 0 ? 0 : gammaPQ(shape, t).p;
      },
      p,
      0,
      Math.max(2 * x0, 1),
      x0
    );
    return x / rate;
  }

  /**
   * @brief Density of the (non-central) chi-squared distribution.
   * @param {number} x Quantile.
   * @param {number} df Degrees of freedom.
   * @param {number} [ncp=0] Non-centrality parameter.
   * @returns {number} Density.
   */
  function dchisq(x, df, ncp) {
    if (!ncp) return dgamma(x, df / 2, 0.5);
    return poissonMixture(ncp / 2, function (j) {
      return dgamma(x, df / 2 + j, 0.5);
    });
  }

  /**
   * @brief Distribution function of the (non-central) chi-squared distribution.
   * @param {number} q Quantile.
   * @param {number} df Degrees of freedom.
   * @param {number} [ncp=0] Non-centrality parameter.
   * @param {boolean} [lowerTail=true] false gives the upper tail probability.
   * @returns {number} P(X <= q), or P(X > q) if lowerTail is false.
   */
  function pchisq(q, df, ncp, lowerTail) {
    if (!ncp) return pgamma(q, df / 2, 0.5, lowerTail);
    return poissonMixture(ncp / 2, function (j) {
      return pgamma(q, df / 2 + j, 0.5, lowerTail);
    });
  }

  /**
   * @brief Quantile of the (non-central) chi-squared distribution.
   * @param {number} p Lower tail probability.
   * @param {number} df Degrees of freedom.
   * @param {number} [ncp=0] Non-centrality parameter.
   * @returns {number} Quantile.
   */
  function qchisq(p, df, ncp) {
    if (!ncp) return 2 * qgamma(p, df / 2, 1);
    return invertCdf(
      function (t) {
        return t <= 0 ? 0 : pchisq(t, df, ncp);
      },
      p,
      0,
      df + ncp + 10 * Math.sqrt(2 * (df + 2 * ncp)),
      df + ncp
    );
  }

  /**
   * @private
   * @brief Poisson mixture sum_j P(J = j) f(j) with J ~ Poisson(lambda).
   * @details Terms are added from the mode outwards in both directions until the weights are negligible.
   * @param {number} lambda Poisson mean.
   * @param {function(number): number} f Function of j.
   * @returns {number} Mixture.
   */
  function poissonMixture(lambda, f) {
    var m = Math.floor(lambda);
    var w0 = Math.exp(m * Math.log(lambda) - lambda - lgamma(m + 1));
    var total = w0 * f(m),
      w = w0,
      wsum = w0;
    for (var j = m + 1; j < m + 100000; j++) {
      w *= lambda / j;
      wsum += w;
      total += w * f(j);
      if (w < 1e-17 * wsum && j > lambda) break;
    }
    w = w0;
    for (j = m; j > 0; j--) {
      w *= j / lambda;
      wsum += w;
      total += w * f(j - 1);
      if (w < 1e-17 * wsum) break;
    }
    return total;
  }

  /**************************************/
  // F distribution
  /**************************************/

  /**
   * @brief Density of the (central) F distribution.
   * @param {number} x Quantile.
   * @param {number} df1 Numerator degrees of freedom.
   * @param {number} df2 Denominator degrees of freedom.
   * @returns {number} Density.
   */
  function df(x, df1, df2) {
    if (x < 0) return 0;
    if (x === 0) return df1 < 2 ? Infinity : df1 === 2 ? 1 : 0;
    return Math.exp(
      (df1 / 2) * Math.log(df1 / df2) +
        (df1 / 2 - 1) * Math.log(x) -
        ((df1 + df2) / 2) * Math.log(1 + (df1 * x) / df2) -
        lbeta(df1 / 2, df2 / 2)
    );
  }

  /**
   * @brief Distribution function of the (central) F distribution.
   * @details Exported as jsn.pf(q, df1, df2, ncp = 0).
   * @param {number} x Quantile.
   * @param {number} df1 Numerator degrees of freedom.
   * @param {number} df2 Denominator degrees of freedom.
   * @returns {number} P(F <= x).
   */
  function pf(x, df1, df2) {
    var beta = lgamma(df1 / 2.0) + lgamma(df2 / 2.0) - lgamma(df1 / 2.0 + df2 / 2.0);
    var xx = (df1 * x) / (df1 * x + df2);

    return betain(xx, df1 / 2.0, df2 / 2.0, beta);
  }

  /**
   * @private
   * @brief Distribution function of the non-central F distribution (Poisson mixture).
   * @param {number} x Quantile.
   * @param {number} df1 Numerator degrees of freedom.
   * @param {number} df2 Denominator degrees of freedom.
   * @param {number} ncp Non-centrality parameter.
   * @returns {number} P(F <= x).
   */
  function pfNoncentral(x, df1, df2, ncp) {
    if (x <= 0) return 0;
    var y = (df1 * x) / (df1 * x + df2);
    return poissonMixture(ncp / 2, function (j) {
      return pbeta(y, df1 / 2 + j, df2 / 2);
    });
  }

  /**
   * @brief Quantile of the (non-central) F distribution.
   * @param {number} p Lower tail probability.
   * @param {number} df1 Numerator degrees of freedom.
   * @param {number} df2 Denominator degrees of freedom.
   * @param {number} [ncp=0] Non-centrality parameter.
   * @returns {number} Quantile.
   */
  function qf(p, df1, df2, ncp) {
    var cdf = function (t) {
      return t <= 0 ? 0 : ncp ? pfNoncentral(t, df1, df2, ncp) : pf(t, df1, df2);
    };
    var x0;
    if (!ncp) {
      var yb = qbeta(p, df1 / 2, df2 / 2);
      x0 = (df2 * yb) / (df1 * (1 - yb));
    }
    return invertCdf(cdf, p, 0, 10, x0);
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
   * @details Same algorithm as betain (AS 63); log B(p, q) is computed internally.
   * @param {number} x Quantile (0 <= x <= 1).
   * @param {number} p First shape parameter.
   * @param {number} q Second shape parameter.
   * @returns {number} P(X <= x), or NaN for invalid arguments.
   */
  function pbeta(x, p, q) {
    var acu = 0.1e-14;
    var ai, betain, cx, indx, ns, pp, psq, qq, rx, temp, term, value, xx;

    var beta = lgamma(p) + lgamma(q) - lgamma(p + q);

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
   * @brief Solves cdf(x) = p for a continuous distribution (Brent's method).
   * @param {function(number): number} cdf Distribution function.
   * @param {number} p Probability.
   * @param {number} lo Lower end of the initial interval.
   * @param {number} hi Upper end of the initial interval (extended if necessary).
   * @param {number} [x0] Starting value used to narrow the interval.
   * @returns {number} Quantile, or NaN if p is not in [0, 1].
   */
  function invertCdf(cdf, p, lo, hi, x0) {
    if (isNaN(p) || p < 0 || p > 1) return NaN;
    if (x0 !== undefined && isFinite(x0)) {
      if (cdf(x0) < p) {
        lo = Math.max(lo, x0);
      } else {
        hi = Math.min(hi, x0);
      }
    }
    var k = 0;
    while (cdf(hi) < p && k++ < 2000) {
      lo = hi;
      hi = hi > 0 ? hi * 2 : hi === 0 ? 1 : hi / 2;
    }
    k = 0;
    while (cdf(lo) > p && k++ < 2000) {
      hi = lo;
      lo = lo < 0 ? lo * 2 : lo === 0 ? -1 : lo / 2;
    }
    return uniroot(
      function (x) {
        return cdf(x) - p;
      },
      lo,
      hi,
      { tol: 1e-14 }
    );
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
  // (without the optional arguments the original function is called, so results are unchanged)
  /**************************************/

  var publicOverrides = {
    /** jsn.pnorm(q, mean = 0, sd = 1): normal distribution function. */
    pnorm: function (q, mean, sd) {
      if (arguments.length < 2) return pnorm(q);
      return pnorm((q - (mean || 0)) / (sd === undefined ? 1 : sd));
    },
    /** jsn.qnorm(p, mean = 0, sd = 1): normal quantile. */
    qnorm: function (p, mean, sd) {
      if (arguments.length < 2) return qnorm(p);
      return (mean || 0) + (sd === undefined ? 1 : sd) * qnorm(p);
    },
    /** jsn.dnorm(x, mean = 0, sd = 1): normal density. */
    dnorm: function (x, mean, sd) {
      if (arguments.length < 2) return dnorm(x);
      var s = sd === undefined ? 1 : sd;
      return dnorm((x - (mean || 0)) / s) / s;
    },
    /** jsn.pt(q, df, ncp = 0): t distribution function (central if ncp is omitted). */
    pt: function (q, df, ncp) {
      return pt(q, df, ncp === undefined ? 0 : ncp);
    },
    /** jsn.qt(p, df, ncp = 0): t quantile. */
    qt: function (p, df, ncp) {
      if (!ncp) return qt(p, df);
      return qtNoncentral(p, df, ncp);
    },
    /** jsn.pf(q, df1, df2, ncp = 0): F distribution function. */
    pf: function (q, df1, df2, ncp) {
      if (!ncp) return pf(q, df1, df2);
      return pfNoncentral(q, df1, df2, ncp);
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
  jsn.dt = dt;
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
