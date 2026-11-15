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
// jsn.js: sample size and power calculations for clinical studies.
//
// Requires statlib.js, which must be loaded first. Both files are classic scripts written in
// ECMAScript 5 that define only one global object, jsn; every function is called as jsn.<name>(...).
// They can be loaded from any origin (for example, a CDN) without CORS headers, and also run in Node.js.
//
// Naming scheme
//   Prefix   one = one sample, pair = paired samples, two = two independent groups
//   Outcome  Cont = continuous, Bin = binary, Surv = time to event
//   Suffix   NI = non-inferiority (test with a margin)
//            Pow = power for a given sample size (without Pow: required sample size)
//   Example  twoBinNIPow = two groups, binary outcome, non-inferiority, power
//   Other functions: twoMmrm, nTwoStageDesign, nSelectionDesign.
//
// Return values
//   Sample size and power functions return an object with labelled fields, for example
//   jsn.twoBin(0.3, 0.5, 1, 0.05, 0.2, 1) returns { n: 186, n1: 93, n2: 93, power: 0.8000... }.
//   Common fields: n (total sample size), n1 and n2 (sample size of groups 1 and 2),
//   power (power achieved with the returned sample size), events1 and events2 (expected numbers
//   of events in groups 1 and 2). The fields of each function are listed under @returns.
//
// Conventions
//   alpha is the significance level and beta the type II error rate (target power 1 - beta).
//   For a one-sided test alpha is the one-sided level; for a two-sided test alpha / 2 is used in each tail.
//   Integer codes select the hypothesis (side) and the method; they are listed for each function.
//   Arguments are not validated (the web applications check them before calling).
//
// Third-party code: nTwoStageDesign is a modified port of ph2simon from the R package clinfun
// (Venkatraman E. Seshan, Karissa Whiting; GNU GPL version 2 or later). See THIRD_PARTY_NOTICES.md.

var jsn = jsn || {};

(function (jsn) {
  /**************************************/
  // One sample, continuous outcome
  /**************************************/

  /**
   * @brief Sample size for the one-sample t test.
   * @details Finds the smallest n whose power, computed from the non-central t distribution, is at
   * least 1 - beta (doubling search followed by bisection). Also used for the paired t test (pairCont).
   * @param {number} diff Expected difference between the mean and the null value (mu - mu0).
   * @param {number} sd Standard deviation.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: mean below the null value; 3 = one-sided, H1: mean above the null value.
   * @returns {{n: number, power: number}} n: required sample size; power: power achieved with n.
   */
  function oneCont(diff, sd, alpha, beta, side) {
    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        return jsn.pt(jsn.qt(alpha, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn));
      } else if (side == 3) {
        return 1.0 - jsn.pt(jsn.qt(1.0 - alpha, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn));
      } else {
        return (
          1.0 -
          jsn.pt(jsn.qt(1.0 - alpha / 2.0, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn)) +
          jsn.pt(jsn.qt(alpha / 2.0, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn))
        );
      }
    };

    // Search: double the sample size until the target power is reached, then bisect
    var power = 0.0;
    var result = new Array(2);
    var nmin = 2;
    var n;
    var m = 2;

    while (power < 1.0 - beta) {
      m *= 2;
      power = getPower(m);
    }
    n = m / 2;
    if (n < nmin) {
      n = nmin;
    }

    while (m - n > 1) {
      power = getPower(Math.floor((n + m) / 2));
      if (power >= 1.0 - beta) {
        m = Math.floor((n + m) / 2);
      } else {
        n = Math.floor((n + m) / 2);
      }
    }

    result[0] = m;
    result[1] = getPower(m);

    return {
      n: result[0],
      power: result[1]
    };
  }

  /**
   * @brief Power of the one-sample t test for a given sample size.
   * @param {number} diff Expected difference between the mean and the null value (mu - mu0).
   * @param {number} sd Standard deviation.
   * @param {number} alpha Significance level.
   * @param {number} n Sample size.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: mean below the null value; 3 = one-sided, H1: mean above the null value.
   * @returns {{power: number, n: number}} power: power; n: sample size (the input).
   */
  function oneContPow(diff, sd, alpha, n, side) {
    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        return jsn.pt(jsn.qt(alpha, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn));
      } else if (side == 3) {
        return 1.0 - jsn.pt(jsn.qt(1.0 - alpha, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn));
      } else {
        return (
          1.0 -
          jsn.pt(jsn.qt(1.0 - alpha / 2.0, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn)) +
          jsn.pt(jsn.qt(alpha / 2.0, nn - 1.0), nn - 1.0, (diff / sd) * Math.sqrt(nn))
        );
      }
    };

    var result = new Array(2);

    result[0] = getPower(n);
    result[1] = n;

    return {
      power: result[0],
      n: result[1]
    };
  }

  /**************************************/
  // Paired samples, continuous outcome
  /**************************************/

  /**
   * @brief Sample size (number of pairs) for the paired t test.
   * @details Equivalent to the one-sample t test applied to the within-pair differences; calls oneCont.
   * @param {number} diff Expected mean of the within-pair differences.
   * @param {number} sd Standard deviation of the within-pair differences.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: mean below the null value; 3 = one-sided, H1: mean above the null value.
   * @returns {{n: number, power: number}} n: required number of pairs; power: power achieved with n.
   */
  function pairCont(diff, sd, alpha, beta, side) {
    return oneCont(diff, sd, alpha, beta, side);
  }

  /**
   * @brief Power of the paired t test for a given number of pairs.
   * @details Calls oneContPow.
   * @param {number} diff Expected mean of the within-pair differences.
   * @param {number} sd Standard deviation of the within-pair differences.
   * @param {number} alpha Significance level.
   * @param {number} n Number of pairs.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: mean below the null value; 3 = one-sided, H1: mean above the null value.
   * @returns {{power: number, n: number}} power: power; n: number of pairs (the input).
   */
  function pairContPow(diff, sd, alpha, n, side) {
    return oneContPow(diff, sd, alpha, n, side);
  }

  /**************************************/
  // Two groups, continuous outcome
  /**************************************/

  /**
   * @brief Sample size for the two-sample t test (superiority).
   * @details Finds the smallest sample sizes whose power, computed from the non-central t distribution,
   * is at least 1 - beta (doubling search followed by bisection). A common standard deviation is assumed.
   * @param {number} diff Expected difference between the group means.
   * @param {number} sd Common standard deviation.
   * @param {number} alloc Allocation ratio n2 / n1.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: difference < 0; 3 = one-sided, H1: difference > 0.
   * @returns {{n1: number, n2: number, power: number}} n1, n2: required sample sizes of groups 1 and 2; power: power achieved.
   */
  function twoCont(diff, sd, alloc, alpha, beta, side) {
    var w1 = 1.0 / (alloc + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        return jsn.pt(jsn.qt(alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else if (side == 3) {
        return 1.0 - jsn.pt(jsn.qt(1.0 - alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else {
        return (
          1.0 -
          jsn.pt(jsn.qt(1.0 - alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2)) +
          jsn.pt(jsn.qt(alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2))
        );
      }
    };

    // Search: double the sample size until the target power is reached, then bisect
    var power = 0.0;
    var result = new Array(3);
    var nmin = 3;
    var n;
    var m = 2;
    var n1, n2;

    while (power < 1.0 - beta) {
      m *= 2;
      power = getPower(m);
    }
    n = m / 2;
    if (n < nmin) {
      n = nmin;
    }

    while (m - n > 1) {
      power = getPower(Math.floor((n + m) / 2));
      if (power >= 1.0 - beta) {
        m = Math.floor((n + m) / 2);
      } else {
        n = Math.floor((n + m) / 2);
      }
    }

    n1 = Math.ceil(m * w1);
    n2 = Math.ceil(n1 * alloc);

    result[0] = n1;
    result[1] = n2;
    result[2] = getPower(n1 + n2);

    return {
      n1: result[0],
      n2: result[1],
      power: result[2]
    };
  }

  /**
   * @brief Power of the two-sample t test (superiority) for given group sizes.
   * @param {number} diff Expected difference between the group means.
   * @param {number} sd Common standard deviation.
   * @param {number} n1 Sample size of group 1.
   * @param {number} n2 Sample size of group 2.
   * @param {number} alpha Significance level.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: difference < 0; 3 = one-sided, H1: difference > 0.
   * @returns {{power: number, n1: number, n2: number, n: number}} power: power; n1, n2: the inputs; n: n1 + n2.
   */
  function twoContPow(diff, sd, n1, n2, alpha, side) {
    var alloc = n2 / n1;
    var w1 = 1.0 / (alloc + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        return jsn.pt(jsn.qt(alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else if (side == 3) {
        return 1.0 - jsn.pt(jsn.qt(1.0 - alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else {
        return (
          1.0 -
          jsn.pt(jsn.qt(1.0 - alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2)) +
          jsn.pt(jsn.qt(alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2))
        );
      }
    };

    var result = new Array(4);

    result[0] = getPower(n1 + n2);
    result[1] = n1;
    result[2] = n2;
    result[3] = n1 + n2;

    return {
      power: result[0],
      n1: result[1],
      n2: result[2],
      n: result[3]
    };
  }

  /**
   * @brief Sample size for the two-sample t test with a margin (non-inferiority or superiority by a margin).
   * @details Applies the search of twoCont to the difference minus the margin, diff - mu0.
   * @param {number} diff Expected difference between the group means (mu1 - mu2).
   * @param {number} mu0 Margin (difference under the null hypothesis).
   * @param {number} sd Common standard deviation.
   * @param {number} alloc Allocation ratio n2 / n1.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 2 = one-sided, H1: mu1 - mu2 < mu0; 3 = one-sided, H1: mu1 - mu2 > mu0; any other value = two-sided.
   * @returns {{n1: number, n2: number, power: number}} n1, n2: required sample sizes of groups 1 and 2; power: power achieved.
   */
  function twoContNI(diff, mu0, sd, alloc, alpha, beta, side) {
    var w1 = 1.0 / (alloc + 1.0);
    var w2 = 1.0 - w1;
    diff = diff - mu0;

    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        return jsn.pt(jsn.qt(alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else if (side == 3) {
        return 1.0 - jsn.pt(jsn.qt(1.0 - alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else {
        return (
          1.0 -
          jsn.pt(jsn.qt(1.0 - alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2)) +
          jsn.pt(jsn.qt(alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2))
        );
      }
    };

    // Search: double the sample size until the target power is reached, then bisect
    var power = 0.0;
    var result = new Array(2);
    var nmin = 3;
    var n;
    var m = 2;
    var n1, n2;

    while (power < 1.0 - beta) {
      m *= 2;
      power = getPower(m);
    }
    n = m / 2;
    if (n < nmin) {
      n = nmin;
    }

    while (m - n > 1) {
      power = getPower(Math.floor((n + m) / 2));
      if (power >= 1.0 - beta) {
        m = Math.floor((n + m) / 2);
      } else {
        n = Math.floor((n + m) / 2);
      }
    }

    n1 = Math.ceil(m * w1);
    n2 = Math.ceil(n1 * alloc);

    result[0] = n1;
    result[1] = n2;
    result[2] = getPower(n1 + n2);

    return {
      n1: result[0],
      n2: result[1],
      power: result[2]
    };
  }

  /**
   * @brief Power of the two-sample t test with a margin for given group sizes.
   * @param {number} diff Expected difference between the group means (mu1 - mu2).
   * @param {number} mu0 Margin (difference under the null hypothesis).
   * @param {number} sd Common standard deviation.
   * @param {number} n1 Sample size of group 1.
   * @param {number} n2 Sample size of group 2.
   * @param {number} alpha Significance level.
   * @param {number} side Hypothesis: 2 = one-sided, H1: mu1 - mu2 < mu0; 3 = one-sided, H1: mu1 - mu2 > mu0; any other value = two-sided.
   * @returns {{power: number, n1: number, n2: number, n: number}} power: power; n1, n2: the inputs; n: n1 + n2.
   */
  function twoContNIPow(diff, mu0, sd, n1, n2, alpha, side) {
    var w1 = 1.0 / (n2 / n1 + 1.0);
    var w2 = 1.0 - w1;
    diff = diff - mu0;

    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        return jsn.pt(jsn.qt(alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else if (side == 3) {
        return 1.0 - jsn.pt(jsn.qt(1.0 - alpha, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2));
      } else {
        return (
          1.0 -
          jsn.pt(jsn.qt(1.0 - alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2)) +
          jsn.pt(jsn.qt(alpha / 2.0, nn - 2.0), nn - 2.0, (diff / sd) * Math.sqrt(nn * w1 * w2))
        );
      }
    };

    var result = new Array(4);

    result[0] = getPower(n1 + n2);
    result[1] = n1;
    result[2] = n2;
    result[3] = n1 + n2;

    return {
      power: result[0],
      n1: result[1],
      n2: result[2],
      n: result[3]
    };
  }

  /**************************************/
  // One sample, binary outcome
  /**************************************/

  /**
   * @brief Sample size for a test of one proportion.
   * @details Increases n by 1 from nmin until the power is at least 1 - beta.
   * @param {number} p0 Proportion under the null hypothesis.
   * @param {number} p1 Expected proportion.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} method Test: 1 = z test (normal approximation); 2 = z test with arcsine transformation; 3 = z test with continuity correction; 4 = exact binomial test.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p < p0; 3 = one-sided, H1: p > p0.
   * @param {number} nmin Smallest sample size to examine.
   * @returns {{n: number, power: number}} n: required sample size; power: power achieved with n.
   * @note With the exact test (method 4) the power is not monotone in n; the smallest n that reaches the target is returned.
   */
  function oneBin(p0, p1, alpha, beta, method, side, nmin) {
    var n = nmin - 1;
    var power = 0.0;
    var result = new Array(2);
    var uzalpha;
    var lzalpha;
    var uI;
    var lI;

    if (side == 2) {
      uzalpha = jsn.qnorm(alpha);
      lzalpha = jsn.qnorm(alpha);
      uI = 0.0;
      lI = 1.0;
    } else if (side == 3) {
      uzalpha = jsn.qnorm(alpha);
      lzalpha = jsn.qnorm(alpha);
      uI = 1.0;
      lI = 0.0;
    } else {
      uzalpha = jsn.qnorm(alpha / 2.0);
      lzalpha = jsn.qnorm(alpha / 2.0);
      uI = 1.0;
      lI = 1.0;
    }

    if (method == 2) {
      // z test with arcsine transformation
      while (power < 1.0 - beta) {
        n++;
        power =
          uI * jsn.pnorm(uzalpha + (Math.asin(Math.sqrt(p1)) - Math.asin(Math.sqrt(p0))) * Math.sqrt(4.0 * n)) +
          lI * jsn.pnorm(lzalpha - (Math.asin(Math.sqrt(p1)) - Math.asin(Math.sqrt(p0))) * Math.sqrt(4.0 * n));
      }
    } else if (method == 3) {
      // Continuity-adjusted z test
      var mu;
      var sigma;
      var d;
      var k;
      while (power < 1.0 - beta) {
        n++;
        k = 0.5 / Math.sqrt(n * p0 * (1.0 - p0));
        d = (n * p0 - n * p1) / Math.sqrt(n * p1 * (1.0 - p1));
        mu = k * (2.0 * n * p1 - 2.0 * n * p0 + 2.0 * jsn.pnorm(d) - 1.0);
        sigma =
          2.0 *
          k *
          Math.sqrt(
            n * p1 * (1.0 - p1) +
              jsn.pnorm(d) * (1.0 - jsn.pnorm(d)) -
              2 * Math.sqrt(n * p1 * (1.0 - p1)) * jsn.dnorm(d)
          );
        power = uI * jsn.pnorm((uzalpha + mu) / sigma) + lI * jsn.pnorm((uzalpha - mu) / sigma);
      }
    } else if (method == 4) {
      // Exact binomial test
      var cu;
      var cl;
      n = 1;
      if (side == 2) {
        while (isNaN(power) || power < 1.0 - beta) {
          n++;
          for (cl = n - 1.0; cl >= 0; cl--) {
            if (jsn.pbeta(1.0 - p0, n - cl, cl + 1.0) <= alpha) {
              break;
            }
          }
          if (cl == n) {
            power = NaN;
          } else {
            power = jsn.pbeta(1.0 - p1, n - cl, cl + 1.0);
          }
        }
      } else if (side == 3) {
        while (isNaN(power) || power < 1.0 - beta) {
          n++;
          for (cu = 1; cu <= n; cu++) {
            if (jsn.pbeta(p0, cu, n - cu + 1.0) <= alpha) {
              break;
            }
          }
          if (cu == 0) {
            power = NaN;
          } else {
            power = jsn.pbeta(p1, cu, n - cu + 1.0);
          }
        }
      } else {
        while (isNaN(power) || power < 1.0 - beta) {
          n++;
          for (cu = 1; cu <= n; cu++) {
            if (jsn.pbeta(p0, cu, n - cu + 1.0) <= alpha / 2.0) {
              break;
            }
          }
          for (cl = n - 1.0; cl >= 0; cl--) {
            if (jsn.pbeta(1.0 - p0, n - cl, cl + 1.0) <= alpha / 2.0) {
              break;
            }
          }
          if ((cl == n) | (cu == 0)) {
            power = NaN;
          } else {
            power = jsn.pbeta(p1, cu, n - cu + 1.0) + jsn.pbeta(1.0 - p1, n - cl, cl + 1.0);
          }
        }
      }
    } else {
      // z test (normal approximation)
      while (power < 1.0 - beta) {
        n++;
        power =
          uI *
            jsn.pnorm(
              uzalpha * Math.sqrt((p0 * (1.0 - p0)) / p1 / (1.0 - p1)) +
                (Math.sqrt(n) * (p1 - p0)) / Math.sqrt(p1 * (1.0 - p1))
            ) +
          lI *
            jsn.pnorm(
              lzalpha * Math.sqrt((p0 * (1.0 - p0)) / p1 / (1.0 - p1)) -
                (Math.sqrt(n) * (p1 - p0)) / Math.sqrt(p1 * (1.0 - p1))
            );
      }
    }
    result[0] = n;
    result[1] = power;

    return {
      n: result[0],
      power: result[1]
    };
  }

  /**
   * @brief Power of a test of one proportion for a given sample size.
   * @param {number} p0 Proportion under the null hypothesis.
   * @param {number} p1 Expected proportion.
   * @param {number} alpha Significance level.
   * @param {number} n Sample size.
   * @param {number} method Test: 1 = z test (normal approximation); 2 = z test with arcsine transformation; 3 = z test with continuity correction; 4 = exact binomial test.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p < p0; 3 = one-sided, H1: p > p0.
   * @returns {{power: number, n: number}} power: power; n: sample size (the input).
   */
  function oneBinPow(p0, p1, alpha, n, method, side) {
    var power;

    var result = new Array(2);
    var uzalpha;
    var lzalpha;
    var uI;
    var lI;

    if (side == 2) {
      uzalpha = jsn.qnorm(alpha);
      lzalpha = jsn.qnorm(alpha);
      uI = 0.0;
      lI = 1.0;
    } else if (side == 3) {
      uzalpha = jsn.qnorm(alpha);
      lzalpha = jsn.qnorm(alpha);
      uI = 1.0;
      lI = 0.0;
    } else {
      uzalpha = jsn.qnorm(alpha / 2.0);
      lzalpha = jsn.qnorm(alpha / 2.0);
      uI = 1.0;
      lI = 1.0;
    }

    if (method == 2) {
      // z test with arcsine transformation
      power =
        uI * jsn.pnorm(uzalpha + (Math.asin(Math.sqrt(p1)) - Math.asin(Math.sqrt(p0))) * Math.sqrt(4.0 * n)) +
        lI * jsn.pnorm(lzalpha - (Math.asin(Math.sqrt(p1)) - Math.asin(Math.sqrt(p0))) * Math.sqrt(4.0 * n));
    } else if (method == 3) {
      // Continuity-adjusted z test
      var k = 0.5 / Math.sqrt(n * p0 * (1.0 - p0));
      var d = (n * p0 - n * p1) / Math.sqrt(n * p1 * (1.0 - p1));
      var mu = k * (2.0 * n * p1 - 2.0 * n * p0 + 2.0 * jsn.pnorm(d) - 1.0);
      var sigma =
        2.0 *
        k *
        Math.sqrt(
          n * p1 * (1.0 - p1) + jsn.pnorm(d) * (1.0 - jsn.pnorm(d)) - 2 * Math.sqrt(n * p1 * (1.0 - p1)) * jsn.dnorm(d)
        );
      power = uI * jsn.pnorm((uzalpha + mu) / sigma) + lI * jsn.pnorm((uzalpha - mu) / sigma);
    } else if (method == 4) {
      // Exact binomial test
      var cu;
      var cl;
      if (side == 2) {
        for (cl = n - 1.0; cl >= 0; cl--) {
          if (jsn.pbeta(1.0 - p0, n - cl, cl + 1.0) <= alpha) {
            break;
          }
        }
        if (cl == n) {
          power = NaN;
        } else {
          power = jsn.pbeta(1.0 - p1, n - cl, cl + 1.0);
        }
      } else if (side == 3) {
        for (cu = 1; cu <= n; cu++) {
          if (jsn.pbeta(p0, cu, n - cu + 1.0) <= alpha) {
            break;
          }
        }
        if (cu == 0) {
          power = NaN;
        } else {
          power = jsn.pbeta(p1, cu, n - cu + 1.0);
        }
      } else {
        for (cu = 1; cu <= n; cu++) {
          if (jsn.pbeta(p0, cu, n - cu + 1.0) <= alpha / 2.0) {
            break;
          }
        }
        for (cl = n - 1.0; cl >= 0; cl--) {
          if (jsn.pbeta(1.0 - p0, n - cl, cl + 1.0) <= alpha / 2.0) {
            break;
          }
        }
        if ((cl == n) | (cu == 0)) {
          power = NaN;
        } else {
          power = jsn.pbeta(p1, cu, n - cu + 1.0) + jsn.pbeta(1.0 - p1, n - cl, cl + 1.0);
        }
      }
    } else {
      // z test (normal approximation)
      power =
        uI *
          jsn.pnorm(
            uzalpha * Math.sqrt((p0 * (1.0 - p0)) / p1 / (1.0 - p1)) +
              (Math.sqrt(n) * (p1 - p0)) / Math.sqrt(p1 * (1.0 - p1))
          ) +
        lI *
          jsn.pnorm(
            lzalpha * Math.sqrt((p0 * (1.0 - p0)) / p1 / (1.0 - p1)) -
              (Math.sqrt(n) * (p1 - p0)) / Math.sqrt(p1 * (1.0 - p1))
          );
    }

    result[0] = power;
    result[1] = n;

    return {
      power: result[0],
      n: result[1]
    };
  }

  /**
   * @brief Sample size for estimating one proportion with a given precision.
   * @details Finds the smallest n (from nmin) for which the probability that the half-width of the
   * confidence interval is less than h, summed over the binomial distribution of the number of
   * events, is at least 1 - beta.
   * @param {number} p0 Expected proportion.
   * @param {number} h Target half-width of the confidence interval.
   * @param {number} alpha 1 - confidence level.
   * @param {number} beta 1 - target probability of achieving the precision.
   * @param {number} method Confidence interval: 2 = Agresti-Coull; 3 = Jeffreys; 4 = Clopper-Pearson; any other value = Wilson score.
   * @param {number} nmin Smallest sample size to examine.
   * @returns {{n: number, prob: number}} n: required sample size; prob: probability that the half-width is less than h.
   * @see Brown LD, Cai TT, DasGupta A (2001). Interval estimation for a binomial proportion. Statistical Science 16, 101-133.
   */
  function oneBinPrecision(p0, h, alpha, beta, method, nmin) {
    var halfWidth;
    var zalpha = jsn.qnorm(1.0 - alpha / 2.0);
    var zalpha2 = Math.pow(zalpha, 2);
    var x;
    var n = nmin - 1;
    var power = 0.0;
    var result = new Array(2);

    if (method == 2) {
      // Agresti-Coull interval
      while (power < 1.0 - beta) {
        n++;
        power = 0.0;
        for (x = 0; x <= n; x++) {
          halfWidth =
            zalpha *
            Math.sqrt(
              (((x + zalpha2 / 2.0) / (n + zalpha2)) * (1.0 - (x + zalpha2 / 2.0) / (n + zalpha2))) / (n + zalpha2)
            );
          if (halfWidth < h) {
            power += jsn.dbinom(x, n, p0);
          }
        }
      }
    } else if (method == 3) {
      // Jeffreys interval
      while (power < 1.0 - beta) {
        n++;
        power = 0.0;
        for (x = 0; x <= n; x++) {
          halfWidth =
            (jsn.qbeta(1.0 - alpha / 2.0, x + 1.0 / 2.0, n - x + 1.0 / 2.0) -
              jsn.qbeta(alpha / 2.0, x + 1.0 / 2.0, n - x + 1.0 / 2.0)) /
            2.0;
          if (halfWidth < h) {
            power += jsn.dbinom(x, n, p0);
          }
        }
      }
    } else if (method == 4) {
      // Clopper-Pearson interval
      while (power < 1.0 - beta) {
        n++;
        power = 0.0;
        for (x = 0; x <= n; x++) {
          halfWidth = (jsn.qbeta(1.0 - alpha / 2.0, x + 1.0, n - x) - jsn.qbeta(alpha / 2.0, x, n - x + 1.0)) / 2.0;
          if (halfWidth < h) {
            power += jsn.dbinom(x, n, p0);
          }
        }
      }
    } else {
      // Wilson score interval
      while (power < 1.0 - beta) {
        n++;
        power = 0.0;
        for (x = 0; x <= n; x++) {
          halfWidth =
            ((zalpha * Math.sqrt(n)) / (n + zalpha2)) * Math.sqrt((x / n) * (1.0 - x / n) + zalpha2 / (4 * n));
          if (halfWidth < h) {
            power += jsn.dbinom(x, n, p0);
          }
        }
      }
    }
    result[0] = n;
    result[1] = power;

    return {
      n: result[0],
      prob: result[1]
    };
  }

  /**************************************/
  // Paired samples, binary outcome (McNemar test)
  /**************************************/

  /**
   * @brief Sample size (number of pairs) for the McNemar test of paired proportions.
   * @param {number} p01 Probability of the discordant cell (0, 1).
   * @param {number} p10 Probability of the discordant cell (1, 0).
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} method Formula: 1 = unconditional; 2 = conditional (Connett et al., 1987).
   * @returns {{n: number, power: number}} n: required number of pairs; power: power achieved with n.
   * @see Connett JE, Smith JA, McHugh RB (1987). Sample size and power for pair-matched case-control studies. Statistics in Medicine 6, 53-59.
   */
  function pairBin(p01, p10, alpha, beta, method) {
    var n;
    var nu;
    var power;
    var result = new Array(2);
    var zalpha;
    var zbeta;
    var or = p10 / p01;

    zalpha = jsn.qnorm(alpha / 2.0);
    zbeta = jsn.qnorm(beta);

    if (method == 1) {
      // Unconditional formula
      nu = (or - 1.0) * Math.sqrt(p01);
      n = Math.ceil(
        Math.pow((zalpha * Math.sqrt(or + 1.0) + zbeta * Math.sqrt(or + 1.0 - Math.pow(or - 1.0, 2) * p01)) / nu, 2)
      );
      power =
        1.0 -
        jsn.pnorm(
          (-zalpha * Math.sqrt(or + 1.0) - Math.sqrt(n) * Math.abs(nu)) /
            Math.sqrt(or + 1.0 - Math.pow(or - 1.0, 2) * p01)
        );
    } else if (method == 2) {
      // Conditional formula
      nu = (or - 1.0) * Math.sqrt(or + 1.0) * Math.sqrt(p01);
      n = Math.ceil(Math.pow((zalpha * (or + 1.0) + 2.0 * zbeta * Math.sqrt(or)) / nu, 2));
      power = 1.0 - jsn.pnorm((-zalpha * (or + 1.0) - Math.sqrt(n) * Math.abs(nu)) / (2.0 * Math.sqrt(or)));
    }

    result[0] = n;
    result[1] = power;

    return {
      n: result[0],
      power: result[1]
    };
  }

  /**
   * @brief Power of the McNemar test for a given number of pairs.
   * @param {number} p01 Probability of the discordant cell (0, 1).
   * @param {number} p10 Probability of the discordant cell (1, 0).
   * @param {number} alpha Significance level.
   * @param {number} n Number of pairs.
   * @param {number} method Formula: 1 = unconditional; 2 = conditional (Connett et al., 1987).
   * @returns {{power: number, n: number}} power: power; n: number of pairs (the input).
   */
  function pairBinPow(p01, p10, alpha, n, method) {
    var nu;
    var power;
    var result = new Array(2);
    var zalpha;
    var or = p10 / p01;

    zalpha = jsn.qnorm(alpha / 2.0);

    if (method == 1) {
      // Unconditional formula
      nu = (or - 1.0) * Math.sqrt(p01);
      power =
        1.0 -
        jsn.pnorm(
          (-zalpha * Math.sqrt(or + 1.0) - Math.sqrt(n) * Math.abs(nu)) /
            Math.sqrt(or + 1.0 - Math.pow(or - 1.0, 2) * p01)
        );
    } else if (method == 2) {
      // Conditional formula
      nu = (or - 1.0) * Math.sqrt(or + 1.0) * Math.sqrt(p01);
      power = 1.0 - jsn.pnorm((-zalpha * (or + 1.0) - Math.sqrt(n) * Math.abs(nu)) / (2.0 * Math.sqrt(or)));
    }

    result[0] = power;
    result[1] = n;

    return {
      power: result[0],
      n: result[1]
    };
  }

  /**************************************/
  // Two groups, binary outcome
  /**************************************/

  /**
   * @brief Sample size for comparing two proportions (superiority, normal approximation).
   * @details Finds the smallest sample sizes whose power is at least 1 - beta (doubling search followed by bisection).
   * @param {number} p1 Expected proportion in group 1.
   * @param {number} p2 Expected proportion in group 2.
   * @param {number} alloc Allocation ratio n2 / n1.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p2 - p1 > 0; 3 = one-sided, H1: p2 - p1 < 0.
   * @returns {{n: number, n1: number, n2: number, power: number}} n: n1 + n2; n1, n2: required sample sizes of groups 1 and 2; power: power achieved.
   */
  function twoBin(p1, p2, alloc, alpha, beta, side) {
    var w1 = 1.0 / (alloc + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        var delta =
          ((p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else if (side == 3) {
        var delta =
          (-(p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else {
        var delta1 =
          ((p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        var delta2 =
          (-(p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta1) + jsn.pnorm(delta2);
      }
    };

    // Search: double the sample size until the target power is reached, then bisect
    var power = 0.0;
    var result = new Array(4);
    var nmin = 1;
    var n;
    var m = 1;

    while (power < 1.0 - beta) {
      m *= 2;
      power = getPower(m);
    }
    n = m / 2;
    if (n < nmin) {
      n = nmin;
    }

    while (m - n > 1) {
      power = getPower(Math.floor((n + m) / 2));
      if (power >= 1.0 - beta) {
        m = Math.floor((n + m) / 2);
      } else {
        n = Math.floor((n + m) / 2);
      }
    }

    var n1 = Math.ceil(m * w1);
    var n2 = Math.ceil(n1 * alloc);

    result[0] = n1 + n2;
    result[1] = n1;
    result[2] = n2;
    result[3] = getPower(n1 + n2);

    return {
      n: result[0],
      n1: result[1],
      n2: result[2],
      power: result[3]
    };
  }

  /**
   * @brief Power for comparing two proportions (superiority) for given group sizes.
   * @param {number} p1 Expected proportion in group 1.
   * @param {number} p2 Expected proportion in group 2.
   * @param {number} n1 Sample size of group 1.
   * @param {number} n2 Sample size of group 2.
   * @param {number} alpha Significance level.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p2 - p1 > 0; 3 = one-sided, H1: p2 - p1 < 0.
   * @returns {{power: number, n1: number, n2: number, n: number}} power: power; n1, n2: the inputs; n: n1 + n2.
   */
  function twoBinPow(p1, p2, n1, n2, alpha, side) {
    var alloc = n2 / n1;
    var w1 = 1.0 / (alloc + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      if (side == 2) {
        var delta =
          ((p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else if (side == 3) {
        var delta =
          (-(p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else {
        var delta1 =
          ((p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        var delta2 =
          (-(p2 - p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt((w1 * p1 + w2 * p2) * (1.0 - w1 * p1 - w2 * p2))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta1) + jsn.pnorm(delta2);
      }
    };

    // Search: double the sample size until the target power is reached, then bisect
    var power = 0.0;
    var result = new Array(4);

    result[0] = getPower(n1 + n2);
    result[1] = n1;
    result[2] = n2;
    result[3] = n1 + n2;

    return {
      power: result[0],
      n1: result[1],
      n2: result[2],
      n: result[3]
    };
  }

  /**
   * @brief Sample size for a non-inferiority test of two proportions on the risk-difference scale.
   * @details Uses the restricted maximum likelihood estimates under the null hypothesis (Farrington and
   * Manning score test; solution of a cubic equation).
   * @param {number} p1 Expected proportion in group 1.
   * @param {number} p2 Expected proportion in group 2.
   * @param {number} p0 Margin for the difference p2 - p1.
   * @param {number} alloc Allocation ratio n2 / n1.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p2 - p1 > p0; 3 = one-sided, H1: p2 - p1 < p0.
   * @returns {{n: number, n1: number, n2: number, power: number}} n: n1 + n2; n1, n2: required sample sizes of groups 1 and 2; power: power achieved.
   * @see Farrington CP, Manning G (1990). Test statistics and sample size formulae for comparative binomial trials with null hypothesis of non-zero risk difference or non-unity relative risk. Statistics in Medicine 9, 1447-1454.
   */
  function twoBinNI(p1, p2, p0, alloc, alpha, beta, side) {
    var w1 = 1.0 / (alloc + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      var w12 = w1 / w2;
      var a = 1.0 + w12;
      var b = -(1.0 + w12 + p2 + w12 * p1 + p0 * (w12 + 2.0));
      var c = Math.pow(p0, 2) + p0 * (2.0 * p2 + w12 + 1.0) + p2 + w12 * p1;
      var d = -p2 * p0 * (1.0 + p0);
      var v = Math.pow(b, 3) / Math.pow(3.0 * a, 3) - (b * c) / (6 * Math.pow(a, 2)) + (0.5 * d) / a;
      var u = Math.sign(v) * Math.sqrt(Math.pow(b, 2) / Math.pow(3.0 * a, 2) - c / (3.0 * a));
      var w = (Math.PI + Math.acos(v / Math.pow(u, 3))) / 3.0;
      var p2d = 2.0 * u * Math.cos(w) - b / (3.0 * a);
      var p1d = p2d - p0;
      if (side == 2) {
        var delta =
          ((p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else if (side == 3) {
        var delta =
          (-(p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else {
        var delta1 =
          ((p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        var delta2 =
          (-(p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta1) + jsn.pnorm(delta2);
      }
    };

    // Search: double the sample size until the target power is reached, then bisect
    var power = 0.0;
    var result = new Array(4);
    var nmin = 1;
    var n;
    var m = 1;

    while (power < 1.0 - beta) {
      m *= 2;
      power = getPower(m);
    }
    n = m / 2;
    if (n < nmin) {
      n = nmin;
    }

    while (m - n > 1) {
      power = getPower(Math.floor((n + m) / 2));
      if (power >= 1.0 - beta) {
        m = Math.floor((n + m) / 2);
      } else {
        n = Math.floor((n + m) / 2);
      }
    }

    var n1 = Math.ceil(m * w1);
    var n2 = Math.ceil(n1 * alloc);

    result[0] = n1 + n2;
    result[1] = n1;
    result[2] = n2;
    result[3] = getPower(n1 + n2);

    return {
      n: result[0],
      n1: result[1],
      n2: result[2],
      power: result[3]
    };
  }

  /**
   * @brief Power of a non-inferiority test of two proportions on the risk-difference scale for given group sizes.
   * @param {number} p1 Expected proportion in group 1.
   * @param {number} p2 Expected proportion in group 2.
   * @param {number} p0 Margin for the difference p2 - p1.
   * @param {number} n1 Sample size of group 1.
   * @param {number} n2 Sample size of group 2.
   * @param {number} alpha Significance level.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p2 - p1 > p0; 3 = one-sided, H1: p2 - p1 < p0.
   * @returns {{power: number, n1: number, n2: number, n: number}} power: power; n1, n2: the inputs; n: n1 + n2.
   */
  function twoBinNIPow(p1, p2, p0, n1, n2, alpha, side) {
    var w1 = 1.0 / (n2 / n1 + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      var w12 = w1 / w2;
      var a = 1.0 + w12;
      var b = -(1.0 + w12 + p2 + w12 * p1 + p0 * (w12 + 2.0));
      var c = Math.pow(p0, 2) + p0 * (2.0 * p2 + w12 + 1.0) + p2 + w12 * p1;
      var d = -p2 * p0 * (1.0 + p0);
      var v = Math.pow(b, 3) / Math.pow(3.0 * a, 3) - (b * c) / (6 * Math.pow(a, 2)) + (0.5 * d) / a;
      var u = Math.sign(v) * Math.sqrt(Math.pow(b, 2) / Math.pow(3.0 * a, 2) - c / (3.0 * a));
      var w = (Math.PI + Math.acos(v / Math.pow(u, 3))) / 3.0;
      var p2d = 2.0 * u * Math.cos(w) - b / (3.0 * a);
      var p1d = p2d - p0;
      if (side == 2) {
        var delta =
          ((p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else if (side == 3) {
        var delta =
          (-(p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta);
      } else {
        var delta1 =
          ((p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        var delta2 =
          (-(p2 - p1 - p0) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1 - alpha / 2.0) * Math.sqrt(w2 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * p1 * (1 - p1) + w1 * p2 * (1 - p2));
        return jsn.pnorm(delta1) + jsn.pnorm(delta2);
      }
    };

    var result = new Array(4);

    result[0] = getPower(n1 + n2);
    result[1] = n1;
    result[2] = n2;
    result[3] = n1 + n2;

    return {
      power: result[0],
      n1: result[1],
      n2: result[2],
      n: result[3]
    };
  }

  /**
   * @brief Sample size for a non-inferiority test of two proportions on the risk-ratio scale.
   * @details Farrington and Manning score test with restricted maximum likelihood estimates under the null hypothesis.
   * @param {number} p1 Expected proportion in group 1.
   * @param {number} p2 Expected proportion in group 2.
   * @param {number} r0 Margin for the risk ratio p2 / p1.
   * @param {number} alloc Allocation ratio n2 / n1.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p2 / p1 > r0; 3 = one-sided, H1: p2 / p1 < r0.
   * @returns {{n: number, n1: number, n2: number, power: number}} n: n1 + n2; n1, n2: required sample sizes of groups 1 and 2; power: power achieved.
   * @see Farrington CP, Manning G (1990). Statistics in Medicine 9, 1447-1454.
   */
  function twoBinRRNI(p1, p2, r0, alloc, alpha, beta, side) {
    var w1 = 1.0 / (alloc + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      var w12 = w1 / w2;
      var a = 1.0 + w12;
      var b = -(r0 * (1.0 + w12 * p1) + p2 + w12);
      var c = r0 * (p2 + w12 * p1);
      var p2d = (0.5 * (-b - Math.sqrt(Math.pow(b, 2) - 4.0 * a * c))) / a;
      var p1d = p2d / r0;
      var r02 = Math.pow(r0, 2);
      if (side == 2) {
        var delta =
          ((p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        return jsn.pnorm(delta);
      } else if (side == 3) {
        var delta =
          (-(p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        return jsn.pnorm(delta);
      } else {
        var delta1 =
          ((p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - 0.5 * alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        var delta2 =
          (-(p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - 0.5 * alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        return jsn.pnorm(delta1) + jsn.pnorm(delta2);
      }
    };

    // Search: double the sample size until the target power is reached, then bisect
    var power = 0.0;
    var result = new Array(4);
    var nmin = 1;
    var n;
    var m = 1;

    while (power < 1.0 - beta) {
      m *= 2;
      power = getPower(m);
    }
    n = m / 2;
    if (n < nmin) {
      n = nmin;
    }

    while (m - n > 1) {
      power = getPower(Math.floor((n + m) / 2));
      if (power >= 1.0 - beta) {
        m = Math.floor((n + m) / 2);
      } else {
        n = Math.floor((n + m) / 2);
      }
    }

    var n1 = Math.ceil(m * w1);
    var n2 = Math.ceil(n1 * alloc);

    result[0] = n1 + n2;
    result[1] = n1;
    result[2] = n2;
    result[3] = getPower(n1 + n2);

    return {
      n: result[0],
      n1: result[1],
      n2: result[2],
      power: result[3]
    };
  }

  /**
   * @brief Power of a non-inferiority test of two proportions on the risk-ratio scale for given group sizes.
   * @param {number} p1 Expected proportion in group 1.
   * @param {number} p2 Expected proportion in group 2.
   * @param {number} r0 Margin for the risk ratio p2 / p1.
   * @param {number} n1 Sample size of group 1.
   * @param {number} n2 Sample size of group 2.
   * @param {number} alpha Significance level.
   * @param {number} side Hypothesis: 1 = two-sided; 2 = one-sided, H1: p2 / p1 > r0; 3 = one-sided, H1: p2 / p1 < r0.
   * @returns {{power: number, n1: number, n2: number, n: number}} power: power; n1, n2: the inputs; n: n1 + n2.
   */
  function twoBinRRNIPow(p1, p2, r0, n1, n2, alpha, side) {
    var w1 = 1.0 / (n2 / n1 + 1.0);
    var w2 = 1.0 - w1;

    // Power as a function of the sample size
    var getPower = function (nn) {
      var w12 = w1 / w2;
      var a = 1.0 + w12;
      var b = -(r0 * (1.0 + w12 * p1) + p2 + w12);
      var c = r0 * (p2 + w12 * p1);
      var p2d = (0.5 * (-b - Math.sqrt(Math.pow(b, 2) - 4.0 * a * c))) / a;
      var p1d = p2d / r0;
      var r02 = Math.pow(r0, 2);
      if (side == 2) {
        var delta =
          ((p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        return jsn.pnorm(delta);
      } else if (side == 3) {
        var delta =
          (-(p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        return jsn.pnorm(delta);
      } else {
        var delta1 =
          ((p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - 0.5 * alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        var delta2 =
          (-(p2 - r0 * p1) * Math.sqrt(nn * w1 * w2) -
            jsn.qnorm(1.0 - 0.5 * alpha) * Math.sqrt(w2 * r02 * p1d * (1.0 - p1d) + w1 * p2d * (1.0 - p2d))) /
          Math.sqrt(w2 * r02 * p1 * (1.0 - p1) + w1 * p2 * (1.0 - p2));
        return jsn.pnorm(delta1) + jsn.pnorm(delta2);
      }
    };

    var result = new Array(4);

    result[0] = getPower(n1 + n2);
    result[1] = n1;
    result[2] = n2;
    result[3] = n1 + n2;

    return {
      power: result[0],
      n1: result[1],
      n2: result[2],
      n: result[3]
    };
  }

  /**************************************/
  // One sample, time-to-event outcome
  /**************************************/

  /**
   * @brief Sample size for a single-arm survival study (test of the survival probability at a time point).
   * @details Assumes exponential survival, uniform accrual and additional follow-up. The asymptotic
   * variance of the transformed Kaplan-Meier estimator is obtained by numerical integration.
   * @param {number} accrualTime Accrual period (patients enter uniformly over [0, accrualTime]).
   * @param {number} followTime Additional follow-up after the end of accrual.
   * @param {number} survTime Time point at which the survival probability is tested.
   * @param {number} h1 Hazard under the null hypothesis.
   * @param {number} h2 Hazard under the alternative hypothesis.
   * @param {number} p1 Survival probability at survTime under the null hypothesis.
   * @param {number} p2 Survival probability at survTime under the alternative hypothesis.
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} side Hypothesis: 2 = one-sided; any other value = two-sided.
   * @param {number} method Transformation of the Kaplan-Meier estimator: 1 = arcsine square root; 2 = log-log; 3 = logit; 4 = log (cumulative hazard); 5 = log, SWOG variance; any other value = identity.
   * @returns {{n: number, power: number}} n: required sample size; power: power achieved with n.
   * @see Nagashima K, Noma H, Sato Y, Gosho M (2021). Sample size calculations for single-arm survival studies using transformations of the Kaplan-Meier estimator. Pharmaceutical Statistics 20, 499-511.
   */
  function oneSurv(accrualTime, followTime, survTime, h1, h2, p1, p2, alpha, beta, side, method) {
    var k, ncp;

    var a = accrualTime;
    var f = followTime; // = b - a (b: total study duration)
    var b = f + a;
    var s = survTime;
    var avar1 = 0.0;
    var avar2 = 0.0;
    var za;
    var n;
    var power;
    if (side == 2) {
      // 1-sided
      za = jsn.qnorm(1.0 - alpha);
    } else {
      // 2-sided
      za = jsn.qnorm(1.0 - alpha * 0.5);
    }
    var zb = jsn.qnorm(1.0 - beta);
    var result = new Array(2);

    if (s < f) {
      avar1 = Math.exp(h1 * s) - 1.0;
      avar2 = Math.exp(h2 * s) - 1.0;
    } else {
      var nk = 5000; // the number of quadrature points
      var w = (s - f) / nk;
      var t = f;
      avar1 = (Math.exp(h1 * f) / (b - f)) * 0.5;
      avar2 = (Math.exp(h2 * f) / (b - f)) * 0.5;
      for (k = 1; k < nk; k++) {
        t += w;
        avar1 += Math.exp(h1 * t) / (b - t);
        avar2 += Math.exp(h2 * t) / (b - t);
      }
      avar1 += (Math.exp(h1 * s) / (b - s)) * 0.5;
      avar2 += (Math.exp(h2 * s) / (b - s)) * 0.5;
      avar1 = w * avar1 * h1 * a + Math.exp(h1 * f) - 1.0;
      avar2 = w * avar2 * h2 * a + Math.exp(h2 * f) - 1.0;
    }

    if (method == 1) {
      // Arcsine square-root transformation
      ncp = Math.abs(Math.asin(Math.sqrt(p1)) - Math.asin(Math.sqrt(p2)));
      avar2 = ((avar2 * Math.exp(-h2 * s)) / (1.0 - Math.exp(-h2 * s))) * 0.25;
      n = Math.ceil(avar2 * Math.pow((za + zb) / ncp, 2));
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 2) {
      // Log-log transformation
      ncp = Math.abs(Math.log(-Math.log(p1)) - Math.log(-Math.log(p2)));
      avar2 = avar2 / (h2 * h2 * s * s);
      n = Math.ceil(avar2 * Math.pow((za + zb) / ncp, 2));
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 3) {
      // Logit transformation
      ncp = Math.abs(Math.log(p1 / (1.0 - p1)) - Math.log(p2 / (1.0 - p2)));
      avar2 = avar2 / Math.pow(1.0 - Math.exp(-h2 * s), 2);
      n = Math.ceil(avar2 * Math.pow((za + zb) / ncp, 2));
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 4) {
      // Log transformation (cumulative hazard)
      ncp = Math.abs(Math.log(p1) - Math.log(p2));
      n = Math.ceil(avar2 * Math.pow((za + zb) / ncp, 2));
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 5) {
      // Log transformation (SWOG)
      ncp = Math.abs(Math.log(p1) - Math.log(p2));
      n = Math.ceil(Math.pow((Math.sqrt(avar2) * za + Math.sqrt(avar1) * zb) / ncp, 2));
      power = jsn.pnorm((-za * Math.sqrt(avar2)) / Math.sqrt(avar1) + (ncp * Math.sqrt(n)) / Math.sqrt(avar1));
    } else {
      // Identity transformation
      ncp = Math.abs(p1 - p2);
      avar2 = avar2 * Math.exp(-2.0 * h2 * s);
      n = Math.ceil(avar2 * Math.pow((za + zb) / ncp, 2));
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    }

    result[0] = n;
    result[1] = power;

    return {
      n: result[0],
      power: result[1]
    };
  }

  /**
   * @brief Power of a single-arm survival study for a given sample size.
   * @details Same model and codes as oneSurv.
   * @param {number} accrualTime Accrual period (patients enter uniformly over [0, accrualTime]).
   * @param {number} followTime Additional follow-up after the end of accrual.
   * @param {number} survTime Time point at which the survival probability is tested.
   * @param {number} h1 Hazard under the null hypothesis.
   * @param {number} h2 Hazard under the alternative hypothesis.
   * @param {number} p1 Survival probability at survTime under the null hypothesis.
   * @param {number} p2 Survival probability at survTime under the alternative hypothesis.
   * @param {number} alpha Significance level.
   * @param {number} n Sample size.
   * @param {number} side Hypothesis: 2 = one-sided; any other value = two-sided.
   * @param {number} method Transformation of the Kaplan-Meier estimator: 1 = arcsine square root; 2 = log-log; 3 = logit; 4 = log (cumulative hazard); 5 = log, SWOG variance; any other value = identity.
   * @returns {{power: number, n: number}} power: power; n: sample size (the input).
   */
  function oneSurvPow(accrualTime, followTime, survTime, h1, h2, p1, p2, alpha, n, side, method) {
    var k, ncp;

    var a = accrualTime;
    var f = followTime; // = b - a (b: total study duration)
    var b = f + a;
    var s = survTime;
    var avar1 = 0.0;
    var avar2 = 0.0;
    var za;
    var power;
    if (side == 2) {
      // 1-sided
      za = jsn.qnorm(1.0 - alpha);
    } else {
      // 2-sided
      za = jsn.qnorm(1.0 - alpha * 0.5);
    }
    var result = new Array(2);

    if (s < f) {
      avar1 = Math.exp(h1 * s) - 1.0;
      avar2 = Math.exp(h2 * s) - 1.0;
    } else {
      var nk = 5000; // the number of quadrature points
      var w = (s - f) / nk;
      var t = f;
      avar1 = (Math.exp(h1 * f) / (b - f)) * 0.5;
      avar2 = (Math.exp(h2 * f) / (b - f)) * 0.5;
      for (k = 1; k < nk; k++) {
        t += w;
        avar1 += Math.exp(h1 * t) / (b - t);
        avar2 += Math.exp(h2 * t) / (b - t);
      }
      avar1 += (Math.exp(h1 * s) / (b - s)) * 0.5;
      avar2 += (Math.exp(h2 * s) / (b - s)) * 0.5;
      avar1 = w * avar1 * h1 * a + Math.exp(h1 * f) - 1.0;
      avar2 = w * avar2 * h2 * a + Math.exp(h2 * f) - 1.0;
    }

    if (method == 1) {
      // Arcsine square-root transformation
      ncp = Math.abs(Math.asin(Math.sqrt(p1)) - Math.asin(Math.sqrt(p2)));
      avar2 = ((avar2 * Math.exp(-h2 * s)) / (1.0 - Math.exp(-h2 * s))) * 0.25;
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 2) {
      // Log-log transformation
      ncp = Math.abs(Math.log(-Math.log(p1)) - Math.log(-Math.log(p2)));
      avar2 = avar2 / (h2 * h2 * s * s);
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 3) {
      // Logit transformation
      ncp = Math.abs(Math.log(p1 / (1.0 - p1)) - Math.log(p2 / (1.0 - p2)));
      avar2 = avar2 / Math.pow(1.0 - Math.exp(-h2 * s), 2);
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 4) {
      // Log transformation (cumulative hazard)
      ncp = Math.abs(Math.log(p1) - Math.log(p2));
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    } else if (method == 5) {
      // Log transformation (SWOG)
      ncp = Math.abs(Math.log(p1) - Math.log(p2));
      power = jsn.pnorm((-za * Math.sqrt(avar2)) / Math.sqrt(avar1) + (ncp * Math.sqrt(n)) / Math.sqrt(avar1));
    } else {
      // Identity transformation
      ncp = Math.abs(p1 - p2);
      avar2 = avar2 * Math.exp(-2.0 * h2 * s);
      power = jsn.pnorm(-za + (ncp * Math.sqrt(n)) / Math.sqrt(avar2));
    }

    result[0] = power;
    result[1] = n;

    return {
      power: result[0],
      n: result[1]
    };
  }

  /**************************************/
  // Two groups, time-to-event outcome
  /**************************************/

  /**
   * @brief Sample size for comparing two survival curves (superiority) by Lakatos's Markov chain method.
   * @details Assumes exponential survival in each group and uniform accrual, with proportional hazards.
   * @param {number} accrualTime Accrual period (patients enter uniformly over [0, accrualTime]).
   * @param {number} followTime Additional follow-up after the end of accrual.
   * @param {number} alloc Allocation ratio n2 / n1.
   * @param {number} h1 Hazard of group 1 (exponential survival).
   * @param {number} h2 Hazard of group 2 (exponential survival).
   * @param {number} alpha Significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} method Test: 2 = Gehan (generalized Wilcoxon); 3 = Tarone-Ware; any other value = log-rank.
   * @param {number} side Hypothesis: 2 = one-sided; any other value = two-sided.
   * @returns {{n1: number, n2: number, n: number, power: number, events1: number, events2: number}} n1, n2: required sample sizes of groups 1 and 2; n: n1 + n2; power: power achieved; events1, events2: expected numbers of events.
   * @see Lakatos E (1988). Sample sizes based on the log-rank statistic in complex clinical trials. Biometrics 44, 229-241.
   */
  function twoSurv(accrualTime, followTime, alloc, h1, h2, alpha, beta, method, side) {
    var i;

    // 24-point subintervals
    var b = 24;
    var totalTime = accrualTime + followTime;
    var m = Math.floor(totalTime * b);

    var ti = new Array(m);
    var n1 = new Array(m);
    var n2 = new Array(m);
    var hr = h2 / h1;
    var numer = 0.0;
    var denom = 0.0;
    var phi = 0.0;
    var di = 0.0;
    var wi = 0.0;
    var e = 0.0;
    var power = 0.0;
    var n = 0.0;
    var n2side = 0.0;
    var eEvt1 = 0.0;
    var eEvt2 = 0.0;
    var result = new Array(6);
    var allocRatio = 1.0 / (1.0 + alloc);

    for (i = 0; i < ti.length; i++) {
      ti[i] = (i / m) * totalTime;

      if (i == 0) {
        n1[i] = allocRatio;
        n2[i] = 1.0 - allocRatio;
      } else {
        if (ti[i - 1] <= followTime) {
          n1[i] = n1[i - 1] * (1.0 - h1 / b);
          n2[i] = n2[i - 1] * (1.0 - h2 / b);
        } else {
          n1[i] = n1[i - 1] * (1.0 - h1 / b - 1.0 / (b * (totalTime - ti[i - 1])));
          n2[i] = n2[i - 1] * (1.0 - h2 / b - 1.0 / (b * (totalTime - ti[i - 1])));
        }
      }

      phi = n2[i] / n1[i];
      di = (n1[i] * h1 + n2[i] * h2) / b;
      if (method == 2) {
        // Gehan
        wi = n1[i] + n2[i];
      } else if (method == 3) {
        // Tarone-Ware
        wi = Math.sqrt(n1[i] + n2[i]);
      } else {
        // log-rank (default)
        wi = 1.0;
      }

      numer += di * wi * ((hr * phi) / (1.0 + hr * phi) - phi / (1.0 + phi));
      denom += di * Math.pow(wi, 2) * (phi / Math.pow(1.0 + phi, 2));
      eEvt1 += (n1[i] * h1) / b;
      eEvt2 += (n2[i] * h2) / b;
    }

    e = numer / Math.sqrt(denom);
    n2side = Math.pow((jsn.qnorm(1.0 - beta) + jsn.qnorm(1.0 - alpha / 2.0)) / e, 2);

    if (isFinite(n2side) & (n2side < 10000000)) {
      if (side == 2) {
        // 1-sided
        while (power < 1.0 - beta) {
          n++;
          power = jsn.pnorm(-Math.sqrt(n) * e - jsn.qnorm(1.0 - alpha));
        }
        result[0] = Math.ceil(n * allocRatio);
        result[1] = Math.ceil(result[0] * alloc);
        result[2] = result[0] + result[1];
        result[3] = jsn.pnorm(-Math.sqrt(result[2]) * e - jsn.qnorm(1.0 - alpha));
        result[4] = n * eEvt1;
        result[5] = n * eEvt2;
      } else {
        // 2-sided
        while (power < 1.0 - beta) {
          n++;
          power =
            jsn.pnorm(-Math.sqrt(n) * e - jsn.qnorm(1.0 - alpha / 2.0)) +
            jsn.pnorm(Math.sqrt(n) * e - jsn.qnorm(1.0 - alpha / 2.0));
        }
        result[0] = Math.ceil(n * allocRatio);
        result[1] = Math.ceil(result[0] * alloc);
        result[2] = result[0] + result[1];
        result[3] =
          jsn.pnorm(-Math.sqrt(result[2]) * e - jsn.qnorm(1.0 - alpha / 2.0)) +
          jsn.pnorm(Math.sqrt(result[2]) * e - jsn.qnorm(1.0 - alpha / 2.0));
        result[4] = n * eEvt1;
        result[5] = n * eEvt2;
      }
    } else {
      result[0] = Infinity;
      result[1] = Infinity;
      result[2] = Infinity;
      result[3] = 0;
      result[4] = 0;
      result[5] = 0;
    }

    return {
      n1: result[0],
      n2: result[1],
      n: result[2],
      power: result[3],
      events1: result[4],
      events2: result[5]
    };
  }

  /**
   * @brief Power for comparing two survival curves (superiority) by Lakatos's method for given group sizes.
   * @param {number} accrualTime Accrual period (patients enter uniformly over [0, accrualTime]).
   * @param {number} followTime Additional follow-up after the end of accrual.
   * @param {number} n1 Sample size of group 1.
   * @param {number} n2 Sample size of group 2.
   * @param {number} h1 Hazard of group 1 (exponential survival).
   * @param {number} h2 Hazard of group 2 (exponential survival).
   * @param {number} alpha Significance level.
   * @param {number} method Test: 2 = Gehan (generalized Wilcoxon); 3 = Tarone-Ware; any other value = log-rank.
   * @param {number} side Hypothesis: 2 = one-sided; any other value = two-sided.
   * @param {number} [margin] Not used (kept for compatibility).
   * @returns {{power: number, n1: number, n2: number, n: number, events1: number, events2: number}} power: power; n1, n2: the inputs; n: n1 + n2; events1, events2: expected numbers of events.
   */
  function twoSurvPow(accrualTime, followTime, n1, n2, h1, h2, alpha, method, side, margin) {
    var i;

    // 24-point subintervals
    var b = 24;
    var totalTime = accrualTime + followTime;
    var m = Math.floor(totalTime * b);

    var ti = new Array(m);
    var nn1 = new Array(m);
    var nn2 = new Array(m);
    var hr = h2 / h1;
    var numer = 0.0;
    var denom = 0.0;
    var phi = 0.0;
    var di = 0.0;
    var wi = 0.0;
    var e = 0.0;
    var power = 0.0;
    var n = 0.0;
    var n2side = 0.0;
    var eEvt1 = 0.0;
    var eEvt2 = 0.0;
    var result = new Array(6);
    var allocRatio = 1.0 / (1.0 + n2 / n1);

    for (i = 0; i < ti.length; i++) {
      ti[i] = (i / m) * totalTime;

      if (i == 0) {
        nn1[i] = allocRatio;
        nn2[i] = 1.0 - allocRatio;
      } else {
        if (ti[i - 1] <= followTime) {
          nn1[i] = nn1[i - 1] * (1.0 - h1 / b);
          nn2[i] = nn2[i - 1] * (1.0 - h2 / b);
        } else {
          nn1[i] = nn1[i - 1] * (1.0 - h1 / b - 1.0 / (b * (totalTime - ti[i - 1])));
          nn2[i] = nn2[i - 1] * (1.0 - h2 / b - 1.0 / (b * (totalTime - ti[i - 1])));
        }
      }

      phi = nn2[i] / nn1[i];
      di = (nn1[i] * h1 + nn2[i] * h2) / b;
      if (method == 2) {
        // Gehan
        wi = nn1[i] + nn2[i];
      } else if (method == 3) {
        // Tarone-Ware
        wi = Math.sqrt(nn1[i] + nn2[i]);
      } else {
        // log-rank (default)
        wi = 1.0;
      }

      numer += di * wi * ((hr * phi) / (1.0 + hr * phi) - phi / (1.0 + phi));
      denom += di * Math.pow(wi, 2) * (phi / Math.pow(1.0 + phi, 2));
      eEvt1 += (nn1[i] * h1) / b;
      eEvt2 += (nn2[i] * h2) / b;
    }

    e = numer / Math.sqrt(denom);
    n = n1 + n2;
    if (side == 2) {
      // 1-sided
      result[0] = jsn.pnorm(-Math.sqrt(n) * e - jsn.qnorm(1.0 - alpha));
      result[1] = n1;
      result[2] = n2;
      result[3] = n;
      result[4] = n * eEvt1;
      result[5] = n * eEvt2;
    } else {
      // 2-sided
      result[0] =
        jsn.pnorm(-Math.sqrt(n) * e - jsn.qnorm(1.0 - alpha / 2.0)) +
        jsn.pnorm(Math.sqrt(n) * e - jsn.qnorm(1.0 - alpha / 2.0));
      result[1] = n1;
      result[2] = n2;
      result[3] = n;
      result[4] = n * eEvt1;
      result[5] = n * eEvt2;
    }

    return {
      power: result[0],
      n1: result[1],
      n2: result[2],
      n: result[3],
      events1: result[4],
      events2: result[5]
    };
  }

  /**
   * @brief Sample size for a non-inferiority comparison of two survival curves (hazard ratio margin).
   * @details One-sided test. Assumes exponential survival and uniform accrual; the expected numbers of
   * events are obtained by numerical integration (5000 points).
   * @param {number} accrualTime Accrual period (patients enter uniformly over [0, accrualTime]).
   * @param {number} followTime Additional follow-up after the end of accrual.
   * @param {number} alloc Allocation ratio n2 / n1.
   * @param {number} h1 Hazard of group 1 (exponential survival).
   * @param {number} h2 Hazard of group 2 (exponential survival).
   * @param {number} alpha One-sided significance level.
   * @param {number} beta Type II error rate (target power 1 - beta).
   * @param {number} margin Non-inferiority margin (hazard ratio under the null hypothesis).
   * @returns {{n1: number, n2: number, events1: number, events2: number}} n1, n2: required sample sizes of groups 1 and 2; events1, events2: expected numbers of events.
   * @see Jung SH, Chow SC (2012). On sample size calculation for comparing survival curves under general hypothesis testing. Journal of Biopharmaceutical Statistics 22, 485-495.
   */
  function twoSurvNI(accrualTime, followTime, alloc, h1, h2, alpha, beta, margin) {
    var k;

    var totalTime = accrualTime + followTime;
    var hr1 = h2 / h1;
    var hr0 = margin;
    var result = new Array(6);
    var p2 = alloc / (1.0 + alloc);
    var p1 = 1.0 - p2;
    var za = jsn.qnorm(1.0 - alpha);
    var zb = jsn.qnorm(1.0 - beta);

    var nk = 5000; // the number of quadrature points
    var w = totalTime / nk;

    var i0 = ((p1 * h1 + p2 * h2) / Math.pow(p1 + hr0 * p2, 2)) * 0.5 * w;
    var i1 = ((p1 * h1 + p2 * h2) / Math.pow(p1 + hr1 * p2, 2)) * 0.5 * w;
    var om = ((p1 * h1 + p2 * h2) / (p1 + hr0 * p2) / (p1 + hr1 * p2)) * 0.5 * w;
    var d1 = 0.0;
    var d2 = 0.0;

    var t, s1, s2, f1, f2, g, dg, n;

    for (k = 1; k < nk; k++) {
      t = k * w;
      s1 = Math.exp(-h1 * t);
      s2 = Math.pow(s1, hr1);
      f1 = h1 * s1;
      f2 = hr1 * h1 * s2;
      if (t <= followTime) {
        g = 1.0;
        dg = 0.0;
      } else {
        g = -t / accrualTime + totalTime / accrualTime;
        dg = -1.0 / accrualTime;
      }
      i0 += ((g * s1 * s2 * (p1 * f1 + p2 * f2)) / Math.pow(p1 * s1 + hr0 * p2 * s2, 2)) * w;
      i1 += ((g * s1 * s2 * (p1 * f1 + p2 * f2)) / Math.pow(p1 * s1 + hr1 * p2 * s2, 2)) * w;
      om += ((g * s1 * s2 * (p1 * f1 + p2 * f2)) / (p1 * s1 + hr0 * p2 * s2) / (p1 * s1 + hr1 * p2 * s2)) * w;
      d1 += dg * s1 * w;
      d2 += dg * s2 * w;
    }

    i0 = hr0 * p1 * p2 * i0;
    i1 = hr1 * p1 * p2 * i1;
    om = (hr0 - hr1) * p1 * p2 * om;
    n = Math.pow((Math.sqrt(i0) * za + Math.sqrt(i1) * zb) / om, 2);
    d1 = n * p1 * (1.0 + d1);
    d2 = n * p2 * (1.0 + d2);

    result[0] = Math.ceil(n * p1);
    result[1] = Math.ceil(result[0] * alloc);
    result[2] = d1;
    result[3] = d2;

    return {
      n1: result[0],
      n2: result[1],
      events1: result[2],
      events2: result[3]
    };
  }

  /**
   * @brief Power of a non-inferiority comparison of two survival curves for given group sizes.
   * @param {number} accrualTime Accrual period (patients enter uniformly over [0, accrualTime]).
   * @param {number} followTime Additional follow-up after the end of accrual.
   * @param {number} n1 Sample size of group 1.
   * @param {number} n2 Sample size of group 2.
   * @param {number} h1 Hazard of group 1 (exponential survival).
   * @param {number} h2 Hazard of group 2 (exponential survival).
   * @param {number} alpha One-sided significance level.
   * @param {number} margin Non-inferiority margin (hazard ratio under the null hypothesis).
   * @returns {{power: number, n1: number, n2: number, events1: number, events2: number}} power: power; n1, n2: the inputs; events1, events2: expected numbers of events.
   */
  function twoSurvNIPow(accrualTime, followTime, n1, n2, h1, h2, alpha, margin) {
    var k, power;

    var alloc = n2 / n1;
    var totalTime = accrualTime + followTime;
    var hr1 = h2 / h1;
    var hr0 = margin;
    var result = new Array(5);
    var p2 = alloc / (1.0 + alloc);
    var p1 = 1.0 - p2;
    var za = jsn.qnorm(1.0 - alpha);
    var n = n1 + n2;

    var nk = 5000; // the number of quadrature points
    var w = totalTime / nk;

    var i0 = ((p1 * h1 + p2 * h2) / Math.pow(p1 + hr0 * p2, 2)) * 0.5 * w;
    var i1 = ((p1 * h1 + p2 * h2) / Math.pow(p1 + hr1 * p2, 2)) * 0.5 * w;
    var om = ((p1 * h1 + p2 * h2) / (p1 + hr0 * p2) / (p1 + hr1 * p2)) * 0.5 * w;
    var d1 = 0.0;
    var d2 = 0.0;

    var t, s1, s2, f1, f2, g, dg, n;

    for (k = 1; k < nk; k++) {
      t = k * w;
      s1 = Math.exp(-h1 * t);
      s2 = Math.pow(s1, hr1);
      f1 = h1 * s1;
      f2 = hr1 * h1 * s2;
      if (t <= followTime) {
        g = 1.0;
        dg = 0.0;
      } else {
        g = -t / accrualTime + totalTime / accrualTime;
        dg = -1.0 / accrualTime;
      }
      i0 += ((g * s1 * s2 * (p1 * f1 + p2 * f2)) / Math.pow(p1 * s1 + hr0 * p2 * s2, 2)) * w;
      i1 += ((g * s1 * s2 * (p1 * f1 + p2 * f2)) / Math.pow(p1 * s1 + hr1 * p2 * s2, 2)) * w;
      om += ((g * s1 * s2 * (p1 * f1 + p2 * f2)) / (p1 * s1 + hr0 * p2 * s2) / (p1 * s1 + hr1 * p2 * s2)) * w;
      d1 += dg * s1 * w;
      d2 += dg * s2 * w;
    }

    i0 = hr0 * p1 * p2 * i0;
    i1 = hr1 * p1 * p2 * i1;
    om = (hr0 - hr1) * p1 * p2 * om;

    power = jsn.pnorm((om * Math.sqrt(n) - Math.sqrt(i0) * za) / Math.sqrt(i1));
    d1 = n * p1 * (1.0 + d1);
    d2 = n * p2 * (1.0 + d2);

    result[0] = power;
    result[1] = n1;
    result[2] = n2;
    result[3] = d1;
    result[4] = d2;

    return {
      power: result[0],
      n1: result[1],
      n2: result[2],
      events1: result[3],
      events2: result[4]
    };
  }

  /**************************************/
  // Two groups, mixed model for repeated measures (MMRM)
  /**************************************/

  /**
   * @brief Sample size for comparing two groups at the last time point with a mixed model for repeated measures.
   * @details Method of Lu, Luo and Chen (2008). The variance inflation factor at the last time point is
   * obtained from the correlation matrix and the retention probabilities of each group.
   * @param {number[][]} Ra Correlation matrix of group A.
   * @param {number[]} Pa Retention probabilities of group A at each time point (first element 1).
   * @param {number} sa Standard deviation of group A.
   * @param {number[][]} Rb Correlation matrix of group B.
   * @param {number[]} Pb Retention probabilities of group B at each time point (first element 1).
   * @param {number} sb Standard deviation of group B.
   * @param {number} lambda Allocation ratio nA / nB.
   * @param {number} delta Mean difference at the last time point.
   * @param {number} side 1 = one-sided; 2 = two-sided.
   * @param {number} test 1 = t test (search with the non-central t distribution); any other value = z test (closed form).
   * @param {number} alpha Significance level.
   * @param {number} power Target power (1 - beta).
   * @returns {{n1: number, n2: number, timepoints: number}} n1, n2: required sample sizes of groups A and B
   *   (not rounded up); timepoints: number of time points.
   * @note A 0 is appended to Pa and Pb (the input arrays are modified).
   * @see Lu K, Luo X, Chen PY (2008). Sample size estimation for repeated measures analysis in randomized clinical trials with missing data. International Journal of Biostatistics 4, Article 9.
   */
  function twoMmrm(Ra, Pa, sa, Rb, Pb, sb, lambda, delta, side, test, alpha, power) {
    var phia, phib, nah, nal;

    var result = [];
    var sigma;
    var p = Pa.length;

    var Ia = jsn.nmat(p);
    var Ib = jsn.nmat(p);

    Pa[p] = 0;
    Pb[p] = 0;

    for (var i = 0; i < p; i++) {
      Ia = jsn.summat(Ia, jsn.spmat(jsn.exmat(jsn.inv(jsn.dslice(Ra, i + 1)), p), Pa[i] - Pa[i + 1]));
      Ib = jsn.summat(Ib, jsn.spmat(jsn.exmat(jsn.inv(jsn.dslice(Rb, i + 1)), p), Pb[i] - Pb[i + 1]));
    }

    sigma = (sa + sb) * 0.5;

    phia = jsn.inv(Ia)[p - 1][p - 1];
    phib = jsn.inv(Ib)[p - 1][p - 1];

    if (test == 1) {
      var nas;
      var nbs;
      var tpower;
      var nu;
      var se;
      var t;

      nas =
        ((1 + (lambda * phib) / phia) *
          Math.pow(jsn.qnorm(alpha / side) + jsn.qnorm(1 - power), 2) *
          Math.pow(sigma, 2)) /
          Math.pow(delta, 2) -
        1.0;
      tpower = 0;
      while (tpower < power) {
        nas = nas + 1.0;
        nbs = (nas * phia) / (lambda * phib);
        nu = nas + nbs - 2.0;
        se = Math.sqrt(Math.pow(sigma, 2) * (1.0 / nas + 1.0 / nbs));
        t = jsn.qt(1.0 - alpha / side, nu);
        if (side == 1) {
          tpower = 1.0 - jsn.pt(t, nu, delta / se);
        } else {
          tpower = 1.0 - jsn.pt(t, nu, delta / se) + jsn.pt(-t, nu, delta / se);
        }
      }
      nah = nas;
      nal = nas - 1.0;
      for (var i = 0; i < 50; i++) {
        nas = (nal + nah) * 0.5;
        nbs = (nas * phia) / (lambda * phib);
        nu = nas + nbs - 2.0;
        se = Math.sqrt(Math.pow(sigma, 2) * (1.0 / nas + 1.0 / nbs));
        t = jsn.qt(1.0 - alpha / side, nu);
        if (side == 1) {
          tpower = 1.0 - jsn.pt(t, nu, delta / se);
        } else {
          tpower = 1.0 - jsn.pt(t, nu, delta / se) + jsn.pt(-t, nu, delta / se);
        }
        if (tpower - power < 0) {
          nal = nas;
        } else {
          nah = nas;
        }
      }
      result[0] = phia * nas;
      result[1] = phib * nbs;
    } else {
      result[0] =
        ((phia + lambda * phib) * Math.pow(jsn.qnorm(alpha / side) + jsn.qnorm(1 - power), 2) * Math.pow(sigma, 2)) /
        Math.pow(delta, 2);
      result[1] = result[0] / lambda;
    }

    result[2] = p;

    return {
      n1: result[0],
      n2: result[1],
      timepoints: result[2]
    };
  }

  /**************************************/
  // Phase II designs
  /**************************************/

  /**
   * @brief Simon's two-stage designs (minimax and optimal) for single-arm phase II trials.
   * @details Exhaustive search over the total sample size up to nmax, using binomial probabilities from
   * pbinomExt / pbetaExt (statlib.js). Modified port of ph2simon from the R package clinfun
   * (Venkatraman E. Seshan, Karissa Whiting; GNU GPL version 2 or later).
   * @param {number} p0 Response probability that is not of interest (null hypothesis).
   * @param {number} p1 Response probability that is of interest (alternative hypothesis).
   * @param {number} alpha One-sided type I error rate.
   * @param {number} power Target power (1 - beta).
   * @param {number} nmax Largest total sample size to examine.
   * @returns {{found: boolean, minimax: ?Object, optimal: ?Object}} found: false if no design satisfies the
   *   constraints (minimax and optimal are then null). minimax and optimal are objects
   *   { n, n1, r1, r, alpha, power, expectedN, pet }: n = total sample size; n1 = first-stage sample size;
   *   r1 = first-stage boundary (stop if the number of responses is r1 or fewer); r = overall boundary;
   *   alpha = actual type I error rate; power = actual power; expectedN = expected sample size under p0;
   *   pet = probability of early termination under p0.
   * @see Simon R (1989). Optimal two-stage designs for phase II clinical trials. Controlled Clinical Trials 10, 1-10.
   */
  function nTwoStageDesign(p0, p1, alpha, power, nmax) {
    var nmax1 = nmax + 1;
    var result = new Array(nmax1);
    var rn = new Array(nmax1);
    var rn1 = new Array(nmax1);
    var rr1 = new Array(nmax1);
    var rr2 = new Array(nmax1);
    var ren = new Array(nmax1);
    var rpet = new Array(nmax1);
    var racta = new Array(nmax1);
    var ractp = new Array(nmax1);
    var tnmin = Number.MAX_VALUE;
    var tenmin = Number.MAX_VALUE;
    var udferr = true;
    var bprob0 = new Array(nmax1 + 1);
    var bprob1 = new Array(nmax1 + 1);
    var m = (nmax * (nmax + 3)) / 2;
    var dbinom0 = new Array(m + 1);
    var dbinom1 = new Array(m + 1);
    var pbinom0 = new Array(m + 1);
    var pbinom1 = new Array(m + 1);
    var pet0, en0, ten0, n2, ind1, ind2, ind21, rr, minimax, optimal;

    for (var i = 1; i < nmax1 + 1; i = i + 1) {
      for (var j = 0; j < i; j = j + 1) {
        dbinom0[(i * (i - 1)) / 2 + j] = jsn.dbinom(j, i - 1, p0);
        dbinom1[(i * (i - 1)) / 2 + j] = jsn.dbinom(j, i - 1, p1);
        pbinom0[(i * (i - 1)) / 2 + j] = 1.0 - jsn.pbinomExt(j - 1, i - 1, p0);
        pbinom1[(i * (i - 1)) / 2 + j] = 1.0 - jsn.pbinomExt(j - 1, i - 1, p1);
      }
    }

    for (var n = 2; n < nmax1; n = n + 1) {
      ten0 = n;
      for (var n1 = 1; n1 < n; n1 = n1 + 1) {
        n2 = n - n1;
        ind1 = (n1 * (n1 + 3)) / 2;
        ind2 = (n2 * (n2 + 3)) / 2;
        for (var i = 0; i < nmax1 + 1; i = i + 1) {
          bprob0[i] = 0.0;
          bprob1[i] = 0.0;
        }
        pet0 = 1.0;
        for (var r1 = n1; r1 > -1; r1 = r1 - 1) {
          ind21 = ind2;
          pet0 = pet0 - dbinom0[ind1];
          for (var r2 = n2 + r1; r2 > r1 - 1; r2 = r2 - 1) {
            rr = r2 + 1;
            bprob0[rr] = bprob0[rr] + dbinom0[ind1] * pbinom0[ind21];
            bprob1[rr] = bprob1[rr] + dbinom1[ind1] * pbinom1[ind21];
            ind21 = ind21 - 1;
            if (bprob0[rr] < alpha && bprob1[rr] > power) {
              en0 = n1 + (1.0 - pet0) * n2;
              if (en0 < ten0) {
                ten0 = en0;
                rn[n] = n;
                rn1[n] = n1;
                rr1[n] = r1 - 1;
                rr2[n] = r2 - 1;
                ren[n] = en0;
                rpet[n] = pet0;
                racta[n] = bprob0[rr];
                ractp[n] = bprob1[rr];
              }
            }
          }
          rr = r1 + 1;
          for (var r2 = 1; r2 < r1 + 1; r2 = r2 + 1) {
            bprob0[r2] = bprob0[r1 + 1];
            bprob1[r2] = bprob1[r1 + 1];
          }
          ind1 = ind1 - 1;
        }
      }
    }

    // Search for the minimax and optimal designs
    for (var i = 1; i < nmax1; i = i + 1) {
      if (!(typeof rn[i] === "undefined")) {
        udferr = false;
        if (rn[i] < tnmin) {
          tnmin = rn[i];
          minimax = i;
        }
        if (ren[i] < tenmin) {
          tenmin = ren[i];
          optimal = i;
        }
      }
    }

    if (udferr) {
      result[0] = -1;
    } else {
      // minimax
      result[0] = rn[minimax];
      result[1] = rn1[minimax];
      result[2] = rr1[minimax];
      result[3] = rr2[minimax];
      result[4] = racta[minimax];
      result[5] = ractp[minimax];
      result[6] = ren[minimax];
      result[7] = rpet[minimax];

      // optimal
      result[8] = rn[optimal];
      result[9] = rn1[optimal];
      result[10] = rr1[optimal];
      result[11] = rr2[optimal];
      result[12] = racta[optimal];
      result[13] = ractp[optimal];
      result[14] = ren[optimal];
      result[15] = rpet[optimal];
    }

    if (result[0] == -1) {
      return { found: false, minimax: null, optimal: null };
    }
    return {
      found: true,
      minimax: {
        n: result[0],
        n1: result[1],
        r1: result[2],
        r: result[3],
        alpha: result[4],
        power: result[5],
        expectedN: result[6],
        pet: result[7]
      },
      optimal: {
        n: result[8],
        n1: result[9],
        r1: result[10],
        r: result[11],
        alpha: result[12],
        power: result[13],
        expectedN: result[14],
        pet: result[15]
      }
    };
  }

  /**
   * @brief Sample size per group for the randomized phase II selection design with k groups.
   * @details Finds the smallest n (from nmin) for which the probability of correctly selecting the best
   * group (response probability pimin + delta) is at least prob. Uses pbinomExt (statlib.js).
   * @param {number} k Number of groups.
   * @param {number} pimin Smallest response probability among the groups.
   * @param {number} delta Difference in response probability between the best group and the others.
   * @param {number} prob Target probability of correct selection.
   * @param {number} nmin Smallest sample size to examine.
   * @returns {{nPerGroup: number, prob: number}} nPerGroup: required sample size per group; prob: probability of correct selection.
   * @see Simon R, Wittes RE, Ellenberg SS (1985). Randomized phase II clinical trials. Cancer Treatment Reports 69, 1375-1381.
   */
  function nSelectionDesign(k, pimin, delta, prob, nmin) {
    var i, j;

    var n = nmin - 1;
    var obsProb = 0.0;
    var tmp = 0.0;
    var result = new Array(2);
    var dbg;

    while (isNaN(obsProb) || prob > obsProb) {
      n++;
      obsProb = Math.pow(jsn.pbinomExt(0, n, pimin), k - 1) * (1.0 - jsn.pbinomExt(0, n, pimin + delta));
      for (i = 1; i < n + 1; i++) {
        obsProb =
          obsProb +
          (Math.pow(jsn.pbinomExt(i, n, pimin), k - 1) - Math.pow(jsn.pbinomExt(i - 1, n, pimin), k - 1)) *
            (1.0 - jsn.pbinomExt(i, n, pimin + delta));
      }
      for (i = 1; i < n + 1; i++) {
        for (j = 1; j < k; j++) {
          tmp =
            tmp +
            (jsn.choose(k - 1, j) *
              Math.pow(jsn.dbinom(i, n, pimin), j) *
              Math.pow(jsn.pbinomExt(i - 1, n, pimin), k - 1 - j)) /
              (j + 1.0);
        }
        obsProb = obsProb + tmp * jsn.dbinom(i, n, pimin + delta);
        tmp = 0.0;
      }
    }

    result[0] = n;
    result[1] = obsProb;

    return {
      nPerGroup: result[0],
      prob: result[1]
    };
  }

  // ---- Exports (called as jsn.<name>) ----
  jsn.oneCont = oneCont;
  jsn.oneContPow = oneContPow;
  jsn.pairCont = pairCont;
  jsn.pairContPow = pairContPow;
  jsn.twoCont = twoCont;
  jsn.twoContPow = twoContPow;
  jsn.twoContNI = twoContNI;
  jsn.twoContNIPow = twoContNIPow;
  jsn.oneBin = oneBin;
  jsn.oneBinPow = oneBinPow;
  jsn.oneBinPrecision = oneBinPrecision;
  jsn.pairBin = pairBin;
  jsn.pairBinPow = pairBinPow;
  jsn.twoBin = twoBin;
  jsn.twoBinPow = twoBinPow;
  jsn.twoBinNI = twoBinNI;
  jsn.twoBinNIPow = twoBinNIPow;
  jsn.twoBinRRNI = twoBinRRNI;
  jsn.twoBinRRNIPow = twoBinRRNIPow;
  jsn.oneSurv = oneSurv;
  jsn.oneSurvPow = oneSurvPow;
  jsn.twoSurv = twoSurv;
  jsn.twoSurvPow = twoSurvPow;
  jsn.twoSurvNI = twoSurvNI;
  jsn.twoSurvNIPow = twoSurvNIPow;
  jsn.twoMmrm = twoMmrm;
  jsn.nTwoStageDesign = nTwoStageDesign;
  jsn.nSelectionDesign = nSelectionDesign;
})(jsn);
