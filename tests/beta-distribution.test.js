// Beta distribution function in statlib.js: upper tail probabilities and consistency checks (issue #7).
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { loadJsn } = require("./load.js");

const { jsn } = loadJsn();
const close = (a, b, rel, where) =>
  assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${where}: ${a} vs ${b} (rel diff ${Math.abs(a - b) / Math.abs(b)})`);

const SHAPES = [0.1, 0.5, 1, 2, 2.5, 5, 10, 30];
const XS = [1e-10, 0.001, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 0.999, 1 - 1e-6, 1 - 1e-10];

// Binomial sum for integer shapes: P(X > x) = I_{1-x}(b, a) = P(Bin(a + b - 1, x) <= a - 1).
function upperBinomial(x, a, b) {
  const n = a + b - 1;
  const cx = 1 - x;
  let s = 0;
  for (let k = 0; k <= a - 1; k++) s += Math.exp(jsn.lchoose(n, k) + k * Math.log(x) + (n - k) * Math.log(cx));
  return s;
}

test("pbeta: lowerTail defaults to true and existing calls are unchanged", () => {
  for (const a of SHAPES) {
    for (const b of SHAPES) {
      for (const x of XS) {
        const v = jsn.pbeta(x, a, b);
        assert.equal(jsn.pbeta(x, a, b, true), v, `pbeta(${x}, ${a}, ${b}, true)`);
        assert.equal(jsn.pbeta(x, a, b, undefined), v, `pbeta(${x}, ${a}, ${b}, undefined)`);
      }
    }
  }
});

test("pbeta: boundary values and invalid arguments for the upper tail", () => {
  assert.equal(jsn.pbeta(0, 2, 3, false), 1);
  assert.equal(jsn.pbeta(1, 2, 3, false), 0);
  for (const [x, a, b] of [
    [NaN, 2, 3],
    [0.5, NaN, 3],
    [0.5, 2, NaN],
    [0.5, 0, 3],
    [0.5, 2, -1],
  ]) {
    assert.ok(Number.isNaN(jsn.pbeta(x, a, b, false)), `pbeta(${x}, ${a}, ${b}, false)`);
  }
});

test("pbeta: lower + upper tail = 1", () => {
  for (const a of SHAPES) {
    for (const b of SHAPES) {
      for (const x of XS) {
        const s = jsn.pbeta(x, a, b) + jsn.pbeta(x, a, b, false);
        assert.ok(Math.abs(s - 1) < 1e-14, `pbeta(${x}, ${a}, ${b}): lower + upper = ${s}`);
      }
    }
  }
});

test("pbeta: closed forms Beta(1, b) and Beta(a, 1)", () => {
  for (const s of [0.5, 1, 2.5, 7, 30]) {
    for (const x of XS) {
      // Beta(1, b): P(X > x) = (1 - x)^b; Beta(a, 1): P(X <= x) = x^a, P(X > x) = 1 - x^a.
      close(jsn.pbeta(x, 1, s, false), Math.pow(1 - x, s), 1e-13, `pbeta(${x}, 1, ${s}, false)`);
      close(jsn.pbeta(x, 1, s), -Math.expm1(s * Math.log1p(-x)), 1e-13, `pbeta(${x}, 1, ${s})`);
      close(jsn.pbeta(x, s, 1), Math.pow(x, s), 1e-13, `pbeta(${x}, ${s}, 1)`);
      close(jsn.pbeta(x, s, 1, false), -Math.expm1(s * Math.log(x)), 1e-13, `pbeta(${x}, ${s}, 1, false)`);
    }
  }
});

test("pbeta: small upper tail probabilities keep their relative accuracy (not 1 - lower)", () => {
  for (const [a, b] of [
    [2, 3],
    [5, 3],
    [10, 10],
    [3, 30],
  ]) {
    for (const x of [0.9, 0.99, 0.999, 1 - 1e-6, 1 - 1e-10]) {
      const exact = upperBinomial(x, a, b);
      close(jsn.pbeta(x, a, b, false), exact, 1e-12, `pbeta(${x}, ${a}, ${b}, false)`);
    }
  }
  // Far in the upper tail 1 - lower is 0, the upper tail is not.
  assert.equal(1 - jsn.pbeta(1 - 1e-10, 5, 3), 0);
  assert.ok(jsn.pbeta(1 - 1e-10, 5, 3, false) > 1e-40);
});
