// Checks against independently published values (textbooks, papers, closed-form results).
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { loadJsn } = require("./load.js");

const { jsn } = loadJsn();
const near = (actual, expected, tol, msg) =>
  assert.ok(Math.abs(actual - expected) <= tol, `${msg}: expected ${expected} ± ${tol}, got ${actual}`);

test("normal distribution", () => {
  near(jsn.qnorm(0.975), 1.959963985, 1e-8, "qnorm(0.975)");
  near(jsn.pnorm(1.959963985), 0.975, 1e-9, "pnorm(1.96)");
  near(jsn.qnorm(0.8), 0.8416212336, 1e-8, "qnorm(0.8)");
});

test("t distribution", () => {
  near(jsn.qt(0.975, 10), 2.228138852, 1e-7, "qt(0.975, 10)");
  near(jsn.pt(2.228138852, 10), 0.975, 1e-8, "pt(2.228, 10)");
});

test("bivariate and trivariate normal orthant probabilities (closed form)", () => {
  // P(X1 < 0, X2 < 0) = 1/4 + asin(rho) / (2 pi)
  const value = jsn.pmvnorm([-Infinity, -Infinity], [0, 0], [[1, 0.5], [0.5, 1]]);
  near(value, 0.25 + Math.asin(0.5) / (2 * Math.PI), 1e-6, "pmvnorm orthant, rho = 0.5");
  // P(X1 < 0, X2 < 0, X3 < 0) with equal correlation rho = 1/8 + 3 asin(rho) / (4 pi)
  const S = [[1, 0.3, 0.3], [0.3, 1, 0.3], [0.3, 0.3, 1]];
  near(jsn.pmvnorm([-Infinity, -Infinity, -Infinity], [0, 0, 0], S), 0.125 + (3 * Math.asin(0.3)) / (4 * Math.PI), 1e-4, "pmvnorm 3-dim orthant");
});

test("two-sample t test: 64 per group for d = 0.5, two-sided alpha 0.05, power 0.8", () => {
  const r = jsn.twoCont(0.5, 1, 1, 0.05, 0.2, 1);
  assert.equal(r.n1, 64);
  assert.equal(r.n2, 64);
});

test("one-sample t test: 34 for d = 0.5, two-sided alpha 0.05, power 0.8", () => {
  assert.equal(jsn.oneCont(0.5, 1, 0.05, 0.2, 1).n, 34);
});

test("two proportions: closed-form normal approximation (0.3 vs 0.5)", () => {
  // n per group = (z_{1-a/2} sqrt(2 pbar qbar) + z_{1-b} sqrt(p1 q1 + p2 q2))^2 / (p1 - p2)^2
  const z = (p) => jsn.qnorm(p);
  const expected = (za) => Math.ceil(Math.pow(za * Math.sqrt(2 * 0.4 * 0.6) + z(0.8) * Math.sqrt(0.21 + 0.25), 2) / 0.04);
  assert.equal(jsn.twoBin(0.3, 0.5, 1, 0.05, 0.2, 1).n1, expected(z(0.975))); // two-sided: 93
  assert.equal(jsn.twoBin(0.3, 0.5, 1, 0.05, 0.2, 2).n1, expected(z(0.95))); // one-sided: 74
});

test("Simon's two-stage design reproduces Simon (1989), p0 = 0.1, p1 = 0.3, alpha = 0.05, power = 0.8", () => {
  const r = jsn.nTwoStageDesign(0.1, 0.3, 0.05, 0.8, 40);
  assert.equal(r.found, true);
  assert.deepEqual([r.optimal.r1, r.optimal.n1, r.optimal.r, r.optimal.n], [1, 10, 5, 29]);
  assert.deepEqual([r.minimax.r1, r.minimax.n1, r.minimax.r, r.minimax.n], [1, 15, 5, 25]);
  near(r.optimal.expectedN, 15.0, 0.05, "optimal E(N | p0)");
  near(r.optimal.pet, 0.74, 0.005, "optimal PET(p0)");
  near(r.minimax.expectedN, 19.5, 0.05, "minimax E(N | p0)");
  near(r.minimax.pet, 0.55, 0.005, "minimax PET(p0)");
});
