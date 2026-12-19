// F distribution functions in statlib.js (central and noncentral): consistency checks (issue #5).
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { loadJsn } = require("./load.js");

const { jsn } = loadJsn();
const close = (a, b, rel, where) =>
  assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${where}: ${a} vs ${b} (rel diff ${Math.abs(a - b) / Math.abs(b)})`);

const DFS = [
  [1, 1],
  [1, 10],
  [2, 5],
  [3, 10],
  [5, 2],
  [0.5, 4],
  [2.5, 7.5],
  [30, 100],
];
const NCPS = [0.5, 3, 10, 40];

test("F distribution: defaults and boundary values", () => {
  for (const q of [0.2, 1, 3.5]) {
    assert.equal(jsn.pf(q, 3, 10), jsn.pf(q, 3, 10, 0, true));
    assert.equal(jsn.pf(q, 3, 10), jsn.pf(q, 3, 10, undefined, true));
  }
  for (const ncp of [undefined, 0, 2.5]) {
    assert.equal(jsn.pf(-1, 3, 10, ncp), 0);
    assert.equal(jsn.pf(0, 3, 10, ncp), 0);
    assert.equal(jsn.pf(-1, 3, 10, ncp, false), 1);
    assert.equal(jsn.pf(Infinity, 3, 10, ncp), 1);
    assert.equal(jsn.pf(Infinity, 3, 10, ncp, false), 0);
    assert.equal(jsn.df(-1, 3, 10, ncp), 0);
  }
  assert.equal(jsn.df(0, 1, 5), Infinity);
  assert.equal(jsn.df(0, 2, 5), 1);
  assert.equal(jsn.df(0, 3, 5), 0);
});

test("F distribution: NaN for NaN or invalid arguments", () => {
  const bad = [
    [NaN, 3, 10, undefined],
    [1, NaN, 10, undefined],
    [1, 3, NaN, undefined],
    [1, 0, 10, undefined],
    [1, 3, -2, undefined],
    [1, 3, 10, NaN],
    [1, 3, 10, -1],
    [1, -3, 10, 2],
  ];
  for (const [q, d1, d2, ncp] of bad) {
    assert.ok(Number.isNaN(jsn.pf(q, d1, d2, ncp)), `pf(${q}, ${d1}, ${d2}, ${ncp})`);
    assert.ok(Number.isNaN(jsn.pf(q, d1, d2, ncp, false)), `pf(${q}, ${d1}, ${d2}, ${ncp}, false)`);
    assert.ok(Number.isNaN(jsn.df(q, d1, d2, ncp === undefined ? 0 : ncp)), `df(${q}, ${d1}, ${d2}, ${ncp})`);
    if (ncp === undefined) assert.ok(Number.isNaN(jsn.df(q, d1, d2)), `df(${q}, ${d1}, ${d2})`);
  }
});

test("F distribution: lower + upper tail = 1", () => {
  for (const [d1, d2] of DFS) {
    for (const ncp of [undefined, ...NCPS]) {
      for (const q of [0.01, 0.3, 1, 2.5, 8, 40]) {
        const s = jsn.pf(q, d1, d2, ncp) + jsn.pf(q, d1, d2, ncp, false);
        assert.ok(Math.abs(s - 1) < 1e-13, `pf(${q}, ${d1}, ${d2}, ${ncp}): lower + upper = ${s}`);
      }
    }
  }
});

test("F distribution: the density integrates to the distribution function", () => {
  for (const [d1, d2] of DFS.filter(([d1]) => d1 >= 2)) {
    for (const ncp of [undefined, ...NCPS]) {
      for (const [lo, hi] of [
        [0.5, 1.5],
        [1, 4],
        [2, 10],
      ]) {
        const area = jsn.integrate((t) => jsn.df(t, d1, d2, ncp), lo, hi, { relTol: 1e-12, absTol: 1e-15 });
        const diff = jsn.pf(hi, d1, d2, ncp) - jsn.pf(lo, d1, d2, ncp);
        assert.ok(Math.abs(area - diff) <= 1e-10 * diff + 1e-14, `df(${d1}, ${d2}, ${ncp}) on [${lo}, ${hi}]`);
      }
    }
  }
});

test("F distribution: ncp -> 0 gives the central values", () => {
  for (const [d1, d2] of DFS) {
    for (const q of [0.05, 0.7, 2, 9]) {
      close(jsn.df(q, d1, d2, 0), jsn.df(q, d1, d2), 1e-13, `df(${q}, ${d1}, ${d2}, 0)`);
      close(jsn.df(q, d1, d2, 1e-12), jsn.df(q, d1, d2), 1e-10, `df(${q}, ${d1}, ${d2}, 1e-12)`);
      for (const lower of [true, false]) {
        const c = jsn.pf(q, d1, d2, undefined, lower);
        close(jsn.pf(q, d1, d2, 1e-12, lower), c, 1e-10, `pf(${q}, ${d1}, ${d2}, 1e-12, ${lower})`);
      }
    }
  }
});

test("F distribution: upper tail is accurate far in the tail (not 1 - lower)", () => {
  // Central: P(F > q) for df1 = 2 is (1 + 2 q / df2)^(-df2 / 2) exactly.
  for (const q of [10, 1e3, 1e6]) {
    close(jsn.pf(q, 2, 6, undefined, false), Math.pow(1 + (2 * q) / 6, -3), 1e-13, `pf(${q}, 2, 6, upper)`);
  }
  // Noncentral: the upper tail is far below the rounding error of 1 - lower and still positive.
  const up = jsn.pf(1e4, 3, 10, 5, false);
  assert.ok(up > 0 && up < 1e-14, `pf(1e4, 3, 10, 5, upper) = ${up}`);
  assert.ok(jsn.pf(1e4, 3, 10, 5, false) > jsn.pf(1e4, 3, 10, undefined, false));
});
