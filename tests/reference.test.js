// Regression tests: every design function must reproduce the reference values in reference.json.
// The reference values were recorded from the web apps at https://nshi.jp/jsn/ (see CONTRIBUTING.md
// for how to regenerate them after an intentional change of results).
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { loadJsn } = require("./load.js");
const reference = require("./reference.json");

const { jsn } = loadJsn();
const REL_TOL = 1e-9;

function close(actual, expected, where) {
  if (typeof expected === "number" && typeof actual === "number") {
    const scale = Math.max(1, Math.abs(expected));
    assert.ok(Math.abs(actual - expected) <= REL_TOL * scale, `${where}: expected ${expected}, got ${actual}`);
  } else if (expected === null) {
    // JSON stores NaN / Infinity as null
    assert.ok(actual === null || (typeof actual === "number" && !Number.isFinite(actual)), `${where}: expected null/NaN, got ${actual}`);
  } else if (Array.isArray(expected)) {
    assert.ok(Array.isArray(actual), `${where}: expected an array`);
    assert.equal(actual.length, expected.length, `${where}: length`);
    expected.forEach((e, i) => close(actual[i], e, `${where}[${i}]`));
  } else if (typeof expected === "object") {
    assert.deepEqual(Object.keys(actual), Object.keys(expected), `${where}: keys`);
    for (const k of Object.keys(expected)) close(actual[k], expected[k], `${where}.${k}`);
  } else {
    assert.equal(actual, expected, where);
  }
}

for (const [name, cases] of Object.entries(reference.cases)) {
  test(`jsn.${name} reproduces ${cases.length} reference cases`, () => {
    assert.equal(typeof jsn[name], "function", `jsn.${name} is not defined`);
    cases.forEach((c, i) => {
      const args = JSON.parse(JSON.stringify(c.args)); // some functions modify their array arguments
      close(JSON.parse(JSON.stringify(jsn[name](...args))), c.expected, `${name} case ${i} (${c.app})`);
    });
  });
}
