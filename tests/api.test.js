// Public interface: one global namespace, documented functions, labelled return values.
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const { loadJsn } = require("./load.js");

const DESIGN = ["oneCont", "oneContPow", "pairCont", "pairContPow", "twoCont", "twoContPow", "twoContNI", "twoContNIPow",
  "oneBin", "oneBinPow", "oneBinPrecision", "pairBin", "pairBinPow", "twoBin", "twoBinPow", "twoBinNI", "twoBinNIPow",
  "twoBinRRNI", "twoBinRRNIPow", "oneSurv", "oneSurvPow", "twoSurv", "twoSurvPow", "twoSurvNI", "twoSurvNIPow",
  "nTwoStageDesign", "nSelectionDesign", "twoMmrm"];

test("only the global `jsn` is defined", () => {
  const context = loadJsn();
  assert.deepEqual(Object.keys(context), ["jsn"]);
});

test("the public edition contains only sample size and power functions", () => {
  const { jsn } = loadJsn();
  for (const name of ["getCI", "genBlock"]) assert.equal(jsn[name], undefined, name);
});

test("all design functions are exported", () => {
  const { jsn } = loadJsn();
  for (const name of DESIGN) assert.equal(typeof jsn[name], "function", name);
});

test("sample size and power functions return labelled objects", () => {
  const { jsn } = loadJsn();
  assert.deepEqual(Object.keys(jsn.twoBin(0.3, 0.5, 1, 0.05, 0.2, 1)), ["n", "n1", "n2", "power"]);
  assert.deepEqual(Object.keys(jsn.twoContPow(0.5, 1, 64, 64, 0.05, 1)), ["power", "n1", "n2", "n"]);
  const power = jsn.twoContPow(0.5, 1, 64, 64, 0.05, 1).power;
  assert.ok(power > 0.8 && power < 0.81, `power ${power}`);
});

test("loading the files twice does not break the namespace", () => {
  const context = loadJsn();
  const vm = require("vm");
  const fs = require("fs");
  const path = require("path");
  const { ROOT } = require("./load.js");
  vm.runInContext(fs.readFileSync(path.join(ROOT, "statlib.js"), "utf8"), context);
  vm.runInContext(fs.readFileSync(path.join(ROOT, "jsn.js"), "utf8"), context);
  assert.equal(typeof context.jsn.twoBin, "function");
  assert.equal(typeof context.jsn.qnorm, "function");
});
