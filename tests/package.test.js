// Tests for the npm package entry point (index.js).
"use strict";
const test = require("node:test");
const assert = require("node:assert");
const path = require("path");
const { loadJsn, ROOT } = require("./load");

test("require() of the package returns the jsn namespace with the same results as the browser scripts", () => {
  const pkg = require(path.join(ROOT, "package.json"));
  const jsn = require(path.join(ROOT, pkg.main));
  const ref = loadJsn().jsn;
  assert.strictEqual(typeof jsn, "object");
  for (const name of Object.keys(ref)) {
    assert.strictEqual(typeof jsn[name], typeof ref[name], name);
  }
  assert.deepStrictEqual(
    JSON.parse(JSON.stringify(jsn.twoCont(0.5, 1, 1, 0.05, 0.2, 1))),
    JSON.parse(JSON.stringify(ref.twoCont(0.5, 1, 1, 0.05, 0.2, 1)))
  );
  const r = jsn.twoBin(0.3, 0.5, 1, 0.05, 0.2, 1);
  assert.strictEqual(r.n1, 93);
  assert.strictEqual(r.n2, 93);
});
