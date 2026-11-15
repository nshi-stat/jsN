// Load statlib.js and jsn.js the same way a browser does (classic scripts sharing one global scope).
"use strict";
const fs = require("fs");
const path = require("path");
const vm = require("vm");

const ROOT = path.join(__dirname, "..");

function loadJsn() {
  const context = vm.createContext({});
  for (const file of ["statlib.js", "jsn.js"]) {
    vm.runInContext(fs.readFileSync(path.join(ROOT, file), "utf8"), context, { filename: file });
  }
  return context;
}

module.exports = { loadJsn, ROOT };
