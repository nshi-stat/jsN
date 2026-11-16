// Copyright (c) 2012-present Kengo Nagashima
// SPDX-License-Identifier: GPL-3.0-or-later
//
// Node.js entry point for the npm package.
// statlib.js and jsn.js are classic browser scripts that share one global object, jsn.
// This file runs them, unmodified, in a shared context (the same way a browser does)
// and exports that jsn object, so that Node.js users can simply write:
//
//   const jsn = require("@nshi-stat/jsn");
//   jsn.twoCont(0.5, 1, 1, 0.05, 0.2, 1); // { n1: 64, n2: 64, power: 0.8014... }
"use strict";
var fs = require("fs");
var path = require("path");
var vm = require("vm");

var context = vm.createContext({});
["statlib.js", "jsn.js"].forEach(function (file) {
  var filename = path.join(__dirname, file);
  vm.runInContext(fs.readFileSync(filename, "utf8"), context, { filename: filename });
});

module.exports = context.jsn;
