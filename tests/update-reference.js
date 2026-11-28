// Regenerate the expected values in reference.json from the current statlib.js / jsn.js, keeping the inputs.
// Use this ONLY after an intentional, reviewed change of results (see CONTRIBUTING.md), and explain the change
// in CHANGELOG.md. usage: node tests/update-reference.js
"use strict";
const fs = require("fs");
const path = require("path");
const { loadJsn } = require("./load.js");

const file = path.join(__dirname, "reference.json");
const reference = JSON.parse(fs.readFileSync(file, "utf8"));
const { jsn } = loadJsn();
let changed = 0;
for (const [name, cases] of Object.entries(reference.cases)) {
  for (const c of cases) {
    const result = JSON.parse(JSON.stringify(jsn[name](...JSON.parse(JSON.stringify(c.args)))));
    if (JSON.stringify(result) !== JSON.stringify(c.expected)) changed++;
    c.expected = result;
  }
}
reference.generated = new Date().toISOString().slice(0, 10);
fs.writeFileSync(file, JSON.stringify(reference, null, 2) + "\n");
console.log(`reference.json updated (${changed} case(s) changed)`);
