#!/usr/bin/env node
/* Compare docs/demo/model.js with the golden vectors of the RTL and HLS benches, bit for bit.
 *
 *   python3 python/scripts/gen_vectors.py --cfg 16:16:16 64:16:16 64:10:12
 *   node docs/demo/test_model.js [N16_W16_T16 ...]        default: every set in build/vectors
 */
"use strict";
var fs = require("fs"), path = require("path"), R4MDC = require("./model.js");
var dir = path.join(__dirname, "..", "..", "build", "vectors");
var tags = process.argv.slice(2);
if (!tags.length) tags = fs.existsSync(dir) ? fs.readdirSync(dir).filter(function (d) { return /^N\d+_W\d+_T\d+$/.test(d); }) : [];
if (!tags.length) { console.error("no vectors in build/vectors; run python/scripts/gen_vectors.py first"); process.exit(1); }

function rows(file) {
  return fs.readFileSync(file, "utf8").split("\n").filter(function (l) { return l && !/^[#%]/.test(l); })
    .map(function (l) { return l.trim().split(/\s+/).map(Number); });
}

var bad = 0;
tags.forEach(function (tag) {
  var m = /^N(\d+)_W(\d+)_T(\d+)$/.exec(tag), n = +m[1], w = +m[2], t = +m[3], d = path.join(dir, tag);
  var model = R4MDC.create(Math.round(Math.log(n) / Math.log(4)), w, t), errors = 0, checked = 0;
  var x = rows(path.join(d, "in.txt"));
  var xr = Float64Array.from(x, function (r) { return r[0]; }), xi = Float64Array.from(x, function (r) { return r[1]; });
  /* every FFT output: frame tau lane re im  (position = 4 tau + lane) */
  var re = new Float64Array(n), im = new Float64Array(n), cur = -1;
  rows(path.join(d, "exp_fft.txt")).forEach(function (r) {
    if (r[0] !== cur) {
      cur = r[0];
      for (var i = 0; i < n; i++) { re[i] = xr[cur * n + i]; im[i] = xi[cur * n + i]; }
      model.fft(re, im);
    }
    var p = 4 * r[1] + r[2];
    if (re[p] !== r[3] || im[p] !== r[4]) errors++;
    checked++;
  });
  /* every PSD bin: estimate tau lane bin psd */
  var acc = null, est = -1;
  rows(path.join(d, "exp_psd.txt")).forEach(function (r) {
    if (r[0] !== est) { est = r[0]; acc = model.accumulate(xr, xi, est * n * n); }
    var p = 4 * r[1] + r[2];
    if (acc[p] !== r[4] || model.bin[p] !== r[3]) errors++;
    checked++;
  });
  console.log("  " + tag + ": " + checked + " values, " + errors + " mismatches");
  bad += errors;
});
console.log(bad ? "FAIL" : "PASS");
process.exit(bad ? 1 : 0);
