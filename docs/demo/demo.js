/* User interface of the demo page.  The arithmetic is in model.js, the recording in trace_n16.js. */
(function () {
  "use strict";
  var $ = function (id) { return document.getElementById(id); };
  var NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs, parent, text) {
    var e = document.createElementNS(NS, tag);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text !== undefined) e.textContent = text;
    if (parent) parent.appendChild(e);
    return e;
  }
  var db = function (v) { return 10 * Math.log10(Math.max(v, 1e-30)); };
  var minus = function (s) { return String(s).replace("-", "\u2212"); };

  /* ------------------------------------------------------------ 1. spectrum */
  var seed = 7, fileData = null, ecg = null, last = null;

  function rng(s) {                                      /* mulberry32 + Box-Muller */
    var a = s >>> 0;
    var u = function () { a = (a + 0x6D2B79F5) >>> 0; var t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    return { u: u, g: function () { return Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u()); } };
  }

  function loadEcg() {
    if (ecg) return ecg;
    var raw = atob(ECG_MITDB208.diff), v = ECG_MITDB208.first;
    ecg = new Float64Array(raw.length);
    for (var i = 0; i < raw.length; i++) { v += (raw.charCodeAt(i) << 24) >> 24; ecg[i] = v - ECG_MITDB208.zero; }
    return ecg;
  }

  var AR4 = [2.7607, -3.8106, 2.6535, -0.9238];
  function ar4Power(f) {
    var re = 1, im = 0;
    for (var k = 0; k < 4; k++) { re -= AR4[k] * Math.cos(2 * Math.PI * f * (k + 1)); im += AR4[k] * Math.sin(2 * Math.PI * f * (k + 1)); }
    return 1 / (re * re + im * im);
  }

  /* returns {x, truth(f) or null, fs, count} scaled to the wanted rms level */
  function makeSignal(kind, count, rms) {
    var r = rng(seed), x, truth = null, fs = 1, i, s = 0;
    if (kind === "ecg" || kind === "file") {
      var src = kind === "ecg" ? loadEcg() : fileData;
      if (kind === "ecg") fs = 360;
      count = Math.min(count, src.length);
      x = src.slice(0, count);
      if (kind === "file") { var m = 0; for (i = 0; i < count; i++) m += x[i] / count; for (i = 0; i < count; i++) x[i] -= m; }
    } else {
      x = new Float64Array(count);
      if (kind === "white") { for (i = 0; i < count; i++) x[i] = r.g(); truth = function () { return 1; }; }
      if (kind === "tones") {
        var p1 = 6.28 * r.u(), p2 = 6.28 * r.u();
        for (i = 0; i < count; i++) x[i] = Math.cos(2 * Math.PI * 0.11 * i + p1) + 0.02 * Math.cos(2 * Math.PI * 0.3125 * i + p2) + 0.01 * r.g();
      }
      if (kind === "ar4") {
        var a = [0, 0, 0, 0];
        for (i = -4000; i < count; i++) {
          var v = AR4[0] * a[0] + AR4[1] * a[1] + AR4[2] * a[2] + AR4[3] * a[3] + r.g();
          a = [v, a[0], a[1], a[2]];
          if (i >= 0) x[i] = v;
        }
        truth = ar4Power;
      }
    }
    if (truth) { for (i = 0; i < 4096; i++) s += truth(i / 4096) / 4096; }         /* exact power, no sampling error */
    else { for (i = 0; i < count; i++) s += x[i] * x[i] / count; }
    var g = rms / Math.sqrt(s);
    for (i = 0; i < count; i++) x[i] *= g;
    return { x: x, truth: truth ? function (f) { return truth(f) * g * g; } : null, fs: fs, count: count };
  }

  function pressed(id) { return +$(id).querySelector("[aria-pressed=true]").value; }

  function compute() {
    var S = pressed("n"), W = +$("w").value, T = +$("t").value, lvl = +$("lvl").value, many = pressed("avg"), hann = pressed("win");
    $("wv").textContent = W; $("tv").textContent = T; $("lv").textContent = minus(lvl);
    var kind = $("sig").value;
    $("filebox").hidden = kind !== "file";
    if (kind === "file" && !fileData) { $("say").textContent = "Choose a file with at least 256 numbers."; return; }
    var N = Math.pow(4, S), sig = makeSignal(kind, N * N * many, Math.pow(10, lvl / 20)), est = Math.floor(sig.count / (N * N));
    if (!est) { $("say").textContent = "This record has " + sig.count + " samples; one estimate with N = " + N + " needs " + N * N + ". Choose a smaller N."; return; }
    var x = sig.x, i, k, e, norm = 1;
    if (hann) { norm = 0.375; for (i = 0; i < x.length; i++) x[i] *= 0.5 - 0.5 * Math.cos(2 * Math.PI * (i % N) / N); }
    var m = R4MDC.create(S, W, T), xq = R4MDC.quantize(x, W), hw = new Float64Array(N), ref = new Float64Array(N);
    for (e = 0; e < est; e++) {
      var a = m.psd(xq, null, e * N * N), b = R4MDC.bartlettDouble(x, null, N, e * N * N);
      for (k = 0; k < N; k++) { hw[k] += a[k] / est / norm; ref[k] += b[k] / est / norm; }
    }
    var fl = m.floorModel(), mir = $("mirror").checked, rows = [], lsd = 0, weak = 0;
    for (k = 1; k < N / 2; k++) {
      var at = mir ? N - k : k, row = { k: k, f: k / N * sig.fs, hw: hw[at], ref: ref[k], floor: fl[at] / norm, truth: sig.truth ? sig.truth(k / N) : null };
      rows.push(row);
      lsd += Math.pow(db(row.hw) - db(row.ref), 2);
      if (row.floor > 0.1 * row.ref) weak++;
    }
    lsd = Math.sqrt(lsd / rows.length);
    last = { rows: rows, N: N, S: S, W: W, T: T, fs: sig.fs, lsd: lsd, weak: weak, est: est, hann: hann };
    report(); draw();
  }

  function report() {
    var d = last, L = 2 * d.S, us = d.N * d.N / 125;
    var stat = [
      [d.lsd < 0.005 ? "< 0.01 dB" : d.lsd.toFixed(d.lsd < 1 ? 2 : 1) + " dB", "distance to double precision"],
      [(d.N * d.N).toLocaleString("en"), "samples per estimate"],
      [us < 1000 ? us.toFixed(us < 10 ? 2 : 1) + " µs" : (us / 1000).toFixed(2) + " ms", "per estimate at 125 MHz"],
      [12 * (d.S - 1) + 8, "DSP blocks (7-series)"],
      [2 * d.W + L + " bits", "accumulator width"]];
    $("stats").innerHTML = "";
    stat.forEach(function (s) { var q = document.createElement("div"), b = document.createElement("b"), t = document.createElement("span"); b.textContent = s[0]; t.textContent = s[1]; q.append(b, t); $("stats").append(q); });
    var n = d.rows.length, msg;
    if (d.weak === 0) msg = "The arithmetic is transparent here: in every bin the noise floor stays below a tenth of the spectrum. Take bits away or lower the input level.";
    else msg = "In " + d.weak + " of " + n + " bins the arithmetic adds more than 10 %. What helps: more data bits" + ($("mirror").checked ? " or a higher input level." : ", a higher input level, or reading the mirrored bins.");
    if ($("sig").value === "ar4" && !d.hann) msg += " The gap to the true spectrum at high frequencies is not the hardware: Bartlett’s rectangular segments leak. Try the Hann window.";
    $("say").textContent = msg;
  }

  var SER = [
    { key: "truth", name: "true spectrum", color: "var(--ink2)", dash: "2 4", w: 1.8 },
    { key: "ref", name: "Bartlett, double precision", color: "var(--ink)", dash: "", w: 2.4 },
    { key: "hw", name: "this hardware", color: "var(--c0)", dash: "", w: 2, dot: true },
    { key: "floor", name: "predicted noise floor", color: "var(--warn)", dash: "7 5", w: 1.8 }];
  var geo = null;

  function draw() {
    var d = last, svg = $("chart"), W = Math.max(300, svg.clientWidth || 700), H = Math.round(Math.max(280, Math.min(430, W * 0.56)));
    /* beside the controls: use the height that they need anyway */
    var free = $("controls").offsetHeight - $("stats").offsetHeight - 66;
    if ($("controls").getBoundingClientRect().right < svg.getBoundingClientRect().left && free > 300) H = Math.min(free, 540);
    svg.innerHTML = ""; svg.setAttribute("viewBox", "0 0 " + W + " " + H); svg.style.height = H + "px";
    var use = SER.filter(function (s) { return d.rows[0][s.key] !== null; }), lo = 1e9, hi = -1e9;
    d.rows.forEach(function (r) { use.forEach(function (s) { var v = db(r[s.key]); if (v > hi) hi = v; if (v < lo) lo = v; }); });
    lo = Math.max(Math.floor((lo - 2) / 10) * 10, hi - 115); hi = Math.ceil((hi + 2) / 10) * 10; lo = Math.floor(lo / 10) * 10;
    var L = 50, R = 12, T = 10, B = 40, fmax = d.fs / 2;
    var X = function (f) { return L + (W - L - R) * f / fmax; }, Y = function (v) { return T + (H - T - B) * (hi - Math.max(v, lo)) / (hi - lo); };
    var step = hi - lo > 80 ? 20 : 10;
    for (var v = lo; v <= hi; v += step) {
      el("line", { x1: L, x2: W - R, y1: Y(v), y2: Y(v), stroke: "var(--grid)" }, svg);
      el("text", { x: L - 7, y: Y(v) + 4, "text-anchor": "end", "font-size": 12, fill: "var(--ink2)" }, svg, minus(v));
    }
    for (var i = 0; i <= 5; i++) {
      var f = fmax * i / 5;
      el("text", { x: X(f), y: H - B + 18, "text-anchor": i === 5 ? "end" : "middle", "font-size": 12, fill: "var(--ink2)" }, svg, d.fs === 1 ? f.toFixed(1) : f.toFixed(0));
    }
    el("text", { x: (L + W - R) / 2, y: H - 5, "text-anchor": "middle", "font-size": 12.5, fill: "var(--ink)" }, svg, d.fs === 1 ? "frequency (cycles per sample)" : "frequency (Hz)");
    el("text", { x: 13, y: (T + H - B) / 2, "text-anchor": "middle", "font-size": 12.5, fill: "var(--ink)", transform: "rotate(-90 13 " + (T + H - B) / 2 + ")" }, svg, "PSD (dB, full scale² = 0)");
    use.forEach(function (s) {
      var p = d.rows.map(function (r, i) { return (i ? "L" : "M") + X(r.f).toFixed(1) + " " + Y(db(r[s.key])).toFixed(1); }).join("");
      el("path", { d: p, fill: "none", stroke: s.color, "stroke-width": s.w, "stroke-dasharray": s.dash, "stroke-linejoin": "round" }, svg);
      if (s.dot && d.N <= 64) d.rows.forEach(function (r) { el("circle", { cx: X(r.f), cy: Y(db(r[s.key])), r: 3.4, fill: s.color, stroke: "var(--panel)", "stroke-width": 1.2 }, svg); });
    });
    geo = { X: X, cross: el("line", { x1: 0, x2: 0, y1: T, y2: H - B, stroke: "var(--ink2)", "stroke-width": 1, opacity: 0 }, svg), use: use };
    $("legend").innerHTML = "";
    use.forEach(function (s) {
      var k = document.createElement("span"); k.className = "key";
      var g = el("svg", { width: 28, height: 10 }); el("line", { x1: 1, x2: 27, y1: 5, y2: 5, stroke: s.color, "stroke-width": s.w, "stroke-dasharray": s.dash }, g);
      if (s.dot) el("circle", { cx: 14, cy: 5, r: 3.4, fill: s.color }, g);
      k.append(g, document.createTextNode(s.key === "hw" ? "hardware, W = " + d.W : s.name)); $("legend").append(k);
    });
  }

  function hover(ev) {
    if (!last || !geo) return;
    var box = $("chart").getBoundingClientRect(), x = ev.clientX - box.left, best = null, gap = 1e9;
    last.rows.forEach(function (r) { var q = Math.abs(geo.X(r.f) - x); if (q < gap) { gap = q; best = r; } });
    geo.cross.setAttribute("x1", geo.X(best.f)); geo.cross.setAttribute("x2", geo.X(best.f)); geo.cross.setAttribute("opacity", 0.6);
    var tip = $("tip"), host = tip.parentNode.getBoundingClientRect();
    tip.innerHTML = "";
    var head = document.createElement("b"); head.textContent = "bin " + best.k + " · " + (last.fs === 1 ? best.f.toFixed(3) : best.f.toFixed(1) + " Hz"); tip.append(head);
    geo.use.forEach(function (s) { var q = document.createElement("div"); q.textContent = (s.key === "hw" ? "hardware" : s.name) + ": " + minus(db(best[s.key]).toFixed(1)) + " dB"; tip.append(q); });
    var tx = geo.X(best.f) + box.left - host.left + 14;
    if (tx + tip.offsetWidth > host.width - 6) tx -= tip.offsetWidth + 28;
    tip.style.left = Math.max(4, tx) + "px"; tip.style.top = (box.top - host.top + 16) + "px"; tip.style.opacity = 1;
  }

  ["sig", "w", "t", "lvl", "mirror"].forEach(function (id) { $(id).addEventListener("input", compute); });
  ["n", "win", "avg"].forEach(function (id) {
    $(id).addEventListener("click", function (ev) {
      var b = ev.target.closest("button"); if (!b) return;
      $(id).querySelectorAll("button").forEach(function (q) { q.setAttribute("aria-pressed", q === b); });
      compute();
    });
  });
  $("again").addEventListener("click", function () { seed = (seed * 31 + 11) >>> 0; compute(); });
  $("file").addEventListener("change", function () {
    var f = this.files[0]; if (!f) return;
    f.text().then(function (t) {
      var v = t.split(/[\n\r]+/).map(function (l) { return parseFloat(l.split(/[,;\t ]/)[0]); }).filter(isFinite);
      fileData = Float64Array.from(v); compute();
    });
  });
  $("chart").addEventListener("pointermove", hover);
  $("chart").addEventListener("pointerdown", hover);
  $("chart").addEventListener("pointerleave", function () { $("tip").style.opacity = 0; if (geo) geo.cross.setAttribute("opacity", 0); });
  var rt; addEventListener("resize", function () { clearTimeout(rt); rt = setTimeout(function () { if (last) draw(); }, 120); });

  /* ------------------------------------------------------------ 2. registers */
  var P = $("pipe"), Q = 34, G = 39, cells = {}, blocks = {}, Yl = [86, 156, 226, 296];
  function cell(id, x, y) {
    var g = el("g", {}, P);
    el("rect", { x: x, y: y - Q / 2, width: Q, height: Q, rx: 5, fill: "var(--panel)" }, g);        /* hides the wire */
    var r = el("rect", { x: x, y: y - Q / 2, width: Q, height: Q, rx: 5 }, g), t = el("text", { x: x + Q / 2, y: y + 4.5, "text-anchor": "middle", "font-size": 13, "font-weight": 600 }, g);
    cells[id] = { r: r, t: t };
  }
  function wire(d, o) { return el("path", Object.assign({ d: d, fill: "none", stroke: "var(--ink2)", "stroke-width": 1.4, opacity: .55 }, o || {}), P); }
  function blockBox(id, x, w, a, b, color) {
    var g = el("g", {}, P);
    var r = el("rect", { x: x, y: 58, width: w, height: 266, rx: 8, fill: "var(--panel)", stroke: "var(--ink2)", "stroke-width": 1.5 }, g);
    el("text", { x: x + w / 2, y: 187, "text-anchor": "middle", "font-size": 12.5, "font-weight": 600 }, g, a);
    el("text", { x: x + w / 2, y: 203, "text-anchor": "middle", "font-size": 12.5, "font-weight": 600 }, g, b);
    blocks[id] = { r: r, color: color };
  }
  function head(x, y, t, sub) { el("text", { x: x, y: y, "text-anchor": "middle", "font-size": 13.5, "font-weight": 650 }, P, t); el("text", { x: x, y: y + 15, "text-anchor": "middle", "font-size": 11.5, style: "fill:var(--ink2)" }, P, sub); }

  /* tapped delay line: the newest word enters at the left of each row */
  var tx = 30;
  wire("M4 " + Yl[3] + "H" + (tx + 3 * G)); el("text", { x: 4, y: Yl[3] - 12, "font-size": 13, "font-weight": 600 }, P, "x[t]");
  for (var row = 0; row < 3; row++) {
    var from = Yl[3 - row], to = Yl[2 - row], xe = tx + 4 * G;
    wire("M" + (xe - 5) + " " + from + "H" + (xe + 8) + "V" + (from - 35) + "H" + (tx - 10) + "V" + to + "H" + tx);
    wire("M" + (xe - 5) + " " + to + "H222");
    for (var c = 0; c < 4; c++) cell("tap" + (row + 1) + c, tx + c * G, to);
  }
  wire("M" + (tx + 3 * G) + " " + Yl[3] + "H222"); cell("in0", tx + 3 * G, Yl[3]);
  head(108, 30, "tapped delay line", "12 words");
  blockBox("bf0", 222, 58, "÷4", "BF 0", 0);
  Yl.forEach(function (y, q) {
    wire("M280 " + y + "H920"); cell("bf0" + q, 291, y); cell("mul" + q, 348, y); cell("rnd" + q, 387, y);
    wire("M955 " + y + "H1068"); wire("M1068 " + y + "H1085");
  });
  [1, 2, 3].forEach(function (q) { el("circle", { cx: 337, cy: Yl[q] - 24, r: 9, fill: "var(--panel)", stroke: "var(--c3)", "stroke-width": 1.6 }, P); el("text", { x: 337, y: Yl[q] - 19.5, "text-anchor": "middle", "font-size": 13 }, P, "×"); });
  head(367, 30, "twiddle factors", "2 registers per lane");
  /* commutator */
  var sx = 592;
  [["in1", 1, 1], ["in2", 2, 2], ["in3", 3, 3]].forEach(function (d) { for (var i = 0; i < d[2]; i++) cell(d[0] + i, sx - 12 - (d[2] - i) * G, Yl[d[1]]); });
  el("rect", { x: sx, y: 58, width: 58, height: 266, rx: 8, fill: "var(--panel)", stroke: "var(--ink2)", "stroke-width": 1.5 }, P);
  var sw = [0, 1, 2, 3].map(function () { return el("path", { fill: "none", "stroke-width": 2.6, "stroke-linecap": "round" }, P); });
  el("text", { x: sx + 29, y: 342, "text-anchor": "middle", "font-size": 11.5, style: "fill:var(--ink2)" }, P, "4 × 4 switch");
  Yl.forEach(function (y, q) { cell("sw" + q, sx + 68, y); });
  [["out0", 0, 3], ["out1", 1, 2], ["out2", 2, 1]].forEach(function (d) { for (var i = 0; i < d[2]; i++) cell(d[0] + i, 840 - (d[2] - 1 - i) * G, Yl[d[1]]); });
  head(660, 30, "delay commutator", "16 words, turns rows into columns");
  blockBox("bf1", 893, 58, "÷4", "BF 1", 1);
  Yl.forEach(function (y, q) {
    cell("bf1" + q, 962, y); cell("pw" + q, 1031, y); el("rect", { x: 1001, y: y - 9, width: 25, height: 18, fill: "var(--panel)" }, P); el("text", { x: 1013, y: y + 4.5, "text-anchor": "middle", "font-size": 12, style: "fill:var(--ink2)" }, P, "|·|²");
    for (var i = 0; i < 4; i++) {
      var ax = 1085 + i * 37, k = 4 * q + i;
      el("rect", { x: ax, y: y - 17, width: 32, height: 34, rx: 4, fill: "var(--idle)", stroke: "var(--line)" }, P);
      cells["acc" + k] = { r: el("rect", { x: ax, y: y + 17, width: 32, height: 0, rx: 3, fill: "var(--warn)", opacity: .55 }, P), t: el("text", { x: ax + 16, y: y + 4.5, "text-anchor": "middle", "font-size": 12.5 }, P, k), y: y };
    }
  });
  head(984, 30, "FFT output", "bins k"); head(1158, 30, "accumulator", "one word per bin");
  el("text", { x: 1230, y: 342, "text-anchor": "end", "font-size": 11.5, style: "fill:var(--ink2)" }, P, "level: frames summed (16 fills it)");
  var clock = el("text", { x: 30, y: 384, "font-size": 15, "font-weight": 650 }, P);
  var stateText = el("text", { x: 170, y: 384, "font-size": 13, style: "fill:var(--ink2)" }, P);

  var MAP = { "in": "in", tap1: "tap1", tap2: "tap2", tap3: "tap3", bf0: "bf0", mul: "mul", rnd: "rnd", in1: "in1", in2: "in2", in3: "in3", sw: "sw", out0: "out0", out1: "out1", out2: "out2", bf1: "bf1", pw: "pw" };
  function paint(id, code) {
    var c = cells[id];
    if (code < 0) { c.r.setAttribute("style", "fill:var(--idle);stroke:var(--line);stroke-width:1"); c.t.textContent = ""; return; }
    var used = code >= 10000; if (used) code -= 10000;
    var f = code >> 6, v = code & 63, col, name;
    if (v < 16) { col = v & 3; name = v; } else if (v < 32) { col = (v - 16) >> 2; name = "" + col + ((v - 16) & 3); } else { col = (v - 32) & 3; name = v - 32; }
    if (used) { c.r.setAttribute("style", "fill:var(--used);stroke:none"); c.t.textContent = name; c.t.setAttribute("style", "fill:var(--ink2)"); return; }
    var odd = f & 1;
    c.r.setAttribute("style", "fill:var(--c" + col + ");stroke:var(--c" + col + ");stroke-width:2;fill-opacity:" + (odd ? .2 : 1));
    c.t.textContent = name; c.t.setAttribute("style", odd ? "fill:var(--ink)" : "fill:#fff");
  }
  var D = TRACE_N16, now = 0, timer = null;
  function show(t) {
    now = t; $("clk").value = t;
    for (var g in MAP) D.cells[g][t].forEach(function (code, i) { paint(MAP[g] + i, code); });
    for (var k = 0; k < 16; k++) { var a = cells["acc" + k], h = 34 * D.acc[t][k] / 16; a.r.setAttribute("height", h); a.r.setAttribute("y", a.y + 17 - h); }
    var sel = D.control.sel[t];
    for (var q = 0; q < 4; q++) {
      var p = (sel - q + 4) % 4, busy = D.cells.sw[Math.min(t + 1, D.clocks - 1)][q] >= 0;
      sw[q].setAttribute("d", "M" + (sx + 5) + " " + Yl[p] + "L" + (sx + 53) + " " + Yl[q]);
      sw[q].setAttribute("stroke", busy ? "var(--c" + p + ")" : "var(--line)");
    }
    var nx = Math.min(t + 1, D.clocks - 1);
    ["bf0", "bf1"].forEach(function (b) { var on = D.cells[b][nx].some(function (c) { return c >= 0; }); blocks[b].r.setAttribute("stroke", on ? "var(--c0)" : "var(--ink2)"); blocks[b].r.setAttribute("stroke-width", on ? 3.5 : 1.5); });
    clock.textContent = "clock " + t;
    stateText.textContent = "switch position " + sel + (D.control.y_valid[t] ? " · FFT output valid, beat " + D.control.y_tau[t] : "") + " · frame " + D.control.frame[t] + " in the accumulator";
    $("now").textContent = story(t);
  }
  function story(t) {
    var p = t % 16;
    if (t === 0) return "After reset. One sample enters per clock.";
    if (t < 13) return "The first frame fills the delay line. The butterfly has to wait until the fourth quarter arrives.";
    if (p >= 13 || p === 0) return "Operand window: the ends of the three taps and the input register now hold x[n], x[n+4], x[n+8], x[n+12]. Same colour, same butterfly. The division by four comes first, so nothing can overflow.";
    if (p <= 3) return "Butterfly 0 has produced four lanes. Each lane now belongs to one sub-transform, shown by its colour. A butterfly cannot use that yet: it needs four words of the same colour at once.";
    if (p <= 8) return "The commutator has turned lanes into time slots: every clock delivers four words of one colour. Butterfly 1 combines them into four bins, which are 4 apart.";
    if (p <= 10) return "The powers |Y|² go to the accumulator, one word per bin. After 16 frames the sums are the spectrum.";
    return "The arithmetic rests while the next frame arrives. It works in 4 of 16 clocks; GATE_IDLE = 1 stops it from switching in between.";
  }
  function stop() { clearInterval(timer); timer = null; $("play").textContent = "Play"; }
  function start() { stop(); $("play").textContent = "Pause"; timer = setInterval(function () { show(now + 1 < D.clocks ? now + 1 : 0); }, +$("speed").value); }
  $("play").addEventListener("click", function () { timer ? stop() : start(); });
  $("step").addEventListener("click", function () { stop(); show(Math.min(D.clocks - 1, now + 1)); });
  $("back").addEventListener("click", function () { stop(); show(Math.max(0, now - 1)); });
  $("clk").addEventListener("input", function () { stop(); show(+this.value); });
  $("speed").addEventListener("change", function () { if (timer) start(); });

  compute();
  show(19);
})();
