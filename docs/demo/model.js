/* Bit-accurate model of the R4MDC Bartlett PSD estimator in plain JavaScript.
 *
 * Same integers as the Verilog RTL, the HLS kernel and the Python golden model:
 * docs/demo/test_model.js compares it with their test vectors, bit for bit.
 * Numbers are integers held in doubles; they stay exact while 2W + log2(N) <= 53.
 *
 *   var m = R4MDC.create(3, 16, 16);            // N = 4^3, W, T
 *   m.fft(re, im);                              // in place, position order, Y = X/N
 *   var p = m.psd(re, im);                      // N*N samples -> N bins, natural order, |x|^2 units
 */
(function (root) {
  "use strict";

  function clamp(v, bits) {
    var hi = Math.pow(2, bits - 1) - 1;
    return v > hi ? hi : v < -hi - 1 ? -hi - 1 : v;
  }

  /* value in [-1, 1) -> Q1.(bits-1), round half up, saturate */
  function quantize(x, bits) {
    var s = Math.pow(2, bits - 1), out = new Float64Array(x.length);
    for (var i = 0; i < x.length; i++) out[i] = clamp(Math.floor(x[i] * s + 0.5), bits);
    return out;
  }

  function twiddles(n, t) {
    var s = Math.pow(2, t - 1), re = new Float64Array(n), im = new Float64Array(n);
    for (var e = 0; e < n; e++) {
      re[e] = clamp(Math.floor(Math.cos(2 * Math.PI * e / n) * s + 0.5), t);
      im[e] = clamp(Math.floor(-Math.sin(2 * Math.PI * e / n) * s + 0.5), t);
    }
    return { re: re, im: im };
  }

  function create(stages, w, t) {
    var n = Math.pow(4, stages), tw = twiddles(n, t);
    var half = Math.pow(2, t - 2), one = Math.pow(2, t - 1);
    var bin = new Int32Array(n);                 /* position -> bin: base-4 digit reversal */
    for (var i = 0; i < n; i++) {
      var r = 0, v = i;
      for (var d = 0; d < stages; d++) { r = 4 * r + (v & 3); v >>= 2; }
      bin[i] = r;
    }

    function rotate(re, im, k, e) {              /* exact products, one rounding, saturation */
      var xr = re[k], xi = im[k], wr = tw.re[e], wi = tw.im[e];
      re[k] = clamp(Math.floor((xr * wr - xi * wi + half) / one), w);
      im[k] = clamp(Math.floor((xr * wi + xi * wr + half) / one), w);
    }

    /* one frame, in place; trace(stage, re, im) is called after every stage */
    function fft(re, im, trace) {
      for (var s = 0; s < stages; s++) {
        var D = n >> (2 * s + 2), step = 1 << (2 * s);
        for (var b = 0; b < n; b += 4 * D) {
          for (var j = 0; j < D; j++) {
            var k0 = b + j, k1 = k0 + D, k2 = k1 + D, k3 = k2 + D;
            /* safe scaler: floor(x / 4) */
            var ar = Math.floor(re[k0] / 4), ai = Math.floor(im[k0] / 4), br = Math.floor(re[k1] / 4), bi = Math.floor(im[k1] / 4);
            var cr = Math.floor(re[k2] / 4), ci = Math.floor(im[k2] / 4), dr = Math.floor(re[k3] / 4), di = Math.floor(im[k3] / 4);
            re[k0] = ar + br + cr + dr; im[k0] = ai + bi + ci + di;
            re[k1] = ar + bi - cr - di; im[k1] = ai - br - ci + dr;
            re[k2] = ar - br + cr - dr; im[k2] = ai - bi + ci - di;
            re[k3] = ar - bi - cr + di; im[k3] = ai + br - ci - dr;
            if (j > 0 && s < stages - 1) {       /* W^0 = 1 bypasses the multiplier */
              rotate(re, im, k1, j * step); rotate(re, im, k2, 2 * j * step); rotate(re, im, k3, 3 * j * step);
            }
          }
        }
        if (trace) trace(s, re, im);
      }
    }

    /* Bartlett estimate(s): K = N frames of N samples; returns integers in position order */
    function accumulate(xr, xi, first) {
      var acc = new Float64Array(n), re = new Float64Array(n), im = new Float64Array(n);
      for (var f = 0; f < n; f++) {
        for (var i = 0; i < n; i++) { re[i] = xr[first + f * n + i]; im[i] = xi ? xi[first + f * n + i] : 0; }
        fft(re, im);
        for (i = 0; i < n; i++) acc[i] += re[i] * re[i] + im[i] * im[i];
      }
      return acc;
    }

    function psd(xr, xi, first) {
      var acc = accumulate(xr, xi, first || 0), p = new Float64Array(n), lsb = Math.pow(2, -(2 * w - 2));
      for (var i = 0; i < n; i++) p[bin[i]] = acc[i] * lsb;
      return p;
    }

    /* closed-form noise floor of the arithmetic (experiment E1), natural order, |x|^2 units */
    function floorModel() {
      var c = 0, k, z, j, p = new Float64Array(n);
      for (j = 0; j < stages; j++) c += 5 / 16 * Math.pow(4, -j);
      for (j = 0; j < stages - 1; j++) c += (1 - Math.pow(4, j + 1) / n) / 16 * Math.pow(4, -(stages - 1 - j));
      for (k = 0; k < n; k++) {
        for (z = 0, j = 1; j <= stages; j++) if (k < Math.pow(4, stages - j)) z++;
        p[k] = n * 2 * (c + 2.25 * z * z) * Math.pow(2, -(2 * w - 2));
      }
      return p;
    }

    return { n: n, stages: stages, w: w, t: t, bin: bin, twiddle: tw, fft: fft, accumulate: accumulate, psd: psd, floorModel: floorModel };
  }

  /* double-precision reference: radix-2 FFT, Bartlett average of K = N frames */
  function bartlettDouble(xr, xi, n, first) {
    var p = new Float64Array(n), re = new Float64Array(n), im = new Float64Array(n), i, f, len;
    first = first || 0;
    for (f = 0; f < n; f++) {
      for (i = 0; i < n; i++) {
        for (var r = 0, v = i, m = n >> 1; m; m >>= 1) { r = 2 * r + (v & 1); v >>= 1; }
        re[r] = xr[first + f * n + i]; im[r] = xi ? xi[first + f * n + i] : 0;
      }
      for (len = 2; len <= n; len *= 2) {
        for (var h = len / 2, j = 0; j < h; j++) {
          var c = Math.cos(2 * Math.PI * j / len), s = -Math.sin(2 * Math.PI * j / len);
          for (i = j; i < n; i += len) {
            var k = i + h, tr = re[k] * c - im[k] * s, ti = re[k] * s + im[k] * c;
            re[k] = re[i] - tr; im[k] = im[i] - ti; re[i] += tr; im[i] += ti;
          }
        }
      }
      for (i = 0; i < n; i++) p[i] += (re[i] * re[i] + im[i] * im[i]) / (n * n);
    }
    return p;
  }

  var api = { create: create, quantize: quantize, twiddles: twiddles, bartlettDouble: bartlettDouble };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.R4MDC = api;
})(typeof self !== "undefined" ? self : this);
