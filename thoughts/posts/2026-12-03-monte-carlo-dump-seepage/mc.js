/* Monte Carlo dump-seepage model. Runs in the browser; no libraries.
   C (mg/L) = R * M * f_fl / (P * f_inf * A) * 1000
   Shared by the English and Indonesian pages; labels follow <html lang>. */
(function () {
  "use strict";
  var ID = (document.documentElement.lang || "").toLowerCase().indexOf("id") === 0;
  var L = ID ? {
    p5: "P5", p50: "P50 (median)", p95: "P95", mean: "Rata-rata", central: "Satu run nilai tengah",
    pex: "P(C > ambang)", ci: "SK 95%", runs: "run", thr: "ambang", exc: "Peluang pelampauan P(C > x)",
    hist: "Sebaran SO₄ rembesan", sens: "Korelasi peringkat Spearman dengan SO₄",
    bad: "Periksa input: f_inf min harus > 0 dan < maks, simpangan baku dan parameter beta harus > 0.",
    note: function (n, d) { return n.toLocaleString("id-ID") + " run dalam " + d + " ms."; },
    unit: "mg/L", corr: "Korelasi peringkat f_inf–f_fl yang tercapai", mcse: "galat MC ±"
  } : {
    p5: "P5", p50: "P50 (median)", p95: "P95", mean: "Mean", central: "Single central-value run",
    pex: "P(C > threshold)", ci: "95% CI", runs: "runs", thr: "threshold", exc: "Exceedance probability P(C > x)",
    hist: "Seepage SO₄ distribution", sens: "Spearman rank correlation with SO₄",
    bad: "Check the inputs: f_inf min must be > 0 and below max; standard deviations and beta parameters must be > 0.",
    note: function (n, d) { return n.toLocaleString("en-US") + " runs in " + d + " ms."; },
    unit: "mg/L", corr: "Achieved f_inf–f_fl rank correlation", mcse: "MC error ±"
  };
  var loc = ID ? "id-ID" : "en-US";
  var T = "#1f5f5b", G = "#c9a227", R = "#b5523b", GY = "#8a8a8a";

  function $(id) { return document.getElementById(id); }
  function v(id) { return parseFloat($(id).value); }
  function fmt(x, d) { return x.toLocaleString(loc, { maximumFractionDigits: d || 0, minimumFractionDigits: d || 0 }); }

  /* ---------- random numbers ---------- */
  function mulberry32(a) {
    return function () {
      a |= 0; a = a + 0x6D2B79F5 | 0;
      var t = Math.imul(a ^ a >>> 15, 1 | a);
      t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
      return ((t ^ t >>> 14) >>> 0) / 4294967296;
    };
  }
  function normGen(u) {
    var spare = null;
    return function () {
      if (spare !== null) { var s = spare; spare = null; return s; }
      var a, b, r;
      do { a = 2 * u() - 1; b = 2 * u() - 1; r = a * a + b * b; } while (r >= 1 || r === 0);
      var f = Math.sqrt(-2 * Math.log(r) / r); spare = b * f; return a * f;
    };
  }
  function gamma(k, u, n) { // Marsaglia & Tsang (2000)
    if (k < 1) return gamma(k + 1, u, n) * Math.pow(u(), 1 / k);
    var d = k - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
      var x, w;
      do { x = n(); w = 1 + c * x; } while (w <= 0);
      w = w * w * w; var U = u();
      if (U < 1 - 0.0331 * x * x * x * x) return d * w;
      if (Math.log(U) < 0.5 * x * x + d * (1 - w + Math.log(w))) return d * w;
    }
  }

  /* ---------- statistics helpers ---------- */
  function sorted(a) { return Float64Array.from(a).sort(); }
  function pct(s, p) { var h = (s.length - 1) * p, i = Math.floor(h); return s[i] + (h - i) * ((s[i + 1] || s[i]) - s[i]); }
  function ranks(a) {
    var idx = Array.from(a.keys()).sort(function (i, j) { return a[i] - a[j]; });
    var r = new Float64Array(a.length);
    for (var k = 0; k < idx.length; k++) r[idx[k]] = k;
    return r;
  }
  function pearson(x, y) {
    var n = x.length, mx = 0, my = 0, sxy = 0, sxx = 0, syy = 0, i;
    for (i = 0; i < n; i++) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    for (i = 0; i < n; i++) { var dx = x[i] - mx, dy = y[i] - my; sxy += dx * dy; sxx += dx * dx; syy += dy * dy; }
    return sxy / Math.sqrt(sxx * syy);
  }
  function spearman(x, y) { return pearson(ranks(x), ranks(y)); }
  function wilson(k, n) {
    var z = 1.96, p = k / n, d = 1 + z * z / n, c = (p + z * z / (2 * n)) / d,
      h = z * Math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d;
    return [Math.max(0, c - h), Math.min(1, c + h)];
  }
  // Iman & Conover (1982): re-pair y with x so their rank correlation is ~rho; marginals unchanged
  function imanConover(x, y, rho, nrm) {
    var n = x.length, z1 = new Float64Array(n), z2 = new Float64Array(n), s = Math.sqrt(1 - rho * rho);
    for (var i = 0; i < n; i++) { z1[i] = nrm(); z2[i] = rho * z1[i] + s * nrm(); }
    var xs = sorted(x), ys = sorted(y), r1 = ranks(z1), r2 = ranks(z2), X = new Float64Array(n), Y = new Float64Array(n);
    for (i = 0; i < n; i++) { X[i] = xs[r1[i]]; Y[i] = ys[r2[i]]; }
    return [X, Y];
  }

  /* ---------- model ---------- */
  var last = null;
  function run() {
    var t0 = performance.now();
    var P = v("mcP"), A = v("mcA") * 1e4, N = parseInt($("mcN").value, 10), thr = v("mcThr"),
      Rmed = v("mcRmed"), Rsd = v("mcRsd"), Mm = v("mcMm") * 1e6, Ms = v("mcMs") * 1e6,
      ba = v("mcBa"), bb = v("mcBb"), f0 = v("mcF0"), f1 = v("mcF1"), rho = v("mcRho"), seed = parseInt($("mcSeed").value, 10) || 1;
    $("mcRhoV").textContent = fmt(rho, 2);
    if (!(f0 > 0 && f1 > f0 && f1 <= 1 && Rsd > 0 && Ms >= 0 && ba > 0 && bb > 0 && Rmed > 0 && P > 0 && A > 0)) {
      $("mcMsg").textContent = L.bad; $("mcMsg").className = "msg warn"; return;
    }
    var u = mulberry32(seed), nrm = normGen(u);
    var Rr = new Float64Array(N), M = new Float64Array(N), ff = new Float64Array(N), fi = new Float64Array(N), i;
    for (i = 0; i < N; i++) {
      Rr[i] = Rmed * Math.exp(Rsd * nrm());
      var m; do { m = Mm + Ms * nrm(); } while (m <= 0); M[i] = m;
      var g1 = gamma(ba, u, nrm), g2 = gamma(bb, u, nrm); ff[i] = g1 / (g1 + g2);
      fi[i] = f0 + (f1 - f0) * u();
    }
    if (Math.abs(rho) > 1e-9) { var p = imanConover(fi, ff, rho, nrm); fi = p[0]; ff = p[1]; }
    var C = new Float64Array(N), sum = 0, k = 0;
    for (i = 0; i < N; i++) { C[i] = Rr[i] * M[i] * ff[i] / (P * fi[i] * A) * 1000; sum += C[i]; if (C[i] > thr) k++; }
    var s = sorted(C), mean = sum / N, ci = wilson(k, N);
    var central = Rmed * Mm * (ba / (ba + bb)) / (P * ((f0 + f1) / 2) * A) * 1000;
    var sens = [["R", spearman(Rr, C)], ["f_fl", spearman(ff, C)], ["f_inf", spearman(fi, C)], ["M", spearman(M, C)]];
    var ach = Math.abs(rho) > 1e-9 ? spearman(fi, ff) : null;
    last = { R: Rr, M: M, ff: ff, fi: fi, C: C };

    var rows = [
      [L.p5, fmt(pct(s, .05)) + " " + L.unit], [L.p50, fmt(pct(s, .5)) + " " + L.unit],
      [L.mean, fmt(mean) + " " + L.unit], [L.p95, fmt(pct(s, .95)) + " " + L.unit],
      [L.pex + " (" + fmt(thr) + ")", fmt(k / N, 3) + " <span class='sm'>(" + L.ci + " " + fmt(ci[0], 3) + "–" + fmt(ci[1], 3) + ")</span>"],
      [L.central, fmt(central) + " " + L.unit]
    ];
    if (ach !== null) rows.push([L.corr, fmt(ach, 2)]);
    $("mcTab").innerHTML = rows.map(function (r) { return "<tr><td>" + r[0] + "</td><td class='v'>" + r[1] + "</td></tr>"; }).join("");
    $("mcMsg").textContent = L.note(N, Math.round(performance.now() - t0)); $("mcMsg").className = "msg";
    drawHist(s, mean, thr); drawExc(s, thr); drawSens(sens);
  }

  /* ---------- drawing ---------- */
  var NS = "http://www.w3.org/2000/svg";
  function el(svg, tag, at, txt) {
    var e = document.createElementNS(NS, tag);
    for (var k in at) e.setAttribute(k, at[k]);
    if (txt !== undefined) e.textContent = txt;
    svg.appendChild(e); return e;
  }
  function clear(svg) { while (svg.firstChild) svg.removeChild(svg.firstChild); }
  function logAxis(svg, lo, hi, x0, x1, y, X) {
    el(svg, "line", { x1: x0, x2: x1, y1: y, y2: y, stroke: "currentColor", "stroke-opacity": .5 });
    for (var e = Math.ceil(lo); e <= Math.floor(hi); e++) {
      var x = X(e);
      el(svg, "line", { x1: x, x2: x, y1: y, y2: y + 4, stroke: "currentColor", "stroke-opacity": .5 });
      el(svg, "text", { x: x, y: y + 16, "text-anchor": "middle", "font-size": 11, fill: "currentColor" }, fmt(Math.pow(10, e)));
    }
    el(svg, "text", { x: (x0 + x1) / 2, y: y + 32, "text-anchor": "middle", "font-size": 11, fill: "currentColor", opacity: .8 }, "SO₄ (mg/L)");
  }
  function drawHist(s, mean, thr) {
    var svg = $("mcHist"); clear(svg);
    var W = 560, H = 270, x0 = 20, x1 = W - 15, yb = H - 45, yt = 52;
    var lo = Math.log10(Math.max(s[Math.floor(s.length * .001)], 1e-3)), hi = Math.log10(s[Math.ceil(s.length * .999) - 1]);
    lo = Math.min(lo, Math.log10(thr) - .2); hi = Math.max(hi, Math.log10(thr) + .2);
    var X = function (e) { return x0 + (e - lo) / (hi - lo) * (x1 - x0); };
    var nb = 50, cnt = new Array(nb).fill(0);
    for (var i = 0; i < s.length; i++) { var b = Math.floor((Math.log10(s[i]) - lo) / (hi - lo) * nb); if (b >= 0 && b < nb) cnt[b]++; }
    var mx = Math.max.apply(null, cnt), bw = (x1 - x0) / nb;
    el(svg, "text", { x: x0, y: 14, "font-size": 12, "font-weight": 700, fill: "currentColor" }, L.hist + " — " + fmt(s.length) + " " + L.runs);
    cnt.forEach(function (c, j) {
      var h = c / mx * (yb - yt);
      el(svg, "rect", { x: x0 + j * bw + .5, y: yb - h, width: Math.max(bw - 1, .5), height: h, fill: T, opacity: .85 });
    });
    var marks = [[pct(s, .05), "P5", GY, "3 3", 0], [pct(s, .5), "P50", T, "", 0], [mean, L.mean, G, "6 3", 1], [pct(s, .95), "P95", GY, "3 3", 0]];
    marks.forEach(function (m) {
      var x = X(Math.log10(m[0]));
      el(svg, "line", { x1: x, x2: x, y1: yt - 8 + m[4] * 14, y2: yb, stroke: m[2], "stroke-width": 1.6, "stroke-dasharray": m[3] });
      el(svg, "text", { x: x, y: 30 + m[4] * 14, "text-anchor": "middle", "font-size": 10.5, fill: m[2] === GY ? "currentColor" : m[2] }, m[1] + " " + fmt(m[0]));
    });
    var xt = X(Math.log10(thr));
    el(svg, "line", { x1: xt, x2: xt, y1: yt + 20, y2: yb, stroke: R, "stroke-width": 2 });
    el(svg, "text", { x: xt - 4, y: yt + 30, "text-anchor": "end", "font-size": 10.5, fill: R, "font-weight": 600 }, L.thr + " " + fmt(thr));
    logAxis(svg, lo, hi, x0, x1, yb, X);
  }
  function drawExc(s, thr) {
    var svg = $("mcExc"); clear(svg);
    var W = 360, H = 270, x0 = 42, x1 = W - 26, yb = H - 45, yt = 28;
    var lo = Math.log10(Math.max(s[0], 1e-3)), hi = Math.log10(s[s.length - 1]);
    var X = function (e) { return x0 + (e - lo) / (hi - lo) * (x1 - x0); }, Y = function (p) { return yb - p * (yb - yt); };
    el(svg, "text", { x: 4, y: 14, "font-size": 12, "font-weight": 700, fill: "currentColor" }, L.exc);
    [0, .25, .5, .75, 1].forEach(function (p) {
      el(svg, "line", { x1: x0, x2: x1, y1: Y(p), y2: Y(p), stroke: "currentColor", "stroke-opacity": .1 });
      el(svg, "text", { x: x0 - 6, y: Y(p) + 4, "text-anchor": "end", "font-size": 10.5, fill: "currentColor" }, fmt(p, 2));
    });
    var step = Math.max(1, Math.floor(s.length / 400)), d = "";
    for (var i = 0; i < s.length; i += step) d += (i ? "L" : "M") + X(Math.log10(s[i])).toFixed(1) + "," + Y(1 - (i + 1) / s.length).toFixed(1);
    el(svg, "path", { d: d, fill: "none", stroke: T, "stroke-width": 2.2 });
    var k = 0; for (i = 0; i < s.length; i++) if (s[i] > thr) k++;
    var pe = k / s.length, xt = X(Math.log10(thr));
    if (xt >= x0 && xt <= x1) {
      el(svg, "line", { x1: xt, x2: xt, y1: yt, y2: yb, stroke: R, "stroke-width": 1.5 });
      el(svg, "circle", { cx: xt, cy: Y(pe), r: 4, fill: R });
      el(svg, "text", { x: xt + 7, y: Y(pe) - 7, "font-size": 11, fill: R, "font-weight": 700 }, fmt(pe, 2));
    }
    logAxis(svg, lo, hi, x0, x1, yb, X);
  }
  function drawSens(sens) {
    var svg = $("mcSens"); clear(svg);
    var W = 360, H = 170, x0 = 60, x1 = W - 20, xm = (x0 + x1) / 2;
    sens.sort(function (a, b) { return Math.abs(b[1]) - Math.abs(a[1]); });
    el(svg, "text", { x: 4, y: 14, "font-size": 12, "font-weight": 700, fill: "currentColor" }, L.sens);
    el(svg, "line", { x1: xm, x2: xm, y1: 24, y2: H - 22, stroke: "currentColor", "stroke-opacity": .6 });
    sens.forEach(function (p, j) {
      var y = 30 + j * 30, w = p[1] * (x1 - x0) / 2;
      el(svg, "text", { x: x0 - 8, y: y + 15, "text-anchor": "end", "font-size": 12, fill: "currentColor" }, p[0]);
      el(svg, "rect", { x: Math.min(xm, xm + w), y: y + 3, width: Math.abs(w), height: 18, fill: p[1] > 0 ? T : R });
      el(svg, "text", { x: xm + w + (p[1] > 0 ? 5 : -5), y: y + 16, "text-anchor": p[1] > 0 ? "start" : "end", "font-size": 11, fill: "currentColor" }, (p[1] > 0 ? "+" : "") + fmt(p[1], 2));
    });
    [-1, 0, 1].forEach(function (t) {
      el(svg, "text", { x: xm + t * (x1 - x0) / 2, y: H - 6, "text-anchor": "middle", "font-size": 10.5, fill: "currentColor", opacity: .7 }, fmt(t));
    });
  }

  /* ---------- CSV ---------- */
  function csv() {
    if (!last) return;
    var out = ["R_kg_t_yr,M_t,f_fl,f_inf,SO4_mg_L"];
    for (var i = 0; i < last.C.length; i++)
      out.push([last.R[i].toPrecision(6), last.M[i].toFixed(0), last.ff[i].toFixed(5), last.fi[i].toFixed(5), last.C[i].toFixed(1)].join(","));
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([out.join("\n")], { type: "text/csv" }));
    a.download = "monte-carlo-dump-seepage.csv"; document.body.appendChild(a); a.click(); a.remove();
  }

  /* ---------- wiring ---------- */
  var tm = null;
  function later() { clearTimeout(tm); tm = setTimeout(run, 150); }
  document.querySelectorAll("#mc input, #mc select").forEach(function (e) { e.addEventListener("input", later); });
  $("mcRerun").addEventListener("click", function () { $("mcSeed").value = 1 + Math.floor(Math.random() * 99999); run(); });
  $("mcCsv").addEventListener("click", csv);
  $("mcReset").addEventListener("click", function () {
    document.querySelectorAll("#mc input, #mc select").forEach(function (e) { e.value = e.defaultValue !== undefined && e.tagName === "INPUT" ? e.defaultValue : e.value; });
    $("mcN").value = "10000"; run();
  });
  run();
})();
