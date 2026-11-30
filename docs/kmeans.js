/*
  k-means from kmeans.py ported to JavaScript for the demo page:
    1. k-means++ start (first centroid at random, the next ones drawn with
       probability proportional to the squared distance to the nearest centroid),
    2. Lloyd iterations: assign each sequence to the nearest centroid, move each
       centroid to the mean of its members, stop when nobody changes cluster,
    3. n_init runs with different seeds, keep the one with the lowest inertia.
  Every assignment and update is recorded so the page can replay the run.
  The random generator is not numpy's, so a seed here does not reproduce the
  exact same draws as the Python version; the algorithm is the same.
*/
(function (root) {
  'use strict';
  var SV = root.SeqVec || (typeof require !== 'undefined' ? require('./seqvec.js') : null);

  function nearest(X, centers) {
    var labels = new Array(X.length), d2 = new Array(X.length);
    for (var i = 0; i < X.length; i++) {
      var best = Infinity, arg = 0;
      for (var c = 0; c < centers.length; c++) {
        var d = SV.dist2(X[i], centers[c]);
        if (d < best) { best = d; arg = c; }
      }
      labels[i] = arg; d2[i] = best;
    }
    return { labels: labels, d2: d2 };
  }

  function kmeansPP(X, k, rand) {
    var n = X.length, picks = [];
    var first = Math.floor(rand() * n);
    var centers = [Float64Array.from(X[first])];
    picks.push({ index: first, probs: null });
    var d2 = X.map(function (x) { return SV.dist2(x, centers[0]); });
    for (var c = 1; c < k; c++) {
      var total = d2.reduce(function (a, b) { return a + b; }, 0), i;
      var probs = d2.map(function (d) { return total > 0 ? d / total : 1 / n; });
      if (total > 0) {
        var r = rand() * total, accum = 0;
        for (i = 0; i < n; i++) { accum += d2[i]; if (r < accum) break; }
        if (i === n) i = n - 1;
      } else i = Math.floor(rand() * n);
      centers.push(Float64Array.from(X[i]));
      picks.push({ index: i, probs: probs });
      for (var j = 0; j < n; j++) d2[j] = Math.min(d2[j], SV.dist2(X[j], centers[c]));
    }
    return { centers: centers, picks: picks };
  }

  function lloyd(X, centers, maxIter, tol) {
    var k = centers.length, d = X[0].length, labels = null, history = [], iter;
    for (iter = 1; iter <= maxIter; iter++) {
      var a = nearest(X, centers);
      var prev = labels;
      labels = a.labels;
      var inertia = a.d2.reduce(function (s, x) { return s + x; }, 0);
      var changed = prev ? labels.filter(function (l, i) { return l !== prev[i]; }).length : X.length;
      history.push({ type: 'assign', labels: labels.slice(), centers: centers.map(function (c) { return Float64Array.from(c); }), inertia: inertia, changed: changed });
      if (prev && changed === 0) break; // nobody changed cluster: converged

      var sums = [], sizes = new Array(k).fill(0), c, j;
      for (c = 0; c < k; c++) sums.push(new Float64Array(d));
      for (var i = 0; i < X.length; i++) {
        sizes[labels[i]]++;
        for (j = 0; j < d; j++) sums[labels[i]][j] += X[i][j];
      }
      var empty = [];
      for (c = 0; c < k; c++) {
        if (sizes[c]) for (j = 0; j < d; j++) sums[c][j] /= sizes[c];
        else empty.push(c);
      }
      if (empty.length) {
        // an empty cluster takes the sequence farthest from its own centroid
        var far = X.map(function (_, i) { return i; }).sort(function (p, q) { return a.d2[q] - a.d2[p]; });
        empty.forEach(function (c, e) { sums[c] = Float64Array.from(X[far[e]]); });
      }
      var shift = 0;
      for (c = 0; c < k; c++) shift += SV.dist2(sums[c], centers[c]);
      centers = sums;
      history.push({ type: 'update', centers: centers.map(function (c) { return Float64Array.from(c); }), shift: shift, sizes: sizes });
      if (shift <= tol) break;
    }
    var fin = nearest(X, centers);
    return {
      labels: fin.labels, centers: centers, iterations: Math.min(iter, maxIter),
      inertia: fin.d2.reduce(function (s, x) { return s + x; }, 0), history: history
    };
  }

  function kmeans(X, k, opts) {
    opts = opts || {};
    var nInit = opts.nInit || 10, maxIter = opts.maxIter || 300, tol = opts.tol === undefined ? 1e-10 : opts.tol;
    if (!(k >= 1 && k <= X.length)) throw new Error('k must be between 1 and ' + X.length);
    var rand = SV.rng(opts.seed || 0), runs = [], best = null;
    for (var r = 0; r < nInit; r++) {
      var init = kmeansPP(X, k, rand);
      var res = lloyd(X, init.centers, maxIter, tol);
      res.init = init;
      res.run = r;
      runs.push(res);
      if (!best || res.inertia < best.inertia) best = res;
    }
    return { best: best, runs: runs };
  }

  // the real sequence nearest to each centroid, marked with '*' in the .clstr
  function representatives(X, labels, centers) {
    return centers.map(function (c, ci) {
      var best = -1, bd = Infinity;
      for (var i = 0; i < X.length; i++) {
        if (labels[i] !== ci) continue;
        var d = SV.dist2(X[i], c);
        if (d < bd) { bd = d; best = i; }
      }
      return best;
    });
  }

  var api = { kmeans: kmeans, kmeansPP: kmeansPP, lloyd: lloyd, nearest: nearest, representatives: representatives };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.KMeans = api;
})(this);
