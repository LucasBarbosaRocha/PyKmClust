/*
  Shared core of the PyKmClust and PyMeShClust demo pages.

  Mirrors kmer.py and avaliar.py of the two repositories:
    - FASTA reading (sequences may span several lines),
    - k-mer frequency vector of each sequence (4^k positions, normalised to sum 1,
      windows with a base other than ACGT are skipped),
    - the labels taken from the HBV headers (genotype, genome region),
    - the Adjusted Rand Index used to score a clustering.
  Plus what only the page needs: a seeded random generator and a 2-D PCA
  projection to draw the 4^k-dimensional vectors on screen.

  Runs in the browser (window.SeqVec) and in Node (module.exports).
*/
(function (root) {
  'use strict';

  var CODE = { A: 0, C: 1, G: 2, T: 3, a: 0, c: 1, g: 2, t: 3 };

  function parseFasta(text) {
    var out = [], name = null, parts = [];
    String(text || '').split(/\r?\n/).forEach(function (line) {
      line = line.trim();
      if (!line) return;
      if (line.charAt(0) === '>') {
        if (name !== null) out.push({ name: name, seq: parts.join('') });
        name = line.slice(1); parts = [];
      } else {
        if (name === null) name = 'seq' + (out.length + 1);
        parts.push(line);
      }
    });
    if (name !== null) out.push({ name: name, seq: parts.join('') });
    return out;
  }

  // Same as vetor_kmer + normalisation in carregar(): counts of each k-mer / total.
  function kmerVector(seq, k) {
    var size = Math.pow(4, k), counts = new Float64Array(size), total = 0;
    var idx = 0, valid = 0, mask = size; // valid = how many ACGT bases in a row
    for (var p = 0; p < seq.length; p++) {
      var c = CODE[seq.charAt(p)];
      if (c === undefined) { valid = 0; idx = 0; continue; }
      idx = (idx * 4 + c) % mask;
      valid++;
      if (valid >= k) { counts[idx]++; total++; }
    }
    var v = new Float32Array(size);
    if (total) for (var i = 0; i < size; i++) v[i] = counts[i] / total;
    return v;
  }

  function kmerName(index, k) {
    var s = '';
    for (var i = 0; i < k; i++) { s = 'ACGT'.charAt(index % 4) + s; index = Math.floor(index / 4); }
    return s;
  }

  // ---------------------------------------------------------------- labels (avaliar.py)
  function labelGenotype(name) {
    var m = /genotype ([A-H])/.exec(name);
    return m ? m[1] : null;
  }
  function labelRegion(name) {
    if (name.indexOf('complete genome') !== -1 || name.indexOf('complete cds') !== -1) return 'complete genome';
    if (name.indexOf('preS1') !== -1) return 'P/preS/S partial';
    if (name.indexOf(' S gene') !== -1) return 'S gene partial';
    if (name.indexOf('Pol gene') !== -1 || name.indexOf('polymerase (P) gene') !== -1) return 'P gene partial';
    return null;
  }

  function comb2(n) { return n * (n - 1) / 2; }

  // Adjusted Rand Index over the items that have a label (same rule as avaliar.py).
  function ari(classes, clusters) {
    var cls = [], clu = [];
    classes.forEach(function (c, i) { if (c !== null && c !== undefined) { cls.push(c); clu.push(clusters[i]); } });
    var n = cls.length;
    if (n < 2) return NaN;
    var table = {}, a = {}, b = {};
    for (var i = 0; i < n; i++) {
      var key = cls[i] + '\u0000' + clu[i];
      table[key] = (table[key] || 0) + 1;
      a[cls[i]] = (a[cls[i]] || 0) + 1;
      b[clu[i]] = (b[clu[i]] || 0) + 1;
    }
    var sumIJ = 0, sumA = 0, sumB = 0, x;
    for (x in table) sumIJ += comb2(table[x]);
    for (x in a) sumA += comb2(a[x]);
    for (x in b) sumB += comb2(b[x]);
    var expected = sumA * sumB / comb2(n), max = (sumA + sumB) / 2;
    if (max === expected) return 1;
    return (sumIJ - expected) / (max - expected);
  }

  // ---------------------------------------------------------------- helpers
  // mulberry32: small seeded generator, so a given seed always gives the same run
  function rng(seed) {
    var a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      var t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function dist2(a, b) {
    var s = 0;
    for (var i = 0; i < a.length; i++) { var d = a[i] - b[i]; s += d * d; }
    return s;
  }

  // Interseção de histogramas from meshclust.py: sum(min(a, b)), between 0 and 1.
  function similarity(a, b) {
    var s = 0;
    for (var i = 0; i < a.length; i++) s += a[i] < b[i] ? a[i] : b[i];
    return s;
  }

  // First two principal components (power iteration with deflation).
  // Returns a function that projects any vector of the same space, so centroids
  // can be drawn in the same picture as the sequences.
  function pca2(X) {
    var n = X.length, d = X[0].length, mean = new Float64Array(d), i, j;
    for (i = 0; i < n; i++) for (j = 0; j < d; j++) mean[j] += X[i][j] / n;
    var C = X.map(function (x) { var c = new Float64Array(d); for (var j = 0; j < d; j++) c[j] = x[j] - mean[j]; return c; });
    var comps = [];
    for (var comp = 0; comp < 2; comp++) {
      var v = new Float64Array(d);
      for (j = 0; j < d; j++) v[j] = Math.sin(j * 12.9898 + comp * 78.233) + 0.5; // deterministic start
      for (var it = 0; it < 200; it++) {
        var w = new Float64Array(d);
        for (i = 0; i < n; i++) {
          var dot = 0;
          for (j = 0; j < d; j++) dot += C[i][j] * v[j];
          for (j = 0; j < d; j++) w[j] += dot * C[i][j];
        }
        comps.forEach(function (u) { // remove what the previous component already explains
          var p = 0; for (var j = 0; j < d; j++) p += w[j] * u[j];
          for (j = 0; j < d; j++) w[j] -= p * u[j];
        });
        var norm = 0; for (j = 0; j < d; j++) norm += w[j] * w[j];
        norm = Math.sqrt(norm) || 1;
        for (j = 0; j < d; j++) v[j] = w[j] / norm;
      }
      // fix the sign so the picture does not flip between runs
      var big = 0; for (j = 0; j < d; j++) if (Math.abs(v[j]) > Math.abs(big)) big = v[j];
      if (big < 0) for (j = 0; j < d; j++) v[j] = -v[j];
      comps.push(v);
    }
    return function (x) {
      var p = [0, 0];
      for (var c = 0; c < 2; c++) for (var j = 0; j < d; j++) p[c] += (x[j] - mean[j]) * comps[c][j];
      return p;
    };
  }

  var api = {
    parseFasta: parseFasta, kmerVector: kmerVector, kmerName: kmerName,
    labelGenotype: labelGenotype, labelRegion: labelRegion, ari: ari,
    rng: rng, dist2: dist2, similarity: similarity, pca2: pca2
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.SeqVec = api;
})(this);
