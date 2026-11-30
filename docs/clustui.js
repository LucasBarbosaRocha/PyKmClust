/*
  Shared page code of the PyKmClust and PyMeShClust demos: language toggle,
  event player, terminal, k-mer heatmap, PCA scatter plot and cluster table.
  Each page's app.js builds its own list of events and texts on top of this.
*/
(function (root) {
  'use strict';

  var SVGNS = 'http://www.w3.org/2000/svg';
  var $ = function (id) { return document.getElementById(id); };
  var SPEEDS = [0.25, 0.5, 0.75, 1, 2, 4, 10];

  // categorical colours for clusters; past the tenth they repeat in a lighter tone
  var COLORS = ['#2f7d55', '#c07a12', '#2f6fb0', '#b8433a', '#7a4fb0', '#1f8a8a', '#a0527a', '#6b7d2a', '#5a6470', '#d0461e'];
  function color(c) {
    if (c < 0 || c === null || c === undefined) return 'var(--muted)';
    var base = COLORS[c % COLORS.length];
    return c < COLORS.length ? base : 'color-mix(in srgb, ' + base + ' 55%, var(--surface))';
  }
  var SHAPES = ['circle', 'square', 'triangle', 'diamond'];

  function el(tag, attrs, parent) {
    var e = document.createElementNS(SVGNS, tag);
    if (attrs) for (var a in attrs) e.setAttribute(a, attrs[a]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function esc(x) {
    return String(x).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; });
  }
  function shortName(name) { return String(name).split(/\s+/)[0]; }

  // ---------------------------------------------------------------- i18n
  function I18n(TEXT, PT_STATIC) {
    var self = this;
    this.lang = 'en';
    this.TEXT = TEXT;
    this.nodes = Array.prototype.slice.call(document.querySelectorAll('[data-i18n]'));
    this.en = this.nodes.map(function (n) { return n.innerHTML; });
    this.t = function (key, vars, raw) {
      var s = TEXT[self.lang][key];
      if (s === undefined) return key;
      return s.replace(/\{(\w+)\}/g, function (_, k) {
        if (!vars || !(k in vars)) return '';
        return raw && raw.indexOf(k) !== -1 ? vars[k] : esc(vars[k]);
      });
    };
    this.apply = function (lang) {
      self.lang = lang;
      self.nodes.forEach(function (node, i) {
        var key = node.getAttribute('data-i18n');
        node.innerHTML = lang === 'pt' && PT_STATIC[key] ? PT_STATIC[key] : self.en[i];
      });
      var T = TEXT[lang];
      document.documentElement.lang = lang === 'pt' ? 'pt-BR' : 'en';
      document.title = T.docTitle;
      var btn = $('lang-toggle');
      btn.textContent = T.toggle;
      btn.setAttribute('lang', T.toggleLang);
      btn.setAttribute('aria-label', T.toggleLabel);
      try { history.replaceState(null, '', lang === 'pt' ? '?lang=pt' : location.pathname); } catch (e) { /* file:// */ }
    };
    this.initial = function () {
      var p = new URLSearchParams(location.search).get('lang');
      return p === 'pt' || (!p && /^pt/i.test(navigator.language || '')) ? 'pt' : 'en';
    };
  }

  // ---------------------------------------------------------------- player
  function Player(opts) {
    var self = this;
    this.events = []; this.idx = 0; this.playing = false;
    var acc = 0, lastTs = 0, stage = null;
    var stagesEl = $('stages');

    function setStage(s) {
      var at = opts.stages.indexOf(s);
      Array.prototype.forEach.call(stagesEl.children, function (li, i) {
        li.classList.toggle('active', i === at);
        li.classList.toggle('done', i < at);
      });
    }
    this.load = function (events) {
      self.pause();
      self.events = events; self.idx = 0; acc = 0; stage = null;
      setStage(null);
      self.update();
    };
    this.next = function (fast) {
      if (self.idx >= self.events.length) return;
      var e = self.events[self.idx++];
      if (stage !== e.stage) { stage = e.stage; setStage(stage); }
      e.run(fast);
      if (self.idx >= self.events.length) {
        Array.prototype.forEach.call(stagesEl.children, function (li) { li.classList.add('done'); li.classList.remove('active'); });
        self.pause();
      }
    };
    function frame(ts) {
      if (!self.playing) return;
      var dt = lastTs ? Math.min((ts - lastTs) / 1000, 0.1) : 0;
      lastTs = ts;
      if (self.idx < self.events.length) acc += dt * opts.rate(self.events[self.idx].stage) * SPEEDS[+$('speed').value];
      var budget = 200;
      while (acc >= 1 && self.idx < self.events.length && budget-- > 0) {
        var before = self.events[self.idx].stage;
        self.next(acc >= 2);
        acc -= 1;
        if (self.idx < self.events.length && self.events[self.idx].stage !== before) { acc = 0; break; }
      }
      if (self.playing) requestAnimationFrame(frame);
    }
    this.play = function () {
      if (self.idx >= self.events.length) opts.restart();
      self.playing = true; lastTs = 0; acc = 1;
      self.update();
      requestAnimationFrame(frame);
    };
    this.pause = function () { self.playing = false; self.update(); };
    this.skip = function () {
      if (self.idx >= self.events.length) return;
      var s = self.events[self.idx].stage;
      while (self.idx < self.events.length && self.events[self.idx].stage === s) self.next(true);
      self.update();
    };
    this.update = function () {
      var T = opts.i18n.TEXT[opts.i18n.lang];
      var end = self.idx >= self.events.length;
      $('play').textContent = self.playing ? T.pause : (end && self.events.length ? T.replay : T.play);
      $('step').disabled = end;
      $('skip').disabled = end;
    };

    $('play').addEventListener('click', function () { if (self.playing) self.pause(); else self.play(); });
    $('step').addEventListener('click', function () { self.pause(); self.next(false); self.update(); });
    $('skip').addEventListener('click', function () { self.skip(); });
    $('restart').addEventListener('click', function () { opts.restart(); });
    $('speed').addEventListener('input', function () { $('speed-out').textContent = SPEEDS[+this.value] + '×'; });
  }

  // ---------------------------------------------------------------- terminal
  function Terminal(i18n) {
    var lines = [];
    this.clear = function () { lines = []; this.render(); };
    this.push = function (line) { lines.push(line); this.render(); };
    this.render = function () {
      var html = lines.map(function (l) {
        var text = l.key ? i18n.t(l.key, l.vars) : esc(l.text);
        if (l.cls === 'cmd') return '<span class="prompt">$</span> ' + text;
        return '<span class="' + l.cls + '">' + text + '</span>';
      }).join('\n');
      var term = $('terminal');
      term.innerHTML = html + (html ? '\n' : '') + '<span class="prompt">$</span> <span class="cursor"></span>';
      term.scrollTop = term.scrollHeight;
    };
  }

  // ---------------------------------------------------------------- heatmap of k-mer vectors
  function Heatmap(svg, X, names, k) {
    svg.textContent = '';
    var n = X.length, d = X[0].length;
    var avail = Math.max(svg.parentNode.clientWidth, 320);
    var left = 104, cw = Math.max(1.5, Math.min(12, (avail - left - 8) / d)), rh = Math.max(9, Math.min(16, 220 / n));
    var top = 4, W = left + d * cw + 4, H = top + n * rh + 18;
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
    svg.setAttribute('width', W);
    svg.setAttribute('height', H);
    var max = 0;
    X.forEach(function (x) { for (var j = 0; j < d; j++) if (x[j] > max) max = x[j]; });
    var rows = X.map(function (x, i) {
      var g = el('g', { 'class': 'hrow hidden', transform: 'translate(0,' + (top + i * rh) + ')' }, svg);
      var band = el('rect', { 'class': 'band', x: left - 6, y: 1, width: 4, height: rh - 2, rx: 1 }, g);
      var lab = el('text', { 'class': 'hlab', x: left - 10, y: rh / 2 }, g);
      lab.textContent = shortName(names[i]);
      for (var j = 0; j < d; j++) {
        if (!x[j]) continue;
        var r = el('rect', { 'class': 'hcell', x: left + j * cw, y: 0.5, width: Math.max(cw - (cw > 3 ? 0.5 : 0), 0.8), height: rh - 1 }, g);
        r.style.opacity = Math.min(1, 0.08 + 0.92 * Math.sqrt(x[j] / max));
      }
      return { g: g, band: band };
    });
    // a few k-mer names along the bottom
    var every = Math.max(1, Math.ceil(36 / cw));
    for (var j = 0; j < d; j += every) {
      var tx = el('text', { 'class': 'hax', x: left + j * cw + cw / 2, y: top + n * rh + 12 }, svg);
      tx.textContent = SeqVec.kmerName(j, k);
    }
    this.show = function (i) { rows[i].g.classList.remove('hidden'); rows[i].g.classList.add('appear'); };
    this.showAll = function () { rows.forEach(function (r) { r.g.classList.remove('hidden'); }); };
    this.mark = function (i, on) { rows[i].g.classList.toggle('mark', !!on); };
    this.setClusters = function (labels) {
      rows.forEach(function (r, i) { r.band.style.fill = labels && labels[i] >= 0 ? color(labels[i]) : 'transparent'; });
    };
    // move rows so members of a cluster sit together
    this.order = function (labels) {
      var order = labels.map(function (_, i) { return i; }).sort(function (a, b) { return labels[a] - labels[b] || a - b; });
      order.forEach(function (i, pos) { rows[i].g.setAttribute('transform', 'translate(0,' + (top + pos * rh) + ')'); });
    };
    this.reset = function () { rows.forEach(function (r, i) { r.g.setAttribute('transform', 'translate(0,' + (top + i * rh) + ')'); }); };
  }

  // ---------------------------------------------------------------- PCA scatter
  function Scatter(svg, X, names, shapeOf) {
    svg.textContent = '';
    var project = SeqVec.pca2(X);
    var raw = X.map(project);
    var minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    raw.forEach(function (p) { minX = Math.min(minX, p[0]); maxX = Math.max(maxX, p[0]); minY = Math.min(minY, p[1]); maxY = Math.max(maxY, p[1]); });
    var W = 560, H = 380, pad = 26;
    var sx = (W - 2 * pad) / ((maxX - minX) || 1), sy = (H - 2 * pad) / ((maxY - minY) || 1);
    var toXY = function (p) { return [pad + (p[0] - minX) * sx, H - pad - (p[1] - minY) * sy]; };
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
    el('text', { 'class': 'axlab', x: W - 4, y: H - 6, 'text-anchor': 'end' }, svg).textContent = 'PC1 →';
    el('text', { 'class': 'axlab', x: 6, y: 12 }, svg).textContent = '↑ PC2';
    var gLinks = el('g', null, svg), gPts = el('g', null, svg), gCent = el('g', null, svg), gTop = el('g', null, svg);
    var pos = raw.map(toXY);

    function shapePath(kind, r) {
      if (kind === 'square') return 'M' + -r + ',' + -r + 'h' + 2 * r + 'v' + 2 * r + 'h' + -2 * r + 'z';
      if (kind === 'triangle') return 'M0,' + (-r * 1.2) + 'L' + r * 1.1 + ',' + r * 0.8 + 'L' + -r * 1.1 + ',' + r * 0.8 + 'z';
      if (kind === 'diamond') return 'M0,' + (-r * 1.3) + 'L' + r * 1.1 + ',0L0,' + r * 1.3 + 'L' + -r * 1.1 + ',0z';
      return 'M' + -r + ',0a' + r + ',' + r + ' 0 1,0 ' + 2 * r + ',0a' + r + ',' + r + ' 0 1,0 ' + -2 * r + ',0';
    }
    var pts = pos.map(function (p, i) {
      var g = el('g', { 'class': 'pt hidden', transform: 'translate(' + p[0].toFixed(1) + ',' + p[1].toFixed(1) + ')' }, gPts);
      var halo = el('circle', { 'class': 'halo', r: 13 }, g);
      var sh = el('path', { 'class': 'shape', d: shapePath(SHAPES[shapeOf(i)] || 'circle', 6) }, g);
      var tl = el('title', null, g); tl.textContent = names[i];
      return { g: g, sh: sh, halo: halo };
    });
    var links = [];
    var cents = [];

    this.pos = pos;
    this.project = function (v) { return toXY(project(v)); };
    this.show = function (i) { pts[i].g.classList.remove('hidden'); pts[i].g.classList.add('appear'); };
    this.showAll = function () { pts.forEach(function (p) { p.g.classList.remove('hidden'); }); };
    this.colors = function (labels) {
      pts.forEach(function (p, i) { p.sh.style.fill = labels && labels[i] >= 0 ? color(labels[i]) : 'var(--surface)'; });
    };
    this.halo = function (list, cls) {
      pts.forEach(function (p, i) { p.g.classList.toggle(cls || 'hl', list.indexOf(i) !== -1); });
    };
    this.clearHalos = function () { pts.forEach(function (p) { p.g.classList.remove('hl', 'center', 'pick', 'join', 'dim'); }); };
    this.classOn = function (i, cls, on) { pts[i].g.classList.toggle(cls, !!on); };
    // segments from each point to a target position, coloured by cluster
    this.links = function (pairs) {
      gLinks.textContent = '';
      links = pairs.map(function (pr) {
        var a = pos[pr.i], b = pr.to;
        return el('line', { 'class': 'link', x1: a[0], y1: a[1], x2: b[0], y2: b[1], style: 'stroke:' + color(pr.c) }, gLinks);
      });
    };
    // centroids drawn as crossed squares; positions animate with CSS transitions
    this.centroids = function (list) {
      while (cents.length > list.length) gCent.removeChild(cents.pop());
      list.forEach(function (c, i) {
        var g = cents[i];
        if (!g) {
          g = el('g', { 'class': 'cent' }, gCent);
          el('path', { d: 'M-8,-8h16v16h-16z', 'class': 'cbox' }, g);
          el('path', { d: 'M-5,0h10M0,-5v10', 'class': 'cx' }, g);
          cents.push(g);
        }
        g.style.transform = 'translate(' + c.xy[0].toFixed(1) + 'px,' + c.xy[1].toFixed(1) + 'px)';
        g.firstChild.style.fill = color(c.c);
      });
    };
    this.arrow = function (from, to, c) {
      gTop.textContent = '';
      if (!from) return;
      el('line', { 'class': 'shift', x1: from[0], y1: from[1], x2: to[0], y2: to[1], style: 'stroke:' + color(c) }, gTop);
      el('circle', { 'class': 'meanpt', cx: from[0], cy: from[1], r: 4, style: 'fill:' + color(c) }, gTop);
    };
  }

  // ---------------------------------------------------------------- cluster table
  function clusterTable(container, labels, reps, names, lens, labelFn, i18n) {
    container.textContent = '';
    var C = Math.max.apply(null, labels.concat([-1])) + 1;
    for (var c = 0; c < C; c++) {
      var members = [];
      labels.forEach(function (l, i) { if (l === c) members.push(i); });
      if (!members.length) continue;
      var box = document.createElement('div');
      box.className = 'cluster';
      box.style.setProperty('--cc', color(c));
      var h = document.createElement('h3');
      h.innerHTML = '<i></i>' + esc(i18n.t('clusterN', { c: c, n: members.length }));
      box.appendChild(h);
      var ul = document.createElement('ul');
      members.forEach(function (i) {
        var li = document.createElement('li');
        var lab = labelFn(i);
        li.innerHTML = '<code>' + esc(shortName(names[i])) + '</code> <span>' + esc(lens[i]) + 'nt</span>' +
          (lab ? ' <em>' + esc(lab) + '</em>' : '') + (i === reps[c] ? ' <b title="representative">*</b>' : '');
        ul.appendChild(li);
      });
      box.appendChild(ul);
      container.appendChild(box);
    }
  }

  function clstrLines(labels, reps, names, lens) {
    var out = [], C = Math.max.apply(null, labels.concat([-1])) + 1;
    for (var c = 0; c < C; c++) {
      var j = 0, first = true;
      labels.forEach(function (l, i) {
        if (l !== c) return;
        if (first) { out.push('>Cluster ' + c); first = false; }
        out.push(j++ + '\t' + lens[i] + 'nt, >' + names[i] + (i === reps[c] ? ' *' : ''));
      });
    }
    return out;
  }

  root.ClustUI = {
    $: $, el: el, esc: esc, color: color, shortName: shortName, SHAPES: SHAPES,
    I18n: I18n, Player: Player, Terminal: Terminal, Heatmap: Heatmap, Scatter: Scatter,
    clusterTable: clusterTable, clstrLines: clstrLines
  };
})(this);
