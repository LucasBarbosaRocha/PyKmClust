/*
  PyKmClust demo page: turns one k-means run (kmeans.js) into events and plays them.
*/
(function () {
  'use strict';
  var U = ClustUI, $ = U.$, el = U.el;

  var PT_STATIC = {
    'back': '← Lucas B. C. Rocha',
    'code': 'Código-fonte',
    'sibling': 'Projeto irmão: PyMeShClust',
    'eyebrow': 'Disciplina de Inteligência Artificial · Python + numpy · demonstração interativa',
    'title': 'Agrupando sequências de DNA com k-means, sem alinhá-las',
    'lede': 'Cada sequência vira um vetor com a frequência de cada k-mer, e o k-means divide esses vetores no número de grupos que você escolher. Esta página executa o mesmo algoritmo de <code>kmeans.py</code> (início k-means++, iterações de Lloyd, melhor de 10 execuções) nas 16 sequências do vírus da hepatite B do repositório.',
    'h-input': 'Entrada',
    'f-data': 'Sequências',
    'ds-hbv': 'hbv.fasta (16 sequências de HBV)',
    'ds-custom': 'Colar meu próprio FASTA',
    'f-kmer': 'Tamanho do k-mer',
    'f-k': 'Clusters <code>k</code>: <b class="val" id="k-out">4</b>',
    'f-label': 'Avaliar contra',
    'lb-region': 'região do genoma',
    'lb-genotype': 'genótipo',
    'run': 'Executar main.py',
    'f-fasta': 'FASTA (até 120 sequências)',
    'play': 'Executar', 'step': 'Passo', 'skip': 'Pular etapa', 'restart': 'Recomeçar', 'speed': 'Velocidade',
    'st-vec': 'Vetores de k-mers', 'st-init': 'Início k-means++', 'st-lloyd': 'Iterações de Lloyd', 'st-runs': 'Melhor de 10 execuções', 'st-done': 'Resultado',
    'h-sc': 'Sequências no espaço de k-mers',
    'sc-meta': 'projeção 2-D (PCA) dos vetores',
    'h-term': 'Terminal',
    'h-heat': 'Vetores de frequência de k-mers',
    'heat-meta': 'uma linha por sequência, uma coluna por k-mer; mais escuro = mais frequente',
    'how-sum': 'Como o k-means funciona aqui',
    'how-body': '<p>Cada sequência é cortada em k-mers sobrepostos (para k = 3: AAA, AAC, …, TTT, 64 no total) e as contagens são divididas pelo total, para que sequências longas e curtas sejam comparáveis. A distância entre duas sequências é a distância euclidiana entre os vetores.</p><ul><li><b>k-means++:</b> o primeiro centróide é uma sequência aleatória; cada próximo é sorteado com probabilidade proporcional ao quadrado da distância ao centróide mais próximo já escolhido, para que os inícios fiquem espalhados.</li><li><b>Lloyd:</b> cada sequência vai para o centróide mais próximo; cada centróide vai para a média dos seus membros; repete até nenhuma sequência mudar de cluster.</li><li><b>Melhor de 10:</b> tudo roda 10 vezes a partir de inícios diferentes e fica a execução com menor inércia (soma dos quadrados das distâncias aos centróides).</li></ul><p>A figura é uma projeção 2-D do espaço de 4<sup>k</sup> dimensões, então pontos que parecem próximos podem estar mais longe no espaço real.</p>',
    'h-in': 'Inércia',
    'ch-iter': 'por iteração da execução mostrada',
    'ch-runs': 'inércia final de cada uma das 10 execuções',
    'h-res': 'Clusters',
    'foot': 'Lucas Barbosa Carinhanha Rocha, trabalho da disciplina de Inteligência Artificial, baseado em <i>Application of k-means clustering algorithm in grouping the DNA sequences of hepatitis B virus (HBV)</i>. Esta página roda só no seu navegador; a implementação de referência é o código Python do repositório.'
  };

  var TEXT = {
    en: {
      docTitle: 'PyKmClust · k-means clustering of DNA sequences',
      toggle: 'PT', toggleLang: 'pt-BR', toggleLabel: 'Ver em português',
      play: 'Play', pause: 'Pause', replay: 'Replay',
      idle: 'Press <b>Play</b> to watch k-means run, or <b>Step</b> to go one event at a time.',
      capVec: '<code>{name}</code>: {len} bases → {n} k-mers counted, a vector of {d} frequencies.',
      capInit0: 'k-means runs 10 times from different starts; this is run {run}, the one with the lowest final inertia. First centroid: <code>{name}</code>, drawn at random.',
      capInit: 'Centroid {c}: <code>{name}</code>, drawn with probability {p}% (proportional to its squared distance to the nearest centroid).',
      capAssign: 'Iteration {it}: each sequence goes to its nearest centroid. {changed} changed cluster; inertia {inertia}.',
      capAssign0: 'Iteration {it}: each sequence goes to its nearest centroid; inertia {inertia}.',
      capConv: 'Iteration {it}: nobody changed cluster, so k-means has converged with inertia {inertia}.',
      capUpdate: 'Each centroid moves to the mean of its members (total movement {shift}).',
      capRuns: 'The 10 runs ended with inertia between {min} and {max}; run {run} is kept.',
      capDone: 'ARI {ari} against the {label}: 1 is a perfect match, around 0 is no better than chance.',
      capDoneNoLabel: 'Done: {c} clusters written in the .clstr file.',
      stSeqs: 'sequences', stDim: 'vector size (4^k)', stK: 'clusters k', stIter: 'iteration', stInertia: 'inertia', stRun: 'run shown',
      clusterN: 'Cluster {c} · {n} sequence(s)',
      ari: 'ARI vs {label}', inertiaM: 'inertia', itersM: 'iterations',
      region: 'genome region', genotype: 'genotype',
      lgCentroid: 'centroid', lgNone: 'no label',
      regions: { 'complete genome': 'complete genome', 'S gene partial': 'S gene, partial', 'P gene partial': 'P gene, partial', 'P/preS/S partial': 'P/preS/S, partial' },
      tConv: '### Convertendo sequências para vetores de k-mers.',
      errFasta: 'Give at least 2 sequences in FASTA format (up to 120).',
      errK: 'k must be between 1 and the number of sequences.'
    },
    pt: {
      docTitle: 'PyKmClust · Agrupamento de sequências de DNA com k-means',
      toggle: 'EN', toggleLang: 'en', toggleLabel: 'View in English',
      play: 'Executar', pause: 'Pausar', replay: 'Repetir',
      idle: 'Aperte <b>Executar</b> para ver o k-means rodar, ou <b>Passo</b> para avançar um evento por vez.',
      capVec: '<code>{name}</code>: {len} bases → {n} k-mers contados, um vetor de {d} frequências.',
      capInit0: 'O k-means roda 10 vezes a partir de inícios diferentes; esta é a execução {run}, a de menor inércia final. Primeiro centróide: <code>{name}</code>, sorteado.',
      capInit: 'Centróide {c}: <code>{name}</code>, sorteado com probabilidade {p}% (proporcional ao quadrado da distância ao centróide mais próximo).',
      capAssign: 'Iteração {it}: cada sequência vai para o centróide mais próximo. {changed} mudaram de cluster; inércia {inertia}.',
      capAssign0: 'Iteração {it}: cada sequência vai para o centróide mais próximo; inércia {inertia}.',
      capConv: 'Iteração {it}: ninguém mudou de cluster, então o k-means convergiu com inércia {inertia}.',
      capUpdate: 'Cada centróide vai para a média dos seus membros (deslocamento total {shift}).',
      capRuns: 'As 10 execuções terminaram com inércia entre {min} e {max}; fica a execução {run}.',
      capDone: 'ARI {ari} contra o rótulo {label}: 1 é concordância perfeita, perto de 0 é o mesmo que o acaso.',
      capDoneNoLabel: 'Pronto: {c} clusters gravados no arquivo .clstr.',
      stSeqs: 'sequências', stDim: 'tamanho do vetor (4^k)', stK: 'clusters k', stIter: 'iteração', stInertia: 'inércia', stRun: 'execução mostrada',
      clusterN: 'Cluster {c} · {n} sequência(s)',
      ari: 'ARI vs {label}', inertiaM: 'inércia', itersM: 'iterações',
      region: 'região do genoma', genotype: 'genótipo',
      lgCentroid: 'centróide', lgNone: 'sem rótulo',
      regions: { 'complete genome': 'genoma completo', 'S gene partial': 'gene S parcial', 'P gene partial': 'gene P parcial', 'P/preS/S partial': 'P/preS/S parcial' },
      tConv: '### Convertendo sequências para vetores de k-mers.',
      errFasta: 'Informe ao menos 2 sequências em formato FASTA (até 120).',
      errK: 'k deve estar entre 1 e o número de sequências.'
    }
  };

  var REGION_SHAPE = { 'complete genome': 0, 'S gene partial': 1, 'P gene partial': 2, 'P/preS/S partial': 3 };

  var i18n = new U.I18n(TEXT, PT_STATIC);
  var t = i18n.t;
  var term = new U.Terminal(i18n);
  var D = null, KM = null, best = null, heat = null, sc = null, caption = null;
  var state = { iter: 0, inertia: null, iterPts: [] };

  var player = new U.Player({
    i18n: i18n,
    stages: ['vec', 'init', 'lloyd', 'runs', 'done'],
    rate: function (s) { return { vec: Math.max(4, D.n / 6), init: 1.2, lloyd: 1.1, runs: 0.8, done: 1 }[s]; },
    restart: function () { setup(); }
  });

  function fmt(x) { return x < 0.01 ? x.toExponential(2) : x.toFixed(4); }
  function setCaption(fn) { caption = fn; $('caption').innerHTML = fn(); }

  function prep(text, k) {
    var seqs = SeqVec.parseFasta(text).filter(function (s) { return s.seq.length > 0; });
    var X = seqs.map(function (s) { return SeqVec.kmerVector(s.seq, k); });
    return {
      seqs: seqs, X: X, n: seqs.length, k: k,
      names: seqs.map(function (s) { return s.name; }),
      lens: seqs.map(function (s) { return s.seq.length; }),
      region: seqs.map(function (s) { return SeqVec.labelRegion(s.name); }),
      genotype: seqs.map(function (s) { return SeqVec.labelGenotype(s.name); })
    };
  }

  function labelOf(i) {
    var which = $('label').value;
    var v = D[which][i];
    if (!v) return '';
    return which === 'region' ? (TEXT[i18n.lang].regions[v] || v) : TEXT[i18n.lang].genotype + ' ' + v;
  }

  function legend() {
    var T = TEXT[i18n.lang], box = $('sc-legend');
    var shapes = ['M7,7m-5,0a5,5 0 1,0 10,0a5,5 0 1,0 -10,0', 'M2,2h10v10h-10z', 'M7,1.5L12.5,12H1.5z', 'M7,0.5L13,7L7,13.5L1,7z'];
    var html = '';
    Object.keys(REGION_SHAPE).forEach(function (r) {
      if (D.region.indexOf(r) === -1) return;
      html += '<span><svg viewBox="0 0 14 14"><path d="' + shapes[REGION_SHAPE[r]] + '"/></svg>' + U.esc(T.regions[r]) + '</span>';
    });
    html += '<span><svg viewBox="0 0 14 14"><path d="M2,2h10v10h-10z" style="fill:var(--ink)"/></svg>' + U.esc(T.lgCentroid) + '</span>';
    box.innerHTML = html;
  }

  function renderStats() {
    var T = TEXT[i18n.lang];
    var items = [[T.stSeqs, D.n], [T.stDim, D.X[0].length], [T.stK, KM ? best.centers.length : '–'],
      [T.stRun, best ? (best.run + 1) + ' / 10' : '–'], [T.stIter, state.iter || '–'], [T.stInertia, state.inertia === null ? '–' : fmt(state.inertia)]];
    $('stats').innerHTML = items.map(function (it) { return '<div><dt>' + U.esc(it[0]) + '</dt><dd>' + U.esc(it[1]) + '</dd></div>'; }).join('');
  }

  // ---------------------------------------------------------------- small charts
  function lineChart(svg, values, maxPoints) {
    svg.textContent = '';
    var W = 320, H = 130, l = 58, r = 8, tp = 10, b = 22;
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
    if (!values.length) return;
    var max = Math.max.apply(null, values), min = Math.min.apply(null, values);
    if (max === min) { max += max * 0.1 || 1; min -= min * 0.1; }
    var n = Math.max(maxPoints, 2);
    var x = function (i) { return l + (W - l - r) * (i / (n - 1)); };
    var y = function (v) { return tp + (H - tp - b) * (1 - (v - min) / (max - min)); };
    el('line', { 'class': 'axis', x1: l, x2: W - r, y1: H - b, y2: H - b }, svg);
    el('text', { 'class': 'lbl', x: l - 4, y: y(max) + 3, 'text-anchor': 'end' }, svg).textContent = fmt(max);
    el('text', { 'class': 'lbl', x: l - 4, y: y(min) + 3, 'text-anchor': 'end' }, svg).textContent = fmt(min);
    el('text', { 'class': 'lbl', x: l, y: H - 6 }, svg).textContent = '1';
    el('text', { 'class': 'lbl', x: W - r, y: H - 6, 'text-anchor': 'end' }, svg).textContent = String(maxPoints);
    el('polyline', { 'class': 'line', points: values.map(function (v, i) { return x(i) + ',' + y(v); }).join(' ') }, svg);
    values.forEach(function (v, i) { el('circle', { 'class': 'dot', cx: x(i), cy: y(v), r: 3 }, svg); });
  }

  function runsChart(svg, runs, bestRun, shown) {
    svg.textContent = '';
    var W = 320, H = 130, l = 8, r = 8, tp = 14, b = 22;
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
    var vals = runs.map(function (x) { return x.inertia; });
    var max = Math.max.apply(null, vals);
    var bw = (W - l - r) / runs.length;
    runs.forEach(function (run, i) {
      if (i >= shown) return;
      var h = Math.max(2, (run.inertia / max) * (H - tp - b));
      el('rect', { 'class': 'bar' + (i === bestRun ? ' best' : ''), x: l + i * bw + 3, y: H - b - h, width: bw - 6, height: h, rx: 2 }, svg);
      el('text', { 'class': 'lbl', x: l + i * bw + bw / 2, y: H - 6, 'text-anchor': 'middle' }, svg).textContent = i + 1;
      if (i === bestRun) el('text', { 'class': 'val', x: l + i * bw + bw / 2, y: H - b - h - 4 }, svg).textContent = fmt(run.inertia);
    });
  }

  // ---------------------------------------------------------------- events
  function centroidList(centers) {
    return centers.map(function (c, ci) { return { xy: sc.project(c), c: ci }; });
  }

  function buildEvents() {
    var ev = [], T = function () { return TEXT[i18n.lang]; };
    var counted = D.seqs.map(function (s, i) { return Math.max(0, s.seq.length - D.k + 1); });

    D.seqs.forEach(function (s, i) {
      ev.push({ stage: 'vec', run: function () {
        if (i === 0) term.push({ cls: 'out', key: 'tConv' });
        heat.show(i); sc.show(i);
        if (i > 0) heat.mark(i - 1, false);
        heat.mark(i, true);
        sc.clearHalos(); sc.classOn(i, 'hl', true);
        if (i === D.n - 1) {
          var mb = (D.n * D.X[0].length * 4 / 1048576).toFixed(2);
          term.push({ cls: 'out', text: '==> ' + D.n + ' sequências convertidas (' + mb + ' MB).' });
        }
        setCaption(function () { return t('capVec', { name: U.shortName(s.name), len: s.seq.length, n: counted[i], d: D.X[0].length }); });
      } });
    });

    // k-means++ picks of the run that is shown
    best.init.picks.forEach(function (pk, c) {
      ev.push({ stage: 'init', run: function () {
        if (c === 0) {
          heat.mark(D.n - 1, false);
          term.push({ cls: 'out', text: '### Rodando k-means com k=' + best.centers.length + '.' });
        }
        sc.clearHalos();
        sc.classOn(pk.index, 'pick', true);
        var cs = best.init.centers.slice(0, c + 1);
        sc.centroids(centroidList(cs));
        var p = pk.probs ? (pk.probs[pk.index] * 100).toFixed(1) : null;
        setCaption(function () {
          return c === 0 ? t('capInit0', { run: best.run + 1, name: U.shortName(D.names[pk.index]) })
            : t('capInit', { c: c, name: U.shortName(D.names[pk.index]), p: p });
        });
        renderStats();
      } });
    });

    var iter = 0, maxIter = best.history.filter(function (h) { return h.type === 'assign'; }).length;
    best.history.forEach(function (h, hi) {
      if (h.type === 'assign') iter++;
      var it = iter;
      ev.push({ stage: 'lloyd', run: function () {
        sc.clearHalos();
        if (h.type === 'assign') {
          state.iter = it; state.inertia = h.inertia;
          state.iterPts = state.iterPts.slice(0, it - 1).concat([h.inertia]);
          sc.colors(h.labels);
          heat.setClusters(h.labels);
          sc.centroids(centroidList(h.centers));
          sc.links(h.labels.map(function (c, i) { return { i: i, to: sc.project(h.centers[c]), c: c }; }));
          lineChart($('ch-iter'), state.iterPts, maxIter);
          var last = hi === best.history.length - 1;
          setCaption(function () {
            if (last && it > 1) return t('capConv', { it: it, inertia: fmt(h.inertia) });
            return it === 1 ? t('capAssign0', { it: it, inertia: fmt(h.inertia) })
              : t('capAssign', { it: it, changed: h.changed, inertia: fmt(h.inertia) });
          });
        } else {
          var labels = best.history[hi - 1].labels;
          sc.centroids(centroidList(h.centers));
          sc.links(labels.map(function (c, i) { return { i: i, to: sc.project(h.centers[c]), c: c }; }));
          setCaption(function () { return t('capUpdate', { shift: fmt(h.shift) }); });
        }
        renderStats();
      } });
    });

    ev.push({ stage: 'runs', run: function () {
      runsChart($('ch-runs'), KM.runs, best.run, KM.runs.length);
      var vals = KM.runs.map(function (r) { return r.inertia; });
      term.push({ cls: 'out', text: '==> Convergiu em ' + best.iterations + ' iterações, inércia ' + best.inertia.toFixed(6) + '.' });
      setCaption(function () {
        return t('capRuns', { min: fmt(Math.min.apply(null, vals)), max: fmt(Math.max.apply(null, vals)), run: best.run + 1 });
      });
    } });

    ev.push({ stage: 'done', run: function () {
      var reps = KMeans.representatives(D.X, best.labels, best.centers);
      sc.colors(best.labels);
      sc.centroids(centroidList(best.centers));
      sc.links(best.labels.map(function (c, i) { return { i: i, to: sc.project(best.centers[c]), c: c }; }));
      heat.setClusters(best.labels);
      heat.order(best.labels);
      var out = 'outputk' + best.centers.length + '.clstr';
      term.push({ cls: 'out', text: '### Escrevendo no arquivo de saída.' });
      term.push({ cls: 'out', text: '==> ' + out + ' criado!' });
      term.push({ cls: 'cmd', text: 'cat ' + out });
      U.clstrLines(best.labels, reps, D.names, D.lens).forEach(function (line) { term.push({ cls: line.charAt(0) === '>' ? 'hl' : 'out', text: line }); });
      state.reps = reps;
      renderResult();
      setCaption(function () {
        var which = $('label').value, a = SeqVec.ari(D[which], best.labels);
        return isNaN(a) ? t('capDoneNoLabel', { c: best.centers.length }) : t('capDone', { ari: a.toFixed(3), label: TEXT[i18n.lang][which] });
      });
    } });
    return ev;
  }

  function renderResult() {
    if (!state.reps) { $('metrics').textContent = ''; $('clusters').textContent = ''; return; }
    var T = TEXT[i18n.lang];
    var items = [];
    ['region', 'genotype'].forEach(function (w) {
      var a = SeqVec.ari(D[w], best.labels);
      if (!isNaN(a)) items.push([t('ari', { label: T[w] }), a.toFixed(3)]);
    });
    items.push([T.inertiaM, fmt(best.inertia)], [T.itersM, best.iterations]);
    $('metrics').innerHTML = items.map(function (it) { return '<div><dt>' + U.esc(it[0]) + '</dt><dd>' + U.esc(it[1]) + '</dd></div>'; }).join('');
    U.clusterTable($('clusters'), best.labels, state.reps, D.names, D.lens, labelOf, i18n);
  }

  // ---------------------------------------------------------------- setup
  function readInputs() {
    var text = $('dataset').value === 'hbv' ? window.HBV_FASTA : $('fasta').value;
    var n = SeqVec.parseFasta(text).filter(function (s) { return s.seq.length; }).length;
    if (n < 2 || n > 120) return { error: t('errFasta') };
    var k = +$('k').value;
    if (k < 1 || k > n) return { error: t('errK') };
    return { text: text, kmer: +$('kmer').value, k: k };
  }

  var input = null;
  function compute() {
    var inp = readInputs();
    if (inp.error) { $('error').innerHTML = inp.error; $('error').hidden = false; return false; }
    $('error').hidden = true;
    input = inp;
    D = prep(inp.text, inp.kmer);
    KM = KMeans.kmeans(D.X, inp.k, { nInit: 10, seed: 0 });
    best = KM.best;
    return true;
  }

  function setup() {
    state = { iter: 0, inertia: null, iterPts: [], reps: null };
    term.clear();
    heat = new U.Heatmap($('heat'), D.X, D.names, D.k);
    sc = new U.Scatter($('scatter'), D.X, D.names, function (i) { var r = D.region[i]; return r ? REGION_SHAPE[r] : 0; });
    sc.colors(null);
    $('ch-iter').textContent = ''; $('ch-runs').textContent = '';
    legend();
    renderResult();
    var file = $('dataset').value === 'hbv' ? 'hbv.fasta' : 'sequencias.fasta';
    term.push({ cls: 'cmd', text: 'python3 main.py ' + file + ' -k ' + input.k + (input.kmer !== 3 ? ' --kmer ' + input.kmer : '') });
    player.load(buildEvents());
    renderStats();
    setCaption(function () { return t('idle'); });
  }

  function run(autoplay) {
    if (!compute()) return;
    setup();
    if (autoplay) player.play();
  }

  function updateKMax() {
    var text = $('dataset').value === 'hbv' ? window.HBV_FASTA : $('fasta').value;
    var n = SeqVec.parseFasta(text).length;
    $('k').max = Math.max(1, Math.min(10, n));
  }

  function applyLang(lang) {
    i18n.apply(lang);
    $('k-out').textContent = $('k').value; // the label was re-rendered
    if (D) {
      term.render(); renderStats(); legend(); renderResult();
      if (caption) $('caption').innerHTML = caption();
    }
    player.update();
  }

  // ---------------------------------------------------------------- wiring
  $('lang-toggle').addEventListener('click', function () { applyLang(i18n.lang === 'en' ? 'pt' : 'en'); });
  $('k').addEventListener('input', function () { $('k-out').textContent = this.value; });
  $('dataset').addEventListener('change', function () {
    $('fasta-wrap').hidden = this.value !== 'custom';
    if (this.value === 'custom' && !$('fasta').value) $('fasta').value = window.HBV_FASTA.split('\n').slice(0, 12).join('\n');
    updateKMax();
  });
  $('fasta').addEventListener('input', updateKMax);
  $('run').addEventListener('click', function () { run(true); });
  $('label').addEventListener('change', function () { renderResult(); if (caption) $('caption').innerHTML = caption(); });

  applyLang(i18n.initial());
  updateKMax();
  run(false);
  var reduce = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  if (!reduce) setTimeout(function () { player.play(); }, 700);
})();
