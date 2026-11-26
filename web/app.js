/* app.js - controls, requests to the engine and drawing. */
'use strict';

const C = { tx: '#338ced', rx: '#e76624', noisy: '#00a888', warm: '#d28e05' };
const $ = id => document.getElementById(id);
const DEG = Math.PI / 180;

/* ------------------------------------------------------------ controls */

const GROUPS = [
  { title: 'Agua', items: [
    { id: 'water', type: 'select', label: 'Tipo de agua', options: [], def: 'coastal', mc: true },
    { id: 'a', label: 'Absorción a', unit: '1/m', min: 0.01, max: 1, log: true, def: 0.179, mc: true },
    { id: 'b', label: 'Dispersión b', unit: '1/m', min: 0.001, max: 3, log: true, def: 0.219, mc: true },
    { id: 'phase', type: 'select', label: 'Forma de la dispersión', def: 'ff', mc: true, options: [
      ['ff', 'Fournier–Forand (la más realista)'], ['tthg', 'Henyey–Greenstein de dos términos'], ['hg', 'Henyey–Greenstein']] },
    { id: 'g', label: 'Asimetría g', unit: '', min: 0.5, max: 0.99, def: 0.93, mc: true, when: v => v.phase === 'hg' },
  ] },
  { title: 'Enlace', items: [
    { id: 'range', label: 'Distancia', unit: 'm', min: 1, max: 100, log: true, def: 10, mc: true },
    { id: 'source', type: 'select', label: 'Fuente', def: 'laser', mc: true, options: [['laser', 'Láser'], ['led', 'LED']] },
    { id: 'div', label: 'Divergencia del láser', unit: 'mrad', min: 0.1, max: 50, log: true, def: 1.5, mc: true, when: v => v.source === 'laser' },
    { id: 'led', label: 'Semiángulo del LED', unit: '°', min: 5, max: 60, def: 15, mc: true, when: v => v.source === 'led' },
    { id: 'rxd', label: 'Abertura del receptor', unit: 'cm', min: 1, max: 50, log: true, def: 5, mc: true },
    { id: 'fov', label: 'Campo de visión', unit: '°', min: 2, max: 180, def: 180, mc: true },
    { id: 'offset', label: 'Desalineación', unit: 'cm', min: 0, max: 100, def: 0, mc: true },
  ] },
  { title: 'Transmisor', items: [
    { id: 'ptx', label: 'Potencia óptica media', unit: 'mW', min: 0.1, max: 5000, log: true, def: 50 },
    { id: 'bitrate', label: 'Velocidad', unit: 'bit/s', si: true, min: 1e6, max: 1e10, log: true, def: 1e9 },
    { id: 'mod', type: 'select', label: 'Modulación', def: 'ook', options: [['ook', 'OOK (2 niveles)'], ['pam4', 'PAM-4 (4 niveles)']] },
    { id: 'pattern', type: 'select', label: 'Qué se envía', def: 'random', options: [['random', 'Datos aleatorios'], ['pulse', 'Un pulso aislado']] },
    { id: 'txsat', type: 'select', label: 'Saturación del emisor', def: '0', options: [['0', 'Ninguna (lineal)'], ['1.6', 'Suave'], ['1.1', 'Fuerte']] },
  ] },
  { title: 'Receptor', items: [
    { id: 'det', type: 'select', label: 'Detector', options: [], def: 'apd' },
    { id: 'rxsat', type: 'check', label: 'El detector se satura', def: false },
    { id: 'pbg', label: 'Luz de fondo (sol)', unit: 'W', si: true, min: 1e-9, max: 1e-3, log: true, zero: true, def: 0 },
  ] },
  { title: 'Turbulencia y burbujas', items: [
    { id: 'fading', type: 'select', label: 'Modelo', def: 'none', options: [
      ['none', 'Agua en calma'], ['ln', 'Turbulencia débil (lognormal)'], ['gg', 'Turbulencia fuerte (Gamma–Gamma)'], ['egg', 'Burbujas (EGG)']] },
    { id: 'si', label: 'Índice de centelleo', unit: '', min: 0.01, max: 1.5, log: true, def: 0.1, when: v => v.fading === 'ln' },
    { id: 'gga', label: 'α (remolinos grandes)', unit: '', min: 0.5, max: 20, log: true, def: 4, when: v => v.fading === 'gg' },
    { id: 'ggb', label: 'β (remolinos pequeños)', unit: '', min: 0.5, max: 20, log: true, def: 2, when: v => v.fading === 'gg' },
    { id: 'eggw', label: 'Peso de las burbujas', unit: '', min: 0, max: 0.9, def: 0.213, when: v => v.fading === 'egg' },
    { id: 'animate', type: 'button', label: '▶ Animar el desvanecimiento', when: v => v.fading !== 'none' },
  ] },
  { title: 'Simulación', items: [
    { id: 'photons', label: 'Fotones', unit: '', si: true, min: 1e5, max: 1e7, log: true, def: 2e6, mc: true },
  ] },
];

const SCENARIOS = [
  { name: 'Costera · 10 m', set: {} },
  { name: 'Puerto turbio · 8 m', set: { water: 'harbor', range: 8, rxd: 20, ptx: 200, photons: 4e6 } },
  { name: 'Pulso en agua turbia', set: { water: 'harbor', range: 10, rxd: 20, ptx: 2000, bitrate: 5e8, pattern: 'pulse', photons: 4e6 } },
  { name: 'Océano claro · 50 m', set: { water: 'clear', range: 50, rxd: 10, ptx: 500 } },
  { name: 'Burbujas', set: { fading: 'egg', ptx: 0.25, range: 12 } },
  { name: 'Detector saturado', set: { water: 'pure', range: 60, det: 'sipm', rxsat: true, ptx: 1, bitrate: 1e8 } },
];

const ITEMS = {};
const V = {};
let META = null;

function sliderToValue(it, pos) {
  const t = pos / 1000;
  if (it.zero && pos === 0) return 0;
  if (it.log) return it.min * Math.pow(it.max / it.min, t);
  return it.min + t * (it.max - it.min);
}

function valueToSlider(it, v) {
  if (it.zero && v <= 0) return 0;
  const t = it.log ? Math.log(v / it.min) / Math.log(it.max / it.min) : (v - it.min) / (it.max - it.min);
  return Math.round(Math.max(0, Math.min(1, t)) * 1000);
}

function showValue(it) {
  const v = V[it.id];
  if (it.zero && v === 0) return 'ninguna';
  if (it.si) return fmtSI(v, it.unit, 2);
  return trimNum(v, 3) + (it.unit ? ' ' + it.unit : '');
}

function buildControls() {
  const root = $('controls');
  for (const g of GROUPS) {
    const fs = document.createElement('fieldset');
    fs.innerHTML = `<legend>${g.title}</legend>`;
    for (const it of g.items) {
      ITEMS[it.id] = it;
      const div = document.createElement('div');
      div.className = 'ctl' + (it.type === 'check' ? ' check' : '');
      it.el = div;
      if (it.type === 'select') {
        V[it.id] = it.def;
        div.innerHTML = `<label for="c-${it.id}">${it.label}</label><select id="c-${it.id}">` +
          it.options.map(([v, l]) => `<option value="${v}">${l}</option>`).join('') + '</select>';
        it.input = div.querySelector('select');
        it.input.value = it.def;
        it.input.addEventListener('change', () => { V[it.id] = it.input.value; changed(it); });
      } else if (it.type === 'check') {
        V[it.id] = it.def;
        div.innerHTML = `<label><input type="checkbox" id="c-${it.id}"> ${it.label}</label>`;
        it.input = div.querySelector('input');
        it.input.addEventListener('change', () => { V[it.id] = it.input.checked; changed(it); });
      } else if (it.type === 'button') {
        div.innerHTML = `<button id="c-${it.id}" style="width:100%">${it.label}</button>`;
        it.input = div.querySelector('button');
        it.input.addEventListener('click', toggleAnimation);
      } else {
        V[it.id] = it.def;
        div.innerHTML = `<label for="c-${it.id}"><span>${it.label}</span><output></output></label>` +
          `<input type="range" id="c-${it.id}" min="0" max="1000" step="1">`;
        it.input = div.querySelector('input');
        it.out = div.querySelector('output');
        it.input.value = valueToSlider(it, it.def);
        it.out.textContent = showValue(it);
        it.input.addEventListener('input', () => {
          V[it.id] = sliderToValue(it, +it.input.value);
          it.out.textContent = showValue(it);
          changed(it);
        });
      }
      fs.appendChild(div);
    }
    root.appendChild(fs);
  }
  const sc = $('scenarios');
  SCENARIOS.forEach((s, i) => {
    const b = document.createElement('button');
    b.textContent = s.name;
    b.addEventListener('click', () => applyScenario(i));
    sc.appendChild(b);
    s.btn = b;
  });
}

function setValue(id, v) {
  const it = ITEMS[id];
  V[id] = v;
  if (it.type === 'select') it.input.value = v;
  else if (it.type === 'check') it.input.checked = v;
  else { it.input.value = valueToSlider(it, v); it.out.textContent = showValue(it); }
}

function applyWater() {
  const w = META.waters.find(x => x.id === V.water);
  if (w) { setValue('a', w.a); setValue('b', w.b); }
}

function refreshVisibility() {
  for (const id in ITEMS) {
    const it = ITEMS[id];
    if (it.when) it.el.hidden = !it.when(V);
  }
}

function applyScenario(i) {
  stopAnimation();
  for (const id in ITEMS) if (ITEMS[id].def !== undefined) setValue(id, ITEMS[id].def);
  const s = SCENARIOS[i];
  for (const k in s.set) setValue(k, s.set[k]);
  applyWater();
  SCENARIOS.forEach((x, j) => x.btn.classList.toggle('on', j === i));
  refreshVisibility();
  request('preview');
}

function changed(it) {
  SCENARIOS.forEach(x => x.btn.classList.remove('on'));
  if (it.id === 'water') applyWater();
  if (it.id === 'a' || it.id === 'b') setValue('water', 'custom');
  if (it.id === 'fading') stopAnimation();
  if (it.id === 'g' || it.id === 'phase') phaseData = null;
  refreshVisibility();
  request(it.mc ? 'preview' : 'link');
}

/* ------------------------------------------------------------ requests */

const PREVIEW_PHOTONS = 150000;
let busy = false, want = null, lastPhotons = PREVIEW_PHOTONS;
let R = null;            /* last full response */
let phaseData = null;
let anim = { on: false, idx: 0, timer: null };

function query(photons, extra) {
  const q = {
    a: V.a, b: V.b, phase: V.phase, g: V.g,
    range: V.range, source: V.source, div: V.div * 1e-3, led: V.led * DEG,
    rxr: V.rxd / 200, fov: V.fov / 2 * DEG, offset: V.offset / 100,
    photons: Math.round(photons),
    ptx: V.ptx * 1e-3, bitrate: V.bitrate, mod: V.mod, pattern: V.pattern, txsat: V.txsat,
    det: V.det, rxsat: V.rxsat ? 1 : 0, pbg: V.pbg,
    fading: V.fading, si: V.si, gga: V.gga, ggb: V.ggb, eggw: V.eggw,
  };
  Object.assign(q, extra || {});
  return Object.entries(q).map(([k, v]) => k + '=' + (typeof v === 'number' ? +v.toPrecision(6) : v)).join('&');
}

function request(stage) {
  const rank = { fade: 0, link: 1, full: 2, preview: 3 };
  if (!want || rank[stage] >= rank[want]) want = stage;
  pump();
}

async function pump() {
  if (busy) return;
  busy = true;
  while (want) {
    const stage = want;
    want = null;
    let photons = lastPhotons, extra = null;
    if (stage === 'preview') photons = Math.min(V.photons, PREVIEW_PHOTONS);
    if (stage === 'full') photons = V.photons;
    if (stage === 'fade') {
      if (!R || !R.fading || !anim.on) continue;
      anim.idx = (anim.idx + 1) % R.fading.series.length;
      extra = { fade: R.fading.series[anim.idx], lite: 1 };
    }
    const qs = query(photons, extra);
    if (stage !== 'fade') $('status').innerHTML = stage === 'preview' ? 'Calculando una vista rápida…' : 'Calculando…';
    try {
      const res = await fetch('/api/simulate?' + qs);
      const data = await res.json();
      if (data.error) throw new Error(data.error);
      if (stage === 'fade') {
        if (anim.on && !want) { R.link = data.link; renderLink(); renderTiles(); renderExtra(); }
      } else {
        lastPhotons = photons;
        R = data;
        $('json-link').href = '/api/simulate?' + qs;
        renderAll();
        if (stage === 'preview' && !want && V.photons > photons) want = 'full';
      }
    } catch (e) {
      $('status').textContent = 'No hay respuesta del motor (' + e.message + '). ¿Sigue abierto «uwoc serve»?';
      stopAnimation();
    }
  }
  busy = false;
}

function toggleAnimation() {
  if (anim.on) { stopAnimation(); request('link'); return; }
  anim.on = true;
  ITEMS.animate.input.textContent = '■ Detener';
  anim.timer = setInterval(() => request('fade'), 170);
}

function stopAnimation() {
  anim.on = false;
  clearInterval(anim.timer);
  if (ITEMS.animate) ITEMS.animate.input.textContent = '▶ Animar el desvanecimiento';
}

/* ------------------------------------------------------------- drawing */

const dB = x => 10 * Math.log10(x);

function fmtBer(x) {
  if (x === null || !isFinite(x)) return '—';
  if (x < 1e-15) return '< 10⁻¹⁵';
  return fmtExp(x);
}

function renderTiles() {
  const c = R.channel, l = R.link, w = R.water;
  const tiles = [
    ['Espesor óptico', trimNum(w.optical_depth, 3), `c·d, con c = ${trimNum(w.c, 3)} 1/m`],
    ['Pérdida del canal', c.h0 > 0 ? trimNum(-dB(c.h0), 3) + ' dB' : 'sin luz',
      c.beer_lambert > 0 ? `Beer–Lambert predice ${trimNum(-dB(c.beer_lambert), 3)} dB` : ''],
    ['Luz que llega directa', c.h0 > 0 ? trimNum(100 * c.h0_ballistic / c.h0, 3) + ' %' : '—', 'el resto llega dispersada'],
    ['Dispersión temporal', c.h0 > 0 ? fmtSI(c.tau_rms, 's', 3) : '—',
      c.bw3db > 0 ? `ancho de banda ${fmtSI(c.bw3db, 'Hz', 2)}` : 'ancho de banda > 1 THz'],
    ['Potencia recibida', l ? fmtSI(l.prx, 'W', 3) : '—', l && l.prx > 0 ? trimNum(dB(l.prx / 1e-3), 3) + ' dBm' : ''],
  ];
  if (l && !l.pulse) {
    const f = R.fading;
    tiles.push(['Tasa de error (BER)', fmtBer(l.ber),
      f && f.kind ? `media con desvanecimiento ${fmtBer(f.ber_avg)}` : `factor Q = ${l.q < 0.01 ? '0' : trimNum(Math.min(l.q, 999), 3)}`]);
  }
  $('tiles').innerHTML = tiles.map(([k, v, s]) =>
    `<div class="tile"><div class="k">${k}</div><div class="v">${v}</div><div class="s">${s}</div></div>`).join('');
}

function renderStatus() {
  const m = R.mc;
  let s = `<b>${fmtSI(m.photons, '', 2).trim()}</b> fotones · <b>${m.detections.toLocaleString('es')}</b> llegan al receptor · ` +
    `${m.cached ? 'en memoria' : trimNum(m.elapsed_ms, 2) + ' ms de cálculo'}`;
  if (m.detections < 400)
    s += `<span class="warn">Llegan pocos fotones: las curvas tienen ruido estadístico. Sube «Fotones» o la abertura.</span>`;
  else if (m.photons < V.photons) s += ' · afinando…';
  $('status').innerHTML = s;
}

/* --- beam view --- */

let mapImage = null;

function ramp(t) {
  const stops = [[0, 10, 13, 16], [0.35, 0, 87, 77], [0.65, 0, 168, 136], [0.88, 127, 230, 196], [1, 244, 255, 249]];
  for (let i = 1; i < stops.length; i++) {
    if (t <= stops[i][0]) {
      const a = stops[i - 1], b = stops[i], u = (t - a[0]) / (b[0] - a[0]);
      return [a[1] + u * (b[1] - a[1]), a[2] + u * (b[2] - a[2]), a[3] + u * (b[3] - a[3])];
    }
  }
  return [244, 255, 249];
}

function buildMap() {
  const m = R.map;
  if (!m) return;
  const cv = document.createElement('canvas');
  cv.width = m.nz; cv.height = m.nx;
  const ctx = cv.getContext('2d');
  const img = ctx.createImageData(m.nz, m.nx);
  const lut = [];
  for (let i = 0; i < 256; i++) lut.push(ramp(Math.pow(i / 255, 2.2)));
  for (let iz = 0; iz < m.nz; iz++) {
    for (let ix = 0; ix < m.nx; ix++) {
      const k = (iz * m.nx + ix) * 2;
      const v = parseInt(m.hex.substr(k, 2), 16);
      const o = ((m.nx - 1 - ix) * m.nz + iz) * 4;
      const c = lut[v];
      img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; img.data[o + 3] = 255;
    }
  }
  ctx.putImageData(img, 0, 0);
  mapImage = { cv, range: R.mc.range, half: m.halfwidth, a: R.water.a, paths: R.paths,
    rxr: R.mc.rx_radius, off: R.mc.rx_offset };
}

function drawBeam(time) {
  requestAnimationFrame(drawBeam);
  const cv = $('beam');
  if (!mapImage || !cv.clientWidth) return;
  const { ctx, w, h } = setupCanvas(cv);
  const M = mapImage, d = M.range, X = M.half;
  ctx.fillStyle = '#0a0d10';
  ctx.fillRect(0, 0, w, h);
  const pad = { l: 40, r: 40, t: 8, b: 24 };
  const s = Math.min((w - pad.l - pad.r) / d, (h - pad.t - pad.b) / (2 * X));
  const pw = d * s, ph = 2 * X * s;
  const ox = (w - pw) / 2, oy = pad.t + (h - pad.t - pad.b - ph) / 2;
  const zx = z => ox + z * s, xy = x => oy + ph / 2 - x * s;
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(M.cv, ox, oy, pw, ph);

  /* photons */
  ctx.save();
  ctx.beginPath(); ctx.rect(ox, oy, pw, ph); ctx.clip();
  const smax = 1.25 * d, speed = d / 2600; /* metres per millisecond of screen time */
  const trail = 0.05 * d, np = M.paths.length;
  for (let i = 0; i < np; i++) {
    const p = M.paths[i], nv = p.length / 3;
    const sNow = (time * speed + (i * 0.618034 % 1) * smax) % smax;
    if (sNow > p[(nv - 1) * 3 + 2]) continue;
    let j = 0;
    while (j < nv - 2 && p[(j + 1) * 3 + 2] < sNow) j++;
    const at = sv => {
      let k = j;
      while (k > 0 && p[k * 3 + 2] > sv) k--;
      const L0 = p[k * 3 + 2], L1 = p[(k + 1) * 3 + 2];
      const u = L1 > L0 ? Math.max(0, (sv - L0) / (L1 - L0)) : 0;
      return [zx(p[k * 3 + 1] + u * (p[(k + 1) * 3 + 1] - p[k * 3 + 1])), xy(p[k * 3] + u * (p[(k + 1) * 3] - p[k * 3]))];
    };
    const head = at(sNow), tail = at(Math.max(0, sNow - trail));
    const col = j === 0 ? '244,255,249' : '210,142,5';
    const alpha = Math.max(0.3, Math.exp(-M.a * sNow));
    const g = ctx.createLinearGradient(tail[0], tail[1], head[0], head[1]);
    g.addColorStop(0, `rgba(${col},0)`);
    g.addColorStop(1, `rgba(${col},${alpha})`);
    ctx.strokeStyle = g; ctx.lineWidth = 1.5;
    ctx.beginPath(); ctx.moveTo(tail[0], tail[1]);
    if (j > 0 && p[j * 3 + 2] > sNow - trail) ctx.lineTo(zx(p[j * 3 + 1]), xy(p[j * 3]));
    ctx.lineTo(head[0], head[1]); ctx.stroke();
    ctx.fillStyle = `rgba(${col},${alpha})`;
    ctx.beginPath(); ctx.arc(head[0], head[1], 1.8, 0, 6.2832); ctx.fill();
  }
  ctx.restore();

  /* transmitter and receiver */
  ctx.font = '11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif';
  ctx.fillStyle = C.tx;
  ctx.fillRect(ox - 12, xy(0) - 7, 12, 14);
  ctx.fillStyle = INK.dim; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
  ctx.fillText('TX', ox - 6, xy(0) - 10);
  const rh = Math.max(8, 2 * M.rxr * s);
  let ry = xy(M.off);
  ry = Math.max(oy + rh / 2, Math.min(oy + ph - rh / 2, ry));
  ctx.fillStyle = C.rx;
  ctx.fillRect(ox + pw + 2, ry - rh / 2, 5, rh);
  ctx.fillStyle = INK.dim;
  ctx.fillText('RX', ox + pw + 16, ry - rh / 2 - 3);

  /* scale */
  ctx.textBaseline = 'top'; ctx.strokeStyle = INK.axis; ctx.lineWidth = 1;
  for (const z of niceTicks(0, d, 8)) {
    const x = Math.round(zx(z)) + 0.5;
    ctx.beginPath(); ctx.moveTo(x, oy + ph); ctx.lineTo(x, oy + ph + 4); ctx.stroke();
    ctx.fillText(trimNum(z) + ' m', x, oy + ph + 6);
  }
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText(`alto de la vista: ${trimNum(2 * X, 2)} m`, ox + 6, oy + 5);
}

/* --- waveform and eye --- */

function renderLink() {
  const l = R.link;
  if (!l) return;
  const sps = l.sps, n = l.tx.length;
  const first = l.pulse ? 4 * sps : 0;
  const count = Math.min(n - first, (l.pulse ? 14 : 24) * sps);
  const t = [], tx = [], rx = [], rxn = [];
  let txMax = 0, rxMax = 0;
  for (let i = 0; i < n; i++) { txMax = Math.max(txMax, l.tx[i]); rxMax = Math.max(rxMax, l.rx[i]); }
  for (let i = first; i < first + count; i++) {
    t.push((i - first) * l.dt);
    tx.push(l.tx[i] / txMax); rx.push(l.rx[i] / rxMax); rxn.push(l.rxn[i] / rxMax);
  }
  const rawTx = l.tx.slice(first, first + count), rawRx = l.rx.slice(first, first + count), rawN = l.rxn.slice(first, first + count);
  let lo = 0, hi = 1.08;
  for (const v of rxn) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
  lo = Math.max(lo, -0.6); hi = Math.min(hi, 1.8);
  drawChart($('wave'), {
    xrange: [0, count * l.dt], yrange: [lo, hi],
    xlabel: 'tiempo', ylabel: 'amplitud normalizada',
    xfmt: v => fmtSI(v, 's', 3),
    series: [
      { name: 'Recibida con ruido', x: t, y: rxn, raw: rawN, color: C.noisy, width: 1, alpha: 0.75, fmt: v => fmtSI(v, 'A') },
      { name: 'Enviada (potencia óptica)', x: t, y: tx, raw: rawTx, color: C.tx, fmt: v => fmtSI(v, 'W') },
      { name: 'Recibida sin ruido', x: t, y: rx, raw: rawRx, color: C.rx, fmt: v => fmtSI(v, 'A') },
    ],
  });
  $('wave-legend').innerHTML =
    `<span><i class="sw" style="background:${C.tx}"></i>Enviada</span>` +
    `<span><i class="sw" style="background:${C.rx}"></i>Recibida, sin ruido</span>` +
    `<span><i class="sw" style="background:${C.noisy}"></i>Recibida, con ruido</span>` +
    (l.fade !== 1 ? `<span>ganancia del desvanecimiento: ×${trimNum(l.fade, 3)}</span>` : '');

  /* eye: two symbols centred on the decision instant */
  if (l.pulse) {
    drawChart($('eye'), { empty: 'El diagrama de ojo necesita datos aleatorios, no un pulso aislado.' });
    return;
  }
  const series = [];
  const ui = [];
  for (let k = -sps; k <= sps; k++) ui.push(k / sps);
  let ymin = Infinity, ymax = -Infinity;
  const nsym = Math.floor(n / sps);
  for (let k = 2; k < nsym - 2 && series.length < 260; k++) {
    const c = k * sps + (l.delay % sps);
    const y = [];
    for (let j = -sps; j <= sps; j++) { const v = l.rxn[c + j]; y.push(v); ymin = Math.min(ymin, v); ymax = Math.max(ymax, v); }
    series.push({ x: ui, y, color: C.rx, width: 1, alpha: 0.22, hover: false });
  }
  const padY = 0.06 * (ymax - ymin || 1);
  drawChart($('eye'), {
    xrange: [-1, 1], yrange: [ymin - padY, ymax + padY],
    xlabel: 'tiempo (períodos de símbolo)', ylabel: 'corriente',
    yfmt: v => fmtSI(v, 'A', 3),
    series,
    hlines: l.thr.map((y, i) => ({ y, label: i === 0 ? 'umbral de decisión' : '' })),
    vlines: [{ x: 0, label: 'instante de decisión' }],
  });
}

/* --- impulse response --- */

function renderImpulse() {
  const c = R.channel;
  const x = [], y = [];
  let ymax = 0;
  for (let i = 0; i < c.h.length; i++) {
    if (c.h[i] <= 0) continue;
    const v = c.h[i] / c.h0 * 1e-9;
    x.push(Math.sqrt(c.t[i] * c.t[i + 1])); y.push(v);
    ymax = Math.max(ymax, v);
  }
  const direct = c.h0 > 0 ? 100 * c.h0_ballistic / c.h0 : 0;
  $('h-hint').textContent = `Luz dispersada según su retardo tras la luz directa. El ${trimNum(direct, 3)} % llega directo, en t = 0.`;
  if (x.length < 3) {
    drawChart($('impulse'), { empty: 'Casi toda la luz llega directa: no hay cola que dibujar.' });
    return;
  }
  drawChart($('impulse'), {
    xlog: true, ylog: true,
    xrange: [x[0] / 1.3, x[x.length - 1] * 1.3], yrange: [ymax / 1e6, ymax * 3],
    xlabel: 'retardo', ylabel: 'energía recibida por ns',
    xfmt: v => fmtSI(v, 's', 2), yfmt: v => fmtExp(v).replace('1.0×', ''),
    series: [{ name: 'Fracción por ns', x, y, color: C.rx, fmt: v => fmtExp(v) }],
    vlines: [{ x: 1 / V.bitrate * (V.mod === 'pam4' ? 2 : 1), label: 'duración de un símbolo' }],
  });
}

/* --- tabbed panel --- */

let tab = 'plane';
const TAB_HINT = {
  plane: 'Cuánta luz cae a cada distancia del eje del haz, al llegar al receptor.',
  freq: 'Qué frecuencias de modulación deja pasar el agua.',
  phase: 'Hacia dónde desvía la luz una partícula: tres modelos para la misma agua.',
  fading: 'Cómo sube y baja la potencia recibida por turbulencia o burbujas.',
};

async function renderExtra() {
  $('tab-hint').textContent = TAB_HINT[tab];
  const cv = $('extra'), lg = $('extra-legend');
  lg.innerHTML = '';
  if (tab === 'plane') {
    const p = R.plane, x = [], y = [];
    let ymax = 0;
    for (let i = 0; i < p.e.length; i++) {
      x.push(i === 0 ? p.r[1] / 2 : Math.sqrt(p.r[i] * p.r[i + 1])); y.push(p.e[i]);
      ymax = Math.max(ymax, p.e[i]);
    }
    const vl = [{ x: R.mc.rx_radius, label: 'radio de la abertura' }];
    if (R.mc.rx_offset > 0) vl.push({ x: R.mc.rx_offset, label: 'centro del receptor', row: 1 });
    drawChart(cv, {
      xlog: true, ylog: true, xrange: [5e-4, 20], yrange: [ymax / 1e9, ymax * 3],
      xlabel: 'distancia al eje del haz', ylabel: 'irradiancia por vatio (1/m²)',
      xfmt: v => fmtSI(v, 'm', 2), yfmt: v => fmtExp(v).replace('1.0×', ''),
      series: [{ name: 'Irradiancia', x, y, color: C.rx, fmt: v => fmtExp(v) + ' /m²' }],
      vlines: vl,
    });
  } else if (tab === 'freq') {
    const c = R.channel;
    drawChart(cv, {
      xlog: true, xrange: [1e6, 1e12], yrange: [-30, 3],
      xlabel: 'frecuencia de modulación', ylabel: 'respuesta (dB)',
      xfmt: v => fmtSI(v, 'Hz', 2),
      series: [{ name: 'Respuesta', x: c.f, y: c.hf.map(v => 20 * Math.log10(Math.max(v, 1e-9))), color: C.rx, fmt: v => trimNum(v, 3) + ' dB' }],
      hlines: [{ y: -3, label: '−3 dB' }],
      vlines: [{ x: V.bitrate / (V.mod === 'pam4' ? 2 : 1), label: 'velocidad de símbolo' }],
    });
  } else if (tab === 'phase') {
    if (!phaseData) {
      try { phaseData = await (await fetch('/api/phase?g=' + V.g)).json(); } catch (e) { return; }
      if (tab !== 'phase') return;
    }
    const d = phaseData;
    const defs = [['ff', 'Fournier–Forand', C.tx], ['hg', 'Henyey–Greenstein', C.rx], ['tthg', 'HG de dos términos', C.noisy]];
    drawChart(cv, {
      xlog: true, ylog: true, xrange: [0.1, 180], yrange: [1e-3, 3e3],
      xlabel: 'ángulo de desvío', ylabel: 'función de fase (1/sr)',
      xfmt: v => trimNum(v) + '°', yfmt: v => fmtExp(v).replace('1.0×', ''),
      series: defs.map(([k, name, color]) => ({ name, x: d.theta_deg, y: d[k].p, color, fmt: v => fmtExp(v) })),
    });
    lg.innerHTML = defs.map(([k, name, color]) =>
      `<span><i class="sw" style="background:${color}"></i>${name} · g = ${trimNum(d[k].g, 3)}, retrodispersión ${trimNum(100 * d[k].bb, 3)} %</span>`).join('');
  } else {
    const f = R.fading;
    if (!f || !f.kind) {
      drawChart(cv, { empty: 'Agua en calma. Elige un modelo en «Turbulencia y burbujas».' });
      return;
    }
    const x = f.series.map((_, i) => i);
    const ymax = Math.max(2, ...f.series) * 1.05;
    drawChart(cv, {
      xrange: [0, x.length - 1], yrange: [0, ymax],
      xlabel: 'instantes sucesivos', ylabel: 'potencia relativa',
      series: [{ name: 'Potencia relativa', x, y: f.series, color: C.rx, width: 1.5, fmt: v => '×' + trimNum(v, 3) }],
      hlines: [{ y: 1, label: 'media' }],
      vlines: anim.on ? [{ x: anim.idx, label: 'ahora' }] : [],
    });
    lg.innerHTML = `<span>índice de centelleo ${trimNum(f.si, 3)}</span><span>BER media ${fmtBer(f.ber_avg)}</span>` +
      `<span>${trimNum(100 * f.outage, 3)} % del tiempo con BER &gt; 3,8×10⁻³</span>`;
  }
}

function renderAll() {
  renderStatus();
  renderTiles();
  buildMap();
  renderLink();
  renderImpulse();
  renderExtra();
}

/* ---------------------------------------------------------------- start */

async function start() {
  try {
    META = await (await fetch('/api/meta')).json();
  } catch (e) {
    $('status').textContent = 'No encuentro el motor. Arranca «./build/uwoc serve» y recarga la página.';
    return;
  }
  GROUPS[0].items[0].options = META.waters.map(w => [w.id, w.label]).concat([['custom', 'Personalizada']]);
  GROUPS[3].items[0].options = META.detectors.map(d => [d.id, d.label]);
  buildControls();
  refreshVisibility();
  document.querySelectorAll('#tabs button').forEach(b => b.addEventListener('click', () => {
    tab = b.dataset.tab;
    document.querySelectorAll('#tabs button').forEach(x => x.classList.toggle('on', x === b));
    if (R) renderExtra();
  }));
  window.addEventListener('resize', () => { if (R) { renderLink(); renderImpulse(); renderExtra(); } });
  requestAnimationFrame(drawBeam);
  /* #s=2,tab=phase opens a scenario and a tab directly */
  const h = Object.fromEntries(location.hash.slice(1).split(',').map(x => x.split('=')));
  if (h.tab && TAB_HINT[h.tab]) {
    tab = h.tab;
    document.querySelectorAll('#tabs button').forEach(x => x.classList.toggle('on', x.dataset.tab === tab));
  }
  applyScenario(SCENARIOS[+h.s] ? +h.s : 0);
}

start();
