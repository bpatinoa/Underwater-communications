/* plot.js - small canvas line-chart helper with a hover tooltip. */
'use strict';

const SI_PREFIX = [[1e12, 'T'], [1e9, 'G'], [1e6, 'M'], [1e3, 'k'], [1, ''], [1e-3, 'm'], [1e-6, 'µ'], [1e-9, 'n'], [1e-12, 'p'], [1e-15, 'f']];

function fmtSI(x, unit = '', digits = 3) {
  if (x === null || x === undefined || !isFinite(x)) return '—';
  if (x === 0) return '0 ' + unit;
  const ax = Math.abs(x);
  for (const [f, p] of SI_PREFIX) {
    if (ax >= f * 0.9995) return trimNum(x / f, digits) + ' ' + p + unit;
  }
  return x.toExponential(1) + ' ' + unit;
}

function trimNum(x, digits = 3) {
  return String(parseFloat(x.toPrecision(digits)));
}

function fmtExp(x) {
  if (x === null || !isFinite(x)) return '—';
  if (x === 0) return '0';
  const e = Math.floor(Math.log10(Math.abs(x)));
  const m = x / Math.pow(10, e);
  const sup = String(e).replace(/[-0-9]/g, c => '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]);
  return m.toFixed(1) + '×10' + sup;
}

function niceTicks(lo, hi, n) {
  const span = hi - lo;
  if (!(span > 0)) return [lo];
  const raw = span / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 5, 10].map(m => m * mag).find(s => s >= raw);
  const out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}

function logTicks(lo, hi, maxN) {
  const a = Math.ceil(Math.log10(lo) - 1e-9), b = Math.floor(Math.log10(hi) + 1e-9);
  const every = Math.max(1, Math.ceil((b - a + 1) / maxN));
  const out = [];
  for (let e = a; e <= b; e += every) out.push(Math.pow(10, e));
  return out;
}

function setupCanvas(cv) {
  const dpr = window.devicePixelRatio || 1;
  const w = cv.clientWidth, h = cv.clientHeight;
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) {
    cv.width = Math.round(w * dpr);
    cv.height = Math.round(h * dpr);
  }
  const ctx = cv.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}

const INK = { text: '#efefef', dim: '#9c9c9c', grid: '#2a2d30', axis: '#4a4e54' };

/*
 * cfg: { xlog, ylog, xlabel, ylabel, xrange, yrange, xfmt, yfmt,
 *        series: [{ name, x, y, color, width, alpha, hover, fmt }],
 *        vlines: [{ x, color, label }], hlines: [{ y, color, label }],
 *        note, empty }
 */
function drawChart(cv, cfg) {
  const { ctx, w, h } = setupCanvas(cv);
  ctx.clearRect(0, 0, w, h);
  ctx.font = '11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif';
  const m = { l: 64, r: 12, t: 10, b: 34 };
  const pw = w - m.l - m.r, ph = h - m.t - m.b;

  if (cfg.empty) {
    ctx.fillStyle = INK.dim;
    ctx.textAlign = 'center';
    ctx.fillText(cfg.empty, w / 2, h / 2);
    cv._chart = null;
    return;
  }

  const tx = v => cfg.xlog ? Math.log10(v) : v;
  const ty = v => cfg.ylog ? Math.log10(v) : v;
  const [x0, x1] = cfg.xrange.map(tx), [y0, y1] = cfg.yrange.map(ty);
  const px = v => m.l + (tx(v) - x0) / (x1 - x0) * pw;
  const py = v => m.t + ph - (ty(v) - y0) / (y1 - y0) * ph;
  const xfmt = cfg.xfmt || (v => trimNum(v));
  const yfmt = cfg.yfmt || (v => trimNum(v));

  /* grid and ticks */
  const xt = cfg.xlog ? logTicks(cfg.xrange[0], cfg.xrange[1], 7) : niceTicks(cfg.xrange[0], cfg.xrange[1], 6);
  const yt = cfg.ylog ? logTicks(cfg.yrange[0], cfg.yrange[1], 6) : niceTicks(cfg.yrange[0], cfg.yrange[1], 5);
  ctx.strokeStyle = INK.grid;
  ctx.lineWidth = 1;
  ctx.fillStyle = INK.dim;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'top';
  for (const v of xt) {
    const X = Math.round(px(v)) + 0.5;
    ctx.beginPath(); ctx.moveTo(X, m.t); ctx.lineTo(X, m.t + ph); ctx.stroke();
    ctx.fillText(xfmt(v), X, m.t + ph + 5);
  }
  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';
  for (const v of yt) {
    const Y = Math.round(py(v)) + 0.5;
    ctx.beginPath(); ctx.moveTo(m.l, Y); ctx.lineTo(m.l + pw, Y); ctx.stroke();
    ctx.fillText(yfmt(v), m.l - 6, Y);
  }
  ctx.strokeStyle = INK.axis;
  ctx.beginPath(); ctx.moveTo(m.l + 0.5, m.t); ctx.lineTo(m.l + 0.5, m.t + ph + 0.5); ctx.lineTo(m.l + pw, m.t + ph + 0.5); ctx.stroke();
  ctx.textAlign = 'center';
  ctx.textBaseline = 'bottom';
  if (cfg.xlabel) ctx.fillText(cfg.xlabel, m.l + pw / 2, h - 2);
  if (cfg.ylabel) {
    ctx.save(); ctx.translate(9, m.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = 'middle'; ctx.fillText(cfg.ylabel, 0, 0); ctx.restore();
  }

  ctx.save();
  ctx.beginPath(); ctx.rect(m.l, m.t, pw, ph); ctx.clip();
  for (const hl of cfg.hlines || []) {
    const Y = py(hl.y);
    ctx.strokeStyle = hl.color || INK.dim; ctx.setLineDash([5, 4]); ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(m.l, Y); ctx.lineTo(m.l + pw, Y); ctx.stroke();
    ctx.setLineDash([]);
    if (hl.label) { ctx.fillStyle = INK.dim; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.fillText(hl.label, m.l + pw - 4, Y - 2); }
  }
  for (const vl of cfg.vlines || []) {
    const X = px(vl.x);
    ctx.strokeStyle = vl.color || INK.dim; ctx.setLineDash([5, 4]); ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(X, m.t); ctx.lineTo(X, m.t + ph); ctx.stroke();
    ctx.setLineDash([]);
    if (vl.label) {
      ctx.fillStyle = INK.dim; ctx.textBaseline = 'top';
      const right = X < m.l + pw - 110;
      ctx.textAlign = right ? 'left' : 'right';
      const tw = ctx.measureText(vl.label).width;
      ctx.fillStyle = 'rgba(25,25,25,0.8)';
      ctx.fillRect(X + (right ? 2 : -tw - 6), m.t + 2 + (vl.row || 0) * 13, tw + 4, 13);
      ctx.fillStyle = INK.dim;
      ctx.fillText(vl.label, X + (right ? 4 : -4), m.t + 3 + (vl.row || 0) * 13);
    }
  }
  for (const s of cfg.series) {
    ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 2; ctx.globalAlpha = s.alpha || 1;
    ctx.lineJoin = 'round';
    ctx.beginPath();
    let pen = false;
    for (let i = 0; i < s.x.length; i++) {
      const xv = s.x[i], yv = s.y[i];
      if (yv === null || !isFinite(yv) || (cfg.ylog && yv <= 0) || (cfg.xlog && xv <= 0)) { pen = false; continue; }
      const X = px(xv), Y = py(yv);
      if (pen) ctx.lineTo(X, Y); else { ctx.moveTo(X, Y); pen = true; }
    }
    ctx.stroke();
    ctx.globalAlpha = 1;
  }
  ctx.restore();
  if (cfg.note) {
    ctx.fillStyle = INK.text; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
    ctx.fillText(cfg.note, m.l + pw - 6, m.t + 4);
  }

  cv._chart = { cfg, m, pw, ph, px, py, x0, x1, tx };
  if (!cv._hover) attachHover(cv);
}

function attachHover(cv) {
  cv._hover = true;
  const tip = document.getElementById('tooltip');
  cv.addEventListener('mousemove', ev => {
    const c = cv._chart;
    if (!c) return;
    const r = cv.getBoundingClientRect();
    const mx = ev.clientX - r.left;
    if (mx < c.m.l || mx > c.m.l + c.pw) { tip.hidden = true; return; }
    const xt = c.x0 + (mx - c.m.l) / c.pw * (c.x1 - c.x0);
    const rows = [];
    let xv = null;
    for (const s of c.cfg.series) {
      if (s.hover === false) continue;
      let best = -1, bd = Infinity;
      for (let i = 0; i < s.x.length; i++) {
        if (c.cfg.xlog && s.x[i] <= 0) continue;
        const d = Math.abs(c.tx(s.x[i]) - xt);
        if (d < bd) { bd = d; best = i; }
      }
      if (best < 0) continue;
      if (xv === null) xv = s.x[best];
      const raw = s.raw ? s.raw[best] : s.y[best];
      rows.push(`<div><i style="background:${s.color}"></i>${s.name}: <b>${(s.fmt || c.cfg.yfmt || trimNum)(raw)}</b></div>`);
    }
    if (!rows.length) { tip.hidden = true; return; }
    tip.innerHTML = `<div class="tt-x">${(c.cfg.xtip || c.cfg.xfmt || trimNum)(xv)}</div>` + rows.join('');
    tip.hidden = false;
    const tw = tip.offsetWidth;
    tip.style.left = Math.min(ev.clientX + 14, window.innerWidth - tw - 8) + 'px';
    tip.style.top = (ev.clientY + 14) + 'px';
    /* crosshair */
    drawChart(cv, c.cfg);
    const ctx = cv.getContext('2d');
    ctx.strokeStyle = '#6a6f76'; ctx.lineWidth = 1;
    const X = Math.round(cv._chart.px(xv)) + 0.5;
    ctx.beginPath(); ctx.moveTo(X, c.m.t); ctx.lineTo(X, c.m.t + c.ph); ctx.stroke();
  });
  cv.addEventListener('mouseleave', () => {
    tip.hidden = true;
    if (cv._chart) drawChart(cv, cv._chart.cfg);
  });
}
