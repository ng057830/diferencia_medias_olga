/* =========================================================================
   DIFERENCIA DE MEDIAS INDEPENDIENTES · LABORATORIO VISUAL DE OLGA
   Población: N_A = 20 000 (Presencial) y N_B = 20 000 (Híbrido) · Estrés 0–100
   ========================================================================= */

const POP_N = 20000;

const state = {
  popA: new Float64Array(POP_N),
  popB: new Float64Array(POP_N),
  binsA: new Array(25).fill(0),
  binsB: new Array(25).fill(0),
  muA: 0,
  muB: 0,
  sdA: 0,
  sdB: 0,
  delta: 0,
  deltaUnlocked: false,

  confLevel: 0.95,
  method: 'welch', // 'welch' | 'z'
  nA: 30,
  nB: 30,
  zoomMode: true,

  currentSample: null,
  experiments: [],
  selectedExpId: null,

  // Vista 2 (Campana)
  bellConf: 0.95,
  bellFocus: 'cum', // 'cum' (cola izq. 1 - α/2) | 'both' | 'upper'
  showSampleOnBell: true,

  // Vista 3 (t Welch vs Z)
  ztSampleN: 30,

  // Vista 4 (Tamaño ideal por grupo)
  sizeConf: 0.95,
  sizeSA: 12,
  sizeSB: 15,
  sizeE: 3,
  idealN: 158,

  seedCounter: 1,
  batchTimer: null
};

/* =========================================================
   UTILIDADES MATEMÁTICAS EXACTAS (NORMAL Z Y t DE STUDENT)
   ========================================================= */

function mulberry32(a) {
  return function () {
    let t = (a += 0x6D2B79F5);
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function lnGamma(z) {
  const g = 7;
  const p = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
  ];
  if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - lnGamma(1 - z);
  z -= 1;
  let x = p[0];
  for (let i = 1; i < g + 2; i++) x += p[i] / (z + i);
  const t = z + g + 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
}

function normalPDF(x) {
  return Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI);
}

function normalInv(p) {
  if (p <= 0) return -Infinity;
  if (p >= 1) return Infinity;
  if (p === 0.5) return 0;
  const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
  const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
  const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
  const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
  const plow = 0.02425, phigh = 1 - plow;
  let q, r;
  if (p < plow) {
    q = Math.sqrt(-2 * Math.log(p));
    return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
  }
  if (p <= phigh) {
    q = p - 0.5; r = q * q;
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
  }
  q = Math.sqrt(-2 * Math.log(1 - p));
  return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
}

function studentTPDF(t, df) {
  const logCoef = lnGamma((df + 1) / 2) - 0.5 * Math.log(df * Math.PI) - lnGamma(df / 2);
  return Math.exp(logCoef - ((df + 1) / 2) * Math.log(1 + (t * t) / df));
}

function betacf(x, a, b) {
  const MAXIT = 200, EPS = 3e-12, FPMIN = 1e-30;
  const qab = a + b, qap = a + 1, qam = a - 1;
  let c = 1, d = 1 - (qab * x) / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= MAXIT; m++) {
    const m2 = 2 * m;
    let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; h *= d * c;
    aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; const del = d * c; h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

function regIncompleteBeta(x, a, b) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(lnGamma(a + b) - lnGamma(a) - lnGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  if (x < (a + 1) / (a + b + 2)) return (bt * betacf(x, a, b)) / a;
  return 1 - (bt * betacf(1 - x, b, a)) / b;
}

function studentTCDF(t, df) {
  if (t === 0) return 0.5;
  const x = df / (df + t * t);
  const ib = regIncompleteBeta(x, df / 2, 0.5);
  return t > 0 ? 1 - 0.5 * ib : 0.5 * ib;
}

function studentTInv(p, df) {
  if (p === 0.5) return 0;
  const sign = p > 0.5 ? 1 : -1;
  const target = p > 0.5 ? p : 1 - p;
  const z = normalInv(target);
  const g1 = (z * z * z + z) / 4;
  const g2 = (5 * Math.pow(z, 5) + 16 * z * z * z + 3 * z) / 96;
  let t = z + g1 / df + g2 / (df * df);
  for (let i = 0; i < 7; i++) {
    const err = studentTCDF(t, df) - target;
    const pdf = studentTPDF(t, df);
    if (pdf > 1e-15) t -= err / pdf;
  }
  return sign * t;
}

function fmt(num, dec = 2) {
  return Number(num).toFixed(dec).replace('.', ',');
}

function fmtSigned(num, dec = 2) {
  const s = num > 0 ? '+' : '';
  return `${s}${fmt(num, dec)}`;
}

function renderTexInto(el, tex, displayMode = false) {
  if (!el) return;
  if (window.katex) {
    window.katex.render(tex, el, { throwOnError: false, displayMode });
  } else {
    el.textContent = tex;
  }
}

function renderAllMath() {
  if (window.renderMathInElement) {
    window.renderMathInElement(document.body, {
      delimiters: [
        { left: '\\(', right: '\\)', display: false },
        { left: '\\[', right: '\\]', display: true }
      ],
      throwOnError: false
    });
  }
}

/* =========================================================
   GENERACIÓN DE POBLACIONES (20 000 A + 20 000 B)
   ========================================================= */

function fillNormalPop(arr, bins, rng, targetMu, targetSigma) {
  bins.fill(0);
  let sum = 0;
  for (let i = 0; i < POP_N; i++) {
    let u1 = rng();
    const u2 = rng();
    if (u1 < 1e-12) u1 = 1e-12;
    const z = Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
    let val = Math.max(0, Math.min(100, Math.round((targetMu + targetSigma * z) * 10) / 10));
    arr[i] = val;
    sum += val;
    bins[Math.min(24, Math.floor(val / 4))]++;
  }
  const mean = sum / POP_N;
  let sq = 0;
  for (let i = 0; i < POP_N; i++) {
    const d = arr[i] - mean;
    sq += d * d;
  }
  return { mean, sd: Math.sqrt(sq / POP_N) };
}

function generatePopulations(isInitial = false) {
  let rng, mA, sA, mB, sB;
  if (isInitial) {
    rng = mulberry32(20261212);
    mA = 61.5; sA = 12.4;
    mB = 55.2; sB = 14.6;
  } else {
    state.seedCounter++;
    rng = mulberry32(Date.now() + state.seedCounter * 8191);
    mB = 46 + rng() * 14;
    // Diferencia real secreta entre -6 y +10 puntos
    const diff = -6 + rng() * 16;
    mA = Math.max(35, Math.min(72, mB + diff));
    sA = 10.5 + rng() * 4.5;
    sB = 11.0 + rng() * 5.0;
  }

  const resA = fillNormalPop(state.popA, state.binsA, rng, mA, sA);
  const resB = fillNormalPop(state.popB, state.binsB, rng, mB, sB);

  state.muA = resA.mean;
  state.sdA = resA.sd;
  state.muB = resB.mean;
  state.sdB = resB.sd;
  state.delta = state.muA - state.muB;

  state.deltaUnlocked = false;
  state.currentSample = null;
  state.experiments = [];
  state.selectedExpId = null;
}

/* =========================================================
   MUESTREO INDEPENDIENTE SIN REEMPLAZO Y CÁLCULO DEL IC
   ========================================================= */

function sampleFrom(pop, n, prefix, idOffset) {
  const chosen = new Set();
  while (chosen.size < n) chosen.add(Math.floor(Math.random() * POP_N));
  return Array.from(chosen).map((idx) => ({
    id: `${prefix}-${String(idx + 1 + idOffset).padStart(5, '0')}`,
    stress: pop[idx]
  }));
}

function drawTwoSamples() {
  const groupA = sampleFrom(state.popA, state.nA, 'A', 0);
  const groupB = sampleFrom(state.popB, state.nB, 'B', 20000);
  const calc = computeDiffInterval(groupA, groupB, state.confLevel, state.method);
  return {
    expNumber: null,
    verified: false,
    hit: null,
    groupA,
    groupB,
    ...calc
  };
}

function computeDiffInterval(groupA, groupB, confLevel, method) {
  const nA = groupA.length;
  const nB = groupB.length;
  const meanA = groupA.reduce((a, e) => a + e.stress, 0) / nA;
  const meanB = groupB.reduce((a, e) => a + e.stress, 0) / nB;
  const varA = groupA.reduce((a, e) => a + Math.pow(e.stress - meanA, 2), 0) / (nA - 1);
  const varB = groupB.reduce((a, e) => a + Math.pow(e.stress - meanB, 2), 0) / (nB - 1);
  const sA = Math.sqrt(varA);
  const sB = Math.sqrt(varB);
  const diff = meanA - meanB;

  const alpha = 1 - confLevel;
  let se, df, crit;

  if (method === 'z') {
    const vA = (state.sdA * state.sdA / nA) * ((POP_N - nA) / (POP_N - 1));
    const vB = (state.sdB * state.sdB / nB) * ((POP_N - nB) / (POP_N - 1));
    se = Math.sqrt(vA + vB);
    df = Infinity;
    crit = normalInv(1 - alpha / 2);
  } else {
    const vA = (varA / nA) * (1 - nA / POP_N);
    const vB = (varB / nB) * (1 - nB / POP_N);
    se = Math.sqrt(vA + vB);
    const denom = (vA * vA) / (nA - 1) + (vB * vB) / (nB - 1);
    df = denom > 0 ? Math.pow(vA + vB, 2) / denom : nA + nB - 2;
    crit = studentTInv(1 - alpha / 2, df);
  }

  const margin = crit * se;
  const lower = diff - margin;
  const upper = diff + margin;
  const statObs = se > 0 ? (diff - state.delta) / se : 0;
  const containsZero = lower <= 0 && upper >= 0;

  return {
    nA, nB, confLevel, alpha, method,
    meanA, meanB, sA, sB, diff,
    se, df, crit, margin, lower, upper, statObs, containsZero
  };
}

function verifySampleObj(sample) {
  state.deltaUnlocked = true;
  sample.verified = true;
  sample.hit = state.delta >= sample.lower && state.delta <= sample.upper ? 1 : 0;
  sample.expNumber = state.experiments.length + 1;
  state.experiments.push(sample);
  state.selectedExpId = sample.expNumber;
}

function recalculateAll() {
  if (state.currentSample && !state.currentSample.verified) {
    Object.assign(
      state.currentSample,
      computeDiffInterval(state.currentSample.groupA, state.currentSample.groupB, state.confLevel, state.method)
    );
  }
  state.experiments.forEach((exp) => {
    Object.assign(exp, computeDiffInterval(exp.groupA, exp.groupB, state.confLevel, state.method));
    exp.hit = state.delta >= exp.lower && state.delta <= exp.upper ? 1 : 0;
  });
  if (state.selectedExpId !== null) {
    const found = state.experiments.find((e) => e.expNumber === state.selectedExpId);
    if (found) state.currentSample = found;
  }
}

/* =========================================================
   ACTUALIZACIÓN DE TODAS LAS VISTAS
   ========================================================= */

function updateAllViews() {
  updateScoreboard();
  updateControlsState();
  renderCurrentIntervalSVG();
  updateSampleStatsStrip();
  renderDualSamplesGrid();
  renderHistorySVG();
  renderBellSVG();
  renderZTCompareSVG();
  renderSampleSizeView();
  renderPopulationSVG();
}

function updateScoreboard() {
  const total = state.experiments.length;
  const hits = state.experiments.reduce((acc, e) => acc + e.hit, 0);
  const misses = total - hits;

  const confPct = Math.round(state.confLevel * 100);
  document.getElementById('kpi-target-label').textContent = `Confianza: ${confPct} %`;
  document.getElementById('kpi-target-tick').style.left = `${confPct}%`;
  document.getElementById('kpi-ratio').textContent = `${hits} / ${total}`;
  document.getElementById('kpi-misses').textContent = `Fuera (0): ${misses}`;

  const hitsDetailEl = document.getElementById('kpi-hits-detail');
  const pctEl = document.getElementById('kpi-pct');
  const barFill = document.getElementById('kpi-bar-fill');

  if (total === 0) {
    hitsDetailEl.textContent = 'Sin muestras';
    pctEl.textContent = '— %';
    barFill.style.width = '0%';
  } else {
    const pct = (hits / total) * 100;
    hitsDetailEl.textContent = `${hits} en 1 · ${misses} en 0`;
    pctEl.textContent = `${fmt(pct, 1)} %`;
    barFill.style.width = `${Math.min(100, pct)}%`;
  }

  const card = document.getElementById('delta-status-card');
  const deltaEl = document.getElementById('kpi-delta');
  const deltaSub = document.getElementById('kpi-delta-sub');
  const popBadge = document.getElementById('pop-delta-badge');

  if (!state.deltaUnlocked) {
    card.classList.remove('unlocked');
    deltaEl.textContent = '🔒 Oculta';
    deltaSub.textContent = state.currentSample ? 'Pulsa «2. Verificar Δ real»' : 'Construye el IC primero';
    popBadge.textContent = 'Δ real: 🔒 Oculta';
  } else {
    card.classList.add('unlocked');
    deltaEl.textContent = `${fmtSigned(state.delta, 2)} pts`;
    deltaSub.textContent = `μA=${fmt(state.muA, 1)} · μB=${fmt(state.muB, 1)}`;
    popBadge.textContent = `Δ = ${fmtSigned(state.delta, 2)} (μA=${fmt(state.muA, 1)}, μB=${fmt(state.muB, 1)})`;
  }
}

function updateControlsState() {
  document.getElementById('btn-draw').textContent = `🎲 1. Muestrear (${state.nA} y ${state.nB})`;
  const btnVerify = document.getElementById('btn-verify');
  const hasUnverified = state.currentSample && !state.currentSample.verified;
  btnVerify.disabled = !hasUnverified;
  btnVerify.classList.toggle('pulse', Boolean(hasUnverified));
}

function updateSampleStatsStrip() {
  const s = state.currentSample;
  const badge = document.getElementById('verdict-badge');
  const zeroBadge = document.getElementById('zero-badge');
  const statusP = document.getElementById('current-sample-status');
  const titleH2 = document.getElementById('current-sample-title');
  const subFormula = document.getElementById('formula-substituted-text');
  const conclBox = document.getElementById('conclusion-box');
  const conclText = document.getElementById('conclusion-text');

  // Actualizar fórmulas del cajón según método (Welch vs Z)
  const seMath = document.getElementById('formula-se-math');
  const marginMath = document.getElementById('formula-margin-math');
  if (state.method === 'z') {
    renderTexInto(seMath, `EE = \\sqrt{\\frac{\\sigma_A^2}{n_A}\\!\\left(\\frac{N_A-n_A}{N_A-1}\\right) + \\frac{\\sigma_B^2}{n_B}\\!\\left(\\frac{N_B-n_B}{N_B-1}\\right)}`, true);
    renderTexInto(marginMath, `E = Z_{1-\\alpha/2} \\cdot EE`, true);
  } else {
    renderTexInto(seMath, `EE = \\sqrt{\\frac{s_A^2}{n_A}\\!\\left(1-\\frac{n_A}{N_A}\\right) + \\frac{s_B^2}{n_B}\\!\\left(1-\\frac{n_B}{N_B}\\right)}`, true);
    renderTexInto(marginMath, `E = t^*_{\\nu;\\,1-\\alpha/2} \\cdot EE`, true);
  }

  if (!s) {
    titleH2.textContent = 'Intervalo Actual para μA − μB';
    statusP.textContent = 'Extrae dos muestras independientes para estimar la diferencia media de estrés.';
    badge.className = 'verdict-badge hidden';
    zeroBadge.className = 'zero-pill hidden';
    ['st-groupA', 'st-groupB', 'st-diff', 'st-se', 'st-crit-margin', 'st-ci'].forEach((id) => {
      document.getElementById(id).textContent = '—';
    });
    subFormula.textContent = 'Extrae una muestra para ver la sustitución numérica exacta.';
    conclBox.className = 'conclusion-box';
    conclText.innerHTML = 'Aún no se han extraído muestras. Pulsa <strong>«1. Muestrear»</strong> para seleccionar empleados de ambos grupos y construir el intervalo de confianza.';
    return;
  }

  document.getElementById('st-groupA').textContent = `${fmt(s.meanA, 2)} (s=${fmt(s.sA, 2)})`;
  document.getElementById('st-groupB').textContent = `${fmt(s.meanB, 2)} (s=${fmt(s.sB, 2)})`;
  document.getElementById('st-diff').textContent = `${fmtSigned(s.diff, 2)} pts`;
  document.getElementById('st-se').textContent = `${fmt(s.se, 2)} pts`;
  const critSym = s.method === 'z' ? 'Z*' : `t*(gl=${fmt(s.df, 1)})`;
  document.getElementById('st-crit-margin').textContent = `${critSym}=${fmt(s.crit, 3)} · ±${fmt(s.margin, 2)}`;
  document.getElementById('st-ci').textContent = `[${fmt(s.lower, 2)} , ${fmt(s.upper, 2)}]`;

  if (s.containsZero) {
    zeroBadge.className = 'zero-pill zero-in';
    zeroBadge.textContent = '⚖️ El 0 está dentro (sin diferencia concluyente)';
  } else {
    zeroBadge.className = 'zero-pill zero-out';
    zeroBadge.textContent = s.lower > 0 ? '📈 μA > μB (Presencial más alto)' : '📉 μB > μA (Híbrido más alto)';
  }

  const f2 = (v) => fmt(v, 2).replace(',', '{,}');
  const f3 = (v) => fmt(v, 3).replace(',', '{,}');
  const texSub =
    `\\hat{\\Delta} = ${f2(s.meanA)} - ${f2(s.meanB)} = ${f2(s.diff)}` +
    `\\;\\longrightarrow\\; EE = ${f2(s.se)}` +
    `\\;\\longrightarrow\\; E = ${f3(s.crit)} \\cdot ${f2(s.se)} = ${f2(s.margin)}` +
    `\\;\\longrightarrow\\; [${f2(s.lower)},\\; ${f2(s.upper)}]`;
  renderTexInto(subFormula, texSub, false);

  const confPct = Math.round(s.confLevel * 100);
  const zeroInterp = s.containsZero
    ? `Como el <strong>0 está dentro del intervalo</strong>, no hay evidencia suficiente al ${confPct} % de confianza para afirmar que difiere el estrés medio entre ambas modalidades.`
    : s.lower > 0
      ? `Como todo el intervalo es <strong>positivo (no incluye al 0)</strong>, hay evidencia al ${confPct} % de confianza de que el estrés medio <strong>Presencial (A)</strong> supera al <strong>Híbrido (B)</strong>.`
      : `Como todo el intervalo es <strong>negativo (no incluye al 0)</strong>, hay evidencia al ${confPct} % de confianza de que el estrés medio <strong>Híbrido (B)</strong> supera al <strong>Presencial (A)</strong>.`;

  if (!s.verified) {
    titleH2.textContent = `Muestra actual (nA = ${s.nA}, nB = ${s.nB})`;
    statusP.textContent = `IC ${confPct} %: [${fmt(s.lower, 2)} , ${fmt(s.upper, 2)}] puntos`;
    badge.className = 'verdict-badge verdict-pending';
    badge.textContent = '⏳ Sin verificar';
    conclBox.className = 'conclusion-box';
    conclText.innerHTML =
      `<strong>Conclusión:</strong> Con un <strong>${confPct} % de confianza</strong>, la diferencia media de estrés (\\(\\mu_A - \\mu_B\\)) se estima entre <strong>${fmt(s.lower, 2)}</strong> y <strong>${fmt(s.upper, 2)} puntos</strong>. ${zeroInterp}`;
  } else {
    titleH2.textContent = `Estudio #${s.expNumber} (nA = ${s.nA}, nB = ${s.nB})`;
    statusP.textContent = `IC ${confPct} %: [${fmt(s.lower, 2)} , ${fmt(s.upper, 2)}] · Δ real = ${fmtSigned(state.delta, 2)} pts`;
    if (s.hit === 1) {
      badge.className = 'verdict-badge verdict-hit';
      badge.textContent = '✅ Cuenta = 1 (Δ dentro)';
      conclBox.className = 'conclusion-box is-hit';
      conclText.innerHTML =
        `<strong>Acierto (Cuenta = 1):</strong> El intervalo <strong>[${fmt(s.lower, 2)} , ${fmt(s.upper, 2)}]</strong> sí capturó la diferencia real <strong>Δ = ${fmtSigned(state.delta, 2)} pts</strong>. ${zeroInterp}`;
    } else {
      badge.className = 'verdict-badge verdict-miss';
      badge.textContent = '❌ Cuenta = 0 (Error Tipo I)';
      conclBox.className = 'conclusion-box is-miss';
      conclText.innerHTML =
        `<strong>Fuera (Cuenta = 0 · Error Tipo I):</strong> El intervalo <strong>[${fmt(s.lower, 2)} , ${fmt(s.upper, 2)}]</strong> no capturó la diferencia real <strong>Δ = ${fmtSigned(state.delta, 2)} pts</strong>. ${zeroInterp}`;
    }
  }
  if (window.renderMathInElement) {
    window.renderMathInElement(conclBox, {
      delimiters: [
        { left: '\\(', right: '\\)', display: false },
        { left: '\\[', right: '\\]', display: true }
      ],
      throwOnError: false
    });
  }
}

/* =========================================================
   MUESTRAS A Y B EXTRAÍDAS
   ========================================================= */

function renderDualSamplesGrid() {
  const wrap = document.getElementById('dual-samples-wrap');
  const title = document.getElementById('samples-title');
  const pill = document.getElementById('samples-pill');
  const s = state.currentSample;

  if (!s) {
    title.textContent = `Muestras Extraídas (nA=${state.nA}, nB=${state.nB})`;
    pill.textContent = 'Estrés (0–100)';
    wrap.innerHTML = `<div class="empty-state">Sin muestras extraídas aún</div>`;
    return;
  }

  title.textContent = s.verified
    ? `Estudio #${s.expNumber} (${s.nA + s.nB} personas)`
    : `Muestras actuales (${s.nA + s.nB} personas)`;
  pill.textContent = `x̄A=${fmt(s.meanA, 1)} · x̄B=${fmt(s.meanB, 1)}`;

  const MAX_SHOW = 60;
  const renderCol = (list, cls, label, mean, sd) => {
    const items = list.slice(0, MAX_SHOW).map((e) => `
      <div class="emp-pill" title="${e.id}: ${fmt(e.stress, 1)} pts">
        <span class="emp-id">${e.id}</span>
        <span class="emp-val">${fmt(e.stress, 1)}</span>
      </div>`).join('');
    const extra = list.length > MAX_SHOW
      ? `<div class="overflow-note">Mostrando ${MAX_SHOW} de ${list.length}</div>`
      : '';
    return `
      <div class="group-col ${cls}">
        <div class="group-col-head">
          <span>${label} (n=${list.length})</span>
          <span>x̄=${fmt(mean, 1)} · s=${fmt(sd, 1)}</span>
        </div>
        <div class="emp-mini-grid">${items}${extra}</div>
      </div>`;
  };

  wrap.innerHTML =
    renderCol(s.groupA, 'group-col-a', 'Grupo A · Presencial', s.meanA, s.sA) +
    renderCol(s.groupB, 'group-col-b', 'Grupo B · Híbrido', s.meanB, s.sB);
}

/* =========================================================
   SVG 1: INTERVALO ACTUAL PARA Δ = μA − μB
   ========================================================= */

function renderCurrentIntervalSVG() {
  const svg = document.getElementById('svg-current-ci');
  const W = 860, H = 215;
  const padL = 55, padR = 55;
  const plotW = W - padL - padR;
  const s = state.currentSample;

  if (!s) {
    svg.innerHTML = `
      <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
      <line x1="${padL}" y1="138" x2="${W - padR}" y2="138" stroke="#CBD5E1" stroke-width="2"/>
      ${[-20, -10, 0, 10, 20].map((v) => {
        const x = padL + ((v + 20) / 40) * plotW;
        return `
          <line x1="${x}" y1="133" x2="${x}" y2="143" stroke="#94A3B8" stroke-width="1.5"/>
          <text x="${x}" y="161" text-anchor="middle" font-size="12" fill="#64748B">${v}</text>`;
      }).join('')}
      <text x="${W / 2}" y="88" text-anchor="middle" font-size="15" font-weight="700" fill="#64748B">
        Diferencia μA − μB (puntos) · Pulsa «1. Muestrear» o «⚡ +1 Clic»
      </text>`;
    return;
  }

  let minX = -25, maxX = 25;
  if (state.zoomMode) {
    const anchor = s.verified ? state.delta : s.diff;
    let halfSpan = Math.max(
      10,
      Math.ceil(Math.abs(s.lower - anchor) + 3),
      Math.ceil(Math.abs(s.upper - anchor) + 3),
      Math.ceil(Math.abs(0 - anchor) + 3)
    );
    if (s.verified) {
      state.experiments.forEach((e) => {
        halfSpan = Math.max(
          halfSpan,
          Math.ceil(Math.abs(e.lower - anchor) + 3),
          Math.ceil(Math.abs(e.upper - anchor) + 3)
        );
      });
    }
    minX = anchor - halfSpan;
    maxX = anchor + halfSpan;
  }

  const xScale = (v) => padL + ((v - minX) / (maxX - minX)) * plotW;
  const range = maxX - minX;
  const step = range <= 20 ? 2 : range <= 45 ? 5 : 10;
  const firstTick = Math.ceil(minX / step) * step;

  let ticksHTML = '';
  for (let v = firstTick; v <= maxX; v += step) {
    const tx = xScale(v);
    ticksHTML += `
      <line x1="${tx}" y1="158" x2="${tx}" y2="165" stroke="#94A3B8" stroke-width="1.4"/>
      <text x="${tx}" y="182" text-anchor="middle" font-size="12" fill="#64748B">${v}</text>`;
  }

  const xLow = xScale(Math.max(minX, s.lower));
  const xHigh = xScale(Math.min(maxX, s.upper));
  const xDiff = xScale(s.diff);
  const xZero = xScale(0);

  let ciColor = '#1D5B9B';
  let ciFill = '#E7F1FC';
  if (s.verified) {
    ciColor = s.hit === 1 ? '#16794B' : '#C92A2A';
    ciFill = s.hit === 1 ? '#E6F6EE' : '#FFE9E9';
  }

  const zeroLineHTML = (0 >= minX && 0 <= maxX) ? `
    <line x1="${xZero}" y1="36" x2="${xZero}" y2="160" stroke="#64748B" stroke-width="2" stroke-dasharray="3,3"/>
    <text x="${xZero}" y="47" text-anchor="middle" font-size="11" font-weight="700" fill="#475569">0 (igualdad)</text>
  ` : '';

  let deltaHTML = '';
  if (s.verified) {
    const xD = xScale(state.delta);
    deltaHTML = `
      <line x1="${xD}" y1="22" x2="${xD}" y2="160" stroke="#5B3FA8" stroke-width="3" stroke-dasharray="6,4"/>
      <rect x="${xD - 58}" y="5" width="116" height="23" rx="11" fill="#5B3FA8"/>
      <text x="${xD}" y="20" text-anchor="middle" font-size="12" font-weight="700" fill="#FFFFFF">
        Δ real = ${fmtSigned(state.delta, 2)}
      </text>`;
  } else {
    deltaHTML = `
      <rect x="${W / 2 - 74}" y="6" width="148" height="23" rx="11" fill="#FEF3C7" stroke="#F59E0B"/>
      <text x="${W / 2}" y="21" text-anchor="middle" font-size="12" font-weight="700" fill="#92400E">
        🔒 Δ real oculta
      </text>`;
  }

  const showArmLabels = (xHigh - xLow) > 125;

  svg.innerHTML = `
    <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
    <rect x="${xLow}" y="56" width="${Math.max(2, xHigh - xLow)}" height="64" rx="8" fill="${ciFill}" opacity="0.88"/>

    ${zeroLineHTML}

    <line x1="${padL}" y1="158" x2="${W - padR}" y2="158" stroke="#94A3B8" stroke-width="1.8"/>
    ${ticksHTML}
    <text x="${W / 2}" y="203" text-anchor="middle" font-size="12" font-weight="700" fill="#64748B">
      Diferencia de estrés medio: μA (Presencial) − μB (Híbrido) [puntos]
    </text>

    ${showArmLabels ? `
      <text x="${(xLow + xDiff) / 2}" y="66" text-anchor="middle" font-size="11" font-weight="700" fill="${ciColor}">−E (${fmt(s.margin, 2)})</text>
      <text x="${(xDiff + xHigh) / 2}" y="66" text-anchor="middle" font-size="11" font-weight="700" fill="${ciColor}">+E (${fmt(s.margin, 2)})</text>
    ` : ''}

    <line x1="${xLow}" y1="90" x2="${xHigh}" y2="90" stroke="${ciColor}" stroke-width="6" stroke-linecap="round"/>
    <line x1="${xLow}" y1="76" x2="${xLow}" y2="104" stroke="${ciColor}" stroke-width="4" stroke-linecap="round"/>
    <line x1="${xHigh}" y1="76" x2="${xHigh}" y2="104" stroke="${ciColor}" stroke-width="4" stroke-linecap="round"/>
    <circle cx="${xDiff}" cy="90" r="7.5" fill="#FFFFFF" stroke="${ciColor}" stroke-width="4"/>

    <text x="${xLow}" y="124" text-anchor="middle" font-size="12" font-weight="700" fill="${ciColor}">${fmt(s.lower, 2)}</text>
    <text x="${xDiff}" y="142" text-anchor="middle" font-size="12" font-weight="700" fill="#1E293B">Δ̂ = ${fmtSigned(s.diff, 2)}</text>
    <text x="${xHigh}" y="124" text-anchor="middle" font-size="12" font-weight="700" fill="${ciColor}">${fmt(s.upper, 2)}</text>

    ${deltaHTML}
  `;
}

/* =========================================================
   SVG 2: HISTORIAL DE INTERVALOS
   ========================================================= */

function renderHistorySVG() {
  const svg = document.getElementById('svg-history');
  const exps = state.experiments;
  const W = 500;

  if (exps.length === 0) {
    svg.setAttribute('viewBox', `0 0 ${W} 210`);
    svg.innerHTML = `
      <rect x="0" y="0" width="${W}" height="210" fill="#FCFBF9"/>
      <text x="${W / 2}" y="110" text-anchor="middle" font-size="13.5" font-weight="700" fill="#94A3B8">
        Sin intervalos verificados aún
      </text>`;
    return;
  }

  const rowH = 30, topPad = 36, botPad = 24;
  const H = Math.max(210, topPad + exps.length * rowH + botPad);
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);

  const padL = 54, padR = 54, plotW = W - padL - padR;
  let halfSpan = 12;
  exps.forEach((e) => {
    halfSpan = Math.max(halfSpan, Math.ceil(Math.abs(e.lower - state.delta) + 3), Math.ceil(Math.abs(e.upper - state.delta) + 3));
  });
  const minX = state.delta - halfSpan;
  const maxX = state.delta + halfSpan;
  const xScale = (v) => padL + ((v - minX) / (maxX - minX)) * plotW;
  const xD = xScale(state.delta);

  const rowsHTML = exps.map((e, idx) => {
    const y = topPad + idx * rowH + rowH / 2;
    const x1 = xScale(Math.max(minX, e.lower));
    const x2 = xScale(Math.min(maxX, e.upper));
    const xm = xScale(e.diff);
    const isSel = state.selectedExpId === e.expNumber;
    const col = e.hit === 1 ? '#16794B' : '#C92A2A';
    const bg = e.hit === 1 ? '#E6F6EE' : '#FFE9E9';
    return `
      <g class="hist-row-clickable" data-exp="${e.expNumber}">
        <rect class="row-bg" x="4" y="${y - rowH / 2 + 2}" width="${W - 8}" height="${rowH - 4}" rx="7"
              fill="${isSel ? '#EDE9FE' : 'transparent'}" stroke="${isSel ? '#8B5CF6' : 'transparent'}" stroke-width="1.2"/>
        <text x="27" y="${y + 4}" text-anchor="middle" font-size="11.5" font-weight="700" fill="#475569">#${e.expNumber}</text>
        <line x1="${x1}" y1="${y}" x2="${x2}" y2="${y}" stroke="${col}" stroke-width="3.5" stroke-linecap="round"/>
        <line x1="${x1}" y1="${y - 5}" x2="${x1}" y2="${y + 5}" stroke="${col}" stroke-width="2.1"/>
        <line x1="${x2}" y1="${y - 5}" x2="${x2}" y2="${y + 5}" stroke="${col}" stroke-width="2.1"/>
        <circle cx="${xm}" cy="${y}" r="4" fill="#FFFFFF" stroke="${col}" stroke-width="2.4"/>
        <rect x="${W - 49}" y="${y - 10}" width="38" height="20" rx="10" fill="${bg}" stroke="${col}" stroke-width="1"/>
        <text x="${W - 30}" y="${y + 4}" text-anchor="middle" font-size="12" font-weight="700" fill="${col}">${e.hit}</text>
      </g>`;
  }).join('');

  svg.innerHTML = `
    <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
    <text x="27" y="21" text-anchor="middle" font-size="11" font-weight="700" fill="#64748B">Est.</text>
    <text x="${W - 30}" y="21" text-anchor="middle" font-size="11" font-weight="700" fill="#64748B">Cuenta</text>
    ${rowsHTML}
    <line x1="${xD}" y1="26" x2="${xD}" y2="${H - 14}" stroke="#5B3FA8" stroke-width="2.2" stroke-dasharray="5,4"/>
    <rect x="${xD - 50}" y="4" width="100" height="20" rx="10" fill="#5B3FA8"/>
    <text x="${xD}" y="18" text-anchor="middle" font-size="11" font-weight="700" fill="#FFFFFF">Δ = ${fmtSigned(state.delta, 1)}</text>
  `;

  svg.querySelectorAll('.hist-row-clickable').forEach((g) => {
    g.addEventListener('click', () => {
      const id = Number(g.getAttribute('data-exp'));
      const found = state.experiments.find((x) => x.expNumber === id);
      if (found) {
        state.selectedExpId = id;
        state.currentSample = found;
        updateAllViews();
      }
    });
  });
}

/* =========================================================
   SVG 3 (VISTA 2): CAMPANA DE CONFIANZA Y α/2
   ========================================================= */

function renderBellSVG() {
  const svg = document.getElementById('svg-bell');
  const W = 860, H = 340;
  const padL = 55, padR = 55, baseY = 265, topY = 48;
  const plotW = W - padL - padR, plotH = baseY - topY;

  const conf = state.bellConf;
  const alpha = 1 - conf;
  const halfAlpha = alpha / 2;
  const useZ = state.method === 'z';
  const df = state.currentSample && Number.isFinite(state.currentSample.df)
    ? state.currentSample.df
    : (state.nA + state.nB - 2);
  const crit = useZ ? normalInv(1 - halfAlpha) : studentTInv(1 - halfAlpha, df);
  const sym = useZ ? 'Z*' : 't*';

  const maxX = 4.0;
  const xScale = (x) => padL + ((x + maxX) / (2 * maxX)) * plotW;
  const pdf = (x) => (useZ ? normalPDF(x) : studentTPDF(x, df));
  const yMax = pdf(0);
  const yScale = (x) => baseY - (pdf(x) / yMax) * plotH;

  function areaPath(a, b, steps = 80) {
    let d = `M ${xScale(a).toFixed(1)} ${baseY}`;
    for (let i = 0; i <= steps; i++) {
      const v = a + ((b - a) * i) / steps;
      d += ` L ${xScale(v).toFixed(1)} ${yScale(v).toFixed(1)}`;
    }
    return d + ` L ${xScale(b).toFixed(1)} ${baseY} Z`;
  }

  let curveD = '';
  for (let i = 0; i <= 150; i++) {
    const v = -maxX + (2 * maxX * i) / 150;
    curveD += (i === 0 ? 'M ' : ' L ') + `${xScale(v).toFixed(1)} ${yScale(v).toFixed(1)}`;
  }

  const xCritL = xScale(-crit), xCritR = xScale(crit), xZero = xScale(0);
  const isCum = state.bellFocus === 'cum';
  let centerFill = 'rgba(22, 121, 75, 0.20)', leftFill = 'rgba(201, 42, 42, 0.34)', rightFill = 'rgba(201, 42, 42, 0.34)';
  let banner = '';

  if (state.bellFocus === 'both') {
    banner = `α = ${fmt(alpha * 100, 0)} %  →  α/2 = ${fmt(halfAlpha * 100, 1)} % (izq.) + ${fmt(halfAlpha * 100, 1)} % (der.)  →  ${sym} = ± ${fmt(crit, 3)}`;
  } else if (state.bellFocus === 'upper') {
    centerFill = leftFill = 'rgba(148, 163, 184, 0.14)';
    rightFill = 'rgba(201, 42, 42, 0.55)';
    banner = `Cola derecha: α/2 = ${fmt(halfAlpha, 4)}  →  ${sym} = ${fmt(crit, 3)}`;
  } else {
    centerFill = leftFill = 'rgba(29, 91, 155, 0.26)';
    rightFill = 'rgba(201, 42, 42, 0.22)';
    banner = `Cola izquierda (Walpole): 1 − α/2 = ${fmt(1 - halfAlpha, 4)} (${fmt((1 - halfAlpha) * 100, 1)} %)  →  ${sym} = ${fmt(crit, 3)}`;
  }

  let pinHTML = '';
  if (state.showSampleOnBell && state.deltaUnlocked && state.currentSample && state.currentSample.verified) {
    const val = state.currentSample.statObs;
    const clamped = Math.max(-maxX + 0.12, Math.min(maxX - 0.12, val));
    const px = xScale(clamped);
    const col = Math.abs(val) <= crit ? '#16794B' : '#C92A2A';
    pinHTML = `
      <line x1="${px}" y1="74" x2="${px}" y2="${baseY}" stroke="${col}" stroke-width="2.6"/>
      <circle cx="${px}" cy="${baseY}" r="6" fill="${col}" stroke="#FFF" stroke-width="2"/>
      <rect x="${px - 54}" y="48" width="108" height="24" rx="12" fill="${col}"/>
      <text x="${px}" y="64" text-anchor="middle" font-size="11.5" font-weight="700" fill="#FFFFFF">
        ${useZ ? 'Z' : 't'} = ${fmt(val, 2)}
      </text>`;
  }

  document.getElementById('vc-conf-title').textContent = `1 − α = ${Math.round(conf * 100)} %`;
  document.getElementById('vc-alpha-title').textContent = `α = ${fmt(alpha * 100, 0)} % → ${fmt(halfAlpha * 100, 1)} % + ${fmt(halfAlpha * 100, 1)} %`;
  document.getElementById('vc-crit-title').textContent = `${sym} = ± ${fmt(crit, 3)}`;
  document.getElementById('vc-crit-desc').textContent = useZ
    ? `Normal Z · acumulada 1 − α/2 = ${fmt(1 - halfAlpha, 4)}`
    : `t Welch (gl ≈ ${fmt(df, 1)}) · 1 − α/2 = ${fmt(1 - halfAlpha, 4)}`;

  svg.innerHTML = `
    <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
    <rect x="35" y="10" width="${W - 70}" height="28" rx="14" fill="#F1ECFD"/>
    <text x="${W / 2}" y="28" text-anchor="middle" font-size="12.5" font-weight="700" fill="#4C2E9B">${banner}</text>
    <path d="${areaPath(-maxX, -crit, 45)}" fill="${leftFill}"/>
    <path d="${areaPath(-crit, crit, 95)}" fill="${centerFill}"/>
    <path d="${areaPath(crit, maxX, 45)}" fill="${rightFill}"/>
    <path d="${curveD}" fill="none" stroke="#1E293B" stroke-width="2.6"/>
    <line x1="${xCritL}" y1="${yScale(-crit)}" x2="${xCritL}" y2="${baseY}" stroke="#5B3FA8" stroke-width="2.4" stroke-dasharray="5,4"/>
    <line x1="${xCritR}" y1="${yScale(crit)}" x2="${xCritR}" y2="${baseY}" stroke="#5B3FA8" stroke-width="2.4" stroke-dasharray="5,4"/>
    <line x1="${xZero}" y1="${topY}" x2="${xZero}" y2="${baseY}" stroke="#94A3B8" stroke-width="1.2" stroke-dasharray="3,4"/>
    <line x1="${padL}" y1="${baseY}" x2="${W - padR}" y2="${baseY}" stroke="#475569" stroke-width="1.8"/>

    <text x="${xZero}" y="175" text-anchor="middle" font-size="17.5" font-weight="700" fill="${isCum ? '#1D5B9B' : '#16794B'}">
      ${isCum ? `Área izq. = ${fmt((1 - halfAlpha) * 100, 1)} %` : `${Math.round(conf * 100)} % central`}
    </text>
    <text x="${xZero}" y="196" text-anchor="middle" font-size="12.5" font-weight="700" fill="${isCum ? '#1D5B9B' : '#16794B'}">
      ${isCum ? `(1 − α/2 = ${fmt(1 - halfAlpha, 4)})` : `(1 − α = ${fmt(conf, 2)})`}
    </text>

    <text x="${Math.min(W - 95, xCritR + 54)}" y="232" text-anchor="middle" font-size="13" font-weight="700" fill="#C92A2A">α/2 = ${fmt(halfAlpha * 100, 1)} %</text>
    <text x="${Math.min(W - 95, xCritR + 54)}" y="248" text-anchor="middle" font-size="11.5" fill="#C92A2A">(${fmt(halfAlpha, 4)})</text>

    <rect x="${xCritL - 46}" y="${baseY + 8}" width="92" height="24" rx="6" fill="#5B3FA8"/>
    <text x="${xCritL}" y="${baseY + 24}" text-anchor="middle" font-size="12" font-weight="700" fill="#FFFFFF">−${sym} = −${fmt(crit, 3)}</text>
    <text x="${xZero}" y="${baseY + 23}" text-anchor="middle" font-size="13" font-weight="700" fill="#475569">0</text>
    <rect x="${xCritR - 46}" y="${baseY + 8}" width="92" height="24" rx="6" fill="#5B3FA8"/>
    <text x="${xCritR}" y="${baseY + 24}" text-anchor="middle" font-size="12" font-weight="700" fill="#FFFFFF">+${sym} = +${fmt(crit, 3)}</text>

    <text x="${W / 2}" y="318" text-anchor="middle" font-size="12" fill="#64748B">
      ${useZ ? 'Normal Estándar Z ~ N(0, 1)' : `t de Student · Welch (gl ≈ ${fmt(df, 1)})`}
    </text>
    ${pinHTML}
  `;
}

/* =========================================================
   SVG 4 (VISTA 3): COMPARADOR Z vs t DE WELCH
   ========================================================= */

function renderZTCompareSVG() {
  const svg = document.getElementById('svg-zt-compare');
  const W = 560, H = 255;
  const padL = 40, padR = 40, baseY = 185, topY = 26;
  const plotW = W - padL - padR, plotH = baseY - topY;

  const n = state.ztSampleN;
  const df = 2 * n - 2; // aproximación equilibrada
  const zCrit = normalInv(0.975);
  const tCrit = studentTInv(0.975, df);
  const maxX = 4.2;

  const xScale = (x) => padL + ((x + maxX) / (2 * maxX)) * plotW;
  const yMax = normalPDF(0);
  const yNorm = (x) => baseY - (normalPDF(x) / yMax) * plotH;
  const yStud = (x) => baseY - (studentTPDF(x, df) / yMax) * plotH;

  let pathZ = '', pathT = '';
  for (let i = 0; i <= 130; i++) {
    const x = -maxX + (2 * maxX * i) / 130;
    pathZ += (i === 0 ? 'M ' : ' L ') + `${xScale(x).toFixed(1)} ${yNorm(x).toFixed(1)}`;
    pathT += (i === 0 ? 'M ' : ' L ') + `${xScale(x).toFixed(1)} ${yStud(x).toFixed(1)}`;
  }

  document.getElementById('zt-n-label').textContent = `n = ${n} por grupo (gl ≈ ${df})`;
  document.getElementById('cmp-z-val').textContent = `± ${fmt(zCrit, 3)}`;
  document.getElementById('cmp-t-label').textContent = `Welch t* (gl=${df})`;
  document.getElementById('cmp-t-val').textContent = `± ${fmt(tCrit, 3)}`;
  document.getElementById('cmp-diff-val').textContent = `+ ${fmt(((tCrit - zCrit) / zCrit) * 100, 1)} %`;

  svg.innerHTML = `
    <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
    <line x1="65" y1="18" x2="92" y2="18" stroke="#1D5B9B" stroke-width="2.5" stroke-dasharray="6,4"/>
    <text x="98" y="22" font-size="12" font-weight="700" fill="#1D5B9B">Normal Z</text>
    <line x1="235" y1="18" x2="262" y2="18" stroke="#5B3FA8" stroke-width="3"/>
    <text x="268" y="22" font-size="12" font-weight="700" fill="#5B3FA8">t de Welch (gl ≈ ${df})</text>
    <path d="${pathZ}" fill="none" stroke="#1D5B9B" stroke-width="2.3" stroke-dasharray="6,4"/>
    <path d="${pathT}" fill="none" stroke="#5B3FA8" stroke-width="3"/>
    <line x1="${padL}" y1="${baseY}" x2="${W - padR}" y2="${baseY}" stroke="#64748B" stroke-width="1.6"/>
    <text x="44" y="214" font-size="11.5" font-weight="700" fill="#1D5B9B">Z:</text>
    <line x1="${xScale(-zCrit)}" y1="210" x2="${xScale(zCrit)}" y2="210" stroke="#1D5B9B" stroke-width="5" stroke-linecap="round"/>
    <text x="44" y="238" font-size="11.5" font-weight="700" fill="#5B3FA8">t:</text>
    <line x1="${xScale(-tCrit)}" y1="234" x2="${xScale(tCrit)}" y2="234" stroke="#5B3FA8" stroke-width="5" stroke-linecap="round"/>
  `;
}

/* =========================================================
   VISTA 4: TAMAÑO IDEAL POR GRUPO
   ========================================================= */

function renderSampleSizeView() {
  const eqBox = document.getElementById('size-equation-box');
  const svg = document.getElementById('svg-sample-size');
  const btnApply = document.getElementById('btn-apply-ideal-n');
  if (!eqBox || !svg) return;

  const conf = state.sizeConf;
  const sA = Math.max(1, state.sizeSA || 12);
  const sB = Math.max(1, state.sizeSB || 15);
  const E = Math.max(0.5, state.sizeE || 3);

  const zRaw = normalInv(1 - (1 - conf) / 2);
  const z = Math.abs(conf - 0.95) < 1e-6 ? 1.96 : Math.round(zRaw * 1000) / 1000;
  const rawN = (z * z * (sA * sA + sB * sB)) / (E * E);
  const idealN = Math.max(5, Math.ceil(rawN));
  state.idealN = idealN;

  if (btnApply) btnApply.textContent = `🎯 Simular con n = ${idealN} por grupo`;

  const fz = fmt(z, z === 1.96 ? 2 : 3).replace(',', '{,}');
  const fsa = fmt(sA, sA % 1 === 0 ? 0 : 1).replace(',', '{,}');
  const fsb = fmt(sB, sB % 1 === 0 ? 0 : 1).replace(',', '{,}');
  const fe = fmt(E, E % 1 === 0 ? 0 : 1).replace(',', '{,}');
  const fraw = fmt(rawN, 2).replace(',', '{,}');

  const tex =
    `n \\ge \\frac{Z_{1-\\alpha/2}^2\\,(s_A^2 + s_B^2)}{E^2} = ` +
    `\\frac{${fz}^2\\,(${fsa}^2 + ${fsb}^2)}{${fe}^2} = ${fraw}` +
    `\\;\\Longrightarrow\\; \\mathbf{n_A = n_B = ${idealN}}\\;(\\text{total } ${2 * idealN})`;
  renderTexInto(eqBox, tex, true);

  const W = 860, H = 250;
  const padL = 62, padR = 45, topY = 26, baseY = 205;
  const plotW = W - padL - padR, plotH = baseY - topY;

  const minN = 10;
  const maxN = Math.max(240, Math.ceil((idealN * 1.45) / 20) * 20);
  const errAt = (nv) => z * Math.sqrt((sA * sA + sB * sB) / nv);
  const maxErr = Math.max(errAt(minN) * 1.05, E * 1.5);

  const xScale = (nv) => padL + ((nv - minN) / (maxN - minN)) * plotW;
  const yScale = (ev) => baseY - (Math.min(maxErr, ev) / maxErr) * plotH;

  let curveD = '';
  for (let i = 0; i <= 120; i++) {
    const nv = minN + ((maxN - minN) * i) / 120;
    curveD += (i === 0 ? 'M ' : ' L ') + `${xScale(nv).toFixed(1)} ${yScale(errAt(nv)).toFixed(1)}`;
  }

  const yTargetE = yScale(E);
  const xIdeal = xScale(Math.min(maxN, idealN));
  const yIdeal = yScale(errAt(idealN));
  const x30 = xScale(30), e30 = errAt(30), y30 = yScale(e30);

  let ticksX = '';
  const stepN = maxN <= 300 ? 40 : 100;
  for (let nv = stepN; nv <= maxN; nv += stepN) {
    const tx = xScale(nv);
    ticksX += `<line x1="${tx}" y1="${baseY}" x2="${tx}" y2="${baseY + 5}" stroke="#64748B" stroke-width="1.3"/>
               <text x="${tx}" y="${baseY + 20}" text-anchor="middle" font-size="12" fill="#475569">${nv}</text>`;
  }

  svg.innerHTML = `
    <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
    <line x1="${padL}" y1="${yTargetE}" x2="${W - padR}" y2="${yTargetE}" stroke="#16794B" stroke-width="2" stroke-dasharray="6,4"/>
    <text x="${W - padR - 6}" y="${yTargetE - 7}" text-anchor="end" font-size="12" font-weight="700" fill="#16794B">Meta E = ± ${fmt(E, 1)} pts</text>
    <path d="${curveD}" fill="none" stroke="#1D5B9B" stroke-width="3"/>

    <line x1="${x30}" y1="${y30}" x2="${x30}" y2="${baseY}" stroke="#D97706" stroke-width="1.8" stroke-dasharray="4,3"/>
    <circle cx="${x30}" cy="${y30}" r="5.5" fill="#D97706" stroke="#FFF" stroke-width="2"/>
    <text x="${x30 + 8}" y="${y30 - 8}" font-size="12" font-weight="700" fill="#B45309">n=30 (±${fmt(e30, 1)})</text>

    <line x1="${xIdeal}" y1="${yIdeal}" x2="${xIdeal}" y2="${baseY}" stroke="#5B3FA8" stroke-width="2.4" stroke-dasharray="5,3"/>
    <circle cx="${xIdeal}" cy="${yIdeal}" r="7" fill="#5B3FA8" stroke="#FFF" stroke-width="2.2"/>
    <rect x="${Math.min(W - padR - 126, Math.max(padL + 4, xIdeal - 63))}" y="${Math.max(8, yIdeal - 34)}" width="126" height="24" rx="12" fill="#5B3FA8"/>
    <text x="${Math.min(W - padR - 63, Math.max(padL + 67, xIdeal))}" y="${Math.max(24, yIdeal - 18)}" text-anchor="middle" font-size="12" font-weight="700" fill="#FFFFFF">Ideal: n = ${idealN}</text>

    <line x1="${padL}" y1="${topY}" x2="${padL}" y2="${baseY}" stroke="#64748B" stroke-width="1.6"/>
    <line x1="${padL}" y1="${baseY}" x2="${W - padR}" y2="${baseY}" stroke="#64748B" stroke-width="1.6"/>
    ${ticksX}
    <text x="${W / 2}" y="242" text-anchor="middle" font-size="12" font-weight="700" fill="#64748B">Tamaño de muestra por grupo (nA = nB = n)</text>
    <text x="18" y="${(topY + baseY) / 2}" transform="rotate(-90 18 ${(topY + baseY) / 2})" text-anchor="middle" font-size="12" font-weight="700" fill="#64748B">Margen ±E (pts)</text>
  `;
}

/* =========================================================
   SVG 5 (VISTA 5): POBLACIONES REALES A Y B
   ========================================================= */

function renderPopulationSVG() {
  const svg = document.getElementById('svg-population');
  const W = 860, H = 315;

  if (!state.deltaUnlocked) {
    svg.innerHTML = `
      <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
      <rect x="190" y="72" width="480" height="170" rx="18" fill="#FEF3C7" stroke="#F59E0B" stroke-width="2" stroke-dasharray="7,5"/>
      <text x="${W / 2}" y="132" text-anchor="middle" font-size="23" font-weight="700" fill="#92400E">🔒 Poblaciones Ocultas</text>
      <text x="${W / 2}" y="166" text-anchor="middle" font-size="14" font-weight="700" fill="#92400E">μA, μB y Δ = μA − μB permanecen ocultas.</text>
      <text x="${W / 2}" y="192" text-anchor="middle" font-size="13" fill="#B45309">Construye y verifica al menos un intervalo en la pestaña 1 para revelarlas.</text>`;
    return;
  }

  const padL = 60, padR = 45, topY = 44, baseY = 260;
  const plotW = W - padL - padR, plotH = baseY - topY;
  const maxBin = Math.max(...state.binsA, ...state.binsB, 1);
  const xScale = (v) => padL + (v / 100) * plotW;

  const drawCurve = (mu, sd, color, fill) => {
    let d = `M ${xScale(0).toFixed(1)} ${baseY}`;
    for (let s = 0; s <= 120; s++) {
      const v = (s / 120) * 100;
      const z = (v - mu) / sd;
      const expected = POP_N * 4 * (Math.exp(-0.5 * z * z) / (sd * Math.sqrt(2 * Math.PI)));
      const y = baseY - (expected / (maxBin * 1.08)) * (plotH - 12);
      d += ` L ${xScale(v).toFixed(1)} ${y.toFixed(1)}`;
    }
    return `<path d="${d} L ${xScale(100).toFixed(1)} ${baseY} Z" fill="${fill}" stroke="${color}" stroke-width="2.6"/>`;
  };

  const xMuA = xScale(state.muA), xMuB = xScale(state.muB);
  const ticksHTML = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100].map((v) => `
    <line x1="${xScale(v)}" y1="${baseY}" x2="${xScale(v)}" y2="${baseY + 6}" stroke="#64748B" stroke-width="1.3"/>
    <text x="${xScale(v)}" y="${baseY + 22}" text-anchor="middle" font-size="12" fill="#475569">${v}</text>`).join('');

  svg.innerHTML = `
    <rect x="0" y="0" width="${W}" height="${H}" fill="#FCFBF9"/>
    ${drawCurve(state.muB, state.sdB, '#C2410C', 'rgba(194, 65, 12, 0.16)')}
    ${drawCurve(state.muA, state.sdA, '#1D5B9B', 'rgba(29, 91, 155, 0.18)')}

    <line x1="${xMuA}" y1="30" x2="${xMuA}" y2="${baseY}" stroke="#1D5B9B" stroke-width="2.6" stroke-dasharray="5,4"/>
    <rect x="${xMuA - 48}" y="8" width="96" height="22" rx="11" fill="#1D5B9B"/>
    <text x="${xMuA}" y="23" text-anchor="middle" font-size="11.5" font-weight="700" fill="#FFFFFF">μA = ${fmt(state.muA, 1)}</text>

    <line x1="${xMuB}" y1="54" x2="${xMuB}" y2="${baseY}" stroke="#C2410C" stroke-width="2.6" stroke-dasharray="5,4"/>
    <rect x="${xMuB - 48}" y="34" width="96" height="22" rx="11" fill="#C2410C"/>
    <text x="${xMuB}" y="49" text-anchor="middle" font-size="11.5" font-weight="700" fill="#FFFFFF">μB = ${fmt(state.muB, 1)}</text>

    <line x1="${padL}" y1="${baseY}" x2="${W - padR}" y2="${baseY}" stroke="#475569" stroke-width="1.8"/>
    ${ticksHTML}
    <text x="${W / 2}" y="298" text-anchor="middle" font-size="12.5" font-weight="700" fill="#5B3FA8">
      Diferencia real: Δ = μA − μB = ${fmtSigned(state.delta, 2)} puntos (σA = ${fmt(state.sdA, 1)}, σB = ${fmt(state.sdB, 1)})
    </text>
  `;
}

/* =========================================================
   EVENTOS
   ========================================================= */

function stopBatchAnimation() {
  if (state.batchTimer !== null) {
    clearTimeout(state.batchTimer);
    state.batchTimer = null;
  }
  const b5 = document.getElementById('btn-quick-five');
  const b20 = document.getElementById('btn-quick-twenty');
  if (b5) b5.textContent = '+5';
  if (b20) b20.textContent = '+20';
}

function runAnimatedBatch(totalSteps, delayMs, triggerBtn) {
  if (state.batchTimer !== null) {
    stopBatchAnimation();
    return;
  }
  let done = 0;
  function step() {
    const s = drawTwoSamples();
    state.currentSample = s;
    verifySampleObj(s);
    updateAllViews();
    scrollHistoryToBottom();
    done++;
    if (triggerBtn) triggerBtn.textContent = `⏹ ${done}/${totalSteps}`;
    if (done < totalSteps) {
      state.batchTimer = setTimeout(step, delayMs);
    } else {
      stopBatchAnimation();
    }
  }
  step();
}

function initEvents() {
  document.querySelectorAll('.tab-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      const tab = btn.getAttribute('data-tab');
      document.querySelectorAll('.tab-btn').forEach((b) => {
        b.classList.toggle('active', b === btn);
        b.setAttribute('aria-selected', b === btn ? 'true' : 'false');
      });
      document.querySelectorAll('.view').forEach((v) => v.classList.toggle('active', v.id === `view-${tab}`));
    });
  });

  document.getElementById('btn-draw').addEventListener('click', () => {
    stopBatchAnimation();
    state.selectedExpId = null;
    state.currentSample = drawTwoSamples();
    updateAllViews();
  });

  document.getElementById('btn-verify').addEventListener('click', () => {
    stopBatchAnimation();
    if (state.currentSample && !state.currentSample.verified) {
      verifySampleObj(state.currentSample);
      updateAllViews();
      scrollHistoryToBottom();
    }
  });

  document.getElementById('btn-quick-one').addEventListener('click', () => {
    stopBatchAnimation();
    const sample = drawTwoSamples();
    state.currentSample = sample;
    verifySampleObj(sample);
    updateAllViews();
    scrollHistoryToBottom();
  });

  document.getElementById('btn-quick-five').addEventListener('click', (e) => {
    runAnimatedBatch(5, 260, e.currentTarget);
  });

  document.getElementById('btn-quick-twenty').addEventListener('click', (e) => {
    runAnimatedBatch(20, 130, e.currentTarget);
  });

  document.getElementById('btn-new-pop').addEventListener('click', () => {
    stopBatchAnimation();
    generatePopulations(false);
    updateAllViews();
  });

  document.getElementById('btn-clear-history').addEventListener('click', () => {
    stopBatchAnimation();
    state.experiments = [];
    state.selectedExpId = null;
    state.currentSample = null;
    updateAllViews();
  });

  document.querySelectorAll('#conf-pills .pill-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#conf-pills .pill-btn').forEach((b) => b.classList.toggle('active', b === btn));
      state.confLevel = Number(btn.getAttribute('data-conf'));
      state.bellConf = state.confLevel;
      document.querySelectorAll('#bell-conf-pills .pill-btn').forEach((b) => {
        b.classList.toggle('active', Number(b.getAttribute('data-bconf')) === state.confLevel);
      });
      recalculateAll();
      updateAllViews();
    });
  });

  document.querySelectorAll('#method-pills .pill-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#method-pills .pill-btn').forEach((b) => b.classList.toggle('active', b === btn));
      state.method = btn.getAttribute('data-method');
      recalculateAll();
      updateAllViews();
    });
  });

  const inNA = document.getElementById('input-nA');
  const inNB = document.getElementById('input-nB');
  function applyEqualN(val) {
    const c = Math.max(3, Math.min(1000, Math.round(val || 30)));
    state.nA = c; state.nB = c;
    inNA.value = String(c); inNB.value = String(c);
    document.querySelectorAll('#n-quick-pills .pill-btn').forEach((b) => {
      b.classList.toggle('active', Number(b.getAttribute('data-npill')) === c);
    });
    updateAllViews();
  }

  inNA.addEventListener('change', (e) => {
    state.nA = Math.max(3, Math.min(1000, Math.round(Number(e.target.value) || 30)));
    inNA.value = String(state.nA);
    document.querySelectorAll('#n-quick-pills .pill-btn').forEach((b) => {
      b.classList.toggle('active', state.nA === state.nB && Number(b.getAttribute('data-npill')) === state.nA);
    });
    updateAllViews();
  });

  inNB.addEventListener('change', (e) => {
    state.nB = Math.max(3, Math.min(1000, Math.round(Number(e.target.value) || 30)));
    inNB.value = String(state.nB);
    document.querySelectorAll('#n-quick-pills .pill-btn').forEach((b) => {
      b.classList.toggle('active', state.nA === state.nB && Number(b.getAttribute('data-npill')) === state.nA);
    });
    updateAllViews();
  });

  document.querySelectorAll('#n-quick-pills .pill-btn').forEach((btn) => {
    btn.addEventListener('click', () => applyEqualN(Number(btn.getAttribute('data-npill'))));
  });

  document.getElementById('btn-scale-mode').addEventListener('click', (e) => {
    state.zoomMode = !state.zoomMode;
    e.currentTarget.textContent = state.zoomMode ? '🔍 Zoom' : '📏 −25 a +25';
    renderCurrentIntervalSVG();
  });

  document.querySelectorAll('#bell-conf-pills .pill-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#bell-conf-pills .pill-btn').forEach((b) => b.classList.toggle('active', b === btn));
      state.bellConf = Number(btn.getAttribute('data-bconf'));
      renderBellSVG();
    });
  });

  document.querySelectorAll('#bell-focus-pills .pill-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#bell-focus-pills .pill-btn').forEach((b) => b.classList.toggle('active', b === btn));
      state.bellFocus = btn.getAttribute('data-bfocus');
      renderBellSVG();
    });
  });

  document.getElementById('chk-show-sample-t').addEventListener('change', (e) => {
    state.showSampleOnBell = e.target.checked;
    renderBellSVG();
  });

  const sliderN = document.getElementById('slider-df-n');
  sliderN.addEventListener('input', () => {
    state.ztSampleN = Number(sliderN.value);
    document.querySelectorAll('.chip-n').forEach((c) => c.classList.toggle('active', Number(c.getAttribute('data-qn')) === state.ztSampleN));
    renderZTCompareSVG();
  });

  document.querySelectorAll('.chip-n').forEach((chip) => {
    chip.addEventListener('click', () => {
      state.ztSampleN = Number(chip.getAttribute('data-qn'));
      sliderN.value = String(state.ztSampleN);
      document.querySelectorAll('.chip-n').forEach((c) => c.classList.toggle('active', c === chip));
      renderZTCompareSVG();
    });
  });

  document.querySelectorAll('#size-conf-pills .pill-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#size-conf-pills .pill-btn').forEach((b) => b.classList.toggle('active', b === btn));
      state.sizeConf = Number(btn.getAttribute('data-sconf'));
      renderSampleSizeView();
    });
  });

  document.getElementById('in-size-sa').addEventListener('input', (e) => {
    state.sizeSA = parseFloat(e.target.value) || 12;
    renderSampleSizeView();
  });

  document.getElementById('in-size-sb').addEventListener('input', (e) => {
    state.sizeSB = parseFloat(e.target.value) || 15;
    renderSampleSizeView();
  });

  document.getElementById('in-size-e').addEventListener('input', (e) => {
    state.sizeE = parseFloat(e.target.value) || 3;
    renderSampleSizeView();
  });

  document.getElementById('btn-use-sample-s').addEventListener('click', () => {
    if (state.currentSample) {
      state.sizeSA = Math.round(state.currentSample.sA * 10) / 10;
      state.sizeSB = Math.round(state.currentSample.sB * 10) / 10;
      document.getElementById('in-size-sa').value = String(state.sizeSA);
      document.getElementById('in-size-sb').value = String(state.sizeSB);
      renderSampleSizeView();
    }
  });

  document.getElementById('btn-apply-ideal-n').addEventListener('click', () => {
    const ideal = state.idealN || 158;
    const idealPill = document.getElementById('pill-ideal-n');
    if (idealPill) {
      idealPill.setAttribute('data-npill', String(ideal));
      idealPill.textContent = `${ideal} (ideal)`;
    }
    applyEqualN(ideal);
    document.querySelector('.tab-btn[data-tab="sim"]').click();
    state.selectedExpId = null;
    state.currentSample = drawTwoSamples();
    updateAllViews();
  });
}

function scrollHistoryToBottom() {
  const c = document.getElementById('history-container');
  if (c) c.scrollTop = c.scrollHeight;
}

document.addEventListener('DOMContentLoaded', () => {
  generatePopulations(true);
  initEvents();
  updateAllViews();
  if (window.renderMathInElement) {
    window.renderMathInElement(conclBox, {
      delimiters: [
        { left: '\\(', right: '\\)', display: false },
        { left: '\\[', right: '\\]', display: true }
      ],
      throwOnError: false
    });
  }
});
