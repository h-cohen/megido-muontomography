/* ==========================================================================
 * Capability Explorer (viewer v5)
 *
 * Appended inside the viewer IIFE, after the scene and the v4 UI exist, so it
 * shares D, $, state, STUD, MAPDATA, camera, scene, renderer and drawToy().
 *
 * One question-driven shell:
 *   mode 1 "Is a void detectable here?"  - live verdict at the E02 location
 *   mode 2 "Where can we see?"           - E03 atlas volume + L_min slice (V6)
 *   mode 3 "Plan a deployment"           - E06 candidates, geometry only (V7)
 *
 * Everything numeric comes from D.capability (tools/viewer/study_capability.py)
 * and keeps its run id in the "explain" popover.  Nothing is extrapolated
 * off-zenith: the card says "not yet simulated".
 * ========================================================================== */

const CAP = {
  mode: 'detect', L: 1.0, T: 30 * 86400, sigma: '0.02', family: 'expected',
  loc: { kind: 'E02', alpha: 0, phi: 0, label: 'directly above sw_stairs' },
  startSeen: false, tourSeen: false, tourStep: 0, tourOpen: false,
  toy: null, drag: null, specOpen: false, mapShown: false,
  atlasT: 90, atlasSigma: 3, atlasD: 0.5, atlasFlux: 'nominal',
  atlasQ2: false, atlasPhi: 0, atlasSel: null, foldedAtlas: false,
};
const CAP_KEY = 'megiddo.viewer.cap.v1';
const CAP_SIGMA = ['0', '0.01', '0.02', '0.05', 'floor'];
const CAP_SIGMA_LABEL = { '0': '0 %', '0.01': '1 %', '0.02': '2 % (nominal)',
  '0.05': '5 %', floor: 'floor (6 % r0 + 5 % amp)' };
const CAP_COLS = { '2.0': '#ff5d6c', '1.5': '#ff8a5c', '1.0': '#e8c25a',
  '0.7': '#8fd46a', '0.5': '#5cc9e6', '0.3': '#9a8cff' };
const CAP_GLOSSARY = {
  Z: ['Z (significance)', 'Z is the detection significance: observed counts ' +
    'minus the no-void expectation, divided by its standard deviation. 3σ is ' +
    'evidence, 5σ is a discovery.'],
  sigma: ['σ (standard deviation)', 'The statistical uncertainty of a count. ' +
    'Z is quoted in units of σ.'],
  T_det: ['T_det (detection time)', 'The detector live time at which the ' +
    'median test statistic reaches 3σ or 5σ (targeted), or the blind power ' +
    'reaches 50 % / 90 % at a global 3σ threshold (blind).'],
  targeted: ['Targeted (Q1)', 'Is there a void at this suspected spot? A ' +
    'shape-aware matched filter over the whole (tx, ty) map using the expected ' +
    'void template.'],
  blind: ['Blind (Q2)', 'Find voids without pointing at them: the best square ' +
    'scan window over the map, with the global false-alarm rate calibrated on ' +
    '10⁴ null toys.'],
  sigma_sys: ['σ_sys (systematic error)', 'A flat per-bin model error added in ' +
    'quadrature to the Poisson variance. E02 sweeps 0 / 1 / 2 / 5 % and a floor ' +
    '(6 % on r0 + 5 % on the template amplitude).'],
  opacity: ['Opacity X', 'Rock thickness in metres of water equivalent ' +
    '(m.w.e.): X = ρ × path. It sets the muon survival probability.'],
  transmission: ['Transmission', 'Count rate under the rock divided by the ' +
    'open-sky rate in the same bin. A void raises the transmission along its ' +
    'shadow because less rock absorbs muons.'],
  mclimited: ['MC-limited', 'The measured paired template has a 3×3-window ' +
    'Monte-Carlo error above 20 %. Its T_det is shown but is not a detection ' +
    'claim; the expected (validated-model) family carries the claims.'],
  exposure: ['Exposure', 'Detector live time, not calendar time. 1 d = 86,400 s ' +
    'of live data.'],
  deficit: ['Deficit map Δr', 'The expected change in rate per 3° bin caused by ' +
    'the void. A void removes rock, so Δr > 0 (more muons reach the detector).'],
  grf: ['GRF / inhomogeneity', 'A Gaussian random field: a smooth random rock-' +
    'density perturbation with amplitude δ (per cent of the density) and ' +
    'correlation length ℓ (m). E04 draws independent fields per ℓ to model a ' +
    'realistic, spatially correlated rock model error.'],
  stereo: ['Stereo angle', 'The angle between the viewing rays of two stations ' +
    'that both see the same voxel. Larger stereo gives a genuine 3-D ' +
    'constraint; below ~30° the two views are nearly the same line of sight.'],
  dz: ['δz (depth resolution)', 'Two-view depth resolution δz = √2 σ_t z² / b: ' +
    'the angular resolution σ_t (3.05°, as fitted) times the range squared, ' +
    'divided by the station baseline b.'],
  closure: ['Closure', 'A measured map compared with the model prediction, bin ' +
    'by bin. χ²/dof ≈ 1 and a count ratio near 1 mean the model reproduces the ' +
    'simulation; it is a validation test, not a detection.'],
  los: ['Line-of-sight ambiguity', 'With one station the void depth is not ' +
    'measured: a bigger void farther away can look like a smaller void closer ' +
    'in. ΔD is the range of depths whose significance stays within 1σ of the ' +
    'best fit (12–30 m here: most of the rock column).'],
  lower: ['Lower limit', 'A value that the model can only bound from below: the ' +
    'real reach can be worse, never better. At α ≥ 40° the acceptance edge, the ' +
    'S(X) extrapolation and the missing edge background make the atlas L_min a ' +
    'lower limit.'],
  viewersafe: ['Viewer-safe / provisional', 'Viewer-safe rows passed the E03 r1 ' +
    'review and may be shown as numbers: Q1 targeted at α ≤ 30°, the detected ' +
    'Q3 localisation and the E02 cross-check above 0.5 m. Everything else is ' +
    'provisional: shown with its interval and a dashed/striped style, never as ' +
    'a validated detection claim.'],
};

// ------------------------------------------------------------------ helpers
function capC() { return window.DATA && window.DATA.capability; }
function capKeyL(L) { return (+L).toFixed(1); }
function capGloss(term, text) {
  return '<span class="gl" data-g="' + term + '" tabindex="0">' + (text || term) + '</span>';
}
function capBadge(st) { return badgeHtml(st); }
function capTone(tone, label, note) {
  return '<span class="vs-dot vs-' + tone + '"></span>' +
    '<span style="color:inherit">' + label + '</span>' +
    (note ? '<span class="s" style="display:block">' + note + '</span>' : '');
}
function capFmtPct(v) { return (100 * v).toFixed(v < 0.1 ? 1 : 0) + ' %'; }
function capSave() {
  try {
    localStorage.setItem(CAP_KEY, JSON.stringify({
      mode: CAP.mode, L: CAP.L, T: CAP.T, sigma: CAP.sigma,
      atlasT: CAP.atlasT, atlasSigma: CAP.atlasSigma, atlasD: CAP.atlasD,
      atlasFlux: CAP.atlasFlux, atlasQ2: CAP.atlasQ2, atlasPhi: CAP.atlasPhi,
      atlasSel: CAP.atlasSel,
      startSeen: CAP.startSeen, tourSeen: CAP.tourSeen,
    }));
  } catch (e) { /* ignore */ }
}
function capLoad() {
  try {
    const s = JSON.parse(localStorage.getItem(CAP_KEY) || 'null');
    if (!s) return;
    if (s.mode === 'detect' || s.mode === 'deploy' || s.mode === 'atlas') {
      CAP.mode = s.mode;
    }
    if (CAP_SIGMA.includes(s.sigma)) CAP.sigma = s.sigma;
    if (typeof s.L === 'number') CAP.L = s.L;
    if (typeof s.T === 'number') CAP.T = s.T;
    if ([30, 90, 365.25].includes(s.atlasT)) CAP.atlasT = s.atlasT;
    if ([3, 5].includes(s.atlasSigma)) CAP.atlasSigma = s.atlasSigma;
    if ([0.25, 0.5, 0.75].includes(s.atlasD)) CAP.atlasD = s.atlasD;
    if (s.atlasFlux === 'optimistic') CAP.atlasFlux = 'optimistic';
    CAP.atlasQ2 = !!s.atlasQ2;
    if (typeof s.atlasPhi === 'number' && s.atlasPhi >= 0 && s.atlasPhi < 360) {
      CAP.atlasPhi = 45 * Math.round(s.atlasPhi / 45) % 360;
    }
    CAP.atlasSel = s.atlasSel || null;
    CAP.startSeen = !!s.startSeen;
    CAP.tourSeen = !!s.tourSeen;
  } catch (e) { /* defaults */ }
}

// ------------------------------------------------------------- data access
function capRow(fam, sigma, L) {
  const c = capC();
  if (!c) return {};
  return c.tdet.find((r) => r.family === fam && r.sigma === sigma &&
    Math.abs(r.L - L) < 1e-9) || {};
}
function capCurve(fam, sigma, L) {
  const c = capC();
  if (!c) return null;
  return ((((c.curves[capKeyL(L)] || {})[fam]) || {})[sigma]) || null;
}
function capZ(fam, sigma, L, T) {
  const row = capCurve(fam, sigma, L);
  if (!row) return null;
  const lt = Math.log(T), tt = row.T;
  if (lt <= Math.log(tt[0])) return row.Z[0];
  for (let i = 1; i < tt.length; i++) {
    if (lt <= Math.log(tt[i])) {
      const w = (lt - Math.log(tt[i - 1])) / (Math.log(tt[i]) - Math.log(tt[i - 1]));
      return row.Z[i - 1] + w * (row.Z[i] - row.Z[i - 1]);
    }
  }
  return row.Z[row.Z.length - 1];
}
function capBlindPower(sigma, fam, L, T) {
  const c = capC();
  const b = c && c.blind && c.blind[sigma];
  if (!b) return { power: null, calibrated: false };
  const pw = ((b.power[fam] || {})[capKeyL(L)]) || null;
  if (!pw) return { power: null, calibrated: false };
  const tt = b.T;
  let i = 0;
  for (i = 0; i < tt.length; i++) if (T <= tt[i]) break;
  i = Math.max(0, Math.min(tt.length - 1, i));
  // the 6 % floor rows are not calibrated for a blind claim (E02_results)
  const cal = sigma !== 'floor' && !!(b.calibrated[i]);
  let p;
  if (T <= tt[0]) p = pw[0];
  else if (T >= tt[tt.length - 1]) p = pw[pw.length - 1];
  else {
    const j = Math.max(1, Math.min(tt.length - 1, i));
    const w = (Math.log(T) - Math.log(tt[j - 1])) / (Math.log(tt[j]) - Math.log(tt[j - 1]));
    p = pw[j - 1] + w * (pw[j] - pw[j - 1]);
  }
  return { power: p, calibrated: cal };
}
function capSmallest(sigma, T) {
  const c = capC();
  if (!c) return { targeted3: null, blind50: null };
  const asc = c.sizes.slice().sort((a, b) => a - b);
  const okT = asc.find((L) => {
    const t = capRow('expected', sigma, L).targeted_Z3_s;
    return typeof t === 'number' && t <= T;
  });
  const okB = asc.find((L) => {
    const t = capRow('expected', sigma, L).blind_50_s;
    return typeof t === 'number' && t <= T;
  });
  return { targeted3: okT === undefined ? null : okT,
    blind50: okB === undefined ? null : okB };
}
function capTargetStatus(z) {
  if (z === null || z === undefined) {
    return { tone: 'grey', label: 'no curve', note: 'not reached in 10 yr' };
  }
  if (z >= 5) return { tone: 'green', label: '5σ discovery', note: 'Z = ' + z.toFixed(1) };
  if (z >= 3) return { tone: 'green', label: '3σ evidence', note: 'Z = ' + z.toFixed(1) };
  if (z >= 1.5) return { tone: 'amber', label: 'trend only', note: 'Z = ' + z.toFixed(2) + ' — below 3σ' };
  return { tone: 'red', label: 'not detectable', note: 'Z = ' + z.toFixed(2) };
}
function capBlindStatus(b) {
  if (!b.calibrated) {
    return { tone: 'grey', label: 'not calibrated',
      note: 'the null tail is not calibrated at this exposure' };
  }
  if (b.power === null) return { tone: 'grey', label: 'no toy', note: '' };
  if (b.power >= 0.9) return { tone: 'green', label: '90 % power', note: 'power = ' + b.power.toFixed(2) };
  if (b.power >= 0.5) return { tone: 'amber', label: '50 % power', note: 'power = ' + b.power.toFixed(2) };
  return { tone: 'red', label: 'below 50 %', note: 'power = ' + b.power.toFixed(2) };
}

// ---------------------------------------------------------- explain + gloss
function capExplain(key) {
  const c = capC();
  const sig = CAP.sigma;
  const row = capRow('expected', sig, CAP.L);
  const prov = (c && c.provenance[capKeyL(CAP.L)]) || {};
  const base = {
    title: 'T_det', formula: '', inputs: '', runs: '',
  };
  const runLine = 'run ' + (c ? c.meta.analyses.primary : 'runs/E02_analysis_final/bin3p0_known') +
    ' · file ' + (c ? c.meta.analyses.table : 'summary/T_det_table.json') +
    ' · N_ref ' + (c ? fmtInt(c.meta.reference_exposure_s) + ' s' : '') +
    ' · void run ' + (prov.run || '—') + ' (N ' +
    (prov.n_tracks ? fmtInt(prov.n_tracks) : '—') + ' tracks, ' +
    (prov.exposure_s ? fmtT(prov.exposure_s) : '—') + ')';
  const out = Object.assign({}, base);
  if (key === 'atlas_cell') {
    const c = CAP.atlasSel ? capAtlasCellByKey(CAP.atlasSel.a,
      CAP.atlasSel.a === 0 ? 0 : CAP.atlasSel.p, CAP.atlasSel.d) : null;
    if (!c) {
      return { title: 'E03 atlas cell', formula: 'Select a cell in the 3-D ' +
        'field or the slice fan.', inputs: 'no cell selected',
        runs: 'runs/E03_atlas/e03_atlas.csv' };
    }
    const x = capAtlasVal(c);
    const q2 = CAP.atlasQ2;
    out.title = 'E03 atlas cell α ' + c.a + '°, φ ' + c.p +
      '°, D/D_rock ' + c.d + (q2 ? ' (Q2 provisional)' : '');
    out.formula = q2
      ? 'Blind (Q2): L_min(50 %) is the smallest L whose global-3σ top-hat ' +
        'scan power reaches 50 % on 150 signal toys; the interval is the 68 % ' +
        'binomial bootstrap on those toys. The blind branch is a (b′) ' +
        'linearisation-limited conservative branch, not a reach claim ' +
        '(E03_atlas_r1 §Priority 1).'
      : 'Q1 targeted: L_min(3σ or 5σ) is the smallest L whose Asimov ' +
        'matched-filter significance reaches the threshold at this exposure, ' +
        'with the E04 (b′) variance and a = 1.107 ± 0.062. The 3σ values are ' +
        'the stored L_min_3sigma rows; 5σ is the log-L crossing of ' +
        'T_det_5σ(L). α ≥ 40° is a lower limit (acceptance edge, S(X) ' +
        'extrapolation, missing edge background).';
    out.inputs = 'D = ' + c.D.toFixed(2) + ' m · X = ' + c.X.toFixed(1) +
      ' m.w.e. · ' + capSxLabel(c) + ' · badge "' + c.badge + '" · ' +
      'viewer_safe = ' + c.safe + ' · ' + capAtlasTLabel() + ' · ' +
      (CAP.atlasFlux === 'optimistic' ? 'flux ×1.637 (optimistic)' : 'nominal flux') +
      ' · shown ' + capAtlasValueHtml(x, c) + ' m';
    out.runs = 'run runs/E03_atlas · file runs/E03_atlas/e03_atlas.csv ' +
      '(row config α=' + c.a + ', φ=' + c.p + ', D/D_rock=' + c.d +
      ', variant bp_d1l3, T_d=' + CAP.atlasT + ' d) · records ' +
      'E03_atlas_q1/q2/q3 · schema runs/E03_atlas/schema.json';
    return out;
  }
  if (key === 'tdet_targeted_3' || key === 'tdet_targeted_5') {
    const lvl = key.endsWith('_3') ? '3σ' : '5σ';
    out.title = 'Targeted T_det (' + lvl + ', ' + capFmtPct(+sig) + ' σ_sys)';
    out.formula = 'Z_A(T) = sqrt( sᵀ V⁻¹ s ), with s = Δr·T the expected ' +
      'deficit and V = diag( b + (σ_sys b)² + (σ_tpl s)² ) + σ_norm² b bᵀ, ' +
      'b = r0·T. T_det is the log-T crossing Z_A = ' + lvl.slice(0, 1) + '.';
    out.inputs = 'L = ' + CAP.L.toFixed(1) + ' m · ' + capFmtPct(+sig) +
      ' per-bin model error · nominal Guan rate 0.1327 Hz · expected template ' +
      'from the E02 void-crossing map.';
    out.runs = runLine + ' · curve file void_detection.json';
    return out;
  }
  if (key === 'tdet_blind_50' || key === 'tdet_blind_90') {
    const lvl = key.endsWith('_50') ? '50 %' : '90 %';
    out.title = 'Blind T_det (' + lvl + ' power, ' + capFmtPct(+sig) + ' σ_sys)';
    out.formula = 'For each exposure T: draw 10⁴ null toys and 10³ signal toys, ' +
      'take the maximum local Z over all square windows, set the global 3σ ' +
      'threshold from the null tail, and find the T where ' + lvl +
      ' of signal toys exceed it.';
    out.inputs = 'known smoothed 3×10⁶ null · σ_sys = ' + capFmtPct(+sig) +
      ' · signal template drawn with its per-bin MC error.';
    out.runs = runLine + ' · blind block of void_detection.json';
    return out;
  }
  if (key === 'deficit') {
    out.title = 'Expected deficit map Δr';
    out.formula = 'Δr_i = A(L) · r0_i · g_i: the CSDA amplitude A(L) times the ' +
      'null rate r0 in bin i times the fraction g_i of reference muons whose ' +
      'true line crosses the void.';
    out.inputs = 'L = ' + CAP.L.toFixed(1) + ' m at 14.6 m · ' + (c ? c.meta.bin_deg : 3) +
      '° bins · r0 from the 3×10⁶ full-acceptance null.';
    out.runs = 'run ' + (c ? c.meta.analyses.primary : '') + ' · file templates.npz ' +
      '(dr_L' + capKeyL(CAP.L) + '_exp) · ' + (prov.run || '');
    return out;
  }
  if (key === 'rate') {
    out.title = 'Rate normalisation';
    out.formula = 'Predicted counts = measured open-sky rate per bin × simulated ' +
      'transmission T_sim(d) / T_sim(sky). Absolute T_det scales as 1/k.';
    out.inputs = 'nominal 0.1327 Hz (Guan flux as generated) · optimistic ' +
      '0.2172 ± 0.0177 Hz (×1.637, C01 s = 0.86).';
    out.runs = 'C01 (in progress) · runs/C01_* · E01_R4 sky rate';
    return out;
  }
  if (key === 'minL') {
    out.title = 'Smallest detectable L';
    out.formula = 'The smallest measured grid size whose T_det is below the ' +
      'chosen exposure. The bracket is the grid interval around the crossing.';
    out.inputs = 'grid {2.0, 1.5, 1.0, 0.7, 0.5, 0.3} m · ' + capFmtPct(+sig) +
      ' · expected template · nominal rate.';
    out.runs = 'run runs/E02_analysis_final/bin3p0_known · file ' +
      'summary/min_detectable_L.json';
    return out;
  }
  out.title = 'Result';
  out.formula = 'See the spec sheet.';
  out.runs = runLine;
  return out;
}
function capOpenExplain(key, anchor) {
  const ex = $('explain');
  if (!ex) return null;
  const e = capExplain(key);
  ex.innerHTML = '<button class="icon ex" id="explain-close" title="close">×</button>' +
    '<div class="et">' + e.title + ' ' + capBadge(CAP.sigma === 'floor' ? 'PROVISIONAL' : 'VALID') + '</div>' +
    '<div class="ef">' + e.formula + '</div>' +
    '<div class="ei"><b>Inputs:</b> ' + e.inputs + '</div>' +
    '<div class="er"><b>Provenance:</b> ' + e.runs + '</div>';
  ex.classList.add('open');
  const r = anchor && anchor.getBoundingClientRect ? anchor.getBoundingClientRect()
    : { left: window.innerWidth / 2 - 170, bottom: 120, top: 80 };
  const w = Math.min(360, window.innerWidth - 24);
  ex.style.width = w + 'px';
  let left = Math.min(window.innerWidth - w - 8, Math.max(8, r.left - 40));
  let top = r.bottom + 6;
  if (top + 220 > window.innerHeight) top = Math.max(8, r.top - 220);
  ex.style.left = left + 'px';
  ex.style.top = top + 'px';
  const cl = $('explain-close');
  if (cl) cl.addEventListener('click', () => ex.classList.remove('open'));
  return { title: e.title, formula: e.formula, inputs: e.inputs, runs: e.runs };
}

// --------------------------------------------------------------- start / tour
function capStart(show) {
  const el = $('capstart');
  if (!el) return;
  el.classList.toggle('hidden', !show);
  if (show) CAP.startSeen = false;
}
function capBegin(mode) {
  capStart(false);
  CAP.startSeen = true;
  capSetMode(mode || CAP.mode);
  CAP.tourStep = 0;
  capRender();
  capSave();
}
function capTourSteps() {
  if (CAP.mode === 'atlas') {
    return [
      { h: 'Where can we see?', b: 'One sphere per E03 atlas cell (α, φ, D), ' +
        'coloured by the smallest void this station finds at the chosen ' +
        'exposure. Grey = nothing under 3 m; the amber hatched cone at ' +
        'α = 50–60° needs a tilted station (Part 2). Drag the φ slider for the ' +
        'vertical slice fan, tick Q2 to see the blind map as provisional only, ' +
        'and click any sphere for its T_det curve, localisation and rock path.', s: '#verdict' },
    ];
  }
  if (CAP.mode === 'deploy') {
    return [
      { h: 'Plan a deployment', b: 'The E06 survey samples accessible tunnel floor ' +
        'points every 5 m over 64.5 m. Each candidate is ray-traced through the ' +
        'LiDAR rock to measure how much of the hill it sees.', s: '#mb-deploy' },
      { h: 'Candidate stations', b: '142 candidates at tilts 0°, 30° and 45°. ' +
        'The green ring is the existing sw_stairs detector. This is geometry ' +
        'only: no muon transport and no detection claim.', s: '#verdict' },
      { h: 'Coverage preview', b: 'Two stations see 57.5 % of the above-roof ROI; ' +
        'four stations with tilt see 85.7 %. The full optimiser arrives with ' +
        'E06–E09 (viewer V7).', s: '#v-body' },
    ];
  }
  return [
    { h: 'The hill above the detector', b: 'The cyan box is a 1.0 m air void at ' +
      'the E02 location, 14.6 m above the detector. Click the hill to move the ' +
      'box, or drag the box itself. The verdict on the right updates immediately.', s: '#modebar' },
    { h: 'Set the void size', b: 'Use the slider. The six measured sizes are ' +
      '2.0, 1.5, 1.0, 0.7, 0.5 and 0.3 m. Sizes in between are not simulated, so ' +
      'the slider snaps to the measured grid.', s: '#cap-L' },
    { h: 'Set the exposure', b: 'Detector live time from 1 day to 10 years. The ' +
      'verdict recomputes immediately: green is detectable, amber is a trend, ' +
      'red is not yet.', s: '#cap-T' },
    { h: 'Read T_det and its provenance', b: 'T_det is the live time needed for ' +
      '3σ or 5σ. Press "explain" next to any number to see the formula, the ' +
      'inputs and the run id it came from.', s: '#v-tdet' },
    { h: 'Try a pseudo-experiment', b: 'One Poisson realisation of the final ' +
      'template at this exposure. The seed is shown and reproducible; the map ' +
      'appears on the dome.', s: '#cap-toy' },
    { h: 'Every experiment, with its results', b: 'The Simulation Experiments ' +
      'panel lists E02, E04, E06, E07, S01, E03 and C01, each with a validity ' +
      'badge. Select a card: its scene visuals appear and its tables open ' +
      'underneath. "keep others" overlays several; every number has an explain ' +
      'with its source file and run id.', s: '#exppanel' },
  ];
}
function capTourStart() {
  capStart(false);
  CAP.tourOpen = true;
  CAP.tourStep = 0;
  $('captour').classList.add('open');
  document.body.classList.add('cap-tour');
  capTourRender();
}
function capTourRender() {
  const steps = capTourSteps();
  const i = Math.max(0, Math.min(steps.length - 1, CAP.tourStep));
  const st = steps[i];
  $('tour-n').textContent = 'step ' + (i + 1) + ' / ' + steps.length +
    ' · ' + (CAP.mode === 'deploy' ? 'plan a deployment'
      : (CAP.mode === 'atlas' ? 'where can we see?' : 'is a void detectable here?'));
  $('tour-h').textContent = st.h;
  $('tour-b').textContent = st.b;
  $('tour-dots').innerHTML = steps.map((_, k) =>
    '<i class="' + (k === i ? 'on' : '') + '"></i>').join('');
  $('tour-prev').style.visibility = i === 0 ? 'hidden' : 'visible';
  $('tour-next').textContent = i === steps.length - 1 ? 'Done' : 'Next';
  document.querySelectorAll('.tour-hl').forEach((el) => el.classList.remove('tour-hl'));
  const el = document.querySelector(st.s);
  if (el) el.classList.add('tour-hl');
  if (st.s === '#exppanel' && window.viewerApi && window.viewerApi.expPanel) {
    window.viewerApi.expPanel(true);
    const p = document.querySelector('#exppanel');
    if (p) p.classList.add('tour-hl');
  }
}
function capTourStep(delta) {
  const steps = capTourSteps();
  const n = CAP.tourStep + delta;
  if (n < 0) return;
  if (n >= steps.length) { capTourEnd(); return; }
  CAP.tourStep = n;
  capTourRender();
}
function capTourEnd() {
  CAP.tourOpen = false;
  CAP.tourSeen = true;
  $('captour').classList.remove('open');
  document.body.classList.remove('cap-tour');
  document.querySelectorAll('.tour-hl').forEach((el) => el.classList.remove('tour-hl'));
  capSave();
}

// ------------------------------------------------------------- verdict card
function capStatusLine() {
  const z = capZ('expected', CAP.sigma, CAP.L, CAP.T);
  const b = capBlindPower(CAP.sigma, 'expected', CAP.L, CAP.T);
  return { z, blind: b, ts: capTargetStatus(z), bs: capBlindStatus(b) };
}
function capRender() {
  const c = capC();
  const body = $('v-body');
  if (!body || !c) return;
  const sub = $('v-sub');
  if (sub) sub.textContent = CAP.mode === 'deploy' ? 'E06 preview · geometry only'
    : (CAP.mode === 'atlas' ? 'E03 atlas · single station'
      : (CAP.loc.kind === 'E02' ? 'E02 · zenith' : 'off-zenith'));
  if (CAP.mode === 'atlas') { capRenderAtlas(); return; }
  if (CAP.mode === 'deploy') { capRenderDeploy(); capSyncControls(); return; }
  if (CAP.loc.kind !== 'E02') {
    const a = CAP.loc.alpha.toFixed(1), p = CAP.loc.phi.toFixed(0);
    body.innerHTML =
      '<div class="vloc off"><b>Off-zenith location</b> · α = ' + a + '°, φ = ' + p + '°' +
      '<div class="sub">the selected point is ' + a + '° from the vertical above the detector</div></div>' +
      '<div class="vlist" style="margin-top:8px"><span class="no">Not yet simulated ' +
      'in this card — see mode 2 “Where can we see?” for the E03 off-zenith atlas.</span><br>' +
      'Only the E02 location (directly above sw_stairs) has a Geant4 verdict; ' +
      'the atlas is a surrogate-based reach map, not a per-point detection. ' +
      'No extrapolation is applied here.</div>' +
      '<button class="vbtn alt" id="cap-snap">Snap to the computed E02 location</button>' +
      '<div class="vfoot">E03 atlas: α ∈ {0, 10, 20, 30, 40, 45}°, L ∈ {0.3…3} m; ' +
      'Q1 α ≤ 30° viewer-safe · Q2 provisional.</div>';
    capWireVerdict();
    capSyncControls();
    return;
  }
  const s = capStatusLine();
  const row = capRow('expected', CAP.sigma, CAP.L);
  const smallest = capSmallest(CAP.sigma, CAP.T);
  const sigTxt = CAP_SIGMA_LABEL[CAP.sigma] || CAP.sigma;
  const status = (capTargetStatus(s.z));
  const bstatus = capBlindStatus(s.blind);
  const optValid = row.optimistic_valid;
  body.innerHTML =
    '<div class="vloc"><b>E02 location</b> · directly above sw_stairs' +
    '<div class="sub">void centre ' + c.void.z_m.toFixed(2) + ' m up the vertical · ' +
    c.void.cover_above_m.toFixed(1) + ' m rock above / ' + c.void.cover_below_m.toFixed(1) +
    ' m below · ' + c.meta.depth_m.toFixed(1) + ' m from the detector</div></div>' +
    '<div class="vctl">' +
    '<div class="vrow"><span>void size L</span>' +
    '<span class="val" id="cap-L-val">' + CAP.L.toFixed(1) + ' m</span></div>' +
    '<input type="range" id="cap-L" min="0" max="' + (c.sizes.length - 1) +
    '" step="1" value="' + c.sizes.indexOf(CAP.L) + '">' +
    '<div class="vcap">measured sizes only: ' + c.sizes.map((v) => v.toFixed(1)).join(' · ') +
    ' m (slider snaps to the grid; nothing is interpolated)</div>' +
    '<div class="vrow"><span>' + capGloss('exposure', 'exposure T') + '</span>' +
    '<span class="val" id="cap-T-val">' + fmtT(CAP.T) + '</span></div>' +
    '<input type="range" id="cap-T" min="0" max="1" step="0.0015" value="' +
    capTU(CAP.T).toFixed(4) + '">' +
    '<div class="vcap">1 day … 10 years of detector live time</div>' +
    '<div class="vrow"><span>' + capGloss('sigma_sys', 'σ_sys scenario') + '</span>' +
    '<select id="cap-sigma">' + CAP_SIGMA.map((k) => '<option value="' + k + '"' +
      (k === CAP.sigma ? ' selected' : '') + '>' + CAP_SIGMA_LABEL[k] + '</option>').join('') +
    '</select></div>' +
    '<div class="vrow"><span>template family</span>' +
    '<select id="cap-family">' +
      ['expected', 'measured'].map((k) => '<option value="' + k + '"' +
        (k === CAP.family ? ' selected' : '') + '>' + k +
        (k === 'measured' ? ' (MC-limited)' : ' (validated model)') +
        '</option>').join('') + '</select></div>' +
    '<div class="vcap">measured = ' + capGloss('mclimited', 'MC-limited') +
    ' (no claim) · expected = the validated-model family</div>' +
    '</div>' +
    '<div class="vstat">' +
      '<div class="vsc"><div class="k">' + capGloss('targeted', 'targeted · 3σ') +
      '</div><div class="big"><span id="v-target-dot" class="vs-dot vs-' + status.tone +
      '"></span><span id="v-target-label">' + status.label + '</span></div>' +
      '<div class="s">' + capGloss('Z', 'Z_A') + ' at <span id="v-target-T">' + fmtT(CAP.T) + '</span> ' +
      '<span id="v-target-note">' + (status.note || '') + '</span>' +
      '</div><button class="vexplain" data-ex="tdet_targeted_3">explain</button></div>' +
      '<div class="vsc"><div class="k">' + capGloss('blind', 'blind · global 3σ') +
      '</div><div class="big"><span id="v-blind-dot" class="vs-dot vs-' + bstatus.tone +
      '"></span><span id="v-blind-label">' + bstatus.label + '</span></div>' +
      '<div class="s" id="v-blind-note">' + (bstatus.note || '') + '</div>' +
      '<button class="vexplain" data-ex="tdet_blind_50">explain</button></div>' +
    '</div>' +
    '<div class="vtdet" id="v-tdet"><div class="k" style="font-size:8px;letter-spacing:.1em;' +
    'text-transform:uppercase;color:var(--faint);margin-bottom:2px">' +
    capGloss('T_det', 'T_det') + ' · expected template · ' + sigTxt + '</div>' +
    '<table><tbody>' +
      '<tr><th>targeted 3σ</th><td id="v-t3">' + capTdetCell('targeted_Z3_s') +
      '</td><td><button class="vexplain" data-ex="tdet_targeted_3">explain</button></td></tr>' +
      '<tr><th>targeted 5σ</th><td id="v-t5">' + capTdetCell('targeted_Z5_s') +
      '</td><td><button class="vexplain" data-ex="tdet_targeted_5">explain</button></td></tr>' +
      '<tr><th>blind 50 %</th><td id="v-b50">' + capTdetCell('blind_50_s') +
      '</td><td><button class="vexplain" data-ex="tdet_blind_50">explain</button></td></tr>' +
      '<tr><th>blind 90 %</th><td id="v-b90">' + capTdetCell('blind_90_s') +
      '</td><td><button class="vexplain" data-ex="tdet_blind_90">explain</button></td></tr>' +
      '<tr><th>3σ optimistic rate</th><td id="v-opt">' + capTdetCell('targeted_Z3_opt_s') +
      (optValid ? '' : ' <span class="stbadge st-provisional">SYS</span>') +
      '</td><td></td></tr>' +
    '</tbody></table>' +
    '<div class="vfoot">' + capBadge(CAP.sigma === 'floor' ? 'PROVISIONAL' : 'VALID') +
    ' expected family · nominal 0.1327 Hz · optimistic ×1.637 (C01 s = 0.86) ' +
    (optValid ? '' : '— optimistic is a lower bound here (systematics-dominated)') +
    ' · T_det = live time</div></div>' +
    '<div class="vmapbox"><div class="k" style="font-size:8px;letter-spacing:.1em;' +
    'text-transform:uppercase;color:var(--faint)">' + capGloss('deficit', 'expected deficit map') +
    ' · <span id="v-map-fam">' + CAP.family + '</span> ' +
    '<span id="v-map-badge">' + capBadge(CAP.family === 'measured' ? 'MC-LIMITED' : 'VALID') +
    '</span></div><div class="row"><canvas id="cap-map" width="37" height="37"></canvas>' +
    '<div class="lg">Δr per ' + c.meta.bin_deg.toFixed(0) + '° bin at <span id="v-map-L">' +
    CAP.L.toFixed(1) + '</span> m.<br><span class="grad" id="cap-map-grad"></span>' +
    '<span class="ticks"><span id="cap-map-lo">—</span><span>0</span>' +
    '<span id="cap-map-hi">—</span></span>positive = more muons (void)<br>' +
    '<button class="vexplain" data-ex="deficit">explain</button></div></div>' +
    '<button class="vbtn" id="cap-map-3d">Show this map on the dome</button>' +
    (CAP.sigma === 'floor' ? '<div class="vcap">floor scenario: the dome Z uses the ' +
      '2 % per-bin row; Δr is unaffected.</div>' : '') + '</div>' +
    '<button class="vbtn alt" id="cap-toy">Pseudo-experiment at T = ' + fmtT(CAP.T) +
    ', L = ' + CAP.L.toFixed(1) + ' m</button>' +
    '<div class="vtoy" id="cap-toy-out">' + (CAP.toy ? capToyHtml() : 'one Poisson ' +
      'realisation of the final template · seeded and reproducible') + '</div>' +
    '<div class="vfoot">Smallest targeted-detectable at <span id="v-small-T">' +
    fmtT(CAP.T) + '</span>: <b id="v-small-target">' +
    (smallest.targeted3 === null ? 'none in the grid' : smallest.targeted3.toFixed(1) + ' m') +
    '</b> · blind 50 %: <b id="v-small-blind">' + (smallest.blind50 === null ?
      'none in the grid' : smallest.blind50.toFixed(1) + ' m') + '</b> · ' +
    '<button class="vexplain" data-ex="minL">how</button><br>' +
    'Only the E02 location is simulated. Results are paired Geant4 ' +
    '(2×10⁶–3.2×10⁶ events per size) + the frozen 3° analysis.</div>';
  capWireVerdict();
  capSyncControls();
  capDrawMiniMap();
}
function capLive() {
  const s = capStatusLine();
  const ts = capTargetStatus(s.z), bs = capBlindStatus(s.blind);
  const d1 = $('v-target-dot'), d2 = $('v-blind-dot');
  if (d1) d1.className = 'vs-dot vs-' + ts.tone;
  if (d2) d2.className = 'vs-dot vs-' + bs.tone;
  const tl = $('v-target-label'), bl = $('v-blind-label');
  if (tl) tl.textContent = ts.label;
  if (bl) bl.textContent = bs.label;
  const n1 = $('v-target-note'), n2 = $('v-blind-note');
  if (n1) n1.textContent = ts.note || '';
  if (n2) n2.textContent = bs.note || '';
  const tT = $('v-target-T'); if (tT) tT.textContent = fmtT(CAP.T);
  const setCell = (id, field) => { const el = $(id); if (el) el.innerHTML = capTdetCell(field); };
  setCell('v-t3', 'targeted_Z3_s'); setCell('v-t5', 'targeted_Z5_s');
  setCell('v-b50', 'blind_50_s'); setCell('v-b90', 'blind_90_s');
  setCell('v-opt', 'targeted_Z3_opt_s');
  const sm = capSmallest(CAP.sigma, CAP.T);
  const st = $('v-small-target'), sb = $('v-small-blind'), sT = $('v-small-T');
  if (st) st.textContent = sm.targeted3 === null ? 'none in the grid' : sm.targeted3.toFixed(1) + ' m';
  if (sb) sb.textContent = sm.blind50 === null ? 'none in the grid' : sm.blind50.toFixed(1) + ' m';
  if (sT) sT.textContent = fmtT(CAP.T);
  const lv = $('cap-L-val'); if (lv) lv.textContent = CAP.L.toFixed(1) + ' m';
  const tv = $('cap-T-val'); if (tv) tv.textContent = fmtT(CAP.T);
  const ml = $('v-map-L'); if (ml) ml.textContent = CAP.L.toFixed(1);
  const toyBtn = $('cap-toy');
  if (toyBtn) toyBtn.textContent = 'Pseudo-experiment at T = ' + fmtT(CAP.T) +
    ', L = ' + CAP.L.toFixed(1) + ' m';
  capDrawMiniMap();
}
function capTdetCell(field) {
  const row = capRow('expected', CAP.sigma, CAP.L);
  const v = row[field];
  if (v === undefined || v === null) return 'not reached';
  if (typeof v === 'string') return v;
  return fmtT(v);
}
function capToyHtml() {
  const t = CAP.toy;
  if (!t) return '';
  return '<b>Toy #' + (t.nToy || 1) + '</b> · seed ' + t.seed + ' · T ' + fmtT(t.T) +
    ' · L ' + t.L.toFixed(1) + ' m · ' + fmtInt(t.n) + ' counts<br>' +
    'max |Z| = ' + t.maxZ.toFixed(2) + ' · ' + t.n3 + ' bins above 3σ · ' +
    'background expected ' + fmtInt(Math.round(t.bsum)) + ' ' +
    capBadge(t.family === 'measured' ? 'MC-LIMITED' : 'VALID') +
    '<div style="margin-top:2px">' + capGloss('exposure', 'exposure') + ' ' +
    fmtT(t.T) + ' · <span id="cap-toy-map" style="color:var(--cyan);cursor:pointer">show toy on the dome</span></div>';
}
function capWireVerdict() {
  const L = $('cap-L'), T = $('cap-T'), sg = $('cap-sigma'), fam = $('cap-family');
  if (L && !L.dataset.wired) {
    L.dataset.wired = '1';
    L.addEventListener('input', (e) => {
      const c = capC();
      CAP.L = c.sizes[Math.max(0, Math.min(c.sizes.length - 1, +e.target.value))];
      capUpdateVoidBox();
      capLive();
    });
    L.addEventListener('change', () => { capSave(); capRender(); });
  }
  if (T && !T.dataset.wired) {
    T.dataset.wired = '1';
    T.addEventListener('input', (e) => {
      const lo = 86400, hi = 10 * 3.156e7;
      CAP.T = lo * Math.pow(hi / lo, Math.max(0, Math.min(1, +e.target.value)));
      capLive();
    });
    T.addEventListener('change', () => { capSave(); capRender(); });
  }
  if (sg) sg.addEventListener('change', (e) => capSetSigma(e.target.value));
  if (fam) fam.addEventListener('change', (e) => capSetFamily(e.target.value));
  const snap = $('cap-snap');
  if (snap) snap.addEventListener('click', capSnapE02);
  const m3 = $('cap-map-3d');
  if (m3) m3.addEventListener('click', capShowMap);
  const toy = $('cap-toy');
  if (toy) toy.addEventListener('click', () => capPseudo());
  const tm = $('cap-toy-map');
  if (tm) tm.addEventListener('click', capShowToy);
  document.querySelectorAll('#v-body .vexplain').forEach((b) => {
    if (b.dataset.wired) return;
    b.dataset.wired = '1';
    b.addEventListener('click', (e) => { e.stopPropagation(); capOpenExplain(b.dataset.ex, b); });
  });
}
function capSyncControls() {
  const sub = $('v-sub');
  if (sub) sub.textContent = CAP.mode === 'deploy' ? 'E06 preview · geometry only'
    : (CAP.mode === 'atlas' ? 'E03 atlas · single station'
      : (CAP.loc.kind === 'E02' ? 'E02 · zenith' : 'off-zenith'));
  document.querySelectorAll('[data-capmode]').forEach((b) => {
    const m = b.dataset.capmode;
    b.classList.toggle('on', m === CAP.mode);
    if (b.classList.contains('cs-mode') && m === CAP.mode) b.classList.add('on');
  });
}
function capTU(T) {
  const lo = 86400, hi = 10 * 3.156e7;
  return Math.max(0, Math.min(1, Math.log(T / lo) / Math.log(hi / lo)));
}
function capSetTU(u) {
  const lo = 86400, hi = 10 * 3.156e7;
  CAP.T = lo * Math.pow(hi / lo, Math.max(0, Math.min(1, u)));
  capSave();
  capRender();
}
function capSetT(T) {
  CAP.T = Math.max(86400, Math.min(10 * 3.156e7, +T));
  capSave();
  capRender();
}
function capSetL(L) {
  const c = capC();
  if (!c) return;
  let best = c.sizes[0], d = Infinity;
  c.sizes.forEach((v) => { const q = Math.abs(v - L); if (q < d) { d = q; best = v; } });
  CAP.L = best;
  capSave();
  capUpdateVoidBox();
  capRender();
}
function capSetLIndex(i) {
  const c = capC();
  if (!c) return;
  CAP.L = c.sizes[Math.max(0, Math.min(c.sizes.length - 1, i))];
  capSave();
  capUpdateVoidBox();
  capRender();
}
function capSetSigma(s) {
  CAP.sigma = CAP_SIGMA.includes(String(s)) ? String(s) : '0.02';
  capSave();
  capRender();
}
function capSetFamily(f) {
  CAP.family = f === 'measured' ? 'measured' : 'expected';
  capSave();
  capRender();
}

// ------------------------------------------------------------- mini map
function capDrawMiniMap() {
  const cv = $('cap-map');
  const c = capC();
  if (!cv || !c) return;
  const n = c.n;
  const t = c.templates[capKeyL(CAP.L)];
  if (!t) return;
  const dr = f32(CAP.family === 'measured' ? t.dr : (t.dr_exp || t.dr));
  let vmax = 1e-9;
  for (let i = 0; i < dr.length; i++) vmax = Math.max(vmax, Math.abs(dr[i]));
  const ctx = cv.getContext('2d');
  const img = ctx.createImageData(n, n);
  for (let i = 0; i < n * n; i++) {
    const v = dr[i] / vmax;
    const col = capDivColour(v);
    // canvas rows are top-down; ty increases upward
    const row = n - 1 - Math.floor(i / n), colx = i % n;
    const k = (row * n + colx) * 4;
    img.data[k] = col[0]; img.data[k + 1] = col[1]; img.data[k + 2] = col[2];
    img.data[k + 3] = 255;
  }
  ctx.putImageData(img, 0, 0);
  const lo = $('cap-map-lo'), hi = $('cap-map-hi'), gr = $('cap-map-grad');
  if (lo) lo.textContent = '-' + vmax.toExponential(1);
  if (hi) hi.textContent = '+' + vmax.toExponential(1);
  if (gr) gr.style.background = 'linear-gradient(90deg,#1a52f2,#0d1220,#ff9d00)';
}
function capDivColour(v) {
  const t = Math.max(-1, Math.min(1, v));
  const neg = [26, 82, 242], mid = [13, 18, 32], pos = [255, 157, 0];
  const a = t < 0 ? neg : pos, f = Math.abs(t);
  return [0, 1, 2].map((k) => Math.round(mid[k] + (a[k] - mid[k]) * f));
}

// ------------------------------------------------------- atlas mode (V6)
const ATLAS_L = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0];
const ATLAS_PHI_LABEL = { 0: 'N', 45: 'NE', 90: 'E', 135: 'SE', 180: 'S',
  225: 'SW', 270: 'W', 315: 'NW' };
const ATLAS_RAMP = [[0.5, [0.19, 0.62, 0.49]], [1.0, [0.42, 0.81, 0.45]],
  [1.5, [0.80, 0.85, 0.36]], [2.0, [0.99, 0.70, 0.29]],
  [2.6, [0.98, 0.33, 0.32]]];
const ATLAS_GREY = [0.44, 0.48, 0.52];
let capAtlasGroup = null, capAtlasGlyphs = null, capAtlasFan = null,
  capAtlasHatch = null, capAtlasPicks = [], capAtlasSphere = null,
  capAtlasFanMesh = null, capAtlasProbe = null;

function capAtlas() { return window.DATA && window.DATA.atlas; }
function capAtlasTkey() {
  return CAP.atlasT === 30 ? '30.0' : (CAP.atlasT === 90 ? '90.0' : '365.25');
}
function capAtlasTLabel(T) {
  T = T === undefined ? CAP.atlasT : T;
  return T === 30 ? '30 d' : (T === 90 ? '90 d' : '1 yr');
}
function capAtlasCellByKey(a, p, d) {
  const ds = capAtlas();
  if (!ds) return null;
  return ds.cells.find((c) => c.a === +a &&
    Math.abs(c.d - +d) < 1e-9 &&
    (p === null || p === undefined || c.p === +p)) || null;
}
function capAtlasCellsAt(a, d) {
  const ds = capAtlas();
  return ds ? ds.cells.filter((c) => c.a === +a && Math.abs(c.d - +d) < 1e-9) : [];
}
function capAtlasVal(c) {
  if (!c) return { v: null, st: 'nr', safe: false, q2: false };
  const T = capAtlasTkey();
  if (CAP.atlasQ2) {
    const o = CAP.atlasFlux === 'optimistic';
    const r = o ? c.q2o[T] : c.q2[T];
    return { v: r[0], lo: o ? null : r[1], hi: o ? null : r[2],
      st: o ? r[1] : r[3], safe: false, q2: true };
  }
  const opt = CAP.atlasFlux === 'optimistic';
  const src = CAP.atlasSigma === 5 ? (opt ? c.q5o : c.q5)
    : (opt ? c.q1o : c.q1);
  const r = src[T];
  return { v: r[0], lo: null, hi: null, st: r[1], safe: r[2],
    q2: false, derived5: CAP.atlasSigma === 5 };
}
function capAtlasReach(c) {
  const x = capAtlasVal(c);
  return x.st === 'ok' && x.v !== null && x.v <= 3.0 ? x : null;
}
function capAtlasColour(v) {
  if (v === null || v === undefined) return ATLAS_GREY;
  let c0 = ATLAS_RAMP[0], c1 = ATLAS_RAMP[ATLAS_RAMP.length - 1];
  for (let i = 0; i < ATLAS_RAMP.length - 1; i++) {
    if (v <= ATLAS_RAMP[i + 1][0]) { c0 = ATLAS_RAMP[i]; c1 = ATLAS_RAMP[i + 1]; break; }
  }
  const f = Math.max(0, Math.min(1, (v - c0[0]) / (c1[0] - c0[0])));
  return c0[1].map((x, k) => x + f * (c1[1][k] - x));
}
function capAtlasHex(rgb) {
  return '#' + rgb.map((x) => Math.round(255 * Math.max(0, Math.min(1, x)))
    .toString(16).padStart(2, '0')).join('');
}
function capAtlasMedian(a) {
  const vals = [], los = [], his = [];
  let n = 0, tot = 0;
  capAtlasCellsAt(a, CAP.atlasD).forEach((c) => {
    tot += 1;
    const x = capAtlasReach(c);
    if (x) {
      vals.push(x.v);
      if (x.lo !== null && x.lo !== undefined) los.push(x.lo);
      if (x.hi !== null && x.hi !== undefined) his.push(x.hi);
      n += 1;
    }
  });
  const med = (xs) => {
    if (!xs.length) return null;
    const s = xs.slice().sort((u, v) => u - v);
    return s.length % 2 ? s[(s.length - 1) / 2]
      : 0.5 * (s[s.length / 2 - 1] + s[s.length / 2]);
  };
  return { med: med(vals), lo: med(los), hi: med(his), n, tot };
}
function capAtlasAnswer() {
  const m0 = capAtlasMedian(0), m30 = capAtlasMedian(30), m45 = capAtlasMedian(45);
  const f = (v) => v.toFixed(1) + ' m';
  const dn = CAP.atlasD === 0.25 ? 'near the rock surface'
    : (CAP.atlasD === 0.5 ? 'half-way through the rock' : 'deep in the rock');
  let s = 'At ' + capAtlasTLabel() + ' this detector ';
  if (CAP.atlasQ2) {
    s += 'can only set a provisional blind limit of ';
    s += (m0.med === null ? '—' : f(m0.med)) + ' straight above and ' +
      (m30.med === null ? '—' : f(m30.med)) + ' at 30° (' + dn +
      '); only voids around ' +
      f(Math.max(m0.med || 0, m30.med || 0)) +
      ' or larger are reachable, and the threshold, not the signal, sets the reach.';
  } else {
    s += 'finds a ' + (m0.med === null ? '—' : f(m0.med)) + ' void straight above and ' +
      (m30.med === null ? '—' : f(m30.med)) + ' at 30°, ' + dn + '.';
    if (m45.med === null) {
      s += ' At 45° nothing under 3 m is seen.';
    } else {
      s += ' At 45° the reach is ' + f(m45.med) + ' in ' + m45.n + '/' + m45.tot +
        ' azimuths; the grey cells see nothing under 3 m.';
    }
  }
  if (CAP.atlasSigma === 5 && !CAP.atlasQ2) s += ' Quoted at 5σ.';
  if (CAP.atlasFlux === 'optimistic') s += ' Optimistic flux bracket (×1.637).';
  return s;
}
function capAtlasValueHtml(x, c) {
  if (x.v === null || x.v === undefined) return '<span class="atlas-nr">nr</span>';
  if (CAP.atlasQ2) {
    const iv = (x.lo !== null && x.hi !== null)
      ? ' [' + x.lo.toFixed(2) + '–' + x.hi.toFixed(2) + ']' : ' [interval n/a]';
    return '<span class="atlas-prov">≈ ' + x.v.toFixed(2) + iv + '</span>';
  }
  if (!c.safe) return '<span class="atlas-low">≥ ' + x.v.toFixed(2) + '</span>';
  return x.v.toFixed(2);
}
function capAtlasBadge(c, x) {
  if (CAP.atlasQ2) return '<span class="stbadge st-provisional">PROVISIONAL</span>';
  if (!c.safe) return '<span class="stbadge st-provisional">LOWER LIMIT</span>';
  return '<span class="stbadge st-valid">VALID</span>';
}
function capSxLabel(c) {
  if (c.sx === 'above') return 'S(X) extrapolated above 119.4 m.w.e.';
  if (c.sx === 'below') return 'S(X) extrapolated below 58.1 m.w.e.';
  return 'S(X) v2 in range';
}
function capAtlasLegendHtml() {
  const x = capAtlas();
  const sig = CAP.atlasSigma + 'σ';
  const head = (CAP.atlasQ2 ? 'Q2 blind L<sub>min</sub>(50 %)' : 'Q1 targeted L<sub>min</sub>(' + sig + ')') +
    ' · ' + capAtlasTLabel() + ' · D/D<sub>rock</sub> ' + CAP.atlasD;
  return '<div class="atlas-lg-h">' + head +
    (CAP.atlasFlux === 'optimistic' ? ' · optimistic' : '') + '</div>' +
    '<div class="atlas-lg-bar" style="background:linear-gradient(90deg,' +
    ATLAS_RAMP.map((r) => capAtlasHex(r[1]) + ' ' +
      (100 * (r[0] - 0.5) / 2.1).toFixed(0) + '%').join(',') + ')"></div>' +
    '<div class="atlas-lg-ticks"><span>0.5</span><span>1.0</span><span>1.5</span>' +
    '<span>2.0</span><span>2.6+ m</span></div>' +
    '<div class="atlas-lg-row"><i class="atlas-sw-grey"></i>nothing ≤ 3 m detected</div>' +
    '<div class="atlas-lg-row"><i class="atlas-sw-prov"></i>' +
    (CAP.atlasQ2 ? 'provisional blind value (dashed/striped)' : 'provisional / lower limit (α ≥ 40° or Q2)') +
    '</div>' +
    '<div class="atlas-lg-row"><i class="atlas-sw-hatch"></i>α = 50–60°: needs a tilted station (Part 2)</div>';
}
function capAtlasLegendDom() {
  const el = $('atlaslegend');
  if (!el) return;
  el.innerHTML = capAtlasLegendHtml();
  el.classList.toggle('off', CAP.mode !== 'atlas');
}
function capBuildAtlas() {
  if (capAtlasGroup) return;
  const ds = capAtlas();
  if (!ds) return;
  capAtlasGroup = new THREE.Group();
  capAtlasGroup.userData.isCapAtlas = true;
  capAtlasGlyphs = new THREE.Group();
  capAtlasFan = new THREE.Group();
  capAtlasHatch = new THREE.Group();
  capAtlasGroup.add(capAtlasFan, capAtlasGlyphs, capAtlasHatch);
  capAtlasSphere = new THREE.SphereGeometry(0.42, 12, 8);
  // alpha = 50-60 deg: no horizontal-station acceptance (tan theta ~ 1.02)
  const mat = new THREE.LineBasicMaterial({ color: 0x9aa7b2, transparent: true,
    opacity: 0.45 });
  const v = (th, ph, R) => new THREE.Vector3(
    R * Math.sin(th * DEG) * Math.sin(ph * DEG),
    R * Math.sin(th * DEG) * Math.cos(ph * DEG),
    R * Math.cos(th * DEG));
  [50, 55, 60].forEach((th) => {
    const pts = [];
    for (let k = 0; k <= 64; k++) pts.push(v(th, 360 * k / 64, 20));
    capAtlasHatch.add(new THREE.Line(
      new THREE.BufferGeometry().setFromPoints(pts), mat));
  });
  for (let ph = 0; ph < 360; ph += 30) {
    capAtlasHatch.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([
      v(50, ph, 20), v(60, ph, 20)]), mat));
    for (let th = 50; th < 58; th += 2) {
      capAtlasHatch.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([
        v(th, ph, 20), v(th + 2, ph + 6, 20)]), mat));
    }
  }
  const lb = label('α 50–60° · needs a tilted station (Part 2)',
    v(55, 90, 20.6), 2.4, '#c3ccd4');
  lb.userData.isAtlasLabel = true;
  capAtlasHatch.add(lb);
  capAtlasGroup.visible = false;
  scene.add(capAtlasGroup);
}
function capAtlasGlyphPos(c) {
  const a = c.a * Math.PI / 180, p = c.p * Math.PI / 180;
  return new THREE.Vector3(c.D * Math.sin(a) * Math.sin(p),
    c.D * Math.sin(a) * Math.cos(p), c.D * Math.cos(a));
}
function capRefreshAtlasScene() {
  const ds = capAtlas();
  if (!ds || !capAtlasGroup) return;
  while (capAtlasGlyphs.children.length) {
    const o = capAtlasGlyphs.children.pop();
    if (o.material) o.material.dispose();
  }
  capAtlasPicks = [];
  ds.cells.forEach((c) => {
    const x = capAtlasReach(c);
    const col = x ? capAtlasColour(x.v) : ATLAS_GREY;
    const q2 = CAP.atlasQ2;
    const mat = new THREE.MeshBasicMaterial({ color: new THREE.Color(
      col[0], col[1], col[2]), transparent: true, opacity: q2 ? 0.9 : 0.97,
      wireframe: q2, depthWrite: !q2 });
    const m = new THREE.Mesh(capAtlasSphere, mat);
    m.position.copy(capAtlasGlyphPos(c));
    m.userData.cell = c;
    m.userData.isAtlasGlyph = true;
    capAtlasGlyphs.add(m);
    capAtlasPicks.push(m);
    if (!c.safe && !q2) {
      const ring = new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(
        Array.from({ length: 24 }, (_, k) => {
          const th = 2 * Math.PI * k / 24;
          return new THREE.Vector3(0.55 * Math.cos(th), 0.55 * Math.sin(th), 0);
        })),
        new THREE.LineDashedMaterial({ color: 0xe8c25a, dashSize: 0.18,
          gapSize: 0.12, transparent: true, opacity: 0.9 }));
      ring.computeLineDistances();
      ring.position.copy(m.position);
      ring.lookAt(camera.position);
      capAtlasGlyphs.add(ring);
    }
  });
  // the draggable vertical slice: a coarse coloured fan in (alpha, D) at phi
  while (capAtlasFan.children.length) {
    const o = capAtlasFan.children.pop();
    if (o.geometry) o.geometry.dispose();
    if (o.material) o.material.dispose();
  }
  capAtlasFanMesh = null;
  const phi = CAP.atlasPhi;
  const alphas = [0, 10, 20, 30, 40, 45];
  const dfs = [0.25, 0.5, 0.75];
  const vertex = (a, d) => {
    const c = a === 0 ? capAtlasCellByKey(0, 0, d) : capAtlasCellByKey(a, phi, d);
    return c ? capAtlasGlyphPos(c) : null;
  };
  const quads = [];  for (let i = 0; i < alphas.length - 1; i++) {
    for (let j = 0; j < dfs.length - 1; j++) {
      const a0 = alphas[i], a1 = alphas[i + 1], d0 = dfs[j], d1 = dfs[j + 1];
      const p00 = vertex(a0, d0), p10 = vertex(a1, d0);
      const p11 = vertex(a1, d1), p01 = vertex(a0, d1);
      if (!p00 || !p10 || !p11 || !p01) continue;
      const cs = [capAtlasCellByKey(a0 === 0 ? 0 : a0, a0 === 0 ? 0 : phi, d0),
        capAtlasCellByKey(a1, phi, d1)].filter(Boolean);
      let vsum = 0, n = 0;
      cs.forEach((c) => { const x = capAtlasReach(c); if (x) { vsum += x.v; n += 1; } });
      const col = n ? capAtlasColour(vsum / n) : ATLAS_GREY;
      quads.push({ p00, p10, p11, p01, col });
    }
  }
  const pos = [], colr = [], idx = [];
  quads.forEach((q, qi) => {
    [q.p00, q.p10, q.p11, q.p01].forEach((p) => {
      pos.push(p.x, p.y, p.z);
      colr.push(q.col[0], q.col[1], q.col[2]);
    });
    const o = qi * 4;
    idx.push(o, o + 1, o + 3, o + 1, o + 2, o + 3);
  });
  if (quads.length) {
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
    g.setAttribute('color', new THREE.Float32BufferAttribute(colr, 3));
    g.setIndex(idx);
    const fm = new THREE.MeshBasicMaterial({ vertexColors: true,
      transparent: true, opacity: CAP.atlasQ2 ? 0.5 : 0.7,
      side: THREE.DoubleSide, depthWrite: false,
      wireframe: CAP.atlasQ2 });
    capAtlasFanMesh = new THREE.Mesh(g, fm);
    capAtlasFan.add(capAtlasFanMesh);
  }
  // the fan's outline and the slice azimuth label
  const outl = [];
  dfs.forEach((d) => { const p = vertex(alphas[alphas.length - 1], d); if (p) outl.push(p); });
  alphas.slice().reverse().forEach((a) => {
    const p = vertex(a, dfs[dfs.length - 1]); if (p) outl.push(p);
  });
  if (outl.length) {
    capAtlasFan.add(new THREE.Line(
      new THREE.BufferGeometry().setFromPoints(outl.concat([outl[0]])),
      new THREE.LineBasicMaterial({ color: 0xcfe2ee, transparent: true,
        opacity: 0.55 })));
  }
  const ph = CAP.atlasPhi * Math.PI / 180;
  const fl = label('slice φ = ' + CAP.atlasPhi + '° (' + ATLAS_PHI_LABEL[CAP.atlasPhi] +
    ')', new THREE.Vector3(21 * Math.sin(ph), 21 * Math.cos(ph), 20.8), 2.3, '#cfe2ee');
  capAtlasFan.add(fl);
  capAtlasGroup.visible = CAP.mode === 'atlas';
}
function capAtlasSelect(c) {
  CAP.atlasSel = { a: c.a, p: c.p, d: c.d };
  capSave();
  capRender();
}
function capAtlasTip(c, ev) {
  const tip = $('atlas-tip');
  if (!tip) return;
  const x = capAtlasVal(c);
  tip.innerHTML = '<b>α ' + c.a + '° · φ ' + c.p + '° (' + ATLAS_PHI_LABEL[c.p] + ')</b>' +
    ' · D/D<sub>rock</sub> ' + c.d + ' (D ' + c.D.toFixed(1) + ' m)' +
    '<br>' + (CAP.atlasQ2 ? 'blind 50 % ' : 'L<sub>min</sub> ') +
    capAtlasValueHtml(x, c) + ' m · X ' + c.X.toFixed(0) + ' m.w.e.';
  tip.classList.add('on');
  const r = renderer.domElement.getBoundingClientRect();
  tip.style.left = Math.max(8, Math.min(window.innerWidth - 240,
    ev.clientX + 12)) + 'px';
  tip.style.top = Math.max(8, Math.min(window.innerHeight - 70,
    ev.clientY + 12)) + 'px';
}
function capAtlasHideTip() {
  const tip = $('atlas-tip');
  if (tip) tip.classList.remove('on');
}
function capAtlasCardHtml() {
  const c = CAP.atlasSel ? capAtlasCellByKey(CAP.atlasSel.a,
    CAP.atlasSel.a === 0 ? 0 : CAP.atlasSel.p, CAP.atlasSel.d) : null;
  if (!c) return '';
  const x = capAtlasVal(c);
  const t3 = c.t3[5], t5 = c.t5[5];
  const loc = c.loc['2'] && c.loc['2'].st === 'ok' ? c.loc['2']
    : (c.loc['1'] && c.loc['1'].st === 'ok' ? c.loc['1'] : null);
  const locL = (c.loc['2'] && c.loc['2'].st === 'ok') ? '2 m' : '1 m';
  return '<div class="atlas-card">' +
    '<div class="atlas-card-h"><b>α ' + c.a + '° · φ ' + c.p + '° (' +
    ATLAS_PHI_LABEL[c.p] + ') · D/D<sub>rock</sub> ' + c.d + '</b>' +
    capAtlasBadge(c, x) + '</div>' +
    '<div class="atlas-card-grid">' +
    '<div><span>L<sub>min</sub></span><b>' + capAtlasValueHtml(x, c) + ' m</b></div>' +
    '<div><span>rock path X</span><b>' + c.X.toFixed(0) + ' m.w.e.</b></div>' +
    '<div><span>T<sub>det</sub> 3σ (L 2 m)</span><b>' +
    (t3 ? (t3 / 86400).toFixed(t3 / 86400 < 2 ? 1 : 0) + ' d' : 'nr') + '</b></div>' +
    '<div><span>T<sub>det</sub> 5σ (L 2 m)</span><b>' +
    (t5 ? (t5 / 86400).toFixed(t5 / 86400 < 2 ? 1 : 0) + ' d' : 'nr') + '</b></div>' +
    '<div><span>localisation σ<sub>α</sub></span><b>' +
    (loc ? loc.sigma.toFixed(2) + '° (L ' + locL + ', 90 d)' : 'not detected') + '</b></div>' +
    '<div><span>depth ambiguity ΔD</span><b>' +
    (loc && loc.damb !== null ? loc.damb.toFixed(1) + ' m' : '—') + '</b></div>' +
    '</div>' +
    '<div class="atlas-card-sx">' + capSxLabel(c) + ' · badge <code>' +
    c.badge + '</code></div>' +
    '<canvas id="atlas-tdet" width="300" height="92"></canvas>' +
    '<div class="atlas-card-f"><span>run <b>runs/E03_atlas</b> · csv row config ' +
    'α=' + c.a + ', φ=' + c.p + ', D/D<sub>rock</sub>=' + c.d + '</span>' +
    '<button class="vexplain" data-ex="atlas_cell">explain</button></div>' +
    '</div>';
}
function capDrawAtlasTdet() {
  const cv = $('atlas-tdet');
  const c = CAP.atlasSel ? capAtlasCellByKey(CAP.atlasSel.a,
    CAP.atlasSel.a === 0 ? 0 : CAP.atlasSel.p, CAP.atlasSel.d) : null;
  if (!cv || !c) return;
  const ctx = cv.getContext('2d');
  const W = cv.width, H = cv.height;
  ctx.clearRect(0, 0, W, H);
  const ml = 30, mr = 8, mt = 7, mb = 17;
  const xmin = Math.log(0.3), xmax = Math.log(3.0);
  const ymin = Math.log(0.5 * 86400), ymax = Math.log(3 * 365.25 * 86400);
  const X = (L) => ml + (Math.log(L) - xmin) / (xmax - xmin) * (W - ml - mr);
  const Y = (s) => H - mb - (Math.log(s) - ymin) / (ymax - ymin) * (H - mt - mb);
  ctx.strokeStyle = 'rgba(130,175,205,.18)';
  ctx.fillStyle = '#7f93a4';
  ctx.font = '8px ui-monospace, monospace';
  [0.5, 1, 2].forEach((L) => {
    ctx.beginPath(); ctx.moveTo(X(L), mt); ctx.lineTo(X(L), H - mb); ctx.stroke();
    const s = String(L);
    ctx.fillText(s + ' m', X(L) - ctx.measureText(s + ' m').width / 2, H - 6);
  });
  [1, 30, 365.25].forEach((d) => {
    const s = d === 1 ? '1 d' : (d === 30 ? '30 d' : '1 yr');
    const y = Y(d * 86400);
    ctx.beginPath(); ctx.moveTo(ml, y); ctx.lineTo(W - mr, y); ctx.stroke();
    ctx.fillText(s, 2, y + 3);
  });
  const series = [['t3', '#e8c25a', false], ['t5', '#ff8a5c', true]];
  series.forEach(([k, colour, dash]) => {
    ctx.strokeStyle = colour; ctx.lineWidth = 1.6;
    ctx.setLineDash(dash ? [4, 3] : []);
    let prev = null;
    ATLAS_L.forEach((L, i) => {
      const s = c[k][i];
      if (s === null) { prev = null; return; }
      const x = X(L), y = Y(s);
      if (prev) { ctx.beginPath(); ctx.moveTo(prev[0], prev[1]); ctx.lineTo(x, y); ctx.stroke(); }
      prev = [x, y];
    });
  });
  ctx.setLineDash([]);
  const cy = Y(CAP.atlasT * 86400);
  ctx.strokeStyle = 'rgba(92,214,230,.75)';
  ctx.beginPath(); ctx.moveTo(ml, cy); ctx.lineTo(W - mr, cy); ctx.stroke();
}
function capAtlasControlsHtml() {
  const opt = (v, cur, label) => '<option value="' + v + '"' +
    (v === cur ? ' selected' : '') + '>' + label + '</option>';
  return '<div class="atlas-ctl">' +
    '<label>exposure<select id="atlas-T">' +
    opt(90, CAP.atlasT, '90 d') + opt(30, CAP.atlasT, '30 d') +
    opt(365.25, CAP.atlasT, '1 yr') + '</select></label>' +
    '<label>significance<select id="atlas-sig">' +
    opt(3, CAP.atlasSigma, '3σ') + opt(5, CAP.atlasSigma, '5σ') + '</select></label>' +
    '<label>void depth<select id="atlas-d">' +
    opt(0.25, CAP.atlasD, 'D/D_rock 0.25') + opt(0.5, CAP.atlasD, '0.50') +
    opt(0.75, CAP.atlasD, '0.75') + '</select></label>' +
    '<label>flux<select id="atlas-flux">' +
    opt('nominal', CAP.atlasFlux, 'nominal') +
    opt('optimistic', CAP.atlasFlux, 'optimistic ×1.637') + '</select></label>' +
    '</div>' +
    '<label class="atlas-q2"><input type="checkbox" id="atlas-q2"' +
    (CAP.atlasQ2 ? ' checked' : '') + '> show Q2 blind map (provisional only)</label>' +
    '<div class="atlas-slice"><span>slice φ <b id="atlas-phi-lab">' + CAP.atlasPhi +
    '° ' + ATLAS_PHI_LABEL[CAP.atlasPhi] + '</b></span>' +
    '<input type="range" id="atlas-phi" min="0" max="315" step="45" value="' +
    CAP.atlasPhi + '"></div>';
}
function capAtlasTableHtml() {
  let h = '<div class="atlas-sum"><table><thead><tr><th>α</th>' +
    '<th>median L<sub>min</sub> [m]</th><th>azimuths</th></tr></thead><tbody>';
  [0, 10, 20, 30, 40, 45].forEach((a) => {
    const m = capAtlasMedian(a);
    const low = a >= 40;
    h += '<tr' + (low ? ' class="atlas-lowrow"' : '') + '><td>' + a + '°</td><td>' +
      (m.med === null ? '<span class="atlas-nr">nr</span>' :
        (CAP.atlasQ2 ? '<span class="atlas-prov">≈ ' + m.med.toFixed(2) +
          (m.lo !== null && m.hi !== null ? ' [' + m.lo.toFixed(2) + '–' +
            m.hi.toFixed(2) + ']' : '') + '</span>' :
          (low ? '<span class="atlas-low">≥ ' + m.med.toFixed(2) + '</span>' : m.med.toFixed(2)))) +
      '</td><td>' + m.n + '/' + m.tot + '</td></tr>';
  });
  return h + '</tbody></table>' +
    (CAP.atlasQ2 ? '<div class="atlas-reason"><b>Provisional:</b> ' +
      capAtlas().meta.q2_reason + ' Values are shown with their 68 % ' +
      'bootstrap interval and a dashed/striped style.</div>' : '') +
    '</div>';
}
function capRenderAtlas() {
  const ds = capAtlas();
  const body = $('v-body');
  if (!body) return;
  const sub = $('v-sub');
  if (sub) sub.textContent = 'E03 atlas · single station';
  if (!ds || ds.pending) {
    body.innerHTML = '<div class="vloc off"><b>Atlas unavailable</b><div class="sub">' +
      'the E03 atlas payload is missing</div></div>';
    capSyncControls();
    return;
  }
  const c = CAP.atlasSel ? capAtlasCellByKey(CAP.atlasSel.a,
    CAP.atlasSel.a === 0 ? 0 : CAP.atlasSel.p, CAP.atlasSel.d) : null;
  body.innerHTML =
    '<div class="vloc"><b>Where can we see?</b>' +
    '<div class="sub">sw_stairs, horizontal · 3° bins · 123 (α, φ, D) cells · ' +
    'Q1 targeted' + (CAP.atlasQ2 ? ' + Q2 blind (provisional)' : '') + '</div></div>' +
    '<div class="atlas-answer">' + capAtlasAnswer() + '</div>' +
    capAtlasControlsHtml() +
    capAtlasTableHtml() +
    (c ? capAtlasCardHtml() : '<div class="atlas-note">Click a sphere (or the fan) ' +
      'to open its cell: L<sub>min</sub>, T<sub>det</sub> curve, localisation ' +
      'σ<sub>α</sub>, rock path X and the S(X) badge.</div>') +
    '<div class="vfoot">Source <b>runs/E03_atlas/e03_atlas.csv</b> (76 234 rows) · ' +
    'record E03_atlas_q1/q2/q3 · station horizontal, tan θ ≤ 0.9695. ' +
    'Q1 α ≤ 30° viewer-safe; α ≥ 40° lower limits; Q2 provisional only. ' +
    '<button class="vexplain" data-ex="atlas_cell">explain</button></div>';
  const T = $('atlas-T');
  if (T) T.addEventListener('change', () => { CAP.atlasT = +T.value; capSave(); capRender(); });
  const sg = $('atlas-sig');
  if (sg) sg.addEventListener('change', () => { CAP.atlasSigma = +sg.value; capSave(); capRender(); });
  const dd = $('atlas-d');
  if (dd) dd.addEventListener('change', () => { CAP.atlasD = +dd.value; capSave(); capRender(); });
  const fx = $('atlas-flux');
  if (fx) fx.addEventListener('change', () => {
    CAP.atlasFlux = fx.value === 'optimistic' ? 'optimistic' : 'nominal';
    capSave(); capRender();
  });
  const q2 = $('atlas-q2');
  if (q2) q2.addEventListener('change', () => {
    CAP.atlasQ2 = q2.checked; capSave(); capRefreshAtlasScene(); capRender();
  });
  const ph = $('atlas-phi');
  if (ph) {
    ph.addEventListener('input', () => {
      CAP.atlasPhi = +ph.value;
      const lab = $('atlas-phi-lab');
      if (lab) lab.textContent = CAP.atlasPhi + '° ' + ATLAS_PHI_LABEL[CAP.atlasPhi];
      capRefreshAtlasScene();
    });
    ph.addEventListener('change', () => { capSave(); capRender(); });
  }
  body.querySelectorAll('.vexplain').forEach((b) => {
    if (b.dataset.wired) return;
    b.dataset.wired = '1';
    b.addEventListener('click', (e) => { e.stopPropagation(); capOpenExplain(b.dataset.ex, b); });
  });
  capAtlasLegendDom();
  setTimeout(capDrawAtlasTdet, 0);
  capSyncControls();
}

// ----------------------------------------------------------- deploy preview
function capRenderDeploy() {
  const c = capC();
  const body = $('v-body');
  if (!body || !c || !c.e06) return;
  const e = c.e06;
  const L2 = e.layouts['two stations'] || {};
  const L4 = e.layouts['four stations with tilt'] || {};
  const pct = (v) => (v === undefined ? '—' : (100 * v).toFixed(1) + ' %');
  body.innerHTML =
    '<div class="vloc"><b>Plan a deployment</b> <span class="geo">GEOMETRY ONLY</span>' +
    '<div class="sub">E06 tunnel station survey · no muon transport, no void detection</div></div>' +
    '<div class="vlist">' +
    '<b>' + e.n_candidates + '</b> candidates at <b>' + e.n_positions + '</b> floor ' +
    'positions (every ' + e.spacing_m.toFixed(0) + ' m along ' + e.centreline_length_m.toFixed(1) +
    ' m of tunnel), tilts 0°/30°/45°.<br>' +
    'Existing detector: <b>sw_stairs_15m_az61</b> at the green ring.<br>' +
    'ROI: ' + fmtInt(e.roi_n_voxels) + ' voxels of ' + e.roi_voxel_m.toFixed(1) + ' m; ' +
    'the coverage denominator is the ' + fmtInt(L2.n_above_roof || 94125) +
    ' above-roof voxels.</div>' +
    '<div class="vtdet"><table><tbody>' +
    '<tr><th>layout</th><th>sees any</th><th>2 stations</th><th>≥3</th><th>median stereo</th></tr>' +
    '<tr><th>2 stations</th><td>' + pct(L2.seen_any) + '</td><td>' + pct(L2.seen_two) +
    '</td><td>' + pct(L2.seen_three) + '</td><td>' + (L2.median_stereo_deg || 0).toFixed(1) +
    '°</td></tr>' +
    '<tr><th>4 stations + tilt</th><td>' + pct(L4.seen_any) + '</td><td>' + pct(L4.seen_two) +
    '</td><td>' + pct(L4.seen_three) + '</td><td>' + (L4.median_stereo_deg || 0).toFixed(1) +
    '°</td></tr></tbody></table>' +
    '<div class="vfoot">' + capBadge('VALID') + ' ray-traced opacity and rate threshold ' +
    '(26 counts in 30 d per 3×3° bin) · ' + capBadge('PENDING') +
    ' detection, reconstruction and the optimiser (E07–E09, viewer V7).</div></div>' +
    '<div class="vlist">The full mode will let you pick stations in the tunnel, set ' +
    'their tilt, and see coverage, L_min and reconstruction error update live ' +
    '(surrogate-based, labelled).</div>' +
    '<button class="vbtn" id="cap-deploy-2d">Open the coverage preview drawing</button>' +
    '<canvas id="cap-deploy-canvas" width="320" height="120"></canvas>' +
    '<div class="vfoot">Source: ' + e.source + '</div>';
  const b = $('cap-deploy-2d');
  if (b) b.addEventListener('click', () => capDrawCoverage());
  capDrawCoverage();
}
function capDrawCoverage() {
  const cv = $('cap-deploy-canvas');
  const c = capC();
  if (!cv || !c || !c.e06) return;
  const ctx = cv.getContext('2d');
  const W = cv.width, H = cv.height;
  ctx.fillStyle = 'rgba(6,11,16,0.9)'; ctx.fillRect(0, 0, W, H);
  const st = c.e06.stations;
  const xs = st.map((s) => s.x), ys = st.map((s) => s.y), zs = st.map((s) => s.z);
  const x0 = Math.min(...xs) - 1, x1 = Math.max(...xs) + 1;
  const y0 = Math.min(...ys) - 1, y1 = Math.max(...ys) + 1;
  const px = (x) => 12 + (x - x0) / (x1 - x0) * (W - 24);
  const py = (y) => H - 16 - (y - y0) / (y1 - y0) * (H - 30);
  const col = (t) => (t === 0 ? '#4fcf8a' : t === 30 ? '#ffb24a' : '#ff6b78');
  st.forEach((s) => {
    ctx.fillStyle = col(s.tilt);
    ctx.beginPath(); ctx.arc(px(s.x), py(s.y), s.kind === 'required' ? 4 : 1.8, 0, 6.3); ctx.fill();
  });
  ctx.strokeStyle = '#e6eff8'; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(px(0), py(0)); ctx.lineTo(px(0) + 12, py(0)); ctx.stroke();
  ctx.fillStyle = '#8ba1b2'; ctx.font = '8px ui-monospace, monospace';
  ctx.fillText('tunnel floor, ' + W + '×' + H + ' px · tilt 0/30/45°', 6, 10);
  ctx.fillStyle = '#4fcf8a'; ctx.fillText('existing', 6, H - 4);
  ctx.fillStyle = '#8ba1b2'; ctx.fillText('x [m] →', W - 48, H - 4);
}

// ------------------------------------------------------------ 3D objects
let capVoidGroup = null, capVoidPick = null, capVoidLabel = null;
let capStations = null;
function capBuildVoidBox() {
  if (capVoidGroup) return;
  const geo = new THREE.BoxGeometry(1, 1, 1);
  capVoidGroup = new THREE.Group();
  capVoidPick = new THREE.Mesh(geo, new THREE.MeshBasicMaterial({
    color: 0x5cd6e6, transparent: true, opacity: 0.14, depthWrite: false,
    side: THREE.DoubleSide }));
  const edges = new THREE.LineSegments(new THREE.EdgesGeometry(geo),
    new THREE.LineBasicMaterial({ color: 0x5cd6e6, transparent: true, opacity: 0.95 }));
  capVoidGroup.add(capVoidPick, edges);
  capVoidGroup.userData.isCapVoid = true;
  scene.add(capVoidGroup);
  capVoidLabel = label('void', new THREE.Vector3(0, 0, 0), 2.6, '#8fefff');
  scene.add(capVoidLabel);
  capUpdateVoidBox();
}
function capUpdateVoidBox() {
  if (!capVoidGroup) return;
  const L = CAP.L;
  let center;
  if (CAP.loc.kind === 'E02') center = [0, 0, (capC() ? capC().void.z_m : 14.6)];
  else {
    const a = CAP.loc.alpha * Math.PI / 180, p = CAP.loc.phi * Math.PI / 180;
    const d = 14.6;
    center = [d * Math.sin(a) * Math.sin(p), d * Math.sin(a) * Math.cos(p), d * Math.cos(a)];
  }
  capVoidGroup.position.set(center[0], center[1], center[2]);
  capVoidGroup.scale.set(L, L, L);
  if (capVoidLabel) {
    capVoidLabel.position.set(center[0], center[1], center[2] + L / 2 + 0.5);
    capVoidLabel.visible = CAP.mode === 'detect';
  }
  capVoidGroup.visible = CAP.mode === 'detect';
}
function capBuildStations() {
  if (capStations) return;
  const c = capC();
  if (!c || !c.e06) return;
  const st = c.e06.stations;
  const pos = new Float32Array(st.length * 3);
  const col = new Float32Array(st.length * 3);
  const cc = { 0: [0.31, 0.81, 0.54], 30: [1.0, 0.70, 0.29], 45: [1.0, 0.42, 0.47] };
  st.forEach((s, i) => {
    pos[i * 3] = s.x; pos[i * 3 + 1] = s.y; pos[i * 3 + 2] = s.z;
    const k = cc[s.tilt] || [0.6, 0.7, 0.8];
    col[i * 3] = k[0]; col[i * 3 + 1] = k[1]; col[i * 3 + 2] = k[2];
  });
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  g.setAttribute('color', new THREE.BufferAttribute(col, 3));
  const pts = new THREE.Points(g, new THREE.PointsMaterial({ size: 9,
    sizeAttenuation: false, vertexColors: true, map: dotTex(), transparent: true,
    opacity: 0.98, depthTest: false, depthWrite: false }));
  capStations = new THREE.Group();
  capStations.add(pts);
  const req = st.find((s) => s.kind === 'required');
  if (req) {
    const ring = new THREE.Mesh(new THREE.RingGeometry(0.45, 0.58, 30),
      new THREE.MeshBasicMaterial({ color: 0x4fcf8a, transparent: true, opacity: 0.95,
        side: THREE.DoubleSide, depthTest: false, depthWrite: false }));
    ring.position.set(req.x, req.y, req.z);
    capStations.add(ring);
    const lb = label('existing detector', new THREE.Vector3(req.x - 1.5, req.y + 5.5, req.z + 2.2), 3.2,
      '#4fcf8a');
    capStations.add(lb);
    const lb2 = label('E06 candidates · 142 · tilts 0/30/45°',
      new THREE.Vector3(16, 22, 9), 3.2, '#ffb24a');
    capStations.add(lb2);
  }
  capStations.visible = false;
  scene.add(capStations);
}

// -------------------------------------------------------------- interaction
function capRayPick(cx, cy, objects) {
  const rect = renderer.domElement.getBoundingClientRect();
  const ndc = new THREE.Vector2(((cx - rect.left) / rect.width) * 2 - 1,
    -((cy - rect.top) / rect.height) * 2 + 1);
  const ray = new THREE.Raycaster();
  ray.setFromCamera(ndc, camera);
  const hits = ray.intersectObjects(objects, true);
  return hits.length ? hits[0] : null;
}
function capClassify(point) {
  const r = Math.hypot(point.x, point.y, point.z);
  if (r < 1e-9) return;
  const alpha = Math.acos(Math.max(-1, Math.min(1, point.z / r))) * 180 / Math.PI;
  const phi = (Math.atan2(point.x, point.y) * 180 / Math.PI + 360) % 360;
  if (alpha <= 5.0) {
    CAP.loc = { kind: 'E02', alpha: 0, phi: 0, label: 'directly above sw_stairs' };
  } else {
    CAP.loc = { kind: 'off', alpha, phi, label: 'off-zenith' };
  }
  capUpdateVoidBox();
  capRender();
  const ex = $('explain');
  if (ex) ex.classList.remove('open');
}
function capSnapE02() {
  CAP.loc = { kind: 'E02', alpha: 0, phi: 0, label: 'directly above sw_stairs' };
  capUpdateVoidBox();
  capRender();
}
function capAtlasPickFan(point) {
  const r = Math.hypot(point.x, point.y, point.z);
  if (r < 1e-9) return null;
  const a = Math.acos(Math.max(-1, Math.min(1, point.z / r))) * 180 / Math.PI;
  // nearest atlas cell at this phi / alpha, distance chosen by the nearest dfrac
  const ds = capAtlas();
  if (!ds) return null;
  let best = null, bd = Infinity;
  ds.cells.forEach((c) => {
    if (c.a !== 0 && c.p !== CAP.atlasPhi) return;
    const dd = Math.abs(c.a - a);
    const dr = Math.abs(c.D - r);
    const score = dd * 0.8 + dr;
    if (score < bd) { bd = score; best = c; }
  });
  return best;
}
function capWireCanvas() {
  const el = renderer.domElement;
  let down = null;
  el.addEventListener('pointerdown', (e) => {
    if (document.body.classList.contains('nohud')) return;
    if (CAP.mode === 'atlas') {
      down = { x: e.clientX, y: e.clientY, moved: false, atlas: true };
      return;
    }
    if (CAP.mode !== 'detect') return;
    down = { x: e.clientX, y: e.clientY, moved: false, drag: false, target: e.target };
    if (capVoidGroup && capVoidGroup.visible) {
      const h = capRayPick(e.clientX, e.clientY, [capVoidGroup]);
      if (h) {
        down.drag = true;
        controls.enabled = false;
        el.setPointerCapture && el.setPointerCapture(e.pointerId);
      }
    }
  });
  el.addEventListener('pointermove', (e) => {
    if (CAP.mode === 'atlas') {
      if (down) {
        if (Math.hypot(e.clientX - down.x, e.clientY - down.y) > 4) down.moved = true;
        return;
      }
      const h = capRayPick(e.clientX, e.clientY, capAtlasPicks);
      if (h && h.object.userData.cell) capAtlasTip(h.object.userData.cell, e);
      else capAtlasHideTip();
      return;
    }
    if (!down) return;
    if (Math.hypot(e.clientX - down.x, e.clientY - down.y) > 4) down.moved = true;
    if (down.drag) {
      const h = capRayPick(e.clientX, e.clientY, [terrainMesh]);
      if (h) capClassify(h.point);
    }
  });
  el.addEventListener('pointerup', (e) => {
    if (CAP.mode === 'atlas') {
      const d = down;
      down = null;
      if (!d || d.moved) return;
      capAtlasHideTip();
      const h = capRayPick(e.clientX, e.clientY, capAtlasPicks);
      if (h && h.object.userData.cell) { capAtlasSelect(h.object.userData.cell); return; }
      if (capAtlasFanMesh) {
        const fh = capRayPick(e.clientX, e.clientY, [capAtlasFanMesh]);
        const c = fh ? capAtlasPickFan(fh.point) : null;
        if (c) capAtlasSelect(c);
      }
      return;
    }
    if (!down) return;
    const d = down;
    down = null;
    if (d.drag) { controls.enabled = true; return; }
    if (d.moved) return;
    if (e.target !== el) return;
    const h = capRayPick(e.clientX, e.clientY, [terrainMesh]);
    if (h) capClassify(h.point);
  });
  el.addEventListener('pointerleave', capAtlasHideTip);
  el.addEventListener('pointercancel', () => { down = null; controls.enabled = true;
    capAtlasHideTip(); });
}

// ---------------------------------------------------------------- spec sheet
function capSpecRows(rows, cls) {
  return '<table><tbody>' + rows.map((r) =>
    '<tr><td class="' + (cls || 'k') + '">' + r[0] + '</td><td>' + r[1] + '</td></tr>').join('') +
    '</tbody></table>';
}
function capSpecHtml() {
  const c = capC();
  if (!c) return '<div class="note">no capability payload</div>';
  const s = c.spec, m = c.meta;
  const prov = Object.keys(c.provenance).map((L) => {
    const p = c.provenance[L];
    return '<tr><th>L ' + (+L).toFixed(1) + ' m</th><td>' + (p.run || '—') +
      '</td><td>' + (p.n_tracks ? fmtInt(p.n_tracks) : '—') + '</td><td>' +
      (p.exposure_s ? fmtT(p.exposure_s) : '—') + '</td><td>' +
      (p.rel_mc === null ? '—' : capFmtPct(p.rel_mc)) + '</td></tr>';
  }).join('');
  return '<h3>Detector</h3>' + capSpecRows([
    ['layers', s.detector.layers + ' = ' + s.detector.n_bars + ' bars'],
    ['bar pitch', s.detector.bar_pitch_m.toFixed(3) + ' m'],
    ['envelope', s.detector.envelope_m.map((v) => v.toFixed(3)).join(' × ') + ' m'],
    ['angular resolution', s.detector.resolution_deg + '° (68 %, as_fitted); ' +
      s.detector.resolution_alt_deg + '° continuous bracket'],
    ['acceptance', s.detector.acceptance_axis_deg + '° along the axes, ' +
      s.detector.acceptance_diag_deg + '° on the diagonals'],
    ['sample', s.detector.sample],
  ]) +
    '<h3>Calibration status · C01</h3>' + capSpecRows([
      ['state', s.calibration.experiment],
      ['nominal rate', s.calibration.nominal_hz + ' Hz (Guan flux as generated)'],
      ['optimistic rate', s.calibration.optimistic_hz + ' ± ' + s.calibration.optimistic_err_hz +
        ' Hz (×' + s.calibration.scale + ', sky-scaled)'],
      ['open question', 's = ' + s.calibration.s + ' ± ' + s.calibration.s_err +
        ' (lever arm ' + s.calibration.lever_arm_m + ' cm vs the sim 31.5 cm) — ' +
        'a DAQ convention or a wrong sim layer spacing; 31.5 cm is excluded'],
      ['effect', s.calibration.open_question],
      ['badge', capBadge('PROVISIONAL')],
    ]) +
    '<h3>Systematics scenarios</h3><table><tbody>' +
    s.systematics.map((x) => '<tr><td class="k">' + x.label + '</td><td>' + x.desc +
      '</td></tr>').join('') + '</tbody></table>' +
    '<div class="note">Flat, uncorrelated per-bin σ_sys is the E02 reference sweep. ' +
    'E04 replaces it with a physical correlated model (normalisation, sky shape, ' +
    'spectral index, density inhomogeneity) — the blind rows below 2 % are not ' +
    'a realistic projection.</div>' +
    '<h3>Exposure assumptions</h3>' + capSpecRows([
      ['definition', s.exposure.definition],
      ['range', s.exposure.range],
      ['note', s.exposure.note],
      ['rate', m.rate.nominal_hz + ' Hz nominal · ' + m.rate.optimistic_hz +
        ' Hz optimistic (×' + m.rate.scale + ')'],
    ]) +
    '<h3>Validity badges</h3><table><tbody>' +
    Object.keys(s.validity).map((k) => '<tr><td class="k">' + capBadge(k) +
      '</td><td>' + s.validity[k] + '</td></tr>').join('') + '</tbody></table>' +
    '<h3>Analysis provenance</h3>' + capSpecRows([
      ['primary', m.analyses.primary],
      ['secondary', m.analyses.secondary],
      ['T_det table', m.analyses.table],
      ['min L', m.analyses.minL],
      ['reference', m.reference + ' (' + fmtT(m.reference_exposure_s) + ')'],
      ['null', m.null.join(' + ') + ' (' + fmtT(m.null_exposure_s) + ')'],
      ['toys', m.toys.null + ' null + ' + m.toys.signal + ' signal, seed ' + m.toys.seed],
      ['bins', m.bin_deg + '° (primary), ' + m.analyses.secondary.split('/').pop() + ' secondary'],
    ]) +
    '<h3>Per-size paired runs</h3><table><thead><tr><th>size</th><th>void run</th>' +
    '<th>tracks</th><th>exposure</th><th>3×3 rel. MC</th></tr></thead><tbody>' +
    prov + '</tbody></table>' +
    '<h3>Glossary</h3><table><tbody>' +
    Object.keys(CAP_GLOSSARY).map((k) => '<tr><td class="k">' + CAP_GLOSSARY[k][0] +
      '</td><td>' + CAP_GLOSSARY[k][1] + '</td></tr>').join('') + '</tbody></table>' +
    '<h3>Rules used on every card</h3><ul style="margin:2px 0 0 14px;padding:0;' +
    'font-size:9px;line-height:1.5">' + s.rules.map((r) => '<li>' + r + '</li>').join('') +
    '</ul>' +
    '<div class="note">Export: use Print for a paper copy, or PNG for a slide. ' +
    'All numbers trace to the files above; the viewer never invents a value.</div>';
}
function capOpenSpec(open) {
  CAP.specOpen = open === undefined ? !CAP.specOpen : !!open;
  const el = $('specsheet');
  if (!el) return;
  if (CAP.specOpen) $('spec-body').innerHTML = capSpecHtml();
  el.classList.toggle('open', CAP.specOpen);
}
function capSpecPng() {
  const c = capC();
  if (!c) return null;
  const W = 1240, H = 1750;
  const cv = document.createElement('canvas');
  cv.width = W; cv.height = H;
  const g = cv.getContext('2d');
  g.fillStyle = '#070b10'; g.fillRect(0, 0, W, H);
  g.fillStyle = '#eaf7ff'; g.font = 'bold 26px ui-monospace, monospace';
  g.fillText('Megiddo muon tomography · capability spec sheet', 46, 56);
  g.font = '13px ui-monospace, monospace'; g.fillStyle = '#8ba1b2';
  g.fillText('E02 final · ' + c.meta.created + ' · ' + c.meta.location, 46, 80);
  let y = 116;
  const line = (txt, col, size, bold) => {
    g.fillStyle = col || '#cfe2ee';
    g.font = (bold ? 'bold ' : '') + (size || 13) + 'px ui-monospace, monospace';
    g.fillText(txt, 46, y); y += (size || 13) + 7;
  };
  const sec = (t) => { y += 10; line(t.toUpperCase(), '#5cd6e6', 13, true); };
  sec('Detector');
  const s = c.spec;
  line(s.detector.layers + ' = ' + s.detector.n_bars + ' bars · pitch ' +
    s.detector.bar_pitch_m.toFixed(3) + ' m · envelope ' +
    s.detector.envelope_m.map((v) => v.toFixed(2)).join(' × ') + ' m');
  line('resolution ' + s.detector.resolution_deg + '° (68 %) · acceptance ' +
    s.detector.acceptance_axis_deg + '° axes / ' + s.detector.acceptance_diag_deg + '° diagonals');
  sec('Calibration (C01, in progress)');
  line('nominal ' + s.calibration.nominal_hz + ' Hz · optimistic ' +
    s.calibration.optimistic_hz + ' ± ' + s.calibration.optimistic_err_hz +
    ' Hz (×' + s.calibration.scale + ')');
  line('open: s = ' + s.calibration.s + ' ± ' + s.calibration.s_err +
    ' — absolute T_det rescales by 1/k', '#ffb24a');
  sec('Systematics (flat reference sweep)');
  s.systematics.forEach((x) => line(x.label + ' — ' + x.desc));
  sec('Exposure');
  line('live time, 1 d … 10 yr · nominal Guan flux 0.1327 Hz');
  sec('T_det, targeted 3σ, σ_sys = 0 % (expected template)');
  c.sizes.forEach((L) => {
    const r = c.tdet.find((q) => q.family === 'expected' && q.sigma === '0' &&
      Math.abs(q.L - L) < 1e-9) || {};
    line('L ' + (+L).toFixed(1) + ' m — ' + capT(r.targeted_Z3_s) + ' (optimistic ' +
      capT(r.targeted_Z3_opt_s) + ')');
  });
  sec('Blind 50 %, σ_sys = 0 % (known null)');
  c.sizes.forEach((L) => {
    const r = c.tdet.find((q) => q.family === 'expected' && q.sigma === '0' &&
      Math.abs(q.L - L) < 1e-9) || {};
    line('L ' + (+L).toFixed(1) + ' m — ' + capT(r.blind_50_s));
  });
  sec('Provenance');
  line('runs/E02_analysis_final/bin3p0_known · summary/T_det_table.json', '#8ba1b2', 11);
  line('runs/E02_void_L*  (paired prefixes, 2×10⁶–3.2×10⁶ events each)', '#8ba1b2', 11);
  line('null runs/E02_amendA/fullacc_ref + runs/E02_fullacc_ext', '#8ba1b2', 11);
  const url = cv.toDataURL('image/png');
  const a = document.createElement('a');
  a.href = url; a.download = 'megiddo_capability_spec.png';
  document.body.appendChild(a); a.click(); a.remove();
  return { bytes: url.length };
}

// --------------------------------------------------------------- 3D actions
function capSigmaPanel() {
  return CAP.sigma === 'floor' ? 2 : Math.round((+CAP.sigma) * 100);
}
function capShowMap() {
  if (CAP.loc.kind !== 'E02') return null;
  STUD.E02.L = CAP.L;
  STUD.E02.family = CAP.family;
  STUD.E02.sigma = capSigmaPanel();
  STUD.E02.T = CAP.T;
  saveStud();
  setStudy('E02');
  viewerApi.setStudyLayer('e02_map_dr', true);
  viewerApi.setStudyLayer('e02_map_z', false);
  setStudyControl('proj', 'dome');
  setPreset('void');
  CAP.mapShown = true;
  return { study: STUD.active, L: STUD.E02.L, family: STUD.E02.family };
}
function capShowToy() {
  STUD.E02.L = CAP.L;
  STUD.E02.family = CAP.family;
  STUD.E02.sigma = capSigmaPanel();
  STUD.E02.T = CAP.T;
  saveStud();
  setStudy('E02');
  viewerApi.setStudyLayer('e02_toy', true);
  setStudyControl('proj', 'dome');
  setPreset('void');
  return true;
}
function capPseudo(seed) {
  if (CAP.loc.kind !== 'E02') return null;
  STUD.E02.L = CAP.L;
  STUD.E02.family = CAP.family;
  STUD.E02.sigma = capSigmaPanel();
  STUD.E02.T = CAP.T;
  const r = drawToy(seed);
  if (!r) return null;
  const t = STUD.E02.toy;
  let maxZ = 0;
  for (let i = 0; i < t.values.length; i++) maxZ = Math.max(maxZ, Math.abs(t.values[i]));
  CAP.toy = { seed: t.seed, T: t.T, L: t.L, family: t.family, n: t.n,
    bsum: t.bsum, n3: t.n3, maxZ, nToy: STUD.E02.toyN };
  setStudy('E02');
  viewerApi.setStudyLayer('e02_toy', true);
  setStudyControl('proj', 'dome');
  setPreset('void');
  capRender();
  return JSON.parse(JSON.stringify(CAP.toy));
}

// ------------------------------------------------------------------- mode
function capSetMode(m) {
  if (m === 'atlas') {
    CAP.mode = 'atlas';
    if (window.viewerApi.expPanel) viewerApi.expPanel(false);
    if (window.viewerApi.expClear) viewerApi.expClear();
    const panel = $('panel');
    if (panel && !panel.classList.contains('folded')) {
      CAP.foldedAtlas = true;
      panel.classList.add('folded');
      const f = $('fold');
      if (f) f.textContent = '+';
    }
    if (capStations) capStations.visible = false;
    if (capVoidGroup) capVoidGroup.visible = false;
    if (capVoidLabel) capVoidLabel.visible = false;
    if (viewerApi.getLayers && viewerApi.setStudyLayer) {
      viewerApi.getLayers().filter((l) => l.study === 'E02')
        .forEach((l) => viewerApi.setStudyLayer(l.id, false));
    }
    capBuildAtlas();
    if (capAtlasGroup) capAtlasGroup.visible = true;
    capRefreshAtlasScene();
    setStudy('E01');
    setMode('xray');
    viewerApi.setLayer('terrain', true);
    viewerApi.setLayer('tunnel', true);
    viewerApi.setLayer('detector', true);
    viewerApi.setLayer('north', true);
    viewerApi.setLayer('floor', true);
    ['muons', 'reco', 'cone', 'sky'].forEach((id) => viewerApi.setLayer(id, false));
    setPreset('plan');
    viewerApi.setCamera([44, -62, 62], [0, 0, 10]);
    capAtlasLegendDom();
    capAtlasHideTip();
    capSave();
    capRender();
    return true;
  }
  if (capAtlasGroup) capAtlasGroup.visible = false;
  CAP.mode = m === 'deploy' ? 'deploy' : 'detect';
  capAtlasLegendDom();
  if (CAP.foldedAtlas) {
    const panel = $('panel');
    if (panel) panel.classList.remove('folded');
    const f = $('fold');
    if (f) f.textContent = '–';
    CAP.foldedAtlas = false;
  }
  if (CAP.mode === 'deploy') {
    capBuildStations();
    capDeployScene();
  } else {
    if (capStations) capStations.visible = false;
    setMode('rock');
    setStudy('E01');
    setPreset('overview');
    ['muons', 'reco', 'cone'].forEach((id) => viewerApi.setLayer(id, true));
    capUpdateVoidBox();
  }
  if (!CAP.tourOpen) {
    document.querySelectorAll('.tour-hl').forEach((el) => el.classList.remove('tour-hl'));
  }
  capSave();
  capRender();
  return true;
}
function capDeployScene() {
  setStudy('E01');
  setMode('xray');
  viewerApi.setLayer('terrain', true);
  viewerApi.setLayer('tunnel', true);
  viewerApi.setLayer('detector', true);
  viewerApi.setLayer('north', true);
  viewerApi.setLayer('floor', true);
  ['muons', 'reco', 'cone', 'sky'].forEach((id) => viewerApi.setLayer(id, false));
  setPreset('plan');
  viewerApi.setCamera([46, -68, 118], [6, 2, 0]);
  if (capStations) capStations.visible = true;
  if (capVoidGroup) capVoidGroup.visible = false;
  if (capVoidLabel) capVoidLabel.visible = false;
}

// ------------------------------------------------------------------- init
function capInit() {
  capLoad();
  document.body.classList.add('cap-verdict');
  capBuildVoidBox();
  capBuildStations();
  capWireCanvas();
  // mode bar
  document.querySelectorAll('[data-capmode]').forEach((b) => {
    const m = b.dataset.capmode;
    if (m === 'atlas' && b.classList.contains('cs-mode')) {
      b.addEventListener('click', () => capSetMode('atlas'));
      return;
    }
    b.addEventListener('click', () => {
      if (m === 'atlas') { capSetMode('atlas'); return; }
      capBegin(m);
    });
  });
  const layers = $('mb-layers');
  if (layers) layers.addEventListener('click', () => {
    const narrow = window.matchMedia('(max-width:760px)').matches;
    if (narrow) document.body.classList.toggle('panel-open');
    else {
      $('panel').classList.toggle('folded');
      const f = $('fold');
      if (f) f.textContent = $('panel').classList.contains('folded') ? '+' : '–';
    }
  });
  const help = $('cap-help');
  if (help) help.addEventListener('click', capTourStart);
  const specBtn = $('cap-spec-btn');
  if (specBtn) specBtn.addEventListener('click', () => capOpenSpec());
  const sc = $('spec-close');
  if (sc) sc.addEventListener('click', () => capOpenSpec(false));
  const sp = $('spec-print');
  if (sp) sp.addEventListener('click', () => window.print());
  const spng = $('spec-png');
  if (spng) spng.addEventListener('click', capSpecPng);
  const go = $('cs-go');
  if (go) go.addEventListener('click', () => capBegin('detect'));
  const skip = $('cs-skip');
  if (skip) skip.addEventListener('click', () => capBegin('detect'));
  const tour = $('cs-tour');
  if (tour) tour.addEventListener('click', () => { CAP.startSeen = true; capSave();
    capStart(false); capSetMode('detect'); capTourStart(); });
  const tn = $('tour-next');
  if (tn) tn.addEventListener('click', () => capTourStep(1));
  const tp = $('tour-prev');
  if (tp) tp.addEventListener('click', () => capTourStep(-1));
  const ts = $('tour-skip');
  if (ts) ts.addEventListener('click', capTourEnd);
  const vf = $('v-fold');
  if (vf) vf.addEventListener('click', () => {
    const b = $('v-body');
    b.style.display = b.style.display === 'none' ? '' : 'none';
    vf.textContent = b.style.display === 'none' ? '+' : '–';
  });
  // glossary tooltip
  const tip = $('gloss-tip');
  const showTip = (el) => {
    const g = CAP_GLOSSARY[el.dataset.g];
    if (!g || !tip) return;
    tip.innerHTML = '<b>' + g[0] + '</b>' + g[1];
    tip.style.display = 'block';
    const r = el.getBoundingClientRect();
    const w = Math.min(300, window.innerWidth - 16);
    tip.style.width = w + 'px';
    tip.style.left = Math.max(8, Math.min(window.innerWidth - w - 8, r.left)) + 'px';
    let top = r.bottom + 5;
    if (top + 90 > window.innerHeight) top = Math.max(8, r.top - 95);
    tip.style.top = top + 'px';
  };
  const hideTip = () => { if (tip) tip.style.display = 'none'; };
  document.addEventListener('mouseover', (e) => {
    const el = e.target.closest && e.target.closest('.gl');
    if (el) showTip(el);
  });
  document.addEventListener('mouseout', (e) => {
    if (e.target.closest && e.target.closest('.gl')) hideTip();
  });
  document.addEventListener('focusin', (e) => {
    const el = e.target.closest && e.target.closest('.gl');
    if (el) showTip(el);
  });
  document.addEventListener('focusout', hideTip);
  document.addEventListener('click', (e) => {
    const ex = $('explain');
    if (ex && !e.target.closest('#explain') && !e.target.closest('.vexplain')) {
      ex.classList.remove('open');
    }
  });
  window.addEventListener('keydown', (e) => {
    if (e.key === 'Escape') {
      capOpenSpec(false);
      if (CAP.tourOpen) capTourEnd();
      const ex = $('explain');
      if (ex) ex.classList.remove('open');
      capStart(false);
    }
  });
  // initial state
  capStart(!CAP.startSeen);
  if (CAP.mode !== 'detect') capSetMode(CAP.mode); else capRender();
}

// public test surface
window.viewerApi.capGet = () => {
  const s = capStatusLine();
  const c = capC();
  const sm = capSmallest(CAP.sigma, CAP.T);
  return JSON.parse(JSON.stringify({
    mode: CAP.mode, L: CAP.L, T: CAP.T, sigma: CAP.sigma, family: CAP.family,
    location: CAP.loc, startVisible: !$('capstart').classList.contains('hidden'),
    tourOpen: CAP.tourOpen, tourSeen: CAP.tourSeen, specOpen: CAP.specOpen,
    targeted: { z: s.z, tone: s.ts.tone, label: s.ts.label },
    blind: { power: s.blind.power, calibrated: s.blind.calibrated,
      tone: s.bs.tone, label: s.bs.label },
    tdet: {
      targeted3_s: capRow('expected', CAP.sigma, CAP.L).targeted_Z3_s,
      targeted5_s: capRow('expected', CAP.sigma, CAP.L).targeted_Z5_s,
      blind50_s: capRow('expected', CAP.sigma, CAP.L).blind_50_s,
      blind90_s: capRow('expected', CAP.sigma, CAP.L).blind_90_s,
      targeted3_opt_s: capRow('expected', CAP.sigma, CAP.L).targeted_Z3_opt_s,
    },
    smallest: sm,
    toy: CAP.toy,
    maps: c ? { bin_deg: c.meta.bin_deg, n: c.n, sizes: c.sizes } : null,
  }));
};
window.viewerApi.capSetMode = capSetMode;
window.viewerApi.capSetL = capSetL;
window.viewerApi.capSetT = capSetT;
window.viewerApi.capSetSigma = capSetSigma;
window.viewerApi.capSetFamily = capSetFamily;
window.viewerApi.capSnapE02 = capSnapE02;
window.viewerApi.capPseudo = capPseudo;
window.viewerApi.capClearToy = () => { CAP.toy = null; capRender(); return true; };
window.viewerApi.capExplain = (k) => {
  const b = document.querySelector('#v-body .vexplain[data-ex="' + k + '"]');
  return capOpenExplain(k, b);
};
window.viewerApi.capShowMap = capShowMap;
window.viewerApi.capShowToy = capShowToy;

// ------------------------------------------------------------ atlas API
window.viewerApi.atlasGet = () => {
  const ds = capAtlas();
  const out = {
    mode: CAP.mode, T: CAP.atlasT, sigma: CAP.atlasSigma, dfrac: CAP.atlasD,
    flux: CAP.atlasFlux, q2: CAP.atlasQ2, phi: CAP.atlasPhi,
    sel: CAP.atlasSel, answer: capAtlasAnswer(),
    tilt_note: 'α = 50–60° · needs a tilted station (Part 2)',
    meta: ds ? ds.meta : null, cells: [],
  };
  if (!ds) return out;
  out.cells = ds.cells.map((c) => {
    const x = capAtlasVal(c);
    return { a: c.a, p: c.p, d: c.d, D: c.D, X: c.X, safe: x.safe,
      cell_safe: c.safe, sx: c.sx, badge: c.badge,
      v: x.v, lo: x.lo, hi: x.hi, st: x.st, q2: !!x.q2,
      t3: c.t3, t5: c.t5, loc: c.loc };
  });
  return JSON.parse(JSON.stringify(out));
};
window.viewerApi.atlasSetT = (T) => {
  CAP.atlasT = ([30, 90, 365.25].includes(+T) ? +T : 90);
  capSave(); capRender(); return CAP.atlasT;
};
window.viewerApi.atlasSetSigma = (s) => {
  CAP.atlasSigma = (+s === 5 ? 5 : 3);
  capSave(); capRender(); return CAP.atlasSigma;
};
window.viewerApi.atlasSetD = (d) => {
  CAP.atlasD = ([0.25, 0.5, 0.75].includes(+d) ? +d : 0.5);
  capSave(); capRender(); return CAP.atlasD;
};
window.viewerApi.atlasSetFlux = (f) => {
  CAP.atlasFlux = f === 'optimistic' ? 'optimistic' : 'nominal';
  capSave(); capRender(); return CAP.atlasFlux;
};
window.viewerApi.atlasSetQ2 = (on) => {
  CAP.atlasQ2 = !!on;
  capSave(); capRefreshAtlasScene(); capRender(); return CAP.atlasQ2;
};
window.viewerApi.atlasSetPhi = (p) => {
  CAP.atlasPhi = 45 * Math.round(((+p % 360) + 360) % 360 / 45) % 360;
  capSave(); capRefreshAtlasScene(); capRender(); return CAP.atlasPhi;
};
window.viewerApi.atlasSelect = (a, p, d) => {
  const c = capAtlasCellByKey(a, p, d);
  if (!c) return null;
  capAtlasSelect(c);
  return JSON.parse(JSON.stringify(CAP.atlasSel));
};
window.viewerApi.atlasClear = () => {
  CAP.atlasSel = null;
  capSave();
  capRender();
  return true;
};
window.viewerApi.atlasTiltCard = () => {  CAP.atlasSel = null;
  const body = $('v-body');
  if (!body) return null;
  capRenderAtlas();
  body.insertAdjacentHTML('afterbegin',
    '<div class="atlas-tilt-card"><b>α = 50–60°</b> · needs a tilted station ' +
    '(Part 2). A horizontal station has no 4-of-4 acceptance beyond ' +
    'tan θ ≈ 1.02 (θ 45.5°), so these cells were not computed; the hatched ' +
    'cone marks the missing region. <span class="stbadge st-provisional">' +
    'NOT COMPUTED</span></div>');
  return 'α = 50–60° · needs a tilted station (Part 2)';
};
window.viewerApi.atlasPanel = () => CAP.mode === 'atlas';

window.viewerApi.capStart = (b) => { capStart(b); return !$('capstart').classList.contains('hidden'); };
window.viewerApi.capBegin = capBegin;
window.viewerApi.capTour = (doStart) => {
  if (doStart === false) { capTourEnd(); return false; }
  capTourStart(); return true;
};
window.viewerApi.capTourStep = capTourStep;
window.viewerApi.capSpec = (open) => {
  capOpenSpec(open === undefined ? true : open);
  return { open: CAP.specOpen, html: ($('spec-body') || {}).innerHTML || '' };
};
window.viewerApi.capSpecPng = capSpecPng;
window.viewerApi.capSelectSim = (x, y, z) => {
  capClassify(new THREE.Vector3(x, y, z));
  return JSON.parse(JSON.stringify(CAP.loc));
};
window.viewerApi.capProject = (p) => {
  const v = new THREE.Vector3(p[0], p[1], p[2]).project(camera);
  return { x: (v.x * 0.5 + 0.5) * window.innerWidth,
    y: (1 - (v.y * 0.5 + 0.5)) * window.innerHeight, z: v.z,
    visible: v.z > -1 && v.z < 1 };
};
window.viewerApi.capGlossary = () => JSON.parse(JSON.stringify(CAP_GLOSSARY));

try { capInit(); } catch (e) { fail(e); }
