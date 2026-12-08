/* ==========================================================================
 * Simulation Experiments (viewer v5.1)
 *
 * Appended inside the viewer IIFE after the scene, v4 UI and v5 capability
 * shell, so it shares THREE, scene, camera, MAPDATA, D, $, label, makeLabel,
 * lineMat, box geometry and the skymap builders.
 *
 * One card per experiment, from D.experiments (built from
 * tools/viewer/studies/*.json with "panel": "experiments" and
 * tools/viewer/study_experiments.py).  Selecting a card:
 *   - shows that experiment's scene groups (only the active layout group);
 *   - opens its results under the card: tables, notes and inline charts;
 *   - every numeric cell opens an explain with the source file and run id.
 * "keep others" overlays several experiments.  The selection, the keep flag
 * and the active layout per experiment persist in
 * localStorage['megiddo.viewer.experiments.v1'].
 * A card with a missing source is PENDING: no scene, no numbers.
 * ========================================================================== */

const EXPS = D.experiments || [];
const EXP_KEY = 'megiddo.viewer.experiments.v1';
const EXP = { sel: [], keep: false, group: {}, open: true };
try {
  const s = JSON.parse(localStorage.getItem(EXP_KEY) || 'null');
  if (s && typeof s === 'object') {
    if (Array.isArray(s.sel)) EXP.sel = s.sel.filter((id) => EXPS.some((e) => e.id === id));
    EXP.keep = !!s.keep;
    if (s.group && typeof s.group === 'object') EXP.group = s.group;
  }
} catch (e) { /* defaults */ }
const EXP_BY = Object.fromEntries(EXPS.map((e) => [e.id, e]));
const EXPO = {};                       // id -> {gid: THREE.Group}
const EXPX = {};                       // explain key -> {…}

function expSave() {
  try {
    localStorage.setItem(EXP_KEY, JSON.stringify({
      sel: EXP.sel, keep: EXP.keep, group: EXP.group }));
  } catch (e) { /* ignore */ }
}
function expEsc(s) {
  return String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;',
    '>': '&gt;', '"': '&quot;' }[c]));
}
function expBadge(e) {
  return '<span class="stbadge st-' + expEsc(e.badge_class || 'pending') +
    ' expbadge" title="' + expEsc((e.badge_note || '') +
    (e.doc ? ' · ' + e.doc : '')) + '">' + expEsc(e.badge) + '</span>';
}

// ------------------------------------------------------------- scene items
function expBuildBox(it) {
  const g = new THREE.Group();
  const geo = new THREE.BoxGeometry(it.size[0], it.size[1], it.size[2]);
  const col = new THREE.Color(it.colour || '#ffd166');
  if (it.fill) {
    g.add(new THREE.Mesh(geo, new THREE.MeshBasicMaterial({ color: col,
      transparent: true, opacity: it.fill, depthWrite: false,
      side: THREE.DoubleSide })));
  }
  const mat = it.dashed
    ? new THREE.LineDashedMaterial({ color: col, transparent: true, opacity: 0.95,
      dashSize: 0.45, gapSize: 0.3 })
    : new THREE.LineBasicMaterial({ color: col, transparent: true, opacity: 0.95 });
  const edges = new THREE.LineSegments(new THREE.EdgesGeometry(geo), mat);
  if (it.dashed) edges.computeLineDistances();
  g.add(edges);
  g.position.set(it.centre[0], it.centre[1], it.centre[2]);
  g.rotation.z = -((it.rot_z_deg || 0) * DEG);
  if (it.label) {
    const p = it.label_pos || [0.9, 0.9, it.size[2] / 2 + 0.5];
    g.add(makeLabel(it.label, new THREE.Vector3(p[0], p[1], p[2]),
      it.colour || '#ffd166', 3.0));
  }
  return g;
}

const EXP_TILT_COL = { 0: [0.31, 0.81, 0.54], 30: [1.0, 0.70, 0.29],
  45: [1.0, 0.52, 0.47] };
function expStationDetector(s, colour) {
  const g = new THREE.Group();
  const geo = new THREE.BoxGeometry(2 * HX, 2 * HY, 2 * HZ);
  const c = new THREE.Color(colour);
  const mesh = new THREE.Mesh(geo, new THREE.MeshBasicMaterial({ color: c,
    transparent: true, opacity: s.tilt ? 0.22 : 0.10, depthWrite: false }));
  const edge = new THREE.LineSegments(new THREE.EdgesGeometry(geo),
    new THREE.LineBasicMaterial({ color: c, transparent: true,
      opacity: s.id === 'sw_stairs_15m_az61' ? 1.0 : 0.9 }));
  const tiltG = new THREE.Group();
  tiltG.add(mesh, edge);
  tiltG.rotation.x = -((s.tilt_dir || 1) * (s.tilt || 0) * DEG);
  const azG = new THREE.Group();
  azG.add(tiltG);
  azG.rotation.z = -((s.az || 0) * DEG);
  azG.position.set(s.x, s.y, s.z);
  g.add(azG);
  // a 2.4 m marker so the 0.44 m envelope reads at 40 m; labelled in the panel
  const mk = new THREE.Mesh(new THREE.BoxGeometry(2.4, 2.4, 2.4),
    new THREE.MeshBasicMaterial({ color: c, transparent: true, opacity: 0.05,
      depthWrite: false }));
  mk.position.set(s.x, s.y, s.z);
  const mke = new THREE.LineSegments(
    new THREE.EdgesGeometry(new THREE.BoxGeometry(2.4, 2.4, 2.4)),
    new THREE.LineBasicMaterial({ color: c, transparent: true, opacity: 0.5 }));
  mke.position.set(s.x, s.y, s.z);
  g.add(mk, mke);
  const spire = new THREE.Line(new THREE.BufferGeometry().setFromPoints([
    new THREE.Vector3(s.x, s.y, s.z),
    new THREE.Vector3(s.x, s.y, s.z + 4.5)]),
  new THREE.LineBasicMaterial({ color: c, transparent: true, opacity: 0.55 }));
  g.add(spire);
  // a bright point marker + 3 m crosshair: readable at 60 m over the rock
  const dot = new THREE.BufferGeometry();
  dot.setAttribute('position', new THREE.BufferAttribute(
    new Float32Array([s.x, s.y, s.z + 0.1]), 3));
  g.add(new THREE.Points(dot, new THREE.PointsMaterial({ size: 17,
    sizeAttenuation: false, map: dotTex(), color: c, transparent: true,
    opacity: 1.0, depthWrite: false })));
  const ch = new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true,
    opacity: 0.5 });
  [[5, 0, 0], [0, 5, 0], [0, 0, 5]].forEach((v) => {
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([
      new THREE.Vector3(s.x - v[0] / 2, s.y - v[1] / 2, s.z - v[2] / 2),
      new THREE.Vector3(s.x + v[0] / 2, s.y + v[1] / 2, s.z + v[2] / 2)]), ch));
  });
  if (s.id === 'sw_stairs_15m_az61' || s.id === 'T13_along_t45m') {
    g.add(makeLabel(s.id.split('_')[0], new THREE.Vector3(s.x, s.y, s.z + 5.4),
      '#cfe2ee', 2.4));
  }
  return g;
}
function expBuildStations(it) {
  const g = new THREE.Group();
  const pts = it.points || [];
  if (it.detector_boxes) {
    pts.forEach((s) => g.add(expStationDetector(s, it.colour || '#5cc9e6')));
    if (it.label && pts.length) {
      const c = pts.reduce((a, b) => [a[0] + b.x / pts.length,
        a[1] + b.y / pts.length, a[2] + b.z / pts.length], [0, 0, 0]);
      g.add(makeLabel(it.label, new THREE.Vector3(c[0], c[1], c[2] + 5.0),
        it.colour || '#5cc9e6', 2.6));
    }
    return g;
  }
  const pos = new Float32Array(pts.length * 3);
  const col = new Float32Array(pts.length * 3);
  pts.forEach((p, i) => {
    const x = Array.isArray(p) ? p[0] : p.x;
    const y = Array.isArray(p) ? p[1] : p.y;
    const z = Array.isArray(p) ? p[2] : p.z;
    const tilt = Array.isArray(p) ? p[3] : p.tilt;
    pos.set([x, y, z], i * 3);
    const c = EXP_TILT_COL[tilt] || [0.6, 0.7, 0.8];
    col.set(c, i * 3);
  });
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  geo.setAttribute('color', new THREE.BufferAttribute(col, 3));
  g.add(new THREE.Points(geo, new THREE.PointsMaterial({ size: it.size || 4.5,
    sizeAttenuation: false, map: dotTex(), vertexColors: true,
    transparent: true, opacity: 0.95, depthWrite: false })));
  return g;
}
function expBuildSlice(it) {
  const g = new THREE.Group();
  const pos = f32(it.pos), val = f32(it.val);
  const n = pos.length / 3;
  const col = new Float32Array(n * 3);
  const ramp = [[0, [0.42, 0.46, 0.50]], [1, [0.31, 0.81, 0.54]],
    [2, [1.0, 0.70, 0.29]], [3, [1.0, 0.48, 0.30]], [4, [1.0, 0.28, 0.32]]];
  for (let i = 0; i < n; i++) {
    const v = Math.max(0, Math.min(4, Math.round(val[i])));
    col.set(ramp[v][1], i * 3);
  }
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(pos.slice(), 3));
  geo.setAttribute('color', new THREE.BufferAttribute(col, 3));
  g.add(new THREE.Points(geo, new THREE.PointsMaterial({ size: 4.0,
    sizeAttenuation: false, map: dotTex(), vertexColors: true,
    transparent: true, opacity: 0.7, depthWrite: false })));
  if (it.label) {
    g.add(makeLabel(it.label, new THREE.Vector3(-14, -10, it.z + 1.2),
      '#8ba1b2', 2.4));
  }
  return g;
}
function expBuildWindow(it) {
  const g = new THREE.Group();
  const c = new THREE.Color(it.colour || '#ffb24a');
  const mat = new THREE.LineBasicMaterial({ color: c, transparent: true,
    opacity: 0.55 });
  const R = 16.0;
  const u = (t, p) => {                        // sim frame: x east, y north
    const th = t * DEG, ph = p * DEG;
    return new THREE.Vector3(R * Math.sin(th) * Math.sin(ph),
      R * Math.sin(th) * Math.cos(ph), R * Math.cos(th));
  };
  const [t0, t1] = it.theta;
  const [p0, p1] = it.phi;
  const ts = [];
  for (let k = 0; k <= 8; k++) ts.push(t0 + (t1 - t0) * k / 8);
  [t0, t1].forEach((t) => {
    const pts = [];
    for (let k = 0; k <= 32; k++) pts.push(u(t, p0 + (p1 - p0) * k / 32));
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), mat));
  });
  ts.forEach((t) => {
    const pts = [];
    for (let k = 0; k <= 32; k++) pts.push(u(t, p0 + (p1 - p0) * k / 32));
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), mat));
  });
  [p0, p1].forEach((p) => {
    const pts = ts.map((t) => u(t, p));
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), mat));
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([
      new THREE.Vector3(0, 0, 0), u(t1, p)]), mat));
  });
  if (it.label) {
    g.add(makeLabel(it.label, u((t0 + t1) / 2, (p0 + p1) / 2).add(
      new THREE.Vector3(0, 0, 1.5)), it.colour || '#ffb24a', 2.6));
  }
  return g;
}
function expBuildDome(it) {
  const g = new THREE.Group();
  const R = 18.2;
  const geo = skymapGeometry('dome');
  const mat = skymapMaterial('dome');
  const m = new THREE.Mesh(geo, mat);
  m.userData.proj = 'dome';
  m.renderOrder = 2;
  g.add(m);
  // dome guides: the data cap at θ = 17°, 8 meridians, the horizon ring
  const dim = new THREE.LineBasicMaterial({ color: 0x5cc9e6, transparent: true,
    opacity: 0.22 });
  const ring = (t) => {
    const pts = [];
    for (let k = 0; k <= 64; k++) {
      const p = 2 * Math.PI * k / 64;
      pts.push(new THREE.Vector3(R * Math.sin(t * DEG) * Math.sin(p),
        R * Math.sin(t * DEG) * Math.cos(p), R * Math.cos(t * DEG)));
    }
    return new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), dim);
  };
  g.add(ring(17), ring(80));
  for (let k = 0; k < 8; k++) {
    const ph = 45 * k;
    const pts = [];
    for (let i = 0; i <= 16; i++) {
      const th = (80 * i / 16) * DEG, p = ph * DEG;
      pts.push(new THREE.Vector3(R * Math.sin(th) * Math.sin(p),
        R * Math.sin(th) * Math.cos(p), R * Math.cos(th)));
    }
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), dim));
  }
  g.add(makeLabel(it.label || 'deficit dome',
    new THREE.Vector3(0, 0, R + 0.8), '#ff9d6b', 2.6));
  return g;
}
const EXP_BUILD = { box: expBuildBox, stations: expBuildStations,
  slice: expBuildSlice, window: expBuildWindow, dome: expBuildDome };

function expColourDome(group, L) {
  const tag = Object.keys(MAPDATA.templates)
    .find((t) => Math.abs(MAPDATA.templates[t].L - L) < 1e-9);
  const mesh = group.children.find((c) => c.isMesh);
  if (!tag || !mesh || !MAPDATA.n) return null;
  const t = MAPDATA.templates[tag];
  const dr = t.dr_exp || t.dr;
  const r0 = t.r0;
  const n = MAPDATA.n;
  let vmax = 0;
  for (let i = 0; i < n * n; i++) vmax = Math.max(vmax, Math.abs(dr[i]));
  vmax = Math.max(vmax, 1e-9);
  const cols = new Float32Array(n * n * 18);
  const alpha = new Float32Array(n * n * 6);
  for (let i = 0; i < n * n; i++) {
    const q = Math.max(-1, Math.min(1, dr[i] / vmax));
    const c = rampDiv(q);
    const valid = (r0[i] > 0) || Math.abs(dr[i]) > 0;
    for (let v = 0; v < 6; v++) {
      cols[18 * i + 3 * v] = c[0];
      cols[18 * i + 3 * v + 1] = c[1];
      cols[18 * i + 3 * v + 2] = c[2];
      alpha[6 * i + v] = valid ? 1 : 0;
    }
  }
  mesh.geometry.attributes.color.array.set(cols);
  mesh.geometry.attributes.color.needsUpdate = true;
  if (mesh.geometry.attributes.aAlpha) {
    mesh.geometry.attributes.aAlpha.array.set(alpha);
    mesh.geometry.attributes.aAlpha.needsUpdate = true;
  }
  group.userData.dome = { L, vmax, unit: 'Hz' };
  return group.userData.dome;
}

function expOverlay(o) {
  o.traverse((c) => {
    if (c.material) {
      const ms = Array.isArray(c.material) ? c.material : [c.material];
      ms.forEach((m) => { m.depthTest = false; });
      c.renderOrder = 8;
    }
  });
  return o;
}
function expBuildScene() {
  EXPS.forEach((e) => {
    EXPO[e.id] = {};
    (e.groups || []).forEach((grp) => {
      const g = new THREE.Group();
      g.userData.exp = e.id;
      g.userData.gid = grp.id;
      (grp.items || []).forEach((it) => {
        const b = EXP_BUILD[it.kind];
        if (!b) return;
        const o = b(it);
        if (it.kind === 'dome') {
          const dm = expColourDome(o, it.L);
          if (dm) g.userData.dome = dm;
        } else expOverlay(o);          // schematic: drawn over the rock
        g.add(o);
      });
      g.visible = false;
      scene.add(g);
      EXPO[e.id][grp.id] = g;
    });
  });
}

function expActiveGroup(e) {
  if (!e.groups || !e.groups.length) return null;
  const g = EXP.group[e.id];
  return (e.groups.some((x) => x.id === g) ? g : e.groups[0].id);
}
function expApplyScene() {
  EXPS.forEach((e) => {
    const sel = EXP.sel.includes(e.id);
    const act = expActiveGroup(e);
    Object.entries(EXPO[e.id] || {}).forEach(([gid, g]) => {
      g.visible = sel && gid === act;
    });
  });
}

// ------------------------------------------------------------- results UI
function expFmtT(sec) {
  if (sec === null || sec === undefined) return '—';
  const d = sec / 86400;
  if (d < 2) return (sec / 3600).toFixed(1) + ' h';
  if (d < 365) return d.toFixed(1) + ' d';
  return (d / 365.25).toFixed(1) + ' yr';
}
function expIsNumber(v) {
  const s = String(v);
  if (!/\d/.test(s)) return false;
  if (/^(—|-|nr|above 2 m|n\/a)$/i.test(s.trim())) return false;
  return true;
}
function expTable(exp, bi, b) {
  const wide = (b.head || []).length <= 2 ? ' wide' : '';
  let h = '<div class="expblk"><h4>' + expEsc(b.title || '') + '</h4>';
  h += '<table class="etab' + wide + (b.cls ? ' ' + expEsc(b.cls) : '') +
    '"><thead><tr>' +
    (b.head || []).map((x) => '<th>' + expEsc(x) + '</th>').join('') +
    '</tr></thead><tbody>';
  (b.rows || []).forEach((row, ri) => {
    h += '<tr>' + row.map((cell, ci) => {
      const isNum = ci > 0 && expIsNumber(cell);
      if (!isNum) {
        return '<td' + (ci === 0 ? ' class="k"' : '') + '>' + expEsc(cell) + '</td>';
      }
      const key = exp.id + '|' + bi + '|' + ri + '|' + ci;
      EXPX[key] = { exp, block: b, row, col: ci, value: cell };
      return '<td><button class="vexplain nbtn" data-x="' + expEsc(key) +
        '">' + expEsc(cell) + '</button></td>';
    }).join('') + '</tr>';
  });
  h += '</tbody></table>';
  if (b.note) h += '<div class="expnote">' + expEsc(b.note) + '</div>';
  if (b.src || b.run) {
    h += '<div class="expfoot">' + expEsc(b.src || '') +
      (b.run ? ' · <b>' + expEsc(b.run) + '</b>' : '') +
      ' · <button class="vexplain exmini" data-x="' + expEsc('B|' + exp.id + '|' + bi) +
      '">explain</button></div>';
  }
  return h + '</div>';
}
function expImage(b) {
  return '<div class="expblk"><h4>' + expEsc(b.title || 'figure') + '</h4>' +
    '<img class="expimg" alt="' + expEsc(b.alt || b.title || '') +
    '" src="data:image/png;base64,' + b.b64 + '">' +
    '<div class="expfoot">' + expEsc(b.src || '') +
    (b.run ? ' · <b>' + expEsc(b.run) + '</b>' : '') + '</div></div>';
}
function expNote(b) {  let t = expEsc(b.text || '');
  t = t.replace(/\b(GRF|inhomogeneity|stereo|δz|closure)\b/g,
    (w) => '<span class="gl" data-g="' +
      ({ GRF: 'grf', inhomogeneity: 'grf', stereo: 'stereo',
        'δz': 'dz', closure: 'closure' }[w]) + '" tabindex="0">' + w + '</span>');
  return '<div class="expnote">' + t + '</div>';
}
function expLayoutButtons(exp, b) {
  const act = expActiveGroup(exp);
  return '<div class="expblk"><h4>' + expEsc(b.title || 'layout') + '</h4>' +
    '<div class="explayouts">' + (b.options || []).map((o) =>
      '<button class="expg' + (o.id === act ? ' on' : '') + '" data-g="' +
      expEsc(o.id) + '">' + expEsc(o.label) + '</button>').join('') +
    '</div></div>';
}
function expChart(exp, bi, b) {
  const id = 'expchart-' + exp.id + '-' + bi;
  setTimeout(() => {
    const cv = $(id);
    if (!cv) return;
    const ctx = cv.getContext('2d');
    if (b.kind === 'minL') expDrawMinL(ctx, b, cv.width, cv.height);
  }, 0);
  const leg = (b.series || []).map((s) => '<span><i style="background:' +
    s.colour + '"></i>' + expEsc(s.label) + '</span>').join('');
  return '<div class="expblk"><h4>' + expEsc(b.title) + '</h4>' +
    '<canvas class="expchart" id="' + id + '" width="640" height="200"></canvas>' +
    '<div class="expleg">' + leg + '</div>' +
    '<div class="expfoot">' + expEsc(b.src || '') +
    (b.run ? ' · <b>' + expEsc(b.run) + '</b>' : '') + '</div></div>';
}
function expDrawMinL(ctx, b, W, H) {
  const ml = 34, mr = 14, mt = 10, mb = 26;
  ctx.clearRect(0, 0, W, H);
  ctx.font = '15px ui-monospace, monospace';
  const xmin = Math.log(5.6), xmax = Math.log(520);
  const ymin = 0.2, ymax = 2.25;
  const X = (t) => ml + (Math.log(t) - xmin) / (xmax - xmin) * (W - ml - mr);
  const Y = (v) => H - mb - (v - ymin) / (ymax - ymin) * (H - mt - mb);
  ctx.strokeStyle = 'rgba(130,175,205,.18)';
  ctx.fillStyle = '#7f93a4';
  ctx.lineWidth = 1;
  [0.5, 1.0, 1.5, 2.0].forEach((v) => {
    ctx.beginPath(); ctx.moveTo(ml, Y(v)); ctx.lineTo(W - mr, Y(v)); ctx.stroke();
    const s = v.toFixed(1);
    ctx.fillText(s, ml - 6 - ctx.measureText(s).width, Y(v) + 5);
  });
  [[7, '7 d'], [30, '30 d'], [90, '90 d'], [365, '1 yr']].forEach(([t, s]) => {
    ctx.beginPath(); ctx.moveTo(X(t), mt); ctx.lineTo(X(t), H - mb); ctx.stroke();
    const w = ctx.measureText(s).width;
    ctx.fillText(s, X(t) - w / 2, H - 8);
  });
  ctx.fillStyle = '#9db4c6';
  (b.series || []).forEach((s) => {
    ctx.strokeStyle = s.colour;
    ctx.fillStyle = s.colour;
    ctx.lineWidth = 2;
    let prev = null;
    (s.x || []).forEach((t, i) => {
      const v = (s.y || [])[i];
      if (v === null || v === undefined) { prev = null; return; }
      const x = X(t), y = Y(Math.min(v, ymax));
      if (prev) { ctx.beginPath(); ctx.moveTo(prev[0], prev[1]); ctx.lineTo(x, y); ctx.stroke(); }
      ctx.beginPath(); ctx.arc(x, y, 3.5, 0, 6.3); ctx.fill();
      prev = [x, y];
    });
  });
}
function expBlocks(exp) {
  return (exp.blocks || []).map((b, bi) => {
    if (b.type === 'table') return expTable(exp, bi, b);
    if (b.type === 'chart') return expChart(exp, bi, b);
    if (b.type === 'image') return expImage(b);
    if (b.type === 'layouts') return expLayoutButtons(exp, b);
    return expNote(b);
  }).join('');
}
function expRenderPanel() {
  const host = $('exp-list');
  if (!host) return;
  EXPS.forEach((e) => { delete EXPX[e.id]; });
  Object.keys(EXPX).forEach((k) => { delete EXPX[k]; });
  host.innerHTML = EXPS.map((e) => {
    const sel = EXP.sel.includes(e.id);
    const body = sel && !e.pending
      ? '<div class="expbody">' + expBlocks(e) + '</div>' : '';
    const pend = e.pending
      ? '<div class="expstat" style="color:#ff8f9a">PENDING · missing ' +
        expEsc((e.missing || []).join(', ')) + '</div>' : '';
    return '<div class="expcard' + (sel ? ' on' : '') + (e.pending ? ' pending' : '') +
      '" data-exp="' + expEsc(e.id) + '" id="expcard-' + expEsc(e.id) + '">' +
      '<div class="exphead"><span class="expid">' + expEsc(e.id) + '</span>' +
      '<span class="exptitle">' + expEsc(e.title) + '</span>' + expBadge(e) +
      '</div><div class="exppurpose">' + expEsc(e.purpose || '') + '</div>' +
      (e.status ? '<div class="expstat">' + expEsc(e.status) + '</div>' : '') +
      pend + body + '</div>';
  }).join('');
  const n = $('exp-count');
  if (n) n.textContent = EXPS.length + ' · ' + EXP.sel.length + ' sel';
  const keep = $('exp-keep');
  if (keep) keep.checked = EXP.keep;
  expApplyScene();
}
function expExplain(key) {
  if (key && key.startsWith('B|')) {
    const [, id, bi] = key.split('|');
    const e = EXP_BY[id];
    const b = e && e.blocks[Number(bi)];
    if (!b) return null;
    return {
      title: b.title || id,
      formula: b.how || 'This block is a status note or a provenance line.',
      inputs: (e.status || '') + ' — ' + (e.purpose || ''),
      runs: 'doc ' + (b.src || e.doc || '—') + ' · run ' +
        (b.run || e.run || '—') + ' · manifest sources: ' +
        (e.sources || []).join(', '),
      badge: e.badge,
    };
  }
  const x = EXPX[key];
  if (!x) return null;
  const b = x.block;
  const head = (b.head || [])[x.col] || '';
  return {
    title: (b.title || '') + ' — ' + head,
    formula: b.how || '',
    inputs: 'row "' + x.row[0] + '" · ' + head + ' = ' + x.value +
      (b.note ? ' · ' + b.note : ''),
    runs: 'doc ' + (b.src || x.exp.doc || '—') +
      ' · run ' + (b.run || x.exp.run || '—') +
      ' · experiment ' + x.exp.id + ' (' + x.exp.badge + ')',
    badge: x.exp.badge,
  };
}
function expOpenExplain(key, anchor) {
  const ex = $('explain');
  const e = expExplain(key);
  if (!ex || !e) return null;
  ex.innerHTML = '<button class="icon ex" id="explain-close" title="close">×</button>' +
    '<div class="et">' + expEsc(e.title) + ' ' + expEsc(e.badge || '') + '</div>' +
    '<div class="ef">' + expEsc(e.formula) + '</div>' +
    '<div class="ei"><b>Inputs:</b> ' + expEsc(e.inputs) + '</div>' +
    '<div class="er"><b>Provenance:</b> ' + expEsc(e.runs) + '</div>';
  ex.classList.add('open');
  const r = anchor && anchor.getBoundingClientRect ? anchor.getBoundingClientRect()
    : { left: window.innerWidth / 2 - 170, bottom: 120, top: 80 };
  const w = Math.min(360, window.innerWidth - 24);
  ex.style.width = w + 'px';
  let left = Math.min(window.innerWidth - w - 8, Math.max(8, r.left - 40));
  let top = r.bottom + 6;
  if (top + 200 > window.innerHeight) top = Math.max(8, r.top - 200);
  ex.style.left = left + 'px';
  ex.style.top = top + 'px';
  const cl = $('explain-close');
  if (cl) cl.addEventListener('click', () => ex.classList.remove('open'));
  return e;
}

// --------------------------------------------------------------- selection
function expFocus(e) {
  const c = e.camera;
  if (!c || !c.pos) return;
  applyView(new THREE.Vector3(c.pos[0], c.pos[1], c.pos[2]),
    new THREE.Vector3(c.target[0], c.target[1], c.target[2]), camera.fov);
  if (e.reveal) {
    if (typeof e.reveal.terrainOpacity === 'number') {
      setTerrainOpacity(e.reveal.terrainOpacity);
    }
    if (e.reveal.tunnelMode) setVis('tunnelMode', e.reveal.tunnelMode);
    if (typeof e.reveal.tunnelOpacity === 'number') {
      setVis('tunnelOpacity', e.reveal.tunnelOpacity);
    }
  }
}
function expSelect(id, focus) {
  const e = EXP_BY[id];
  if (!e || e.pending) return false;
  if (EXP.keep) {
    const i = EXP.sel.indexOf(id);
    if (i >= 0) EXP.sel.splice(i, 1); else EXP.sel.push(id);
  } else if (EXP.sel.length === 1 && EXP.sel[0] === id) {
    EXP.sel = [];
  } else {
    EXP.sel = [id];
  }
  expSave();
  expRenderPanel();
  if (focus && EXP.sel.includes(id)) expFocus(e);
  return true;
}
function expSetGroup(id, gid) {
  const e = EXP_BY[id];
  if (!e || !e.groups || !e.groups.some((g) => g.id === gid)) return false;
  EXP.group[id] = gid;
  expSave();
  expRenderPanel();
  return true;
}
function expSetKeep(on) {
  EXP.keep = !!on;
  expSave();
  expRenderPanel();
  return EXP.keep;
}
function expPanel(show) {
  const el = $('exppanel');
  if (!el) return false;
  const narrow = window.innerWidth <= 760;
  let on;
  if (show === undefined) {
    on = narrow ? !document.body.classList.contains('exp-open')
      : el.classList.contains('off');
  } else {
    on = !!show;
  }
  el.classList.toggle('off', !on);
  document.body.classList.toggle('exp-open', on);
  EXP.open = on;
  return EXP.open;
}
function expWire() {
  const host = $('exp-list');
  if (host) {
    host.addEventListener('click', (ev) => {
      const g = ev.target.closest('button.expg');
      if (g) {
        const card = g.closest('.expcard');
        if (card) expSetGroup(card.dataset.exp, g.dataset.g);
        return;
      }
      if (ev.target.closest('.expbody')) return;
      const card = ev.target.closest('.expcard');
      if (card) expSelect(card.dataset.exp, true);
    });
    host.addEventListener('click', (ev) => {
      const b = ev.target.closest('button.vexplain');
      if (!b) return;
      expOpenExplain(b.dataset.x, b);
    });
  }
  const keep = $('exp-keep');
  if (keep) keep.addEventListener('change', () => expSetKeep(keep.checked));
  const clr = $('exp-clear');
  if (clr) clr.addEventListener('click', () => {
    EXP.sel = []; expSave(); expRenderPanel();
  });
  const fold = $('exp-fold');
  if (fold) fold.addEventListener('click', () => {
    const el = $('exppanel');
    el.classList.toggle('folded');
    fold.textContent = el.classList.contains('folded') ? '▸' : '▾';
  });
  const close = $('exp-close');
  if (close) close.addEventListener('click', () => expPanel(false));
  const mb = $('mb-exp');
  if (mb) mb.addEventListener('click', () => expPanel());
  window.addEventListener('resize', () => {
    const el = $('exppanel');
    document.body.classList.toggle('exp-open',
      !el.classList.contains('off') && window.innerWidth > 760);
  });
  if (window.innerWidth <= 760) expPanel(false); else expPanel(true);
}

expBuildScene();
expRenderPanel();
expWire();

// public test surface
window.viewerApi.getExperiments = () => JSON.parse(JSON.stringify(
  EXPS.map((e) => ({ id: e.id, title: e.title, badge: e.badge,
    badge_class: e.badge_class, badge_note: e.badge_note, purpose: e.purpose,
    status: e.status,
    pending: !!e.pending, missing: e.missing || [],
    selected: EXP.sel.includes(e.id), group: expActiveGroup(e),
    groups: (e.groups || []).map((g) => ({ id: g.id, label: g.label,
      stations: (g.items || []).filter((i) => i.kind === 'stations')
        .reduce((n, i) => n + (i.points ? i.points.length : 0), 0) })),
    blocks: (e.blocks || []).map((b) => b.type) }))));
window.viewerApi.expGet = () => JSON.parse(JSON.stringify({
  sel: EXP.sel, keep: EXP.keep, open: EXP.open,
  groups: Object.fromEntries(EXPS.map((e) => [e.id, expActiveGroup(e)])),
  visible: Object.fromEntries(EXPS.map((e) => [e.id,
    Object.values(EXPO[e.id] || {}).some((g) => g.visible)])),
  panel: (() => { const el = $('exppanel');
    return el ? getComputedStyle(el).display !== 'none' : false; })(),
}));
window.viewerApi.expSelect = (id) => expSelect(id, true);
window.viewerApi.expKeep = (on) => expSetKeep(on);
window.viewerApi.expGroup = (id, gid) => expSetGroup(id, gid);
window.viewerApi.expClear = () => { EXP.sel = []; expSave(); expRenderPanel(); return true; };
window.viewerApi.expPanel = (b) => expPanel(b);
window.viewerApi.expExplain = (id, bi, ri, ci) => {
  const key = (ri === undefined) ? 'B|' + id + '|' + bi
    : id + '|' + bi + '|' + ri + '|' + ci;
  return expOpenExplain(key);
};
window.viewerApi.expDome = (id) => {
  const g = EXPO[id] && EXPO[id][expActiveGroup(EXP_BY[id])];
  return g && g.userData ? (g.userData.dome || null) : null;
};
window.viewerApi.expDebug = (id) => {
  const g = EXPO[id] && EXPO[id][expActiveGroup(EXP_BY[id])];
  if (!g) return null;
  const out = [];
  g.traverse((o) => {
    if (!o.isObject3D || o === g) return;
    const p = new THREE.Vector3();
    o.getWorldPosition(p);
    out.push({ type: o.type, visible: o.visible, x: +p.x.toFixed(2),
      y: +p.y.toFixed(2), z: +p.z.toFixed(2) });
  });
  return { visible: g.visible, n: g.children.length, objects: out.slice(0, 24) };
};
