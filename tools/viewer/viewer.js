/* Single-file scene viewer for the Megiddo muon-tomography simulation (v4).
 *
 * Runs as a module together with the three.js bundle that build_viewer.py
 * inlines before this file, so the page needs no network and no external file.
 * Reads the embedded window.DATA produced by tools/viewer/build_viewer.py.
 *
 * Frame: X east, Y north, Z up [m], detector envelope centre at (0,0,0);
 * azimuths clockwise from north.  Everything drawn is simulation input or run
 * output: terrain / tunnel (LiDAR-derived .tmesh), detector bars, the 4/4
 * acceptance limit from the bar layout, R3/R4 muons, reconstructed tracks, the
 * pathlength.npz overburden table, the E01_analysis 4/4 rate map, the
 * contour-floor terrain heights, and the studies declared in
 * tools/viewer/studies/ (E02 void scan: voids, generator disks, nested check,
 * paired muons, excess maps, detection panel, pseudo-experiments).
 *
 * Visual modes (terrain + tunnel): LiDAR rock, X-ray shell (Fresnel),
 * opacity/elevation heatmap, mesh-vertex point cloud.  The layer list is
 * data-driven (D.studies) and the layer builder is selected by `kind`.
 */
window.__VIEWER_STARTED__ = true;
const D = window.DATA, M = D.meta;
const $ = (id) => document.getElementById(id);
const errBox = $('err');
function fail(e) {
  console.error(e);
  errBox.style.display = 'block';
  errBox.textContent = 'Viewer error: ' + (e && e.message ? e.message : e);
}
window.addEventListener('error', (e) => fail(e.error || e.message));

const DEG = Math.PI / 180;
const AZ = M.azimuth_y_deg * DEG, CA = Math.cos(AZ), SA = Math.sin(AZ);
const ALT0 = M.origin[2];
const [HX, HY, HZ] = M.envelope_half;
const U = new THREE.Vector3(SA, CA, 0);      // detector +Y in the sim frame
const SX = new THREE.Vector3(CA, -SA, 0);    // detector +X in the sim frame
const ZUP = new THREE.Vector3(0, 0, 1);

// ---------------------------------------------------------------- decoding
function bytes(s) {
  const bin = atob(s), u = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
  return u;
}
const f32 = (s) => new Float32Array(bytes(s).buffer);
const u32 = (s) => new Uint32Array(bytes(s).buffer);
const u8 = (s) => bytes(s);
const s2l = (x) => (x <= 0.04045 ? x / 12.92 : Math.pow((x + 0.055) / 1.055, 2.4));
const l2s = (x) => (x <= 0.0031308 ? 12.92 * x : 1.055 * Math.pow(x, 1 / 2.4) - 0.055);
const fmtInt = (v) => Math.round(v).toLocaleString('en-US');
const fmt = (v, d = 1) => (Number.isFinite(v) ? v.toFixed(d) : '—');
const lin3 = (c) => [s2l(c[0]), s2l(c[1]), s2l(c[2])];

// ------------------------------------------------- user visual settings
/* Every entry of the collapsible "Visual" panel is one independent setting.
 * The object is persisted in localStorage (key below) and reset by the
 * "Reset visuals" button; the three presets only write into it. */
const VIS_KEY = 'megiddo.viewer.visual.v2';
const VIS_DEFAULTS = {
  // effects
  bloom: true, bloomStrength: 0.34,
  fog: true, fogDensity: 1.0,
  floor: true,
  tone: 'aces', exposure: 1.05,
  background: 'void',
  vignette: true, vignetteStrength: 0.38,
  // terrain
  mode: 'rock',
  terrainOpacity: 0.6, terrainWire: false, terrainShading: 'smooth',
  terrainColour: 'none',
  heatIso: true, heatIsoStep: 100,
  // tunnel
  tunnelShow: true, tunnelMode: 'surface', tunnelColour: '#5fd8ff',
  tunnelOpacity: 0.55,
  // detector
  env: true, bars: true, barLayers: [true, true, true, true], barColour: 'layer',
  cone: true, azArrow: true,
  // muons
  muonTrue: true, muonReco: true, muonSky: false, muonColour: 'category',
  muonOpacity: 0.4, muonMax: 400, trailLen: 1.0,
  flux: false, fluxSpeed: 500,
  // overlays
  north: true, scale: true, axes: false, probe: true,
  legend: true, telemetry: true, badge: true,
  // camera
  fov: 45, autoRotate: false, autoRotateSpeed: 1.0, damping: true,
};
const VIS = Object.assign({}, VIS_DEFAULTS);
try {
  const saved = JSON.parse(localStorage.getItem(VIS_KEY) || 'null');
  if (saved && typeof saved === 'object') {
    Object.keys(VIS_DEFAULTS).forEach((k) => {
      if (saved[k] !== undefined) VIS[k] = saved[k];
    });
    if (!Array.isArray(VIS.barLayers) || VIS.barLayers.length !== 4) {
      VIS.barLayers = VIS_DEFAULTS.barLayers.slice();
    }
  }
} catch (e) { /* corrupted or unavailable storage: defaults */ }
function saveVis() {
  try { localStorage.setItem(VIS_KEY, JSON.stringify(VIS)); } catch (e) { /* ignore */ }
}
function resetVis() {
  Object.keys(VIS_DEFAULTS).forEach((k) => {
    VIS[k] = Array.isArray(VIS_DEFAULTS[k]) ? VIS_DEFAULTS[k].slice() : VIS_DEFAULTS[k];
  });
  saveVis();
}

// ---------------------------------------------------------------- renderer
const canvas = $('c');
const renderer = new THREE.WebGLRenderer({ canvas, antialias: true,
  powerPreference: 'high-performance' });
const PR = Math.min(window.devicePixelRatio || 1, 2);
renderer.setPixelRatio(PR);
renderer.setSize(window.innerWidth, window.innerHeight, false);
renderer.toneMapping = VIS.tone === 'aces' ? THREE.ACESFilmicToneMapping : THREE.NoToneMapping;
renderer.toneMappingExposure = VIS.exposure;
renderer.localClippingEnabled = true;
renderer.info.autoReset = false;

const BG_COL = { void: 0x05080b, black: 0x000000, grey: 0xd9dde2 };
const bgHex = () => (VIS.background in BG_COL ? BG_COL[VIS.background] : BG_COL.void);
const scene = new THREE.Scene();
scene.background = new THREE.Color(bgHex());
const fog = new THREE.Fog(bgHex(), 220, 1100);
scene.fog = VIS.fog ? fog : null;

const camera = new THREE.PerspectiveCamera(VIS.fov, window.innerWidth / window.innerHeight, 0.05, 4000);
camera.up.copy(ZUP);
camera.position.set(155, -180, 138);

const controls = new OrbitControls(camera, canvas);
controls.target.set(0, 0, 6);
controls.enableDamping = VIS.damping;
controls.dampingFactor = 0.08;
controls.autoRotate = VIS.autoRotate;
controls.autoRotateSpeed = VIS.autoRotateSpeed;
controls.rotateSpeed = 0.8;
controls.zoomSpeed = 1.1;
controls.panSpeed = 0.9;
controls.screenSpacePanning = true;
controls.minDistance = 0.3;
controls.maxDistance = 1500;
controls.maxPolarAngle = Math.PI * 0.985;
controls.update();

scene.add(new THREE.HemisphereLight(0xa9c4dd, 0x2a231c, 1.15));
const sun = new THREE.DirectionalLight(0xfff1dd, 3.0);
sun.position.set(-150, -185, 170);
scene.add(sun);
const fill = new THREE.DirectionalLight(0x6fc8e8, 0.4);
fill.position.set(190, 150, 40);
scene.add(fill);

// ------------------------------------------------------- bloom post chain
/* A compact bright-pass + separable gaussian bloom.  The three.js addon chain
 * (EffectComposer/UnrealBloomPass/OutputPass) is not vendored; this keeps the
 * page offline and adds the same subtle glow.  The scene renders into a
 * half-float target (three disables tone mapping / sRGB output there), and the
 * composite pass applies ACES filmic + sRGB, as OutputPass would. */
let rtScene = null, rtA = null, rtB = null;
const fsScene = new THREE.Scene();
const fsCam = new THREE.OrthographicCamera(-1, 1, 1, -1, 0, 1);
const fsQuad = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), null);
fsQuad.frustumCulled = false;
fsScene.add(fsQuad);
const brightMat = new THREE.ShaderMaterial({
  uniforms: { tDiffuse: { value: null }, uThresh: { value: 0.86 }, uKnee: { value: 0.4 } },
  vertexShader: 'varying vec2 vUv; void main(){ vUv=uv; gl_Position=vec4(position.xy,0.0,1.0); }',
  fragmentShader: `uniform sampler2D tDiffuse; uniform float uThresh, uKnee; varying vec2 vUv;
    void main(){
      vec3 c = texture2D(tDiffuse, vUv).rgb;
      float l = max(c.r, max(c.g, c.b));
      float s = clamp((l - uThresh) / max(uKnee, 1e-4), 0.0, 1.0);
      gl_FragColor = vec4(c * s * s, 1.0);
    }`,
  depthTest: false, depthWrite: false,
});
const blurMat = new THREE.ShaderMaterial({
  uniforms: { tDiffuse: { value: null }, uDir: { value: new THREE.Vector2(1, 0) },
    uTexel: { value: new THREE.Vector2(1, 1) } },
  vertexShader: 'varying vec2 vUv; void main(){ vUv=uv; gl_Position=vec4(position.xy,0.0,1.0); }',
  fragmentShader: `uniform sampler2D tDiffuse; uniform vec2 uDir, uTexel; varying vec2 vUv;
    void main(){
      vec2 d = uDir * uTexel;
      vec3 c = texture2D(tDiffuse, vUv).rgb * 0.227027;
      c += (texture2D(tDiffuse, vUv + d * 1.3846).rgb +
            texture2D(tDiffuse, vUv - d * 1.3846).rgb) * 0.3162162;
      c += (texture2D(tDiffuse, vUv + d * 3.2308).rgb +
            texture2D(tDiffuse, vUv - d * 3.2308).rgb) * 0.0702703;
      gl_FragColor = vec4(c, 1.0);
    }`,
  depthTest: false, depthWrite: false,
});
const compMat = new THREE.ShaderMaterial({
  uniforms: { tScene: { value: null }, tBloom: { value: null },
    uStrength: { value: VIS.bloomStrength }, uExposure: { value: VIS.exposure },
    uTone: { value: VIS.tone === 'aces' ? 1 : 0 },
    uVig: { value: VIS.vignette ? VIS.vignetteStrength : 0 } },
  vertexShader: 'varying vec2 vUv; void main(){ vUv=uv; gl_Position=vec4(position.xy,0.0,1.0); }',
  fragmentShader: `uniform sampler2D tScene, tBloom; uniform float uStrength, uExposure, uTone, uVig;
    varying vec2 vUv;
    vec3 aces(vec3 color){
      color *= uExposure / 0.6;
      color = mat3(0.59719, 0.07600, 0.02840,
                   0.35458, 0.90834, 0.13383,
                   0.04823, 0.01566, 0.83777) * color;
      color = (color * (color + 0.0245786) - 0.000090537) /
              (color * (0.983729 * color + 0.432951) + 0.238081);
      return clamp(mat3( 1.60475, -0.10208, -0.00327,
                        -0.53108,  1.10813, -0.07276,
                        -0.07367, -0.00605,  1.07602) * color, 0.0, 1.0);
    }
    vec3 srgb(vec3 c){ return mix(c * 12.92, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055,
                                  step(vec3(0.0031308), c)); }
    void main(){
      vec3 c = texture2D(tScene, vUv).rgb + texture2D(tBloom, vUv).rgb * uStrength;
      c = (uTone > 0.5) ? aces(c) : clamp(c * uExposure, 0.0, 1.0);
      float r = distance(vUv, vec2(0.5));
      c *= 1.0 - uVig * smoothstep(0.32, 0.86, r);
      gl_FragColor = vec4(srgb(c), 1.0);
    }`,
  depthTest: false, depthWrite: false,
});
function makeTargets() {
  const w = Math.max(2, Math.round(window.innerWidth * PR));
  const h = Math.max(2, Math.round(window.innerHeight * PR));
  [rtScene, rtA, rtB].forEach((t) => t && t.dispose());
  rtScene = new THREE.WebGLRenderTarget(w, h, { type: THREE.HalfFloatType, samples: 4 });
  const bw = Math.max(1, Math.round(w / 2)), bh = Math.max(1, Math.round(h / 2));
  rtA = new THREE.WebGLRenderTarget(bw, bh, { type: THREE.HalfFloatType, depthBuffer: false });
  rtB = new THREE.WebGLRenderTarget(bw, bh, { type: THREE.HalfFloatType, depthBuffer: false });
  blurMat.uniforms.uTexel.value.set(1 / bw, 1 / bh);
}
makeTargets();
function fs(pass, target) {
  fsQuad.material = pass;
  renderer.setRenderTarget(target);
  renderer.render(fsScene, fsCam);
}
function postActive() { return VIS.bloom || VIS.vignette; }
function renderFrame() {
  renderer.info.reset();
  const tone = VIS.tone === 'aces' ? THREE.ACESFilmicToneMapping : THREE.NoToneMapping;
  if (!postActive()) {
    renderer.toneMapping = tone;
    renderer.toneMappingExposure = VIS.exposure;
    renderer.setRenderTarget(null);
    renderer.render(scene, camera);
    return;
  }
  renderer.setRenderTarget(rtScene);
  renderer.render(scene, camera);
  if (VIS.bloom) {
    brightMat.uniforms.tDiffuse.value = rtScene.texture;
    fs(brightMat, rtA);
    blurMat.uniforms.tDiffuse.value = rtA.texture;
    blurMat.uniforms.uDir.value.set(1, 0);
    fs(blurMat, rtB);
    blurMat.uniforms.tDiffuse.value = rtB.texture;
    blurMat.uniforms.uDir.value.set(0, 1);
    fs(blurMat, rtA);
    compMat.uniforms.tBloom.value = rtA.texture;
    compMat.uniforms.uStrength.value = VIS.bloomStrength;
  } else {
    compMat.uniforms.tBloom.value = rtA.texture;
    compMat.uniforms.uStrength.value = 0;
  }
  compMat.uniforms.tScene.value = rtScene.texture;
  compMat.uniforms.uExposure.value = VIS.exposure;
  compMat.uniforms.uTone.value = VIS.tone === 'aces' ? 1 : 0;
  compMat.uniforms.uVig.value = VIS.vignette ? VIS.vignetteStrength : 0;
  fs(compMat, null);
}

// ------------------------------------------------------------- decorations
function label(text, worldPos, size, colour) {
  const pad = 10, font = 40;
  const c = document.createElement('canvas');
  const g0 = c.getContext('2d');
  const fontStr = '600 ' + font + 'px ui-monospace,Menlo,Consolas,monospace';
  g0.font = fontStr;
  c.width = Math.ceil(g0.measureText(text).width) + 2 * pad;
  c.height = font + 2 * pad;
  const g = c.getContext('2d');
  g.font = fontStr;
  g.fillStyle = 'rgba(4,8,12,0.66)';
  g.fillRect(0, 0, c.width, c.height);
  g.fillStyle = colour || '#cfe6f0';
  g.textBaseline = 'middle';
  g.fillText(text, pad, c.height / 2 + 1);
  const tex = new THREE.CanvasTexture(c);
  tex.minFilter = THREE.LinearFilter;
  tex.colorSpace = THREE.SRGBColorSpace;
  const spr = new THREE.Sprite(new THREE.SpriteMaterial({
    map: tex, transparent: true, depthTest: false, depthWrite: false,
    sizeAttenuation: false, fog: false,
  }));
  spr.position.copy(worldPos);
  const h = 0.024 * (size ? size / 5 : 1);
  spr.scale.set(h * c.width / c.height, h, 1);
  spr.renderOrder = 1000;
  return spr;
}

function ramp(stops, t) {
  t = Math.max(stops[0][0], Math.min(stops[stops.length - 1][0], t));
  for (let i = 1; i < stops.length; i++) {
    if (t <= stops[i][0]) {
      const a = stops[i - 1], b = stops[i];
      const f = (t - a[0]) / (b[0] - a[0] || 1);
      return [a[1][0] + f * (b[1][0] - a[1][0]), a[1][1] + f * (b[1][1] - a[1][1]),
        a[1][2] + f * (b[1][2] - a[1][2])];
    }
  }
  return stops[stops.length - 1][1];
}
function setColourAttr(geo, n, fn) {
  const arr = new Float32Array(n * 3);
  for (let i = 0; i < n; i++) {
    const c = fn(i);
    arr[3 * i] = c[0]; arr[3 * i + 1] = c[1]; arr[3 * i + 2] = c[2];
  }
  geo.setAttribute('color', new THREE.BufferAttribute(arr, 3));
}
let dotTexture = null;
function dotTex() {
  if (dotTexture) return dotTexture;
  const c = document.createElement('canvas');
  c.width = c.height = 64;
  const g = c.getContext('2d');
  const gr = g.createRadialGradient(32, 32, 0, 32, 32, 32);
  gr.addColorStop(0, 'rgba(255,255,255,1)');
  gr.addColorStop(0.4, 'rgba(255,255,255,0.75)');
  gr.addColorStop(1, 'rgba(255,255,255,0)');
  g.fillStyle = gr;
  g.fillRect(0, 0, 64, 64);
  dotTexture = new THREE.CanvasTexture(c);
  return dotTexture;
}

// ----------------------------------------------------------- clipping state
const CLIP_KEYS = ['x', 'y', 'z'];
const clipState = {
  x: { on: false, off: 0, flip: false },
  y: { on: false, off: 0, flip: false },
  z: { on: false, off: 20, flip: false },
};
const clipBase = { x: new THREE.Vector3(1, 0, 0), y: new THREE.Vector3(0, 1, 0), z: ZUP.clone() };
const clipPlanes = {};
CLIP_KEYS.forEach((k) => { clipPlanes[k] = new THREE.Plane(clipBase[k].clone(), 0); });
const activeClips = [];
const clippedMats = [];
function clipMat(m) { m.clippingPlanes = activeClips; clippedMats.push(m); return m; }
function anyClipOn() { return CLIP_KEYS.some((k) => clipState[k].on); }

// --------------------------------------------- line-of-sight opacity table
const PLT = { L: f32(D.pathlength.L), op: f32(D.pathlength.op), tr: u8(D.pathlength.trunc),
  nt: D.pathlength.n_theta, np: D.pathlength.n_phi };
/* Rock path [m] and opacity [m.w.e.] from the detector centre towards (x,y,z)
 * (sim frame), bilinear in the 1-degree pathlength.npz table, which already
 * has the tunnel cavity carved out. */
function lineOfSight(x, y, z) {
  const r = Math.hypot(x, y, z);
  if (r < 1e-9) return null;
  const th = Math.acos(Math.max(-1, Math.min(1, z / r))) / DEG;
  if (th > 90) return null;
  let ph = Math.atan2(x, y) / DEG;
  if (ph < 0) ph += 360;
  const ft = Math.max(0, Math.min(PLT.nt - 1, th - 0.5));
  const i0 = Math.min(PLT.nt - 2, Math.floor(ft)), wt = ft - i0;
  let fp = ph - 0.5;
  if (fp < 0) fp += PLT.np;
  const j0 = Math.floor(fp) % PLT.np, j1 = (j0 + 1) % PLT.np, wp = fp - Math.floor(fp);
  const at = (a, i, j) => a[i * PLT.np + j];
  const bil = (a) => (1 - wt) * ((1 - wp) * at(a, i0, j0) + wp * at(a, i0, j1)) +
    wt * ((1 - wp) * at(a, i0 + 1, j0) + wp * at(a, i0 + 1, j1));
  const it = Math.round(ft), jp = Math.round(fp) % PLT.np;
  return { theta: th, phi: ph, L: bil(PLT.L), op: bil(PLT.op), trunc: !!PLT.tr[it * PLT.np + jp] };
}

// ---------------------------------------------- E01 R3 4/4 rate map (probe)
const RATE = { hz: f32(D.rate.hz), nt: D.rate.n_theta, nphi: D.rate.n_phi,
  te: D.rate.theta_edges, pe: D.rate.phi_edges };
/* Simulated R3 4-of-4 truth rate [Hz] in the (theta, phi) bin of E01_analysis.
 * BIASED: the absolute rate predates the generator-defocusing fix. */
function rateAt(theta, phi) {
  if (!(theta >= RATE.te[0] && theta < RATE.te[RATE.te.length - 1])) return null;
  let i = 0;
  while (i < RATE.nt - 1 && theta >= RATE.te[i + 1]) i++;
  let p = ((phi % 360) + 360) % 360;
  let j = 0;
  while (j < RATE.nphi - 1 && p >= RATE.pe[j + 1]) j++;
  return { hz: RATE.hz[i * RATE.nphi + j], i, j };
}

// -------------------------------------------------- heatmap colour ramp
const HEAT_STOPS = [
  [0.00, '#0b0a2e'], [0.18, '#24157a'], [0.38, '#57209c'], [0.58, '#ab2f78'],
  [0.76, '#ec5d24'], [0.90, '#ff9d00'], [1.00, '#ffd77e']];
const NODATA = '#26313c', TRUNC = '#8a7fa3';
const HEAT = { opMin: M.heat.op_min, opMax: M.heat.op_max, var: 'opacity',
  elMin: M.terrain_z_min + ALT0, elMax: M.terrain_z_max + ALT0 };
function heatLin(t) {
  const st = HEAT_STOPS.map((s) => [s[0], new THREE.Color(s[1])]);
  for (let i = 1; i < st.length; i++) {
    if (t <= st[i][0]) {
      const f = (t - st[i - 1][0]) / (st[i][0] - st[i - 1][0]);
      const a = st[i - 1][1], b = st[i][1];
      return [a.r + f * (b.r - a.r), a.g + f * (b.g - a.g), a.b + f * (b.b - a.b)];
    }
  }
  const c = st[st.length - 1][1];
  return [c.r, c.g, c.b];
}
const heatT = (op) => Math.max(0, Math.min(1,
  (Math.log(Math.max(op, 1e-3)) - Math.log(HEAT.opMin)) /
  (Math.log(HEAT.opMax) - Math.log(HEAT.opMin))));

// ---------------------------------------------------------- shared shaders
const CLIP_VS = '#include <clipping_planes_pars_vertex>\n';
const CLIP_FS = '#include <clipping_planes_pars_fragment>\n';

/* X-ray: additive Fresnel/rim shell.  Edge-on surfaces glow; the tunnel,
 * detector and tracks stay visible through the rock.  Intensity is the
 * uniform uRim (slider); no depth writes, so no z-fighting. */
function xrayMaterial(colour) {
  return clipMat(new THREE.ShaderMaterial({
    uniforms: { uColor: { value: new THREE.Color(colour) }, uOpacity: { value: 0.45 },
      uBase: { value: 0.015 }, uPow: { value: 3.6 }, uRim: { value: 0.9 } },
    vertexShader: CLIP_VS + `
      varying vec3 vN; varying vec3 vV;
      void main(){
        vec4 mvPosition = modelViewMatrix * vec4(position, 1.0);
        vN = normalize(normalMatrix * normal); vV = -mvPosition.xyz;
        gl_Position = projectionMatrix * mvPosition;
        #include <clipping_planes_vertex>
      }`,
    fragmentShader: CLIP_FS + `
      uniform vec3 uColor; uniform float uOpacity, uBase, uPow, uRim;
      varying vec3 vN; varying vec3 vV;
      void main(){
        #include <clipping_planes_fragment>
        float f = pow(1.0 - abs(dot(normalize(vN), normalize(vV))), uPow);
        float a = uOpacity * (uBase + (1.0 - uBase) * f);
        gl_FragColor = vec4(uColor * (0.10 + 1.15 * f) * uRim, a);
      }`,
    transparent: true, depthWrite: false, side: THREE.DoubleSide,
    blending: THREE.AdditiveBlending, clipping: true,
  }));
}

const heatUniforms = {
  uStops: { value: HEAT_STOPS.map((s) => new THREE.Color(s[1])) },
  uPos: { value: HEAT_STOPS.map((s) => s[0]) },
  uNoData: { value: new THREE.Color(NODATA) }, uTrunc: { value: new THREE.Color(TRUNC) },
  uLogMin: { value: Math.log(HEAT.opMin) },
  uLogMax: { value: Math.log(HEAT.opMax) }, uElMin: { value: HEAT.elMin },
  uElMax: { value: HEAT.elMax }, uAlt0: { value: ALT0 },
  uIso: { value: [0, 0, 0, 0, -1, -1] },
  uIsoN: { value: 0 },
};
/* Heatmap: per-vertex opacity ramp parameter (uint8, from build_viewer.py) or
 * elevation from position.z; contour isolines at the selected m.w.e. step.
 * uVar/uIsoOn are per material (heat mode, overburden colour, elevation
 * colour), while the colour stops and the isoline table are shared. */
function heatMaterial(opts = {}) {
  return clipMat(new THREE.ShaderMaterial({
    uniforms: {
      uStops: heatUniforms.uStops, uPos: heatUniforms.uPos,
      uNoData: heatUniforms.uNoData, uTrunc: heatUniforms.uTrunc,
      uVar: { value: opts.elev ? 1 : 0 },
      uLogMin: heatUniforms.uLogMin, uLogMax: heatUniforms.uLogMax,
      uElMin: heatUniforms.uElMin, uElMax: heatUniforms.uElMax,
      uAlt0: heatUniforms.uAlt0,
      uIso: heatUniforms.uIso, uIsoN: heatUniforms.uIsoN,
      uIsoOn: { value: opts.iso ? 1 : 0 },
      uOpacity: { value: opts.opacity === undefined ? 0.85 : opts.opacity },
      uFlat: { value: 0 },
    },
    vertexShader: CLIP_VS + `
      attribute float aHeat; attribute float aFlag;
      varying float vHeat; varying float vFlag; varying float vElev;
      varying vec3 vN; varying vec3 vV; varying vec3 vPos;
      void main(){
        vHeat = aHeat; vFlag = aFlag; vElev = position.z + ${ALT0.toFixed(3)};
        vec4 mvPosition = modelViewMatrix * vec4(position, 1.0);
        vN = normalize(normalMatrix * normal); vV = -mvPosition.xyz; vPos = mvPosition.xyz;
        gl_Position = projectionMatrix * mvPosition;
        #include <clipping_planes_vertex>
      }`,
    fragmentShader: CLIP_FS + `
      uniform vec3 uStops[7], uNoData, uTrunc;
      uniform float uPos[7], uVar, uLogMin, uLogMax, uElMin, uElMax, uOpacity;
      uniform float uIsoOn, uFlat, uIsoN;
      uniform float uIso[6];
      varying float vHeat; varying float vFlag; varying float vElev;
      varying vec3 vN; varying vec3 vV; varying vec3 vPos;
      vec3 cmap(float t){
        vec3 c = uStops[0];
        for (int i = 1; i < 7; i++) {
          float f = clamp((t - uPos[i-1]) / (uPos[i] - uPos[i-1]), 0.0, 1.0);
          c = (t >= uPos[i-1]) ? mix(uStops[i-1], uStops[i], f) : c;
        }
        return c;
      }
      float iso(float v, float lvl){
        float d = abs(v - lvl) / max(fwidth(v), 1e-4);
        return 1.0 - min(d / 0.75, 1.0);
      }
      void main(){
        #include <clipping_planes_fragment>
        vec3 c; float t;
        if (uVar < 0.5) {
          if (vFlag > 1.5) { c = uTrunc; t = 0.0; }
          else if (vFlag > 0.5) { c = uNoData; t = 0.0; }
          else { t = clamp(vHeat, 0.0, 1.0); c = cmap(t); }
        } else {
          float e = clamp((vElev - uElMin) / (uElMax - uElMin), 0.0, 1.0);
          c = cmap(e); t = -1.0;
        }
        vec3 nrm = normalize(vN);
        if (uFlat > 0.5) nrm = normalize(cross(dFdx(vPos), dFdy(vPos)));
        float sh = 0.84 + 0.16 * abs(dot(nrm, normalize(vV)));
        float ls = 0.0;
        if (uIsoOn > 0.5 && t >= 0.0) {
          for (int i = 0; i < 6; i++) {
            if (float(i) < uIsoN) ls += iso(t, uIso[i]);
          }
          ls = clamp(ls, 0.0, 1.0);
        }
        c = mix(c * sh, vec3(0.95, 0.99, 1.0), ls * 0.45);
        gl_FragColor = vec4(c, uOpacity + 0.12 * ls);
      }`,
    transparent: true, side: THREE.DoubleSide, clipping: true,
  }));
}

// ---------------------------------------------------------------- terrain
const tg = new THREE.BufferGeometry();
tg.setAttribute('position', new THREE.BufferAttribute(f32(D.terrain.pos), 3));
tg.setIndex(new THREE.BufferAttribute(u32(D.terrain.idx), 1));
tg.setAttribute('aHeat', new THREE.BufferAttribute(f32(D.terrain.heat), 1));
tg.setAttribute('aFlag', new THREE.BufferAttribute(u8(D.terrain.flag), 1, true));
tg.computeVertexNormals();
tg.computeBoundingBox();
const nTV = tg.attributes.position.count, nTT = tg.index.count / 3;
const ROCK_RAMP = [[0.00, [0.21, 0.19, 0.16]], [0.30, [0.31, 0.27, 0.22]],
  [0.60, [0.42, 0.37, 0.30]], [0.85, [0.53, 0.48, 0.40]], [1.00, [0.64, 0.60, 0.51]]];
const hash1 = (i) => { const x = Math.sin(i * 12.9898 + 78.233) * 43758.5453; return x - Math.floor(x); };
{
  const p = tg.attributes.position.array, z0 = M.terrain_z_min, z1 = M.terrain_z_max;
  setColourAttr(tg, nTV, (i) => {
    const c = ramp(ROCK_RAMP, (p[3 * i + 2] - z0) / (z1 - z0));
    const band = (Math.floor((p[3 * i + 2] + 20) / 2) % 2) ? 0.94 : 1.0;   // 2 m bands
    const g = band * (0.93 + 0.14 * hash1(i));                             // grain
    return lin3([c[0] * g, c[1] * g, c[2] * g]);
  });
}
const terrainMat = clipMat(new THREE.MeshStandardMaterial({
  vertexColors: true, roughness: 0.96, metalness: 0.0, side: THREE.FrontSide,
  transparent: true, opacity: VIS.terrainOpacity, depthWrite: false,
}));
const terrainHeat = heatMaterial({ iso: true, opacity: 0.85 });
const terrainOver = heatMaterial({ iso: false, opacity: 0.92 });
const terrainElev = heatMaterial({ iso: false, opacity: 0.92, elev: true });
const terrainX = xrayMaterial(0xffa347);
const terrainBackMat = clipMat(new THREE.MeshBasicMaterial({
  color: 0x53463a, side: THREE.BackSide, transparent: true, opacity: 0.9 }));
const terrainMesh = new THREE.Mesh(tg, terrainMat);
const terrainBack = new THREE.Mesh(tg, terrainBackMat);
const terrainWire = new THREE.Mesh(tg, clipMat(new THREE.MeshBasicMaterial({
  color: 0xa8d8ea, wireframe: true, transparent: true, opacity: 0.10, depthWrite: false })));
[terrainMesh, terrainBack, terrainWire].forEach((o) => { o.renderOrder = 2; });
terrainWire.renderOrder = 3;
terrainBack.renderOrder = 1;

// ----------------------------------------------------------------- tunnel
const ug = new THREE.BufferGeometry();
ug.setAttribute('position', new THREE.BufferAttribute(f32(D.tunnel.pos), 3));
ug.setIndex(new THREE.BufferAttribute(u32(D.tunnel.idx), 1));
ug.setAttribute('aHeat', new THREE.BufferAttribute(f32(D.tunnel.heat), 1));
ug.setAttribute('aFlag', new THREE.BufferAttribute(u8(D.tunnel.flag), 1, true));
ug.computeVertexNormals();
ug.computeBoundingBox();
const nUV = ug.attributes.position.count, nUT = ug.index.count / 3;
{
  const p = ug.attributes.position.array;
  const z0 = ug.boundingBox.min.z, z1 = ug.boundingBox.max.z;
  setColourAttr(ug, nUV, (i) => {
    const t = (p[3 * i + 2] - z0) / (z1 - z0 || 1);
    return lin3([0.34 + 0.16 * t, 0.56 + 0.18 * t, 0.70 + 0.14 * t]);
  });
}
const tunnelMat = clipMat(new THREE.MeshStandardMaterial({
  color: new THREE.Color(VIS.tunnelColour), vertexColors: true, roughness: 0.88,
  metalness: 0.0, side: THREE.DoubleSide,
  transparent: true, opacity: VIS.tunnelOpacity, depthWrite: false, flatShading: true,
  emissive: 0x0a2634, emissiveIntensity: 0.9,
}));
const tunnelHeat = heatMaterial({ iso: true, opacity: 0.85 });
const tunnelX = xrayMaterial(VIS.tunnelColour);
tunnelX.uniforms.uOpacity.value = 0.08 + 0.55 * VIS.tunnelOpacity;
const tunnelMesh = new THREE.Mesh(ug, tunnelMat);
tunnelMesh.renderOrder = 3;

// ------------------------------------------------------------- point cloud
const PT = { size: 2.2, by: 'elev', depth: true };
const PT_ELEV = [[0.00, [0.14, 0.26, 0.52]], [0.35, [0.14, 0.60, 0.72]],
  [0.65, [0.74, 0.78, 0.42]], [1.00, [1.00, 0.62, 0.30]]];
const ptMat = clipMat(new THREE.ShaderMaterial({
  uniforms: { uSize: { value: PT.size }, uDepth: { value: 1 }, uOpacity: { value: 0.95 } },
  vertexShader: `
    attribute vec3 color; uniform float uSize, uDepth;
    varying vec3 vColor; varying float vA;
    void main(){
      vColor = color;
      vec4 mv = modelViewMatrix * vec4(position, 1.0);
      float s = uSize * (uDepth > 0.5 ? (320.0 / max(1.0, -mv.z)) : 1.0);
      gl_PointSize = clamp(s, 1.0, 42.0);
      vA = uDepth > 0.5 ? clamp(1.2 - 0.3 * gl_PointSize / 42.0, 0.25, 1.0) : 1.0;
      gl_Position = projectionMatrix * mv;
    }`,
  fragmentShader: `
    varying vec3 vColor; varying float vA; uniform float uOpacity;
    void main(){
      float d = length(gl_PointCoord - vec2(0.5));
      float a = smoothstep(0.5, 0.15, d) * uOpacity * vA;
      if (a < 0.02) discard;
      gl_FragColor = vec4(vColor * 0.9, a);
    }`,
  transparent: true, depthWrite: false, clipping: true,
}));
function pointGeometry(src, z0, z1) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(f32(src.pos), 3));
  const p = g.attributes.position.array, n = p.length / 3;
  const heat = f32(src.heat), flag = u8(src.flag);
  const nd = new THREE.Color(NODATA), tr = new THREE.Color(TRUNC);
  setColourAttr(g, n, (i) => {
    if (PT.by === 'over') {
      if (flag[i] === 1) return [nd.r, nd.g, nd.b];
      if (flag[i] === 2) return [tr.r, tr.g, tr.b];
      return heatLin(heat[i]);
    }
    const t = (p[3 * i + 2] - z0) / (z1 - z0 || 1);
    return lin3(ramp(PT_ELEV, t));
  });
  return g;
}
const pgT = pointGeometry(D.terrain, M.terrain_z_min, M.terrain_z_max);
const pgU = pointGeometry(D.tunnel, ug.boundingBox.min.z, ug.boundingBox.max.z);
const terrainPts = new THREE.Points(pgT, ptMat);
const tunnelPtMat = ptMat.clone();
tunnelPtMat.uniforms.uOpacity.value = 0.35 + 0.65 * VIS.tunnelOpacity;
tunnelPtMat.clipping = true;
tunnelPtMat.clippingPlanes = activeClips;
clippedMats.push(tunnelPtMat);
const tunnelPts = new THREE.Points(pgU, tunnelPtMat);
terrainPts.renderOrder = 3; tunnelPts.renderOrder = 4;
function refreshPointColours() {
  const set = (pg, z0, z1) => {
    const src = pg === pgT ? D.terrain : D.tunnel;
    const p = pg.attributes.position.array, n = p.length / 3;
    const heat = f32(src.heat), flag = u8(src.flag);
    const nd = new THREE.Color(NODATA), trn = new THREE.Color(TRUNC);
    const col = pg.attributes.color.array;
    for (let i = 0; i < n; i++) {
      let c;
      if (PT.by === 'over') {
        if (flag[i] === 1) c = [nd.r, nd.g, nd.b];
        else if (flag[i] === 2) c = [trn.r, trn.g, trn.b];
        else c = heatLin(heat[i]);
      } else {
        c = lin3(ramp(PT_ELEV, (p[3 * i + 2] - z0) / (z1 - z0 || 1)));
      }
      col[3 * i] = c[0]; col[3 * i + 1] = c[1]; col[3 * i + 2] = c[2];
    }
    pg.attributes.color.needsUpdate = true;
  };
  set(pgT, M.terrain_z_min, M.terrain_z_max);
  set(pgU, ug.boundingBox.min.z, ug.boundingBox.max.z);
}

// --------------------------------------------------------------- detector
const detectorGroup = new THREE.Group();
const envGeo = new THREE.BoxGeometry(2 * HX, 2 * HY, 2 * HZ);
const envFace = new THREE.Mesh(envGeo, clipMat(new THREE.MeshStandardMaterial({
  color: 0x58f0a0, transparent: true, opacity: 0.05, side: THREE.DoubleSide,
  depthWrite: false, emissive: 0x1b7a4c, emissiveIntensity: 0.5 })));
envFace.rotation.z = -AZ;                       // G4: rdet.rotateZ(-det_azimuth_y_deg)
const envLine = new THREE.LineSegments(new THREE.EdgesGeometry(envGeo), clipMat(
  new THREE.LineBasicMaterial({ color: 0x58f0a0, transparent: true, opacity: 0.85 })));
envLine.rotation.z = -AZ;
detectorGroup.add(envFace, envLine);

const LAYER_COLOURS = [0xe84a4a, 0x3388ff, 0xff9f43, 0x2ee6a8];
const barFaces = [[0, 1, 2], [3, 4, 5], [0, 1, 4], [0, 4, 3],
  [1, 2, 5], [1, 5, 4], [2, 0, 3], [2, 3, 5]];
const EDGES = [[0, 1], [1, 2], [2, 0], [3, 4], [4, 5], [5, 3], [0, 3], [1, 4], [2, 5]];
const barEdgeMat = clipMat(new THREE.LineBasicMaterial({
  color: 0x081016, transparent: true, opacity: 0.5, depthWrite: false }));
const barLayerGroups = [0, 1, 2, 3].map((l) => {
  const g = new THREE.Group();
  const edgePts = [];
  D.bars.forEach((b) => {
    if (b.l !== l) return;
    const pos = new Float32Array(barFaces.length * 9);
    barFaces.forEach((f, k) => {
      for (let j = 0; j < 3; j++) {
        const p = b.p[f[j]];
        pos[9 * k + 3 * j] = p[0]; pos[9 * k + 3 * j + 1] = p[1]; pos[9 * k + 3 * j + 2] = p[2];
      }
    });
    const geo = new THREE.BufferGeometry();
    geo.setAttribute('position', new THREE.BufferAttribute(pos, 3));
    geo.computeVertexNormals();
    const c = LAYER_COLOURS[l];
    const mesh = new THREE.Mesh(geo, clipMat(new THREE.MeshStandardMaterial({
      color: c, roughness: 0.5, metalness: 0.1, side: THREE.DoubleSide,
      emissive: c, emissiveIntensity: 0.18, flatShading: true })));
    g.add(mesh);
    EDGES.forEach(([i, j]) => { edgePts.push(...b.p[i], ...b.p[j]); });
  });
  const eg = new THREE.BufferGeometry();
  eg.setAttribute('position', new THREE.BufferAttribute(new Float32Array(edgePts), 3));
  g.add(new THREE.LineSegments(eg, barEdgeMat));
  g.renderOrder = 4;
  detectorGroup.add(g);
  return g;
});
detectorGroup.renderOrder = 4;
const barPickMeshes = [];
const barPickLayer = new Map();
barLayerGroups.forEach((g, l) => g.children.forEach((c) => {
  if (c.isMesh) { barPickMeshes.push(c); barPickLayer.set(c, l); }
}));

// ------------------------------------------- 4/4 acceptance cone (bar layout)
const ACC = { psi: D.acceptance.psi_deg, th: D.acceptance.theta_max_deg };
const fromDetFrame = (x, y, z) => new THREE.Vector3(CA * x + SA * y, -SA * x + CA * y, z);
function thetaMaxAt(psiDeg) {
  let p = ((psiDeg % 360) + 360) % 360;
  const step = ACC.psi[1] - ACC.psi[0];
  const i0 = Math.floor(p / step) % ACC.psi.length, i1 = (i0 + 1) % ACC.psi.length;
  const w = p / step - Math.floor(p / step);
  return (1 - w) * ACC.th[i0] + w * ACC.th[i1];
}
const coneGroup = new THREE.Group();
{
  const R = 30, ring = [], ring2 = [], spokes = [];
  for (let k = 0; k < ACC.psi.length; k++) {
    const ps = ACC.psi[k] * DEG, th = ACC.th[k] * DEG;
    const v = fromDetFrame(Math.sin(th) * Math.cos(ps), Math.sin(th) * Math.sin(ps), Math.cos(th));
    ring.push(v.clone().multiplyScalar(R));
    ring2.push(v.clone().multiplyScalar(R / 3));
    if (ACC.psi[k] % 30 === 0) spokes.push(new THREE.Vector3(0, 0, 0), v.clone().multiplyScalar(R));
  }
  const dim = new THREE.LineBasicMaterial({ color: 0xff9d00, transparent: true, opacity: 0.32 });
  coneGroup.add(new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(spokes), dim));
  coneGroup.add(new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(ring),
    new THREE.LineBasicMaterial({ color: 0xffb340, transparent: true, opacity: 0.8 })));
  coneGroup.add(new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(ring2), dim));
  const ax = new THREE.Line(new THREE.BufferGeometry().setFromPoints(
    [new THREE.Vector3(0, 0, 0), new THREE.Vector3(0, 0, R * 1.04)]),
  new THREE.LineDashedMaterial({ color: 0x5cd6e6, dashSize: 1, gapSize: 0.7, transparent: true, opacity: 0.6 }));
  ax.computeLineDistances();
  coneGroup.add(ax);
}
coneGroup.renderOrder = 5;

// ------------------------------------------------------- detector azimuth arrow
/* Detector +Y (the azimuth in the cfg) drawn from the envelope centre; toggled
 * independently of the north arrow. */
const azArrow = new THREE.Group();
{
  const base = new THREE.Vector3(0, 0, 0);
  azArrow.add(new THREE.ArrowHelper(U.clone(), base, 15, 0x5cd6e6, 3.0, 1.5));
  azArrow.add(label('det +Y · ' + M.azimuth_y_deg.toFixed(0) + '°',
    base.clone().addScaledVector(U, 16.5).add(new THREE.Vector3(0, 0, 2.2)), 4,
    '#8ff0ff'));
}
scene.add(azArrow);
const axesGizmo = new THREE.AxesHelper(12);
scene.add(axesGizmo);

// ------------------------------------------------------------ north arrow
const northGroup = new THREE.Group();
{
  const base = new THREE.Vector3(0, -20, M.surface_at_detector + 1.0);
  northGroup.add(new THREE.ArrowHelper(new THREE.Vector3(0, 1, 0), base, 22, 0xe6eff8, 4.5, 2.4));
  northGroup.add(label('N', base.clone().add(new THREE.Vector3(0, 27, 1.5)), 5));
}
scene.add(northGroup);

// ------------------------------------------------------------------ muons
const CAT = [[0.24, 0.86, 0.52], [1.00, 0.70, 0.29], [1.00, 0.36, 0.42]];
const MUON_E_RAMP = [[0.00, [0.20, 0.36, 0.92]], [0.35, [0.10, 0.82, 0.78]],
  [0.70, [0.95, 0.86, 0.28]], [1.00, [1.00, 0.34, 0.26]]];
const MUON_Z_RAMP = [[0.00, [0.22, 0.88, 0.48]], [0.50, [1.00, 0.76, 0.24]],
  [1.00, [1.00, 0.34, 0.42]]];
function muonLines(obj, opacity, fixed) {
  const pos = f32(obj.pos);
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(pos.length), 3));
  const m = new THREE.LineBasicMaterial({ vertexColors: true, transparent: true,
    opacity, depthWrite: false });
  const l = new THREE.LineSegments(g, m);
  const cat = u8(obj.cat), nv = cat.length, n = obj.n;
  const energy = f32(obj.energy);
  const zen = new Float32Array(nv);
  let eMin = Infinity, eMax = -Infinity, zMin = Infinity, zMax = -Infinity;
  for (let t = 0; t < n; t++) {
    const dz = pos[6 * t + 5] - pos[6 * t + 2];
    const len = Math.hypot(pos[6 * t + 3] - pos[6 * t], pos[6 * t + 4] - pos[6 * t + 1], dz) || 1;
    const th = Math.acos(Math.max(-1, Math.min(1, dz / len))) * 180 / Math.PI;
    zen[2 * t] = th; zen[2 * t + 1] = th;
    const e = energy[2 * t];
    if (e < eMin) eMin = e; if (e > eMax) eMax = e;
    if (th < zMin) zMin = th; if (th > zMax) zMax = th;
  }
  l.userData.meta = { cat, energy, zen, n, fixed: fixed || null,
    eMin, eMax, zMin, zMax };
  l.userData.colourMuons = () => {
    const col = g.attributes.color.array, me = l.userData.meta;
    for (let i = 0; i < nv; i++) {
      let c;
      if (VIS.muonColour === 'energy' && me.eMax > me.eMin) {
        c = ramp(MUON_E_RAMP, (me.energy[i] - me.eMin) / (me.eMax - me.eMin));
      } else if (VIS.muonColour === 'zenith' && me.zMax > me.zMin) {
        c = ramp(MUON_Z_RAMP, (me.zen[i] - me.zMin) / (me.zMax - me.zMin));
      } else {
        c = me.fixed || CAT[me.cat[i]];
      }
      const q = lin3(c);
      col[3 * i] = q[0]; col[3 * i + 1] = q[1]; col[3 * i + 2] = q[2];
    }
    g.attributes.color.needsUpdate = true;
  };
  l.userData.colourMuons();
  return l;
}
const rockLines = muonLines(D.muons.rock, VIS.muonOpacity);
const skyLines = muonLines(D.muons.sky, VIS.muonOpacity * 0.85, [0.35, 0.72, 1.0]);
const recoGroup = new THREE.Group();
const recoLines = new THREE.LineSegments(new THREE.BufferGeometry(),
  new THREE.LineBasicMaterial({ color: 0xff4fd8, transparent: true, opacity: 0.9, depthWrite: false }));
recoLines.geometry.setAttribute('position', new THREE.BufferAttribute(f32(D.muons.reco.pos), 3));
const trueLines = new THREE.LineSegments(new THREE.BufferGeometry(),
  new THREE.LineBasicMaterial({ color: 0xb9c6d6, transparent: true, opacity: 0.4, depthWrite: false }));
trueLines.geometry.setAttribute('position', new THREE.BufferAttribute(f32(D.muons.reco.true), 3));
recoGroup.add(recoLines, trueLines);
scene.add(rockLines, skyLines, recoGroup);

// ------------------------------------------------------ contour floor
/* Terrain elevation contours of the simulated surface (2 m, bold every 10 m)
 * plus a 10 m grid, drawn at the terrain base. */
const floorZ = M.terrain_z_min - 0.5;
const floor = (() => {
  const H = D.floor, n = H.n, hz = f32(H.z);
  const half = new Uint16Array(n * n);
  for (let i = 0; i < n * n; i++) half[i] = THREE.DataUtils.toHalfFloat(hz[i]);
  const tex = new THREE.DataTexture(half, n, n, THREE.RedFormat, THREE.HalfFloatType);
  tex.minFilter = tex.magFilter = THREE.LinearFilter;
  tex.needsUpdate = true;
  const ext = (n - 1) * H.step;
  const g = new THREE.PlaneGeometry(ext, ext);
  const mat = new THREE.ShaderMaterial({
    uniforms: { uH: { value: tex }, uX0: { value: H.x0 }, uStep: { value: H.step },
      uN: { value: n }, uR: { value: ext / 2 } },
    vertexShader: `varying vec2 vXY; void main(){ vec4 w = modelMatrix * vec4(position,1.0);
      vXY = w.xy; gl_Position = projectionMatrix * viewMatrix * w; }`,
    fragmentShader: `uniform sampler2D uH; uniform float uX0, uStep, uN, uR; varying vec2 vXY;
      float iso(float v, float w){ float d = abs(fract(v - 0.5) - 0.5) / max(fwidth(v), 1e-4); return 1.0 - min(d / w, 1.0); }
      void main(){
        vec2 uv = ((vXY - uX0) / uStep + 0.5) / uN;
        float h = texture2D(uH, uv).r;
        float minor = iso(h / 2.0, 1.0), major = iso(h / 10.0, 1.4);
        vec2 gq = abs(fract(vXY / 10.0 - 0.5) - 0.5) / max(fwidth(vXY / 10.0), vec2(1e-4));
        float grid = 1.0 - min(min(gq.x, gq.y), 1.0);
        float r = length(vXY) / uR;
        float fade = 1.0 - smoothstep(0.55, 1.0, r);
        vec3 col = vec3(0.0, 0.94, 1.0) * grid * 0.55 + vec3(1.0, 0.62, 0.0) * (minor * 0.45 + major);
        float a = clamp(grid * 0.08 + minor * 0.13 + major * 0.30, 0.0, 1.0) * fade;
        gl_FragColor = vec4(col, a);
      }`,
    transparent: true, depthWrite: false, side: THREE.DoubleSide,
  });
  const m = new THREE.Mesh(g, mat);
  m.position.set(0, 0, floorZ);
  m.renderOrder = -1;
  return m;
})();
scene.add(floor);

// ------------------------------------------------------- scenario layers
/* Every scenario object is declared in a study (D.studies, built from
 * build_viewer.py's LAYERS and the tools/viewer/studies/*.json manifests) as
 * {id, group, label, kind, data|shared, default_on, swatch?, badge?, prov?}.
 * kind picks the builder below; E01 uses BUILD with its original payload keys,
 * E02 uses BUILD_E02 with the payload in D.e02[layer.shared || layer.id].
 * The fine-grained appearance controls live in the "Visual" panel and are
 * applied to materials and visibility, not by rebuilding geometry. */
const BUILD = {
  mesh: (d) => ({ terrain: terrainMesh, tunnel: tunnelMesh }[d.data]),
  map: (d) => ({ excess: terrainOver }[d.data]),
  group: () => detectorGroup,
  lines: (d) => ({
    cone: coneGroup, north: northGroup,
    'muons.rock': rockLines, 'muons.sky': skyLines, 'muons.reco': recoGroup,
  }[d.data]),
  box: (d) => {
    const [cx, cy, cz] = d.data.center || [0, 0, 0];
    const [sx, sy, sz] = d.data.size || [1, 1, 1];
    const g = new THREE.LineSegments(
      new THREE.EdgesGeometry(new THREE.BoxGeometry(sx, sy, sz)),
      new THREE.LineBasicMaterial({ color: d.data.color || 0xffd166, transparent: true }));
    g.position.set(cx, cy, cz);
    return g;
  },
  floor: () => floor,
};

const STUDIES = D.studies || [];
const LAYERS = STUDIES.flatMap((s) => s.layers.map((d) => Object.assign(d, { study: s.id })));
const LAYER_BY_ID = Object.fromEntries(LAYERS.map((d) => [d.id, d]));
const STUDY_BY_ID = Object.fromEntries(STUDIES.map((s) => [s.id, s]));

// ---------------------------------------------------------- study prefs
const STUDY_KEY = 'megiddo.viewer.studies.v1';
const TOY_SEED = 20261205;
const T_MIN = 3600.0, T_MAX = 3600.0 * 87660.0;    // 1 h .. 10 yr
const STUD = {
  active: 'E01',
  E02: { sizes: [2.0, 1.5, 1.0, 0.7, 0.5, 0.3], L: 2.0, dir: 'true',
    proj: 'dome', sigma: 2, family: 'expected', T: 86400.0, u: 0.2792,
    toy: null, toySeed: TOY_SEED, toyN: 0, toyT: 0, toyL: 0, toySigma: 0 },
};
try {
  const saved = JSON.parse(localStorage.getItem(STUDY_KEY) || 'null');
  if (saved && typeof saved === 'object') {
    if (saved.active && STUDY_BY_ID[saved.active]) STUD.active = saved.active;
    const e = saved.E02 || {};
    ['L', 'sigma', 'T', 'u', 'toySeed', 'toyN'].forEach((k) => {
      if (typeof e[k] === 'number') STUD.E02[k] = e[k];
    });
    ['dir', 'proj', 'family'].forEach((k) => { if (e[k]) STUD.E02[k] = e[k]; });
    if (Array.isArray(e.sizes)) STUD.E02.sizes = e.sizes.slice();
  }
} catch (err) { /* defaults */ }
function saveStud() {
  try {
    const { toy, ...rest } = STUD.E02;           // the toy map is not persisted
    localStorage.setItem(STUDY_KEY, JSON.stringify({ active: STUD.active, E02: rest }));
  } catch (err) { /* ignore */ }
}
const selectedL = () => +STUD.E02.L;

// ------------------------------------------------------- E02 builders
function lineMat(colour, opacity) {
  return new THREE.LineBasicMaterial({ color: colour, transparent: true,
    opacity: opacity === undefined ? 0.85 : opacity, depthWrite: false });
}
function makeLabel(text, pos, colour, size) {
  const s = label(text, pos, size || 4, colour);
  s.userData.isLabel = true;
  return s;
}
function e02Box(d, p) {
  const g = new THREE.Group();
  const geo = new THREE.EdgesGeometry(new THREE.BoxGeometry(p.size[0], p.size[1], p.size[2]));
  const mat = p.dashed
    ? new THREE.LineDashedMaterial({ color: p.color, transparent: true, opacity: 0.85,
      dashSize: 0.35, gapSize: 0.28 })
    : lineMat(p.color, 0.9);
  const box = new THREE.LineSegments(geo, mat);
  if (p.dashed) box.computeLineDistances();
  box.rotation.z = -((p.rot_z_deg || 0) * DEG);
  box.position.set(p.center[0], p.center[1], p.center[2]);
  g.add(box);
  const L = p.size[0];
  const idx = [2, 1.5, 1, 0.7, 0.5, 0.3].indexOf(L);
  const ang = (20 + 60 * Math.max(0, idx)) * DEG;
  const off = 4.3;
  const lb = makeLabel(p.label + (p.dashed ? ' · PENDING' : ''),
    new THREE.Vector3(p.center[0] + Math.cos(ang) * off,
      p.center[1] + Math.sin(ang) * off, p.center[2] + L * 0.5 + 0.5),
    p.dashed ? '#93a4b3' : p.color, 3.2);
  g.add(lb);
  g.userData.size = L;
  return g;
}
function e02Disks(d, p) {
  const g = new THREE.Group();
  (p.rings || []).forEach((r, k) => {
    const pts = [];
    const n = 96;
    for (let i = 0; i <= n; i++) {
      const a = 2 * Math.PI * i / n;
      pts.push(new THREE.Vector3(r.r * Math.cos(a), r.r * Math.sin(a), 0));
    }
    const geo = new THREE.BufferGeometry().setFromPoints(pts);
    const mat = r.dashed
      ? new THREE.LineDashedMaterial({ color: r.color, dashSize: 0.25, gapSize: 0.2,
        transparent: true, opacity: 0.8 })
      : lineMat(r.color, 0.75);
    const ring = new THREE.Line(geo, mat);
    if (r.dashed) ring.computeLineDistances();
    ring.position.set(0, 0, r.z || 0);
    ring.userData.size = r.size || null;
    g.add(ring);
    const a = (r.angle_deg || 45) * DEG;
    const lr = r.label_r || r.r;
    g.add(makeLabel(r.label, new THREE.Vector3(lr * Math.cos(a),
      lr * Math.sin(a), (r.z || 0) + 0.28), r.color, 2.6));
  });
  return g;
}
function e02Cone(d, p) {
  const g = new THREE.Group();
  const th = p.theta_deg * DEG, h = p.height;
  const R = h * Math.tan(th);
  const pts = [];
  for (let i = 0; i <= 96; i++) {
    const a = 2 * Math.PI * i / 96;
    pts.push(new THREE.Vector3(R * Math.cos(a), R * Math.sin(a), h));
  }
  g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), lineMat(p.color, 0.8)));
  for (let k = 0; k < 8; k++) {
    const a = 2 * Math.PI * k / 8;
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([
      new THREE.Vector3(0, 0, p.apex[2]),
      new THREE.Vector3(R * Math.cos(a), R * Math.sin(a), h)]), lineMat(p.color, 0.35)));
  }
  g.add(makeLabel(p.label, new THREE.Vector3(R * 0.75, R * 0.75, h + 0.4), p.color, 3));
  return g;
}
function e02Points(d, p) {
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(f32(p.pos), 3));
  const mat = new THREE.PointsMaterial({ size: 7, sizeAttenuation: false, map: dotTex(),
    color: new THREE.Color(d.swatch || '#6fe3ff'), transparent: true, opacity: 0.95,
    depthWrite: false });
  return new THREE.Points(geo, mat);
}
function e02Muons(d) {
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(new Float32Array(0), 3));
  const l = new THREE.LineSegments(geo, lineMat(d.swatch || '#9fb4c8', 0.32));
  l.userData.muRole = d.id.replace('e02_mu_', '');
  return l;
}

// --------------------------------------------------- E02 skymap (tiles)
/* Δr / Z / r0 / occupancy / toy per (tx, ty) bin, drawn on a dome around the
 * detector or back-projected onto the horizontal plane at the void depth. */
const MAPDATA = { edges: [], n: 0, templates: {}, null: null };
{
  const src = D.e02 && D.e02.maps;
  if (src) {
    MAPDATA.edges = src.edges; MAPDATA.n = src.n; MAPDATA.depth_m = src.depth_m;
    const dec = (s) => f32(s);
    Object.keys(src.templates).forEach((tag) => {
      const t = src.templates[tag];
      MAPDATA.templates[tag] = { L: t.L, r0: dec(t.r0), dr: dec(t.dr),
        dr_exp: t.dr_exp ? dec(t.dr_exp) : dec(t.dr),
        err: dec(t.err), err_exp: t.err_exp ? dec(t.err_exp) : dec(t.err),
        nv: dec(t.nv) };
    });
    MAPDATA['null'] = { r0: dec(src['null'].r0), n: dec(src['null'].n) };
  }
}
const DIV_RAMP = [[-1, [0.10, 0.32, 0.95]], [-0.35, [0.16, 0.42, 0.95]],
  [0, [0.10, 0.16, 0.27]], [0.35, [0.75, 0.30, 0.08]], [1, [1.0, 0.36, 0.22]]];
const SEQ_RAMP = [[0, [0.04, 0.09, 0.14]], [0.35, [0.05, 0.45, 0.52]],
  [0.7, [0.55, 0.80, 0.36]], [1, [1.0, 0.85, 0.35]]];
function mapTagForL(L) {
  const tag = Object.keys(MAPDATA.templates).find((t) => MAPDATA.templates[t].L === L);
  return tag || null;
}
function mapStats(q) {
  const tag = mapTagForL(selectedL());
  const n = MAPDATA.n;
  const fam = STUD.E02.family === 'measured' ? 'measured' : 'expected';
  if (!n) return { values: null, unit: '', vmax: 1, ramp: 'div', tag: null, pending: true };
  if (q === 'dr' || q === 'z') {
    if (!tag) return { values: null, unit: q === 'dr' ? 'Hz' : 'σ', vmax: 1,
      ramp: 'div', tag: null, pending: true };
    const t = MAPDATA.templates[tag];
    const dr = fam === 'measured' ? t.dr : (t.dr_exp || t.dr);
    const err = fam === 'measured' ? t.err : (t.err_exp || t.err);
    if (q === 'dr') {
      const vmax = maxAbs(dr);
      return { values: dr, unit: 'Hz', vmax: Math.max(1e-6, vmax),
        ramp: 'div', tag, family: fam, pending: false, kind: 'dr' };
    }
    const v = new Float32Array(n * n);
    const s = STUD.E02.sigma / 100.0, T = STUD.E02.T;
    let vmax = 0;
    for (let i = 0; i < n * n; i++) {
      const b = t.r0[i] * T, sg = dr[i] * T, se = (err ? err[i] : 0) * T;
      const den = Math.sqrt(Math.max(b, 0) + sg * sg + (s * b) * (s * b) + se * se);
      v[i] = den > 0 ? sg / den : 0;
      vmax = Math.max(vmax, Math.abs(v[i]));
    }
    return { values: v, unit: 'σ at T', vmax: Math.max(1, Math.min(vmax, 40)),
      ramp: 'div', tag, family: fam, pending: false, kind: 'z' };
  }
  if (q === 'r0_null') {
    return { values: MAPDATA['null'].r0, unit: 'Hz', vmax: Math.max(1e-6, maxV(MAPDATA['null'].r0)),
      ramp: 'seq', tag: 'null', pending: false, kind: 'r0',
      source: MAPDATA['null'].source };
  }
  if (q === 'occ') {
    const v = new Float32Array(n * n);
    for (let i = 0; i < n * n; i++) v[i] = MAPDATA['null'].n[i] > 0 ? 1 : 0;
    return { values: v, unit: 'occupied', vmax: 1, ramp: 'seq', tag: 'null',
      pending: false, kind: 'occ', source: MAPDATA['null'].source };
  }
  // toy
  const toy = STUD.E02.toy;
  if (!toy) return { values: null, unit: 'σ toy', vmax: 3, ramp: 'div', tag: null,
    pending: true, kind: 'toy' };
  return { values: toy.values, unit: 'σ toy', vmax: Math.max(2.5, toy.vmax),
    ramp: 'div', tag, pending: false, kind: 'toy',
    family: toy.family || STUD.E02.family };
}
function maxAbs(a) { let m = 0; for (let i = 0; i < a.length; i++) m = Math.max(m, Math.abs(a[i])); return m; }
function maxV(a) { let m = 0; for (let i = 0; i < a.length; i++) m = Math.max(m, a[i]); return m; }
function robustMax(a) {
  const v = Array.from(a, Math.abs).filter((x) => x > 0).sort((x, y) => x - y);
  if (!v.length) return 0;
  const p = v[Math.min(v.length - 1, Math.floor(0.95 * v.length))];
  return Math.max(p, 1e-9);
}

function skymapGeometry(proj) {
  const e = MAPDATA.edges, n = MAPDATA.n, zv = MAPDATA.depth_m || 14.6;
  const pos = new Float32Array(n * n * 18);
  let k = 0;
  const corner = (tx, ty) => {
    if (proj === 'plane') return [tx * zv, ty * zv, zv];
    const inv = 1.0 / Math.sqrt(tx * tx + ty * ty + 1.0);
    const R = 18.0;
    return [tx * inv * R, ty * inv * R, inv * R];
  };
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      const a = corner(e[i], e[j]), b = corner(e[i + 1], e[j]);
      const c = corner(e[i + 1], e[j + 1]), d = corner(e[i], e[j + 1]);
      [a, b, c, a, c, d].forEach((p) => { pos[k++] = p[0]; pos[k++] = p[1]; pos[k++] = p[2]; });
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(pos.length), 3));
  g.setAttribute('aAlpha', new THREE.BufferAttribute(new Float32Array(n * n * 6), 1));
  g.computeBoundingSphere();
  return g;
}
function skymapMaterial(proj) {
  return new THREE.ShaderMaterial({
    uniforms: { uOpacity: { value: proj === 'dome' ? 0.78 : 0.86 } },
    vertexShader: `attribute vec3 color; attribute float aAlpha;
      varying vec3 vC; varying float vA;
      void main(){ vC = color; vA = aAlpha;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`,
    fragmentShader: `varying vec3 vC; varying float vA; uniform float uOpacity;
      void main(){ if (vA < 0.02) discard; gl_FragColor = vec4(vC, vA * uOpacity); }`,
    transparent: true, depthWrite: false, side: THREE.DoubleSide,
  });
}
function skymapGroup(d) {
  const g = new THREE.Group();
  const q = d.id === 'e02_map_dr' ? 'dr' : d.id === 'e02_map_z' ? 'z'
    : d.id === 'e02_map_null' ? 'r0_null' : d.id === 'e02_map_occ' ? 'occ' : 'toy';
  ['dome', 'plane'].forEach((proj) => {
    const geo = skymapGeometry(proj);
    const mat = skymapMaterial(proj);
    const m = new THREE.Mesh(geo, mat);
    m.userData.proj = proj;
    m.userData.q = q;
    m.renderOrder = 2;
    g.add(m);
  });
  g.userData.q = q;
  return g;
}
function colourMap(q, entry) {
  const st = mapStats(q);
  if (!st.values) return st;
  const ramp = st.ramp === 'seq' ? SEQ_RAMP : DIV_RAMP;
  const n = MAPDATA.n;
  const tag = mapTagForL(selectedL());
  const r0 = (MAPDATA.templates[tag] || {}).r0 || null;
  const validArr = (q === 'r0_null') ? MAPDATA['null'].r0
    : q === 'occ' ? MAPDATA['null'].n : r0;
  const cols = new Float32Array(n * n * 18);
  const alpha = new Float32Array(n * n * 6);
  for (let i = 0; i < n * n; i++) {
    let t = st.values[i] / st.vmax;
    if (st.ramp === 'div') t = Math.max(-1, Math.min(1, t));
    else t = Math.max(0, Math.min(1, t));
    const c = ramp === SEQ_RAMP ? rampSeq(t) : rampDiv(t);
    const valid = q === 'occ' ? st.values[i] > 0
      : q === 'dr' ? ((validArr && validArr[i] > 0) || Math.abs(st.values[i]) > 0)
        : (validArr ? validArr[i] > 0 : st.values[i] !== 0);
    for (let v = 0; v < 6; v++) {
      cols[18 * i + 3 * v] = c[0]; cols[18 * i + 3 * v + 1] = c[1]; cols[18 * i + 3 * v + 2] = c[2];
      alpha[6 * i + v] = valid ? 1 : 0;
    }
  }
  for (const m of entry) {
    m.geometry.attributes.color.array.set(cols);
    m.geometry.attributes.color.needsUpdate = true;
    if (m.geometry.attributes.aAlpha) {
      m.geometry.attributes.aAlpha.array.set(alpha);
      m.geometry.attributes.aAlpha.needsUpdate = true;
    }
  }
  return st;
}
function rampDiv(t) {
  const st = DIV_RAMP;
  for (let i = 1; i < st.length; i++) {
    if (t <= st[i][0]) {
      const a = st[i - 1], b = st[i];
      const f = (t - a[0]) / (b[0] - a[0] || 1);
      return lin3([a[1][0] + f * (b[1][0] - a[1][0]),
        a[1][1] + f * (b[1][1] - a[1][1]),
        a[1][2] + f * (b[1][2] - a[1][2])]);
    }
  }
  return lin3(st[st.length - 1][1]);
}
function rampSeq(t) {
  for (let i = 1; i < SEQ_RAMP.length; i++) {
    if (t <= SEQ_RAMP[i][0]) {
      const a = SEQ_RAMP[i - 1], b = SEQ_RAMP[i];
      const f = (t - a[0]) / (b[0] - a[0] || 1);
      return lin3([a[1][0] + f * (b[1][0] - a[1][0]), a[1][1] + f * (b[1][1] - a[1][1]),
        a[1][2] + f * (b[1][2] - a[1][2])]);
    }
  }
  return lin3(SEQ_RAMP[SEQ_RAMP.length - 1][1]);
}

const BUILD_E02 = {
  none: () => null,
  box: e02Box,
  disks: e02Disks,
  cone: e02Cone,
  points: e02Points,
  muons: e02Muons,
  skymap: skymapGroup,
  panel: () => null,
};

const state = {};
const LAYER_OBJ = {};
LAYERS.forEach((d) => {
  state[d.id] = !!d.default_on;
  if (d.pending) { LAYER_OBJ[d.id] = null; return; }
  let obj;
  if (d.study === 'E01') {
    const build = BUILD[d.kind];
    if (!build) throw new Error('unknown layer kind ' + d.kind);
    obj = build(d);
  } else {
    const build = BUILD_E02[d.kind];
    if (!build) throw new Error('unknown E02 layer kind ' + d.kind);
    obj = build(d, D.e02[d.shared || d.id]);
  }
  if (!obj) { LAYER_OBJ[d.id] = null; return; }
  LAYER_OBJ[d.id] = obj.isObject3D ? [obj] : obj;
  LAYER_OBJ[d.id].forEach((o) => { if (!o.parent) scene.add(o); });
});
/* Persisted visuals drive the layer defaults they correspond to. */
const LAYER_VIS = { floor: 'floor', tunnel: 'tunnelShow', cone: 'cone',
  north: 'north', muons: 'muonTrue', reco: 'muonReco', sky: 'muonSky' };
Object.keys(LAYER_VIS).forEach((id) => {
  if (LAYER_OBJ[id]) state[id] = !!VIS[LAYER_VIS[id]];
});

function layerSize(d) {
  const m = /e02_void_L([\d.]+)/.exec(d.id);
  return m ? +m[1] : null;
}
function isContext(d) { return d.study === 'E01' && d.group === 'Scene'; }
function layerAllowed(d) {
  if (d.study === 'E01') return isContext(d) || STUD.active === 'E01';
  return STUD.active === d.study;
}
function layerVisible(d) {
  if (!state[d.id] || d.pending) return false;
  if (!layerAllowed(d)) return false;
  const f = d.show_if || {};
  if (f.size_in === 'sizes' && layerSize(d) !== null) {
    return STUD.E02.sizes.includes(layerSize(d));
  }
  return true;
}

/* Mode + layer visibility.  applyLayers() handles the layer rows; the visual
 * mode then picks the terrain material (surface / X-ray / heat / colour by)
 * and the tunnel mode, and shows the wireframe overlay. */
let MODE = 'rock';
function applyModeVisibility() {
  const pts = MODE === 'points';
  terrainMesh.material = MODE === 'xray' ? terrainX
    : MODE === 'heat' ? terrainHeat
      : VIS.terrainColour === 'elevation' ? terrainElev
        : VIS.terrainColour === 'overburden' ? terrainOver : terrainMat;
  terrainMesh.visible = state.terrain && !pts;
  terrainPts.visible = state.terrain && pts;
  terrainWire.visible = state.terrain && !pts && VIS.terrainWire;
  tunnelMesh.material = VIS.tunnelMode === 'xray' ? tunnelX : tunnelMat;
  tunnelMesh.visible = state.tunnel && VIS.tunnelMode !== 'points';
  tunnelPts.visible = state.tunnel && VIS.tunnelMode === 'points';
  terrainBack.visible = MODE === 'rock' && state.terrain && anyClipOn();
  floor.visible = state.floor;
  envFace.visible = envLine.visible = VIS.env;
  barLayerGroups.forEach((g, l) => { g.visible = VIS.bars && !!VIS.barLayers[l]; });
  azArrow.visible = VIS.azArrow;
}
function applyLayers() {
  LAYERS.forEach((d) => {
    const objs = LAYER_OBJ[d.id];
    if (!objs) return;
    const on = layerVisible(d);
    objs.forEach((o) => {
      if (o.userData && o.userData.proj) {
        o.visible = on && o.userData.proj === STUD.E02.proj;
      } else if (o.isGroup && o.children.some((c) => c.userData.proj)) {
        o.visible = on;
        o.children.forEach((c) => {
          if (c.userData.proj) c.visible = c.userData.proj === STUD.E02.proj;
        });
      } else {
        o.visible = on;
      }
    });
  });
  applyModeVisibility();
  updateLegend();
  refreshMaps();
  updateDetectionPanel();
}

/* Paired muon layers: the payload follows the selected L and direction mode. */
function refreshMuonLayers() {
  const tag = Object.keys(D.e02 && D.e02.paired ? D.e02.paired : {})
    .find((t) => D.e02.paired[t].L === selectedL());
  LAYERS.forEach((d) => {
    if (!d.id.startsWith('e02_mu_') || d.pending) return;
    const objs = LAYER_OBJ[d.id];
    if (!objs) return;
    const obj = objs[0];
    const role = obj.userData.muRole;
    let pos = new Float32Array(0);
    if (tag && D.e02.paired[tag][role]) {
      const set = D.e02.paired[tag][role];
      pos = f32(set[STUD.E02.dir] || set.true);
    }
    obj.geometry.setAttribute('position', new THREE.BufferAttribute(pos, 3));
    obj.geometry.computeBoundingSphere();
    obj.visible = layerVisible(d);
  });
}

function refreshMaps() {
  LAYERS.forEach((d) => {
    if (d.study !== 'E02' || d.kind !== 'skymap' || d.pending) return;
    const objs = LAYER_OBJ[d.id];
    if (!objs) return;
    const entry = objs[0].children.filter((m) => m.isMesh);
    colourMap(objs[0].userData.q, entry);
  });
  updateMapLegend();
}


// ------------------------------------------------------------------- UI
function makeRow(d, nested, extra, prefix) {
  const line = document.createElement('div');
  line.className = 'rowline';
  const lab = document.createElement('label');
  lab.className = 'row' + (nested ? ' nest' : '');
  const cb = document.createElement('input');
  cb.type = 'checkbox';
  cb.id = 'ly-' + (prefix || '') + d.id;
  cb.checked = !!state[d.id];
  cb.disabled = !!d.pending;
  cb.addEventListener('change', () => {
    state[d.id] = cb.checked;
    syncVisFromLayers();
    applyLayers();
  });
  lab.appendChild(cb);
  const sw = document.createElement('span');
  sw.className = 'sw';
  sw.style.background = d.swatch || 'transparent';
  if (!d.swatch) sw.style.display = 'none';
  lab.appendChild(sw);
  const lb = document.createElement('span');
  lb.className = 'lb';
  lb.textContent = d.label;
  lab.appendChild(lb);
  line.appendChild(lab);
  if (extra) line.appendChild(extra);
  if (d.badge) {
    const b = document.createElement('span');
    b.className = 'stbadge st-' + d.badge.toLowerCase();
    b.textContent = d.badge;
    line.appendChild(b);
  }
  line.title = provenance(d);
  return line;
}
function provenance(d) {
  const p = d.prov || {};
  const parts = [d.label];
  if (p.source) parts.push('source: ' + p.source);
  if (p.run) parts.push('run: ' + p.run);
  if (p.n_events) parts.push('N events: ' + fmtInt(p.n_events));
  if (p.exposure_s) parts.push('exposure: ' + fmtT(p.exposure_s));
  if (d.pending) parts.push('PENDING: ' + (d.missing || []).join(', '));
  return parts.join('\n');
}
function buildRows() {
  const wrap = { Scene: $('rows-scene'), Data: $('rows-data') };
  LAYERS.filter((d) => d.study === 'E01' && !d.parent).forEach((d) => {
    const host = wrap[d.group];
    if (!host) return;
    host.appendChild(makeRow(d, false));
  });
}

// ------------------------------------------------------------ studies panel
const E02_CONTEXT = ['terrain', 'tunnel', 'detector', 'cone', 'north', 'floor'];
function buildStudiesPanel() {
  const host = $('study-sel');
  if (!host) return;
  STUDIES.forEach((s) => {
    const b = document.createElement('button');
    b.dataset.study = s.id;
    b.textContent = s.label;
    b.addEventListener('click', () => setStudy(s.id));
    host.appendChild(b);
  });
  const pane = $('pane-E02');
  if (!pane) return;
  const ctx = document.createElement('div');
  ctx.className = 'vgroup';
  const h = document.createElement('button');
  h.type = 'button';
  h.className = 'vgroup-head';
  h.innerHTML = '<span class="gcaret">▾</span><span>Scene context</span>';
  const body = document.createElement('div');
  body.className = 'vgroup-body open';
  E02_CONTEXT.forEach((id) => {
    const d = LAYER_BY_ID[id];
    if (d) body.appendChild(makeRow(d, true, null, 'e02-'));
  });
  h.addEventListener('click', () => {
    body.classList.toggle('open');
    h.querySelector('.gcaret').textContent = body.classList.contains('open') ? '▾' : '▸';
  });
  ctx.append(h, body);
  pane.appendChild(ctx);
  buildStudyControls(pane);
  buildStudyGroups(pane);
  buildExposure(pane);
  syncStudyUi();
}
function buildStudyControls(pane) {
  const st = STUDY_BY_ID.E02;
  if (!st) return;
  const box = document.createElement('div');
  box.id = 'e02-controls';
  (st.controls || []).forEach((c) => {
    if (c.type === 'multi') {
      const row = document.createElement('div');
      row.className = 'row small';
      row.innerHTML = '<span class="lb">' + c.label + '</span>';
      box.appendChild(row);
      const wrap = document.createElement('div');
      wrap.className = 'sizes';
      c.options.forEach((v) => {
        const lab = document.createElement('label');
        lab.className = 'row small';
        const cb = document.createElement('input');
        cb.type = 'checkbox';
        cb.dataset.size = v;
        cb.checked = STUD.E02.sizes.includes(v);
        cb.addEventListener('change', () => {
          STUD.E02.sizes = [...box.querySelectorAll('input[data-size]')]
            .filter((x) => x.checked).map((x) => +x.dataset.size);
          saveStud(); applyLayers();
        });
        const s = document.createElement('span');
        s.className = 'lb';
        s.textContent = v.toFixed(1);
        lab.append(cb, s);
        wrap.appendChild(lab);
      });
      box.appendChild(wrap);
    } else if (c.type === 'select') {
      const row = document.createElement('div');
      row.className = 'vrow small';
      const s = document.createElement('span');
      s.className = 'lb';
      s.textContent = c.label;
      const sel = document.createElement('select');
      sel.id = 'study-' + c.id;
      c.options.forEach((v) => {
        const o = document.createElement('option');
        o.value = v;
        o.textContent = c.unit === 'm' ? (+v).toFixed(1) + ' m'
          : c.unit === '%' ? v + ' %' : v;
        sel.appendChild(o);
      });
      sel.value = String(STUD.E02[c.id]);
      sel.addEventListener('change', () => setStudyControl(c.id, sel.value));
      row.append(s, sel);
      box.appendChild(row);
    }
  });
  const ls = document.createElement('div');
  ls.className = 'fnote';
  ls.id = 'e02-Lstatus';
  box.appendChild(ls);
  pane.appendChild(box);
}
function buildStudyGroups(pane) {
  const st = STUDY_BY_ID.E02;
  if (!st) return;
  const groups = [];
  st.layers.forEach((d) => {
    let g = groups.find((x) => x.name === d.group);
    if (!g) { g = { name: d.group, layers: [] }; groups.push(g); }
    g.layers.push(d);
  });
  groups.forEach((g) => {
    const vg = document.createElement('div');
    vg.className = 'vgroup';
    const h = document.createElement('button');
    h.type = 'button';
    h.className = 'vgroup-head';
    const open = ['Voids', 'Generator', 'Paired muons', 'Excess map'].includes(g.name);
    h.innerHTML = '<span class="gcaret">' + (open ? '▾' : '▸') + '</span><span>' + g.name + '</span>';
    const body = document.createElement('div');
    body.className = 'vgroup-body' + (open ? ' open' : '');
    h.addEventListener('click', () => {
      body.classList.toggle('open');
      h.querySelector('.gcaret').textContent = body.classList.contains('open') ? '▾' : '▸';
    });
    g.layers.forEach((d) => {
      const note = document.createElement('span');
      note.className = 'val';
      if (d.pending) note.textContent = 'no data';
      body.appendChild(makeRow(d, true, note));
    });
    vg.append(h, body);
    pane.appendChild(vg);
  });
}
function buildExposure(pane) {
  const box = document.createElement('div');
  box.id = 'e02-exposure';
  box.innerHTML =
    '<div class="row small"><span class="lb">exposure T</span>' +
    '<span class="val" id="T-val">1.0 d</span></div>' +
    '<input type="range" id="study-T" min="0" max="1" step="0.001" value="' +
    STUD.E02.u.toFixed(4) + '">' +
    '<div class="fnote" id="T-z">expected Z at T</div>' +
    '<button id="toy-run" class="vreset">Pseudo-experiment: one Poisson toy</button>' +
    '<div class="fnote" id="toy-info">toy from simulated template · seeded</div>';
  pane.appendChild(box);
  $('study-T').addEventListener('input', (e) => setExposureU(+e.target.value));
  $('toy-run').addEventListener('click', () => drawToy());
}
function setStudy(id) {
  if (!STUDY_BY_ID[id]) return;
  STUD.active = id;
  saveStud();
  syncStudyUi();
  applyLayers();
}
function setStudyControl(key, value) {
  const v = (key === 'L' || key === 'sigma') ? +value : value;
  if (key === 'L' && !STUD.E02.sizes.includes(v)) {
    STUD.E02.sizes.push(v);
  }
  STUD.E02[key] = v;
  saveStud();
  refreshMuonLayers();
  applyLayers();
  syncStudyUi();
}
function setExposureU(u) {
  STUD.E02.u = Math.max(0, Math.min(1, +u));
  STUD.E02.T = T_MIN * Math.pow(T_MAX / T_MIN, STUD.E02.u);
  saveStud();
  updateExposureUi();
  refreshMaps();
}
function setExposure(T) {
  const u = Math.log(+T / T_MIN) / Math.log(T_MAX / T_MIN);
  setExposureU(u);
  $('study-T').value = STUD.E02.u;
}
function syncStudyUi() {
  document.querySelectorAll('[data-study]').forEach((b) =>
    b.classList.toggle('on', b.dataset.study === STUD.active));
  const e1 = $('pane-E01'), e2 = $('pane-E02');
  if (e1) e1.classList.toggle('hidden', STUD.active !== 'E01');
  if (e2) e2.classList.toggle('hidden', STUD.active !== 'E02');
  const note = $('study-note');
  const st = STUDY_BY_ID[STUD.active];
  if (note && st) {
    note.innerHTML = st.note + ' ' + badgeHtml(st.badge);
  }
  ['L', 'dir', 'proj', 'sigma', 'family'].forEach((k) => {
    const el = $('study-' + k);
    if (el) el.value = String(STUD.E02[k]);
  });
  updateExposureUi();
  document.querySelectorAll('#pane-E02 input[data-size]').forEach((cb) => {
    cb.checked = STUD.E02.sizes.includes(+cb.dataset.size);
  });
  const ls = $('e02-Lstatus');
  if (ls) {
    const L = selectedL();
    const fam = STUD.E02.family === 'measured' ? 'measured' : 'expected';
    ls.innerHTML = 'L ' + L.toFixed(1) + ' m · ' + fam + ' template: ' +
      (fam === 'measured'
        ? 'final paired run; MC-limited ' + badgeHtml('MC-LIMITED')
        : 'physics expectation, the claim family ' + badgeHtml('VALID')) +
      ' · E02 location only';
  }
}
function updateExposureUi() {
  const el = $('T-val');
  if (el) el.textContent = fmtT(STUD.E02.T);
  const z = $('T-z');
  if (!z) return;
  const c = D.capability;
  if (!c) { z.textContent = 'no analysis payload'; return; }
  const fam = STUD.E02.family === 'measured' ? 'measured' : 'expected';
  const rows = c.sizes.map((L) => {
    const zz = zAt(L, STUD.E02.T);
    return 'L ' + (+L).toFixed(1) + ' m: Z = ' + (zz === null ? '—' : zz.toFixed(2));
  });
  z.innerHTML = rows.join(' · ') + ' <span class="dim">(σ = ' +
    STUD.E02.sigma + '% · ' + fam + ')</span> ' +
    badgeHtml(fam === 'measured' ? 'MC-LIMITED' : 'VALID');
}
function zAt(L, T) {
  const c = D.capability;
  if (!c) return null;
  const fam = STUD.E02.family === 'measured' ? 'measured' : 'expected';
  const key = String(STUD.E02.sigma / 100);
  const row = ((c.curves[String(+L)] || {})[fam] || {})[key];
  if (!row) return null;
  const lt = Math.log(T);
  if (lt <= Math.log(row.T[0])) return row.Z[0];
  for (let i = 1; i < row.T.length; i++) {
    if (lt <= Math.log(row.T[i])) {
      const w = (lt - Math.log(row.T[i - 1])) / (Math.log(row.T[i]) - Math.log(row.T[i - 1]));
      return row.Z[i - 1] + w * (row.Z[i] - row.Z[i - 1]);
    }
  }
  return row.Z[row.Z.length - 1];
}
function fmtT(sec) {
  const s = +sec;
  if (!Number.isFinite(s)) return '—';
  if (s < 120) return s.toFixed(0) + ' s';
  if (s < 3600) return (s / 60).toFixed(1) + ' min';
  if (s < 172800) return (s / 3600).toFixed(1) + ' h';
  if (s < 3.156e7) return (s / 86400).toFixed(1) + ' d';
  return (s / 3.156e7).toFixed(2) + ' yr';
}

// ------------------------------------------------------ pseudo-experiment
function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
function poisson(rng, mean) {
  if (mean <= 0) return 0;
  if (mean > 40) {
    const u1 = Math.max(rng(), 1e-12), u2 = rng();
    const z = Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
    return Math.max(0, Math.round(mean + Math.sqrt(mean) * z));
  }
  const L = Math.exp(-mean);
  let k = 0, p = 1;
  do { k++; p *= rng(); } while (p > L);
  return k - 1;
}
function drawToy(seed) {
  const tag = mapTagForL(selectedL());
  const info = $('toy-info');
  if (!tag) {
    if (info) info.textContent = 'no template for L = ' + selectedL().toFixed(1) +
      ' m (pending)';
    return null;
  }
  const t = MAPDATA.templates[tag];
  const n = MAPDATA.n;
  const s = STUD.E02.sigma / 100, T = STUD.E02.T;
  const fam = STUD.E02.family === 'measured' ? 'measured' : 'expected';
  const dr = fam === 'measured' ? t.dr : (t.dr_exp || t.dr);
  const err = fam === 'measured' ? t.err : (t.err_exp || t.err);
  const seed0 = seed === undefined ? (STUD.E02.toySeed + STUD.E02.toyN * 7919) : seed;
  const rng = mulberry32(seed0);
  const vals = new Float32Array(n * n);
  let vmax = 0, ntot = 0, btot = 0, stot = 0, nout = 0;
  const absz = [];
  for (let i = 0; i < n * n; i++) {
    const b = t.r0[i] * T, sig = dr[i] * T, se = (err ? err[i] : 0) * T;
    if (b <= 0 && sig <= 0) { vals[i] = 0; continue; }
    const k = poisson(rng, Math.max(0, b + sig));
    const den = Math.sqrt(Math.max(b, 0) + (s * b) * (s * b) + se * se);
    const z = den > 0 ? (k - b) / den : 0;
    vals[i] = Math.max(-8, Math.min(8, z));
    absz.push(Math.abs(vals[i]));
    vmax = Math.max(vmax, Math.abs(vals[i]));
    ntot += k; btot += b; stot += sig;
    if (Math.abs(z) > 3) nout++;
  }
  absz.sort((a, b) => a - b);
  const vscale = Math.max(3, Math.min(8, absz.length
    ? absz[Math.floor(0.7 * absz.length)] : 3));
  STUD.E02.toyN += 1;
  STUD.E02.toy = { values: vals, vmax: vscale, seed: seed0, n: ntot,
    bsum: btot, ssum: stot, n3: nout, T, L: selectedL(), sigma: STUD.E02.sigma,
    family: fam };
  // the toy replaces the smooth template map so the two do not overlap
  ['e02_map_dr', 'e02_map_z'].forEach((id) => {
    state[id] = false;
    const cb = $('ly-' + id);
    if (cb) cb.checked = false;
  });
  state.e02_toy = true;
  const cb = $('ly-e02_toy');
  if (cb) cb.checked = true;
  saveStud();
  applyLayers();
  if (info) {
    info.innerHTML = 'toy from ' + fam + ' template · seed ' + seed0 + ' · T ' +
      fmtT(T) + ' · L ' + selectedL().toFixed(1) + ' m · ' +
      fmtInt(ntot) + ' counts (exp ' + fmtInt(btot) + ') · ' +
      nout + ' bins > 3σ' + (fam === 'measured' ? ' · ' +
      badgeHtml('MC-LIMITED') : ' ' + badgeHtml('VALID'));
  }
  return { seed: seed0, n: ntot, bsum: btot, ssum: stot, n3: nout, vmax, family: fam };
}


const PRESETS = [
  ['overview', 'Overview'], ['top', 'Top'], ['along', 'Up axis'],
  ['tunnel', 'Tunnel'], ['detector', 'Detector'], ['void', 'Void'],
  ['reset', 'Reset'], ['plan', 'Plan'], ['side', 'Side'], ['pov', 'POV'],
];
const V = (x, y, z) => new THREE.Vector3(x, y, z);
function narrowFov(fov) {
  return (window.innerWidth / window.innerHeight < 0.8) ? (fov || 45) * 1.35 : (fov || 45);
}
function applyView(pos, target, fov) {
  camera.up.copy(ZUP);
  camera.fov = narrowFov(fov);
  camera.updateProjectionMatrix();
  camera.position.copy(pos);
  controls.target.copy(target);
  controls.update();
}
const views = {
  overview: () => applyView(V(155, -180, 138), V(0, 0, 7)),
  top: () => applyView(V(0, -0.6, 330), V(0, 0, 0)),
  along: () => applyView(U.clone().multiplyScalar(-0.9).setZ(0.9), U.clone().multiplyScalar(40).setZ(14)),
  tunnel: () => applyView(V(-38, -42, 45), V(8, 4, 0)),
  detector: () => applyView(U.clone().multiplyScalar(0.95).addScaledVector(SX, 0.8).setZ(0.33), V(0, 0, 0.03)),
  void: () => applyView(V(20, -27, 25), V(0, 0, 14.4)),
  reset: () => applyView(V(155, -180, 138), V(0, 0, 7)),
  plan: () => {
    const c = ug.boundingBox.getCenter(new THREE.Vector3());
    applyView(V(c.x, c.y - 0.25, 115), V(c.x, c.y, 0));
  },
  side: () => applyView(SX.clone().multiplyScalar(310).setZ(10), V(0, 0, 10)),
  pov: () => applyView(V(0, 0, HZ + 0.12), V(0, 0, HZ + 0.12).addScaledVector(U, 4).add(V(0, 0, 12)), 75),
};
function setPreset(name) {
  CLIP_KEYS.forEach((k) => setClip(k, false));
  if (views[name]) views[name]();
  document.querySelectorAll('[data-preset]').forEach((b) => b.classList.toggle('on', b.dataset.preset === name));
  VIS.fov = camera.fov; saveVis(); syncVisualUi();
}

function buildPresets() {
  const host = $('presets');
  PRESETS.forEach(([id, text]) => {
    const b = document.createElement('button');
    b.dataset.preset = id;
    b.textContent = text;
    b.addEventListener('click', () => setPreset(id));
    host.appendChild(b);
  });
}

function buildClips() {
  const host = $('clips');
  const MIN = { x: -250, y: -250, z: -20 }, MAX = { x: 250, y: 250, z: 45 };
  CLIP_KEYS.forEach((k) => {
    const row = document.createElement('div');
    row.className = 'clip';
    const head = document.createElement('div');
    head.className = 'row';
    const cb = document.createElement('input');
    cb.type = 'checkbox';
    cb.className = 'clip-on';
    cb.dataset.plane = k;
    const nm = document.createElement('span');
    nm.textContent = { x: 'X east', y: 'Y north', z: 'Z up' }[k];
    const num = document.createElement('input');
    num.type = 'number';
    num.className = 'clip-num';
    num.dataset.plane = k;
    num.step = '0.01';
    const flip = document.createElement('button');
    flip.className = 'flip';
    flip.dataset.flip = k;
    flip.textContent = '⇄';
    flip.title = 'flip kept side';
    head.append(cb, nm, num, flip);
    const rng = document.createElement('input');
    rng.type = 'range';
    rng.className = 'clip-off';
    rng.dataset.plane = k;
    rng.min = MIN[k]; rng.max = MAX[k]; rng.step = 0.25;
    cb.addEventListener('change', () => setClip(k, cb.checked));
    rng.addEventListener('input', () => setClip(k, null, +rng.value));
    num.addEventListener('change', () => { if (Number.isFinite(+num.value)) setClip(k, true, +num.value); });
    flip.addEventListener('click', () => setClip(k, null, null, !clipState[k].flip));
    row.append(head, rng);
    host.appendChild(row);
    clipState[k].cb = cb; clipState[k].num = num; clipState[k].rng = rng;
  });
  CLIP_KEYS.forEach(syncClipUi);
}
function syncClipUi(k) {
  const st = clipState[k];
  if (st.cb) st.cb.checked = st.on;
  if (st.rng) st.rng.value = st.off;
  if (st.num && document.activeElement !== st.num) st.num.value = st.off.toFixed(2);
}
function setClip(k, on, off, flip) {
  const st = clipState[k];
  if (!st) return;
  if (on !== undefined && on !== null) st.on = !!on;
  if (off !== undefined && off !== null) st.off = +off;
  if (flip !== undefined && flip !== null) st.flip = !!flip;
  syncClipUi(k);
  updateClips();
}
function updateClips() {
  const before = activeClips.length;
  activeClips.length = 0;
  CLIP_KEYS.forEach((k) => {
    const st = clipState[k], pl = clipPlanes[k];
    if (!st.on) return;
    const n = clipBase[k].clone().multiplyScalar(st.flip ? -1 : 1);
    pl.normal.copy(n);
    pl.constant = st.flip ? st.off : -st.off;
    activeClips.push(pl);
  });
  if (activeClips.length !== before) clippedMats.forEach((m) => { m.needsUpdate = true; });
  applyLayers();
}

// ------------------------------------------------------------- opacities
function setTerrainOpacity(v) {
  const t = Math.max(0.05, Math.min(1, +v));
  VIS.terrainOpacity = t; saveVis();
  $('terrain-op').value = t;
  $('terrain-op-val').textContent = t.toFixed(2);
  terrainMat.opacity = t;
  const tr = t < 0.999, dw = t > 0.985;
  if (terrainMat.transparent !== tr) { terrainMat.transparent = tr; terrainMat.needsUpdate = true; }
  if (terrainMat.depthWrite !== dw) { terrainMat.depthWrite = dw; terrainMat.needsUpdate = true; }
  terrainOver.uniforms.uOpacity.value = 0.35 + 0.65 * t;
  terrainElev.uniforms.uOpacity.value = 0.35 + 0.65 * t;
  terrainHeat.uniforms.uOpacity.value = 0.45 + 0.55 * t;
  terrainX.uniforms.uOpacity.value = 0.08 + 0.55 * t;
  ptMat.uniforms.uOpacity.value = 0.35 + 0.65 * t;
  syncVisualUi();
}

// ------------------------------------------------------- modes + options
const MODE_LABEL = { rock: 'LiDAR rock surface', xray: 'X-ray cavern shell',
  heat: 'opacity heatmap', points: 'mesh-vertex point cloud' };
function setMode(m) {
  if (!MODE_LABEL[m]) return;
  MODE = m;
  VIS.mode = m; saveVis();
  document.querySelectorAll('[data-mode]').forEach((b) => b.classList.toggle('on', b.dataset.mode === m));
  $('heatopts').style.display = m === 'heat' ? 'block' : 'none';
  $('pointopts').style.display = m === 'points' ? 'block' : 'none';
  $('xrayopts').style.display = m === 'xray' ? 'block' : 'none';
  applyModeVisibility();
  updateLegend();
  syncVisualUi();
}
function setHeatVar(v) {
  HEAT.var = v === 'elev' ? 'elev' : 'opacity';
  const u = HEAT.var === 'elev' ? 1 : 0;
  terrainHeat.uniforms.uVar.value = u;
  tunnelHeat.uniforms.uVar.value = u;
  const r = document.querySelector('input[name="heatvar"][value="' + HEAT.var + '"]');
  if (r) r.checked = true;
  updateLegend();
}
function setPointSize(v) {
  PT.size = Math.max(1, Math.min(9, +v));
  ptMat.uniforms.uSize.value = PT.size;
  tunnelPtMat.uniforms.uSize.value = PT.size;
  $('pt-size').value = PT.size;
  $('pt-size-val').textContent = PT.size.toFixed(1);
}
function setPointColour(v) {
  PT.by = v === 'over' ? 'over' : 'elev';
  const r = document.querySelector('input[name="ptvar"][value="' + PT.by + '"]');
  if (r) r.checked = true;
  refreshPointColours();
  updateLegend();
}
function setPointDepth(on) {
  PT.depth = !!on;
  ptMat.uniforms.uDepth.value = PT.depth ? 1 : 0;
  tunnelPtMat.uniforms.uDepth.value = PT.depth ? 1 : 0;
  $('pt-depth').checked = PT.depth;
}
function setXray(v) {
  const s = Math.max(0.15, Math.min(2.5, +v));
  terrainX.uniforms.uRim.value = s;
  tunnelX.uniforms.uRim.value = s;
  $('xray-s').value = s;
  $('xray-val').textContent = s.toFixed(2);
}
function setEffects(on) {
  // backward-compatible convenience: bloom + fog + vignette + contour floor.
  VIS.bloom = VIS.fog = VIS.vignette = VIS.floor = !!on;
  saveVis();
  applyVisual();
}

// ---------------------------------------------------- visual state apply
function applyBackgroundFogTone() {
  const c = bgHex();
  scene.background.setHex(c);
  fog.color.setHex(c);
  scene.fog = VIS.fog ? fog : null;
  const tone = VIS.tone === 'aces' ? THREE.ACESFilmicToneMapping : THREE.NoToneMapping;
  renderer.toneMapping = tone;
  renderer.toneMappingExposure = VIS.exposure;
  compMat.uniforms.uExposure.value = VIS.exposure;
  compMat.uniforms.uTone.value = VIS.tone === 'aces' ? 1 : 0;
  compMat.uniforms.uVig.value = VIS.vignette ? VIS.vignetteStrength : 0;
}
function updateIsoLevels() {
  const arr = heatUniforms.uIso.value;
  for (let i = 0; i < 6; i++) arr[i] = -1;
  const step = Math.max(10, Math.round(VIS.heatIsoStep));
  let n = 0;
  for (let v = step; v <= HEAT.opMax + 1e-9 && n < 6; v += step) {
    arr[n++] = (Math.log(v) - Math.log(HEAT.opMin)) /
      (Math.log(HEAT.opMax) - Math.log(HEAT.opMin));
  }
  heatUniforms.uIsoN.value = n;
}
function applyTerrainVisual() {
  const flat = VIS.terrainShading === 'flat';
  if (terrainMat.flatShading !== flat) {
    terrainMat.flatShading = flat;
    terrainMat.needsUpdate = true;
  }
  const fl = flat ? 1 : 0;
  [terrainHeat, terrainOver, terrainElev].forEach((m) => { m.uniforms.uFlat.value = fl; });
  updateIsoLevels();
  terrainHeat.uniforms.uIsoOn.value = VIS.heatIso ? 1 : 0;
  tunnelHeat.uniforms.uIsoOn.value = VIS.heatIso ? 1 : 0;
  terrainWire.material.opacity = 0.055 + 0.11 * VIS.terrainOpacity;
  applyModeVisibility();
}
function applyTunnelVisual() {
  tunnelMat.opacity = VIS.tunnelOpacity;
  tunnelMat.color.set(VIS.tunnelColour);
  tunnelX.uniforms.uColor.value.set(VIS.tunnelColour);
  tunnelX.uniforms.uOpacity.value = 0.08 + 0.55 * VIS.tunnelOpacity;
  tunnelPtMat.uniforms.uOpacity.value = 0.35 + 0.65 * VIS.tunnelOpacity;
  applyModeVisibility();
}
function applyDetectorVisual() {
  envFace.visible = envLine.visible = VIS.env;
  barLayerGroups.forEach((g, l) => {
    g.visible = VIS.bars && !!VIS.barLayers[l];
    const c = VIS.barColour === 'single' ? 0x9fe8ff : LAYER_COLOURS[l];
    g.children.forEach((ch) => {
      if (ch.isMesh) {
        ch.material.color.setHex(c);
        ch.material.emissive.setHex(c);
      }
    });
  });
  azArrow.visible = VIS.azArrow;
}
function applyMuonVisual() {
  rockLines.userData.colourMuons();
  skyLines.userData.colourMuons();
  rockLines.material.opacity = VIS.muonOpacity;
  skyLines.material.opacity = 0.85 * VIS.muonOpacity;
  recoLines.material.opacity = Math.min(1, 0.25 + VIS.muonOpacity);
  trueLines.material.opacity = Math.min(0.8, 0.10 + 0.8 * VIS.muonOpacity);
  const mx = Math.max(1, Math.round(VIS.muonMax));
  rockLines.geometry.setDrawRange(0,
    Math.min(rockLines.userData.meta.n, mx) * 2);
  skyLines.geometry.setDrawRange(0,
    Math.min(skyLines.userData.meta.n, mx) * 2);
}
function applyOverlayVisual() {
  document.body.classList.toggle('no-tel', !VIS.telemetry);
  document.body.classList.toggle('no-badge', !VIS.badge);
  $('scale').style.display = VIS.scale ? '' : 'none';
  axesGizmo.visible = VIS.axes;
  if (!VIS.probe) hideProbe();
  updateLegend();
}
function applyCameraVisual() {
  controls.autoRotate = VIS.autoRotate;
  controls.autoRotateSpeed = VIS.autoRotateSpeed;
  controls.enableDamping = VIS.damping;
  const f = Math.max(15, Math.min(110, +VIS.fov));
  if (Math.abs(camera.fov - f) > 1e-6) {
    camera.fov = f;
    camera.updateProjectionMatrix();
  }
}
function applyVisual() {
  applyBackgroundFogTone();
  applyTerrainVisual();
  setTerrainOpacity(VIS.terrainOpacity);
  applyTunnelVisual();
  applyDetectorVisual();
  applyMuonVisual();
  applyOverlayVisual();
  applyCameraVisual();
  syncVisToLayers();
  applyLayers();
  updateLegend();
}
const VIS_UI = [];
let VIS_BUILT = false;
function regVis(el, key, kind, valEl, fmtFn) {
  VIS_UI.push({ el, key, kind, valEl, fmt: fmtFn });
}
function syncVisualUi() {
  if (!VIS_BUILT) return;
  VIS_UI.forEach((c) => {
    if (c.kind === 'check') c.el.checked = !!VIS[c.key];
    else if (c.kind === 'bar') c.el.checked = !!VIS.barLayers[c.idx];
    else if (c.kind === 'range') {
      c.el.value = VIS[c.key];
      if (c.valEl) c.valEl.textContent = c.fmt ? c.fmt(VIS[c.key]) : VIS[c.key];
    } else c.el.value = VIS[c.key];
  });
  const mt = $('v-terrainMode');
  if (mt) mt.value = MODE;
  const fl = $('v-flux');
  if (fl) fl.checked = !!FLUX.on;
  const sp = $('v-fluxSpeed');
  if (sp) sp.value = FLUX.speed;
  const spv = $('v-fluxSpeed-val');
  if (spv) spv.textContent = '×' + fmtInt(FLUX.speed);
  const fov = $('v-fov');
  if (fov) {
    fov.value = camera.fov.toFixed(0);
    $('v-fov-val').textContent = camera.fov.toFixed(0) + '°';
  }
}
function syncVisFromLayers() {
  Object.keys(LAYER_VIS).forEach((id) => {
    if (id in state) VIS[LAYER_VIS[id]] = !!state[id];
  });
  saveVis();
  syncVisualUi();
}
function syncVisToLayers() {
  Object.keys(LAYER_VIS).forEach((id) => {
    if (!(id in state)) return;
    state[id] = !!VIS[LAYER_VIS[id]];
    const cb = $('ly-' + id);
    if (cb) cb.checked = state[id];
    const cb2 = $('ly-e02-' + id);
    if (cb2) cb2.checked = state[id];
  });
  saveVis();
}
function setVis(key, value) {
  VIS[key] = value;
  saveVis();
  if (key === 'flux') setFlux(value);
  else if (key === 'fluxSpeed') setFluxSpeed(value);
  else if (key === 'mode') setMode(value);
  else if (key === 'fov') {
    camera.fov = Math.max(15, Math.min(110, +value));
    camera.updateProjectionMatrix();
  } else applyVisual();
  syncVisualUi();
}

// ------------------------------------------------------- visual presets
const VIS_PRESETS = {
  presentation: {
    bloom: true, bloomStrength: 0.42, fog: true, fogDensity: 0.85,
    vignette: true, vignetteStrength: 0.42, tone: 'aces', exposure: 1.05,
    background: 'void', floor: true, terrainOpacity: 0.58, terrainWire: false,
    mode: 'rock',
    terrainShading: 'smooth', terrainColour: 'none', heatIso: true,
    tunnelShow: true, tunnelMode: 'surface', tunnelOpacity: 0.60,
    env: true, bars: true, barLayers: [true, true, true, true], barColour: 'layer',
    cone: true, azArrow: false, muonTrue: true, muonReco: true, muonSky: false,
    muonColour: 'category', muonOpacity: 0.45, muonMax: 400, trailLen: 1.0,
    north: true, scale: true, axes: false, probe: true,
    legend: false, telemetry: false, badge: false, fov: 45, autoRotate: false,
    autoRotateSpeed: 1.0, damping: true,
  },
  analysis: {
    bloom: false, fog: false, vignette: false, tone: 'none', exposure: 1.0,
    background: 'black', floor: true, terrainOpacity: 1.0, terrainWire: false,
    mode: 'rock',
    terrainShading: 'flat', terrainColour: 'none', heatIso: true,
    tunnelShow: true, tunnelMode: 'surface', tunnelOpacity: 0.70,
    env: true, bars: true, barLayers: [true, true, true, true], barColour: 'layer',
    cone: true, azArrow: true, muonTrue: true, muonReco: true, muonSky: false,
    muonColour: 'category', muonOpacity: 0.55, muonMax: 400, trailLen: 1.0,
    north: true, scale: true, axes: true, probe: true,
    legend: true, telemetry: true, badge: true, fov: 45, autoRotate: false,
    autoRotateSpeed: 1.0, damping: true,
  },
  print: {
    bloom: false, fog: false, vignette: false, tone: 'none', exposure: 1.0,
    background: 'grey', floor: true, terrainOpacity: 1.0, terrainWire: false,
    mode: 'rock',
    terrainShading: 'smooth', terrainColour: 'none', heatIso: true,
    tunnelShow: true, tunnelMode: 'surface', tunnelOpacity: 0.80,
    env: true, bars: true, barLayers: [true, true, true, true], barColour: 'layer',
    cone: false, azArrow: false, muonTrue: true, muonReco: false, muonSky: false,
    muonColour: 'zenith', muonOpacity: 0.75, muonMax: 400, trailLen: 1.0,
    north: true, scale: true, axes: false, probe: true,
    legend: false, telemetry: false, badge: false, fov: 45, autoRotate: false,
    autoRotateSpeed: 1.0, damping: true,
  },
};
function applyVisualPreset(name) {
  const p = VIS_PRESETS[name];
  if (!p) return;
  Object.keys(p).forEach((k) => {
    VIS[k] = Array.isArray(p[k]) ? p[k].slice() : p[k];
  });
  saveVis();
  applyVisual();
  setMode(VIS.mode || 'rock');
  syncVisualUi();
  document.querySelectorAll('[data-vpreset]').forEach((b) =>
    b.classList.toggle('on', b.dataset.vpreset === name));
}

// ------------------------------------------------------ visual panel build
function buildVisualPanel() {
  const host = $('visual-body');
  if (!host) return;
  const pres = document.createElement('div');
  pres.className = 'vpresets';
  [['presentation', 'Presentation'], ['analysis', 'Analysis'], ['print', 'Print']]
    .forEach(([id, txt]) => {
      const b = document.createElement('button');
      b.dataset.vpreset = id;
      b.textContent = txt;
      b.title = id + ' preset';
      b.addEventListener('click', () => applyVisualPreset(id));
      pres.appendChild(b);
    });
  host.appendChild(pres);
  const rst = document.createElement('button');
  rst.className = 'vreset';
  rst.id = 'v-reset';
  rst.textContent = 'Reset visuals';
  rst.addEventListener('click', () => {
    resetVis();
    setMode(VIS.mode || 'rock');
    document.querySelectorAll('[data-vpreset]').forEach((b) => b.classList.remove('on'));
    applyVisual();
    syncVisualUi();
  });
  host.appendChild(rst);

  const eff = vGroup(host, 'Effects', true);
  vToggle(eff, 'Bloom', 'bloom');
  vSlider(eff, 'bloom strength', 'bloomStrength', 0, 1.5, 0.01,
    (v) => v.toFixed(2));
  vToggle(eff, 'Depth fog', 'fog');
  vSlider(eff, 'fog density', 'fogDensity', 0.2, 3, 0.05, (v) => v.toFixed(2));
  vToggle(eff, 'Contour floor grid', 'floor');
  vSelect(eff, 'tone mapping', 'tone', [['aces', 'ACES filmic'], ['none', 'none (linear)']]);
  vSlider(eff, 'exposure', 'exposure', 0.4, 2.5, 0.01, (v) => v.toFixed(2));
  vSelect(eff, 'background', 'background',
    [['void', 'deep void'], ['black', 'plain black'], ['grey', 'light grey']]);
  vToggle(eff, 'Vignette / radial glow', 'vignette');
  vSlider(eff, 'vignette strength', 'vignetteStrength', 0, 1, 0.01,
    (v) => v.toFixed(2));

  const ter = vGroup(host, 'Terrain');
  {
    const row = document.createElement('div');
    row.className = 'vrow small';
    const s = document.createElement('span');
    s.className = 'lb'; s.textContent = 'mode';
    const sel = document.createElement('select');
    sel.id = 'v-terrainMode';
    [['rock', 'Surface'], ['xray', 'X-ray'], ['heat', 'Heatmap'], ['points', 'Points']]
      .forEach(([v, t]) => {
        const o = document.createElement('option'); o.value = v; o.textContent = t;
        sel.appendChild(o);
      });
    sel.value = MODE;
    sel.addEventListener('change', () => setMode(sel.value));
    row.append(s, sel); ter.appendChild(row);
  }
  vSlider(ter, 'opacity', 'terrainOpacity', 0.1, 1, 0.01, (v) => v.toFixed(2));
  vToggle(ter, 'Wireframe overlay', 'terrainWire');
  vSelect(ter, 'shading', 'terrainShading', [['smooth', 'smooth'], ['flat', 'flat']]);
  vSelect(ter, 'colour by', 'terrainColour',
    [['none', 'none'], ['elevation', 'elevation'], ['overburden', 'overburden (m.w.e.)']]);
  vToggle(ter, 'Heatmap isolines', 'heatIso');
  vSlider(ter, 'isoline step [m.w.e.]', 'heatIsoStep', 25, 250, 25,
    (v) => Math.round(v));

  const tun = vGroup(host, 'Tunnel');
  vToggle(tun, 'Show tunnel', 'tunnelShow');
  vSelect(tun, 'mode', 'tunnelMode',
    [['surface', 'Surface'], ['xray', 'X-ray'], ['points', 'Points']]);
  vColor(tun, 'colour', 'tunnelColour');
  vSlider(tun, 'opacity', 'tunnelOpacity', 0.05, 1, 0.01, (v) => v.toFixed(2));

  const det = vGroup(host, 'Detector');
  vToggle(det, 'Envelope', 'env');
  vToggle(det, 'Bars (all layers)', 'bars');
  vBarToggle(det, 'X1', 0);
  vBarToggle(det, 'Y1', 1);
  vBarToggle(det, 'X2', 2);
  vBarToggle(det, 'Y2', 3);
  vSelect(det, 'bar colour', 'barColour',
    [['layer', 'by layer'], ['single', 'single colour']]);
  vToggle(det, '4/4 acceptance cone', 'cone');
  vToggle(det, 'Azimuth arrow (+Y)', 'azArrow');

  const mu = vGroup(host, 'Muons');
  vToggle(mu, 'True tracks (R3)', 'muonTrue');
  vToggle(mu, 'Reconstructed tracks', 'muonReco');
  vToggle(mu, 'Sky sample (R4)', 'muonSky');
  vSelect(mu, 'colour by', 'muonColour',
    [['category', 'category'], ['energy', 'energy'], ['zenith', 'zenith']]);
  vSlider(mu, 'line opacity', 'muonOpacity', 0.05, 1, 0.01, (v) => v.toFixed(2));
  vSlider(mu, 'max tracks shown', 'muonMax', 10, 400, 10, (v) => Math.round(v));
  vToggle(mu, 'Animate 4/4 flux', 'flux');
  vSlider(mu, 'flux speed', 'fluxSpeed', 20, 5000, 20, (v) => '×' + fmtInt(v));
  vSlider(mu, 'flux trail length', 'trailLen', 0.2, 4, 0.1, (v) => v.toFixed(1));

  const ov = vGroup(host, 'Overlays');
  vToggle(ov, 'North arrow', 'north');
  vToggle(ov, 'Scale bar', 'scale');
  vToggle(ov, 'Axes gizmo', 'axes');
  vToggle(ov, 'Probe line (hover/tap)', 'probe');
  vToggle(ov, 'Legend', 'legend');
  vToggle(ov, 'Telemetry panel', 'telemetry');
  vToggle(ov, 'Checks badge', 'badge');

  const cam = vGroup(host, 'Camera');
  vSlider(cam, 'field of view', 'fov', 20, 100, 1, (v) => v.toFixed(0) + '°');
  vToggle(cam, 'Auto-rotate', 'autoRotate');
  vSlider(cam, 'auto-rotate speed', 'autoRotateSpeed', 0.2, 5, 0.1,
    (v) => v.toFixed(1));
  vToggle(cam, 'Damping', 'damping');

  VIS_BUILT = true;
  syncVisualUi();
}
function vGroup(host, title, open) {
  const g = document.createElement('div');
  g.className = 'vgroup';
  const h = document.createElement('button');
  h.type = 'button';
  h.className = 'vgroup-head';
  const c = document.createElement('span');
  c.className = 'gcaret';
  c.textContent = open ? '▾' : '▸';
  const t = document.createElement('span');
  t.textContent = title;
  h.append(c, t);
  const b = document.createElement('div');
  b.className = 'vgroup-body' + (open ? ' open' : '');
  h.addEventListener('click', () => {
    b.classList.toggle('open');
    c.textContent = b.classList.contains('open') ? '▾' : '▸';
  });
  g.append(h, b);
  host.appendChild(g);
  return b;
}
function vToggle(host, text, key) {
  const lab = document.createElement('label');
  lab.className = 'row small';
  const cb = document.createElement('input');
  cb.type = 'checkbox';
  cb.id = 'v-' + key;
  cb.checked = !!VIS[key];
  cb.addEventListener('change', () => setVis(key, cb.checked));
  const s = document.createElement('span');
  s.className = 'lb';
  s.textContent = text;
  lab.append(cb, s);
  host.appendChild(lab);
  regVis(cb, key, 'check');
  return cb;
}
function vSlider(host, text, key, min, max, step, fmtFn) {
  const row = document.createElement('div');
  row.className = 'vrow small';
  const s = document.createElement('span');
  s.className = 'lb';
  s.textContent = text;
  const v = document.createElement('span');
  v.className = 'val';
  v.id = 'v-' + key + '-val';
  v.textContent = fmtFn ? fmtFn(VIS[key]) : VIS[key];
  row.append(s, v);
  host.appendChild(row);
  const r = document.createElement('input');
  r.type = 'range';
  r.id = 'v-' + key;
  r.min = min; r.max = max; r.step = step;
  r.value = VIS[key];
  r.addEventListener('input', () => {
    setVis(key, +r.value);
    v.textContent = fmtFn ? fmtFn(VIS[key]) : VIS[key];
  });
  host.appendChild(r);
  VIS_UI.push({ el: r, key, kind: 'range', valEl: v, fmt: fmtFn });
  return r;
}
function vSelect(host, text, key, opts) {
  const row = document.createElement('div');
  row.className = 'vrow small';
  const s = document.createElement('span');
  s.className = 'lb';
  s.textContent = text;
  const sel = document.createElement('select');
  sel.id = 'v-' + key;
  opts.forEach(([val, txt]) => {
    const o = document.createElement('option');
    o.value = val; o.textContent = txt;
    sel.appendChild(o);
  });
  sel.value = VIS[key];
  sel.addEventListener('change', () => setVis(key, sel.value));
  row.append(s, sel);
  host.appendChild(row);
  regVis(sel, key, 'select');
  return sel;
}
function vColor(host, text, key) {
  const row = document.createElement('div');
  row.className = 'vrow small';
  const s = document.createElement('span');
  s.className = 'lb';
  s.textContent = text;
  const c = document.createElement('input');
  c.type = 'color';
  c.id = 'v-' + key;
  c.value = VIS[key];
  c.addEventListener('input', () => setVis(key, c.value));
  row.append(s, c);
  host.appendChild(row);
  regVis(c, key, 'color');
  return c;
}
function vBarToggle(host, text, idx) {
  const lab = document.createElement('label');
  lab.className = 'row small';
  lab.style.marginLeft = '14px';
  const cb = document.createElement('input');
  cb.type = 'checkbox';
  cb.id = 'v-bar' + idx;
  cb.checked = !!VIS.barLayers[idx];
  cb.addEventListener('change', () => {
    VIS.barLayers[idx] = cb.checked;
    saveVis();
    applyVisual();
    syncVisualUi();
  });
  const s = document.createElement('span');
  s.className = 'lb';
  s.textContent = text;
  lab.append(cb, s);
  host.appendChild(lab);
  VIS_UI.push({ el: cb, idx, kind: 'bar' });
  return cb;
}


// ---------------------------------------------------------------- legend
function acesFilmic(c) {
  const e = renderer.toneMappingExposure / 0.6;
  const x = [c[0] * e, c[1] * e, c[2] * e];
  const i = [0.59719 * x[0] + 0.35458 * x[1] + 0.04823 * x[2],
    0.07600 * x[0] + 0.90834 * x[1] + 0.01566 * x[2],
    0.02840 * x[0] + 0.13383 * x[1] + 0.83777 * x[2]];
  const f = i.map((v) => (v * (v + 0.0245786) - 0.000090537) / (v * (0.983729 * v + 0.4329510) + 0.238081));
  const o = [1.60475 * f[0] - 0.53108 * f[1] - 0.07367 * f[2],
    -0.10208 * f[0] + 1.10813 * f[1] - 0.00605 * f[2],
    -0.00327 * f[0] - 0.07276 * f[1] + 1.07602 * f[2]];
  return o.map((v) => Math.max(0, Math.min(1, v)));
}
const displayCss = (lin) => 'rgb(' +
  (VIS.tone === 'aces' ? acesFilmic(lin) : lin.map((v) => Math.min(1, Math.max(0, v))))
    .map((v) => Math.round(255 * l2s(v))).join(',') + ')';
const cssColour = (c) => displayCss([c.r, c.g, c.b]);
function rampCss(stops, n) {
  const out = [];
  for (let k = 0; k <= n; k++) out.push(displayCss(stops(k / n)) + ' ' + (100 * k / n).toFixed(1) + '%');
  return out.join(',');
}
function isoLegend() {
  const step = Math.max(10, Math.round(VIS.heatIsoStep));
  const lv = [];
  for (let v = step; v <= HEAT.opMax + 1e-9 && lv.length < 6; v += step) lv.push(v);
  return lv.join(' · ');
}

// ------------------------------------------------------- map legend (E02)
function mapQuantityOf(d) {
  return d.id === 'e02_map_dr' ? 'dr' : d.id === 'e02_map_z' ? 'z'
    : d.id === 'e02_map_null' ? 'r0_null' : d.id === 'e02_map_occ' ? 'occ' : 'toy';
}
function updateMapLegend() {
  const el = $('maplegend');
  if (!el) return;
  const vis = LAYERS.filter((d) => d.kind === 'skymap' && layerVisible(d));
  if (!vis.length || !VIS.legend) { el.style.display = 'none'; el.innerHTML = ''; return; }
  const d = vis[0], q = mapQuantityOf(d), st = mapStats(q);
  const tag = mapTagForL(selectedL());
  if (st.pending) {
    el.innerHTML = '<span class="lt">' + d.label + '</span><span class="dim">no template for L ' +
      selectedL().toFixed(1) + ' m (pending)</span>';
    el.style.display = 'flex';
    return;
  }
  const stops = st.ramp === 'seq' ? rampSeq : (u) => rampDiv(u * 2 - 1);
  let ticks;
  if (st.ramp === 'div') {
    ticks = [-st.vmax, -st.vmax / 2, 0, st.vmax / 2, st.vmax].map((v) => {
      const a = Math.abs(v);
      if (a === 0) return '0';
      return a >= 0.01 ? (+v.toPrecision(2)).toString() : v.toExponential(1);
    });
  } else {
    ticks = [0, 0.25, 0.5, 0.75, 1].map((f) => (f * st.vmax).toPrecision(2));
  }
  const title = (q === 'dr' ? 'Δr' : q === 'z' ? 'Z' : q === 'r0_null' ? 'r0 null'
    : q === 'occ' ? 'occupancy' : 'toy Z from simulated template') +
    (tag && q !== 'r0_null' && q !== 'occ' ? ' · L ' + selectedL().toFixed(1) + ' m' : '') +
    ' · ' + st.unit + (q === 'dr' ? ' · 3° bins' : '') +
    (st.family ? ' · ' + st.family : '');
  el.innerHTML = '<div class="ramp"><span class="lt">' + title + '</span>' +
    '<span class="grad" style="background:linear-gradient(90deg,' + rampCss(stops, 24) + ')"></span>' +
    '<span class="ticks">' + ticks.map((t) => '<span>' + t + '</span>').join('') + '</span></div>' +
    badgeHtml(st.family === 'measured' || !st.family ? 'MC-LIMITED' : 'VALID') +
    '<span class="dim">' + (STUD.E02.proj === 'dome' ? 'dome at 18 m' : 'plane at ' +
      (MAPDATA.depth_m || 14.6).toFixed(1) + ' m') + ' · ' + d.label +
      (st.source ? ' · ' + st.source : '') + '</span>';
  el.style.display = 'flex';
}

// -------------------------------------------------- detection panel (E02)
const ST_ORDER = { VALID: 0, PROVISIONAL: 1, 'MC-LIMITED': 2, PENDING: 3 };
function badgeHtml(st) {
  const s = st || 'PROVISIONAL';
  return '<span class="stbadge st-' + s.toLowerCase() + '">' + s + '</span>';
}
const CAP_COL = { '2.0': '#ff5d6c', '1.5': '#ff8a5c', '1.0': '#e8c25a',
  '0.7': '#8fd46a', '0.5': '#5cc9e6', '0.3': '#9a8cff' };
function capT(s) {
  if (s === null || s === undefined) return 'not reached';
  if (typeof s === 'string') return s;
  return fmtT(s);
}
function updateDetectionPanel() {
  const d = LAYER_BY_ID.e02_detection;
  const el = $('detpanel');
  if (!el) return;
  const on = !!d && !d.pending && !!state.e02_detection && STUD.active === 'E02';
  el.classList.toggle('open', on);
  if (on) drawDetectionPanel();
}
function drawDetectionPanel() {
  const c = D.capability;
  if (!c) return;
  drawZChart(c);
  const sig = String(STUD.E02.sigma / 100);
  const rowOf = (fam, L) => c.tdet.find((r) => r.family === fam &&
    r.sigma === sig && Math.abs(r.L - L) < 1e-9) || {};
  const fmtCell = (v) => (v === null || v === undefined) ? '–' : capT(v);
  const block = (fam) => c.sizes.map((L) => {
    const r = rowOf(fam, L);
    const badge = fam === 'measured' ? 'MC-LIMITED' : 'VALID';
    return '<tr><td>' + (+L).toFixed(1) + '</td><td>' + fmtCell(r.targeted_Z3_s) +
      '</td><td>' + fmtCell(r.targeted_Z5_s) + '</td><td>' +
      fmtCell(r.blind_50_s) + '</td><td>' + fmtCell(r.blind_90_s) +
      '</td><td>' + fmtCell(r.targeted_Z3_opt_s) + '</td></tr>';
  }).join('');
  const head = '<tr><th>L [m]</th><th>T 3σ</th><th>T 5σ</th><th>blind 50%</th>' +
    '<th>blind 90%</th><th>3σ opt.</th></tr>';
  $('det-table').innerHTML =
    '<div class="fnote" style="margin-top:4px">expected (validated-model) template ' +
    badgeHtml('VALID') + ' — the claim family</div>' +
    '<table class="dtab">' + head + '<tbody>' + block('expected') + '</tbody></table>' +
    '<div class="fnote" style="margin-top:5px">measured Geant4 template ' +
    badgeHtml('MC-LIMITED') + ' — shown, not a claim</div>' +
    '<table class="dtab">' + head + '<tbody>' + block('measured') + '</tbody></table>' +
    '<div class="fnote">σ_sys = ' + STUD.E02.sigma + '% · 3° tan bins · ' +
    'T on the analysis grid (1 h … 10 yr) · "opt." = ×1.637 sky-scaled rate, ' +
    'valid only where statistics-limited (σ = 0; 1% at L ≤ 1.5 m). Blind rows ' +
    'are the known-null projection; at σ_sys ≥ 2% no void in the grid is ' +
    'blind-detectable. E02 location only; off-zenith is E03.</div>';
  drawMinL(c, sig);
}
function drawMinL(c, sig) {
  const cv = $('det-minl');
  if (!cv) return;
  const dpr = Math.min(2, window.devicePixelRatio || 1);
  const W = cv.clientWidth || 600, H = 170;
  cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
  const g = cv.getContext('2d');
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.fillStyle = 'rgba(6,11,16,0.82)'; g.fillRect(0, 0, W, H);
  const pad = { l: 34, r: 8, t: 16, b: 22 };
  const x0 = pad.l, x1 = W - pad.r, y0 = H - pad.b, y1 = pad.t;
  const Tdays = [7, 30, 90, 365];
  const xOf = (d) => x0 + (Math.log(d / 7) / Math.log(365 / 7)) * (x1 - x0);
  const Lmin = 0.2, Lmax = 2.1;
  const yOf = (L) => y0 - ((L - Lmin) / (Lmax - Lmin)) * (y0 - y1);
  g.strokeStyle = 'rgba(140,175,200,0.28)';
  g.beginPath(); g.moveTo(x0, y0); g.lineTo(x1, y0); g.moveTo(x0, y0); g.lineTo(x0, y1); g.stroke();
  g.font = '9px ui-monospace, monospace'; g.fillStyle = '#8ba1b2';
  Tdays.forEach((d) => {
    const x = xOf(d);
    g.strokeStyle = 'rgba(140,175,200,0.10)';
    g.beginPath(); g.moveTo(x, y0); g.lineTo(x, y1); g.stroke();
    g.textAlign = 'center'; g.fillText(d === 365 ? '1 yr' : d + ' d', x, y0 + 13);
  });
  [0.3, 0.5, 0.7, 1.0, 1.5, 2.0].forEach((L) => {
    const y = yOf(L);
    g.strokeStyle = 'rgba(140,175,200,0.10)';
    g.beginPath(); g.moveTo(x0, y); g.lineTo(x1, y); g.stroke();
    g.fillStyle = '#8ba1b2'; g.textAlign = 'right';
    g.fillText(L.toFixed(1), x0 - 3, y + 3);
  });
  const keys = [
    ['expected_targeted_' + sig + '_nominal', '#5cd6e6', 'targeted 3σ'],
    ['expected_blind_' + sig + '_nominal', '#ffb24a', 'blind 50%'],
    ['expected_targeted_' + sig + '_optimistic', '#4fcf8a', 'targeted 3σ, optimistic'],
  ];
  keys.forEach(([key, col, lbl]) => {
    const rows = (c.minL || {})[key];
    if (!rows) return;
    const pts = Tdays.map((d) => {
      const r = rows[d + ' d'] || rows[d === 365 ? '1 yr' : d + ' d'];
      return r ? { x: xOf(d), y: yOf(r.min_L_m == null ? 2.05 : r.min_L_m),
        v: r.min_L_m, b: r.bracket_m } : null;
    }).filter(Boolean);
    if (!pts.length) return;
    g.strokeStyle = col; g.lineWidth = 1.8; g.beginPath();
    pts.forEach((p, i) => { if (i) g.lineTo(p.x, p.y); else g.moveTo(p.x, p.y); });
    g.stroke();
    pts.forEach((p) => {
      g.fillStyle = col; g.beginPath();
      g.arc(p.x, p.y, 2.3, 0, 2 * Math.PI); g.fill();
    });
    g.fillStyle = col; g.textAlign = 'left';
    g.fillText(lbl, x1 - 138, y0 - 26 + keys.findIndex((k) => k[1] === col) * 10);
  });
  g.fillStyle = '#d5e4ee'; g.textAlign = 'left'; g.font = '9.5px ui-monospace, monospace';
  g.fillText('Smallest detectable L vs exposure · E02', x0, y1 + 9);
  g.save(); g.translate(9, (y0 + y1) / 2); g.rotate(-Math.PI / 2);
  g.fillStyle = '#8ba1b2'; g.textAlign = 'center'; g.fillText('L_min [m]', 0, 0);
  g.restore();
  const note = $('det-minl-note');
  if (note) note.innerHTML = 'Detected grid point (bracket is the crossing); ' +
    'the blind row exists only at σ_sys ≤ 1%. ' + badgeHtml('VALID');
}
function drawZChart(c) {
  const cv = $('det-chart');
  if (!cv) return;
  const dpr = Math.min(2, window.devicePixelRatio || 1);
  const W = cv.clientWidth || 600, H = 250;
  cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
  const g = cv.getContext('2d');
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.fillStyle = 'rgba(6,11,16,0.82)';
  g.fillRect(0, 0, W, H);
  const pad = { l: 36, r: 10, t: 12, b: 26 };
  const x0 = pad.l, x1 = W - pad.r, y0 = H - pad.b, y1 = pad.t;
  const LY0 = -1.2, LY1 = 3.25;                 // log10 Z: 0.06 .. 1800
  const xOf = (T) => x0 + (Math.log10(T / 3600) / Math.log10(87660)) * (x1 - x0);
  const yOf = (z) => y0 - (Math.log10(Math.max(10 ** LY0, Math.min(10 ** LY1, z))) - LY0) /
    (LY1 - LY0) * (y0 - y1);
  g.strokeStyle = 'rgba(140,175,200,0.3)';
  g.lineWidth = 1;
  g.beginPath(); g.moveTo(x0, y0); g.lineTo(x1, y0); g.moveTo(x0, y0); g.lineTo(x0, y1); g.stroke();
  g.fillStyle = '#8ba1b2';
  g.font = '9px ui-monospace, monospace';
  [[1, '1 h'], [24, '1 d'], [720, '1 mo'], [8760, '1 yr'], [87660, '10 yr']].forEach(([h, t]) => {
    const x = xOf(h * 3600);
    g.strokeStyle = 'rgba(140,175,200,0.10)';
    g.beginPath(); g.moveTo(x, y0); g.lineTo(x, y1); g.stroke();
    g.textAlign = 'center';
    g.fillText(t, x, y0 + 13);
  });
  [0.1, 1, 10, 100, 1000].forEach((z) => {
    const y = yOf(z);
    g.strokeStyle = 'rgba(140,175,200,0.10)';
    g.beginPath(); g.moveTo(x0, y); g.lineTo(x1, y); g.stroke();
    g.fillStyle = '#8ba1b2';
    g.textAlign = 'right';
    g.fillText(String(z), x0 - 4, y + 3);
  });
  [3, 5].forEach((z) => {
    const y = yOf(z);
    g.strokeStyle = 'rgba(255,178,74,0.6)';
    g.beginPath(); g.moveTo(x0, y); g.lineTo(x1, y); g.stroke();
    g.fillStyle = '#ffb24a';
    g.textAlign = 'right';
    g.fillText(z + 'σ', x1 - 2, y - 2);
  });
  const sig = String(STUD.E02.sigma / 100);
  const sel = String(+selectedL());
  c.sizes.forEach((L) => {
    const key = String(+L);
    const col = CAP_COL[String((+L).toFixed(1))] || '#5cd6e6';
    const exp = ((c.curves[key] || {}).expected || {})[sig];
    if (!exp) return;
    g.strokeStyle = col; g.lineWidth = sel === key ? 2.0 : 1.2;
    g.globalAlpha = 1;
    g.beginPath();
    exp.T.forEach((T, i) => {
      const x = xOf(T), y = yOf(exp.Z[i]);
      if (i === 0) g.moveTo(x, y); else g.lineTo(x, y);
    });
    g.stroke();
    const mea = ((c.curves[key] || {}).measured || {})[sig];
    if (mea) {
      g.globalAlpha = 0.75;
      g.setLineDash([3, 3]);
      g.lineWidth = sel === key ? 1.6 : 1.0;
      g.beginPath();
      mea.T.forEach((T, i) => {
        const x = xOf(T), y = yOf(mea.Z[i]);
        if (i === 0) g.moveTo(x, y); else g.lineTo(x, y);
      });
      g.stroke();
      g.setLineDash([]);
      if (sel === key) {
        const f = Math.min(3, Math.max(0, mea.rel_mc || 0));
        g.globalAlpha = 0.20;
        g.fillStyle = col;
        g.beginPath();
        mea.T.forEach((T, i) => {
          const x = xOf(T), y = yOf(mea.Z[i] * (1 + f));
          if (i === 0) g.moveTo(x, y); else g.lineTo(x, y);
        });
        for (let i = mea.T.length - 1; i >= 0; i--) {
          g.lineTo(xOf(mea.T[i]), yOf(mea.Z[i] / (1 + f)));
        }
        g.closePath(); g.fill();
      }
      g.globalAlpha = 1;
    }
  });
  // current exposure marker
  const xT = xOf(STUD.E02.T);
  g.strokeStyle = 'rgba(92,214,230,0.55)'; g.setLineDash([2, 3]);
  g.beginPath(); g.moveTo(xT, y0); g.lineTo(xT, y1); g.stroke(); g.setLineDash([]);
  g.fillStyle = '#5cd6e6'; g.textAlign = 'center';
  g.fillText(fmtT(STUD.E02.T), Math.max(x0 + 22, Math.min(x1 - 22, xT)), y1 + 8);
  g.fillStyle = '#d5e4ee'; g.textAlign = 'left'; g.font = '8.5px ui-monospace, monospace';
  g.fillText('Z_A(T) · σ ' + STUD.E02.sigma + '% · solid expected · dashed measured ' +
    '(MC-LIMITED)', x0, y1 - 2);
  g.save();
  g.translate(10, (y0 + y1) / 2); g.rotate(-Math.PI / 2);
  g.fillStyle = '#8ba1b2'; g.textAlign = 'center'; g.fillText('Z_A (log)', 0, 0);
  g.restore();
}
function updateLegend() {
  const el = $('legend');
  if (!VIS.legend) { el.style.display = 'none'; el.innerHTML = ''; return; }
  const items = [], ramps = [];
  LAYERS.forEach((d) => {
    if (!state[d.id] || !layerAllowed(d) || !d.legend) return;
    (d.legend.items || []).forEach((it) => items.push(it));
    if (d.legend.ramp === 'overburden') ramps.push(d);
  });
  const heat = MODE === 'heat';
  const pts = MODE === 'points';
  const colOver = !heat && !pts && VIS.terrainColour === 'overburden';
  const colElev = !heat && !pts && VIS.terrainColour === 'elevation';
  const elev = colElev || (heat && HEAT.var === 'elev');
  const muonRamp = state.muons && VIS.muonColour !== 'category';
  if (!items.length && !ramps.length && !heat && !pts && !colOver && !colElev && !muonRamp) {
    el.style.display = 'none'; el.innerHTML = ''; return;
  }
  let html = '';
  if (heat || ramps.length || colOver || colElev) {
    let title, ticks;
    if (elev) {
      title = 'elevation [m a.s.l.]';
      ticks = [0, 0.25, 0.5, 0.75, 1].map((f) => (HEAT.elMin + f * (HEAT.elMax - HEAT.elMin)).toFixed(0));
    } else {
      title = 'line-of-sight opacity from detector [m.w.e.] · log';
      ticks = [50, 100, 200, 400, 800];
    }
    html += '<div class="ramp"><span class="lt">' + title + '</span>' +
      '<span class="grad" style="background:linear-gradient(90deg,' +
      rampCss(heatLin, 24) + ')"></span>' +
      '<span class="ticks">' + ticks.map((t) => '<span>' + t + '</span>').join('') + '</span></div>';
    if (!elev) {
      html += '<span><i style="background:' + cssColour(new THREE.Color(NODATA)) + '"></i>below horizon</span>' +
        '<span><i style="background:' + cssColour(new THREE.Color(TRUNC)) + '"></i>crop edge (lower bound)</span>';
      if (heat && VIS.heatIso) html += '<span class="lt">isolines ' + isoLegend() + ' m.w.e.</span>';
    }
  }
  if (muonRamp) {
    const me = rockLines.userData.meta;
    const isE = VIS.muonColour === 'energy';
    const lo = isE ? me.eMin : me.zMin, hi = isE ? me.eMax : me.zMax;
    const stops = isE ? (t) => ramp(MUON_E_RAMP, t) : (t) => ramp(MUON_Z_RAMP, t);
    const unit = isE ? 'e [GeV]' : 'zenith [deg]';
    html += '<div class="ramp"><span class="lt">R3 muons · ' + unit + '</span>' +
      '<span class="grad" style="background:linear-gradient(90deg,' + rampCss(stops, 24) + ')"></span>' +
      '<span class="ticks"><span>' + lo.toFixed(isE ? 2 : 0) + '</span><span>' +
      hi.toFixed(isE ? 2 : 0) + '</span></span></div>';
  }
  if (pts) {
    const stops = PT.by === 'over' ? heatLin : (t) => lin3(ramp(PT_ELEV, t));
    const a = PT.by === 'over' ? 'overburden ramp' : 'elevation [m]';
    html += '<div class="ramp"><span class="lt">points · ' + a + '</span>' +
      '<span class="grad" style="background:linear-gradient(90deg,' + rampCss(stops, 24) + ')"></span>' +
      '<span class="ticks"><span>' + (PT.by === 'over' ? HEAT.opMin : M.terrain_z_min.toFixed(0)) +
      '</span><span>' + (PT.by === 'over' ? HEAT.opMax : M.terrain_z_max.toFixed(0)) + '</span></span></div>';
  }
  html += items.map((it) => '<span><i style="background:' + it.color + '"></i>' + it.label + '</span>').join('');
  el.innerHTML = html;
  el.style.display = 'flex';
}

// ------------------------------------------------------- checks + info text
function renderChecks() {
  const nPass = D.checks.filter((c) => c.pass).length;
  $('badge-n').textContent = nPass + '/' + D.checks.length + (nPass === D.checks.length ? ' ✓' : '');
  $('badge').classList.toggle('bad', nPass !== D.checks.length);
  const body = $('checks-body');
  body.innerHTML = D.checks.map((c) =>
    '<div class="chk ' + (c.pass ? 'ok' : 'bad') + '"><span class="tag">' +
    (c.pass ? 'PASS' : 'FAIL') + '</span><div><div class="nm">' + c.name +
    '</div><div class="vl">' + c.value + '</div><div class="dt">' + c.detail + '</div></div></div>').join('');
  const wo = M.world_half, gr = M.gen_radius, gd = M.gen_disk_radius;
  body.innerHTML += '<div class="chk ok"><span class="tag">INFO</span><div><div class="nm">Generator and world</div>' +
    '<div class="vl">sphere r ' + gr.toFixed(0) + ' m · disk r ' + gd.toFixed(2) +
    ' m · θ ≤ ' + M.gen_theta_max_deg.toFixed(0) + '° · E ≥ ' + M.gen_emin_gev +
    ' GeV · world ±' + wo.toFixed(0) + ' m</div>' +
    '<div class="dt">not drawn (checks only): the generator surface and the Geant4 world box are ' +
    'part of the simulation setup, not of the scene.</div></div></div>';
  body.innerHTML += '<div class="files"><h2>Embedded inputs and outputs</h2>' +
    D.files.map((f) => '<div class="file"><div class="fpath">' + f.path +
      '</div><div class="fhash">' + f.sha256 + '</div><div class="fnote">' + f.note +
      ' · ' + f.source + (f.match === null ? '' : f.match
        ? ' · <span style="color:#4fcf8a">sha256 matches DATA.md</span>'
        : ' · <span style="color:#ff6b78">sha256 MISMATCH</span>') + '</div></div>').join('') +
    '</div>';
}

function renderInfo() {
  const v = M.vertical_overburden, sc = M.source_counts;
  $('info').innerHTML =
    '<div><b>' + v.L_m.toFixed(1) + ' m</b> rock · <b>' +
    v.opacity_mwe.toFixed(1) + ' m.w.e.</b> · ' + M.rock_density.toFixed(2) +
    ' g/cm³ ' + M.rock_formula + '</div>' +
    '<div>terrain ' + fmtInt(M.decimation.rendered_triangles) + ' tri · tunnel ' +
    fmtInt(sc.tunnel_triangles) + ' tri · ' + M.n_bars + ' bars</div>' +
    '<div>' + M.position + ' · az ' + M.azimuth_y_deg + '° · ' + M.generated_utc + '</div>';
}

// ------------------------------------------------------------ telemetry
let fps = 0, fpsFrames = 0, fpsT = performance.now();
const TEL = {};
const TEL_ROWS = () => {
  const c = camera.position, r = c.length(), los = lineOfSight(c.x, c.y, c.z);
  const info = renderer.info.render;
  const v = M.vertical_overburden, B = M.bounds;
  const dims = (b) => (b[1][0] - b[0][0]).toFixed(1) + ' × ' +
    (b[1][1] - b[0][1]).toFixed(1) + ' × ' + (b[1][2] - b[0][2]).toFixed(1) + ' m';
  const phi = ((Math.atan2(c.x, c.y) / DEG) + 360) % 360;
  const elev = r > 0 ? Math.asin(Math.max(-1, Math.min(1, c.z / r))) / DEG : 0;
  const fl = FLUX.on ? FLUX : null;
  const list = FLUX.on ? FLUX.lists[FLUX.src] : null;
  const eq = FLUX.eq();
  const voids = M.voids;
  return [
    ['mode', MODE_LABEL[MODE], 'c'],
    ['terrain', fmtInt(nTV) + ' v · ' + fmtInt(nTT) + ' tri'],
    ['tunnel', fmtInt(nUV) + ' v · ' + fmtInt(nUT) + ' tri'],
    ['bounds T', dims(B.terrain)],
    ['bounds C', dims(B.tunnel)],
    null,
    ['overburden ⊥', v.L_m.toFixed(1) + ' m · ' + v.opacity_mwe.toFixed(1) + ' m.w.e.', 'a'],
    ['cam→det LOS', los ? los.L.toFixed(1) + ' m · ' + los.op.toFixed(1) + ' m.w.e.' +
      (los.trunc ? '+' : '') : 'below horizon', 'a'],
    ['ρ rock', M.rock_density.toFixed(2) + ' g/cm³ · ' + M.rock_formula + ' (uniform)'],
    null,
    ['cam xyz', fmt(c.x, 1) + ', ' + fmt(c.y, 1) + ', ' + fmt(c.z, 1) + ' m', 'c'],
    ['cam elev', 'alt ' + fmt(c.z + ALT0, 1) + ' m · ' + fmt(elev, 1) + '°'],
    ['frame', fps + ' fps · ' + fmtInt(info.calls) + ' calls'],
    ['flux 4/4', (fl && list) ? fmtInt(fl.played) + ' / ' + fmtInt(list.n) + ' · ' + eq : 'off'],
    ['study', STUD.active + (STUD.active === 'E02'
      ? ' · L ' + selectedL().toFixed(1) + ' m · ' + STUD.E02.dir + ' dir' : '')],
    ['voids', voids ? (voids.n + ' sizes · L ' + selectedL().toFixed(1) +
      ' m · ' + (voids.volume_m3 || 0).toFixed(1) + ' m³') : '— (no void layer)'],
  ];
};
function updateTelemetry() {
  const rows = TEL_ROWS();
  $('tm').innerHTML = rows.map((rw) => (rw ? '<div class="k">' + rw[0] + '</div><div class="v ' +
    (rw[2] || '') + '">' + rw[1] + '</div>' : '<div class="sep"></div>')).join('');
  $('tmnote').textContent = 'counts = rendered meshes; overburden and LOS from ' +
    'pathlength.npz (tunnel carved); ρ = cfg rock_density; flux times drawn from the E01 ' +
    'exposure, replay ×' + fmtInt(FLUX.speed) + '.';
  Object.assign(TEL, {
    mode: MODE, terrain_vertices: nTV, terrain_triangles: nTT,
    tunnel_vertices: nUV, tunnel_triangles: nUT,
    fps, draw_calls: renderer.info.render.calls,
    camera: camera.position.toArray(), vertical_overburden_m: M.vertical_overburden.L_m,
    vertical_overburden_mwe: M.vertical_overburden.opacity_mwe,
    density: M.rock_density, flux: getFluxStats(), voids: M.voids,
    study: STUD.active, selected_L: selectedL(), exposure_s: STUD.E02.T,
  });
}

// -------------------------------------------------------------- interaction
const raycaster = new THREE.Raycaster();
const ndc = new THREE.Vector2();
let needHud = false, pointer = false, touch = false;
canvas.addEventListener('pointermove', (e) => {
  const r = canvas.getBoundingClientRect();
  ndc.x = ((e.clientX - r.left) / r.width) * 2 - 1;
  ndc.y = -((e.clientY - r.top) / r.height) * 2 + 1;
  pointer = true;
  needHud = true;
});
canvas.addEventListener('pointerdown', (e) => {
  touch = e.pointerType === 'touch';
  const r = canvas.getBoundingClientRect();
  ndc.x = ((e.clientX - r.left) / r.width) * 2 - 1;
  ndc.y = -((e.clientY - r.top) / r.height) * 2 + 1;
  pointer = true;
  needHud = true;
});
canvas.addEventListener('pointerleave', (e) => {
  if (touch && e.pointerType === 'touch') return;
  pointer = false;
  hideProbe();
});
function clipKeeps(p) { return activeClips.every((pl) => pl.distanceToPoint(p) >= 0); }

const probeLine = new THREE.Line(new THREE.BufferGeometry().setFromPoints(
  [new THREE.Vector3(), new THREE.Vector3()]),
new THREE.LineBasicMaterial({ color: 0xaef4ff, transparent: true, opacity: 0.85,
  depthWrite: false, depthTest: false }));
probeLine.frustumCulled = false;
probeLine.visible = false;
probeLine.renderOrder = 6;
scene.add(probeLine);
const probeDot = new THREE.Points(new THREE.BufferGeometry().setAttribute(
  'position', new THREE.BufferAttribute(new Float32Array(3), 3)),
new THREE.PointsMaterial({ size: 9, sizeAttenuation: false, map: dotTex(),
  color: new THREE.Color(0.7, 2.2, 2.6), transparent: true, depthWrite: false,
  depthTest: false }));
probeDot.frustumCulled = false;
probeDot.visible = false;
probeDot.renderOrder = 7;
scene.add(probeDot);
function hideProbe() {
  $('hud').style.display = 'none';
  probeLine.visible = false;
  probeDot.visible = false;
  document.body.classList.remove('probing');
}
function updateProbe() {
  if (!VIS.probe) { if (probeLine.visible) hideProbe(); return; }
  if (!needHud || !pointer) return;
  needHud = false;
  const targets = [];
  if (state.terrain) targets.push(terrainMesh);
  if (state.tunnel && VIS.tunnelMode !== 'points') targets.push(tunnelMesh);
  if (!targets.length) { hideProbe(); return; }
  raycaster.setFromCamera(ndc, camera);
  const hits = raycaster.intersectObjects(targets, false).filter((h) => clipKeeps(h.point));
  if (!hits.length) { hideProbe(); return; }
  const h = hits[0], p = h.point;
  const los = lineOfSight(p.x, p.y, p.z);
  const pos = probeLine.geometry.attributes.position;
  pos.setXYZ(0, 0, 0, 0);
  pos.setXYZ(1, p.x, p.y, p.z);
  pos.needsUpdate = true;
  probeLine.visible = true;
  const dp = probeDot.geometry.attributes.position;
  dp.setXYZ(0, p.x, p.y, p.z);
  dp.needsUpdate = true;
  probeDot.visible = true;
  const name = h.object === tunnelMesh ? 'tunnel' : (MODE === 'points' ? 'terrain pts' : 'terrain');
  let html = '<div><b>' + name + '</b> · x ' + p.x.toFixed(2) + ' · y ' + p.y.toFixed(2) +
    ' · z ' + p.z.toFixed(2) + ' m · alt ' + (p.z + ALT0).toFixed(1) + ' m</div>';
  if (los) {
    html += '<div>θ ' + los.theta.toFixed(1) + '° · φ ' + los.phi.toFixed(1) +
      '° from detector · rock <b>' + los.L.toFixed(1) + ' m</b> · <b>' +
      los.op.toFixed(1) + ' m.w.e.</b>' + (los.trunc ? ' (crop edge, lower bound)' : '') +
      ' <span class="dim">· pathlength.npz, tunnel carved</span></div>';
    const rr = rateAt(los.theta, los.phi);
    if (rr) {
      const rt = rr.hz === 0 ? '0 (no 4/4 event)'
        : rr.hz < 1e-4 ? (rr.hz * 1e6).toFixed(0) + ' µHz'
          : rr.hz < 0.01 ? (rr.hz * 1000).toFixed(2) + ' mHz' : rr.hz.toFixed(3) + ' Hz';
      html += '<div>R3 4/4 rate <b>' + rt + '</b> · bin θ ' +
        RATE.te[rr.i].toFixed(0) + '–' + RATE.te[rr.i + 1].toFixed(0) +
        '°, φ ' + RATE.pe[rr.j].toFixed(0) + '–' + RATE.pe[rr.j + 1].toFixed(0) +
        '° <span class="warn">BIASED — pre generator fix</span></div>';
    } else {
      html += '<div class="dim">no R3 rate bin (θ > ' + RATE.te[RATE.te.length - 1].toFixed(0) + '°)</div>';
    }
  } else {
    html += '<div class="dim">below the horizon: no pathlength.npz entry</div>';
  }
  const el = $('hud');
  el.innerHTML = html;
  el.style.display = 'block';
  document.body.classList.add('probing');
}

function updateScale() {
  const dist = camera.position.distanceTo(controls.target);
  const hPx = renderer.domElement.clientHeight;
  const mpp = 2 * dist * Math.tan(camera.fov * Math.PI / 360) / hPx;
  let m = mpp * 100;
  const p = Math.pow(10, Math.floor(Math.log10(m)));
  const mult = [1, 2, 5, 10].find((v) => v * p >= m * 0.72) || 10;
  m = mult * p;
  $('scaleline').style.width = Math.max(28, Math.round(m / mpp)) + 'px';
  $('scaletext').textContent = (m >= 1 ? m.toFixed(0) + ' m' : (m * 100).toFixed(0) + ' cm');
}

// --------------------------------------------------------------- flux
/* Replay of the real simulated 4/4 muons.  Every event's arrival time is
 * drawn uniformly from the run's exposure (embedded by build_viewer.py), so
 * clock time x speed is equivalent exposure time at the simulated rate. */
const FLUX = {
  on: false, src: 'rock', speed: 500, clock: 0, played: 0, arrived: 0, four: 0,
  slots: [], next: 0, lists: {},
  eq() {
    const t = this.clock;
    return t >= 3600 ? (t / 3600).toFixed(2) + ' h eq' : (t / 60).toFixed(1) + ' min eq';
  },
};
function fluxList(obj) {
  const pos = f32(obj.pos), tt = f32(obj.t), n = obj.n;
  const th = new Float32Array(n), dir = new Float32Array(n * 3), L = new Float32Array(n);
  const inCone = new Uint8Array(n);
  for (let i = 0; i < n; i++) {
    const dx = pos[6 * i + 3] - pos[6 * i];
    const dy = pos[6 * i + 4] - pos[6 * i + 1];
    const dz = pos[6 * i + 5] - pos[6 * i + 2];
    const len = Math.hypot(dx, dy, dz) || 1;
    const ux = dx / len, uy = dy / len, uz = dz / len;
    dir[3 * i] = ux; dir[3 * i + 1] = uy; dir[3 * i + 2] = uz;
    L[i] = len;
    const ddx = CA * ux - SA * uy, ddy = SA * ux + CA * uy;
    const thi = Math.acos(Math.max(-1, Math.min(1, uz))) / DEG;
    const psi = Math.atan2(ddy, ddx) / DEG;
    th[i] = thi;
    inCone[i] = thi <= thetaMaxAt(psi) + 1e-6 ? 1 : 0;
  }
  return { pos, t: tt, n, th, dir, L, inCone,
    exposure_s: obj.exposure_s, rate_hz: obj.rate_hz };
}
FLUX.lists.rock = fluxList(D.flux.rock);
FLUX.lists.sky = fluxList(D.flux.sky);

const MAXSLOTS = 120;
const fluxGroup = new THREE.Group();
fluxGroup.visible = false;
scene.add(fluxGroup);
const cometGeo = new THREE.BufferGeometry();
cometGeo.setAttribute('position', new THREE.BufferAttribute(new Float32Array(MAXSLOTS * 6), 3));
cometGeo.setAttribute('color', new THREE.BufferAttribute(new Float32Array(MAXSLOTS * 6), 3));
const comets = new THREE.LineSegments(cometGeo, new THREE.LineBasicMaterial({
  vertexColors: true, transparent: true, opacity: 0.85, depthWrite: false }));
comets.frustumCulled = false;
fluxGroup.add(comets);
const headGeo = new THREE.BufferGeometry();
headGeo.setAttribute('position', new THREE.BufferAttribute(new Float32Array(MAXSLOTS * 3), 3));
headGeo.setAttribute('color', new THREE.BufferAttribute(new Float32Array(MAXSLOTS * 3), 3));
const heads = new THREE.Points(headGeo, new THREE.PointsMaterial({
  size: 5, sizeAttenuation: false, map: dotTex(), vertexColors: true,
  transparent: true, opacity: 0.95, depthWrite: false }));
heads.frustumCulled = false;
fluxGroup.add(heads);
const trails = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({
  color: 0x1aa6ff, transparent: true, opacity: 0.09, depthWrite: false,
  blending: THREE.AdditiveBlending }));
trails.frustumCulled = false;
fluxGroup.add(trails);
function setTrails() {
  const list = FLUX.lists[FLUX.src];
  // every nth full track as a faint guide: all 22.5k would saturate additively
  const stride = Math.max(1, Math.ceil(list.n / 600));
  const idx = [];
  for (let i = 0; i < list.n; i += stride) idx.push(i);
  const arr = new Float32Array(idx.length * 6);
  idx.forEach((i, k) => {
    for (let q = 0; q < 6; q++) arr[6 * k + q] = list.pos[6 * i + q];
  });
  trails.geometry.setAttribute('position', new THREE.BufferAttribute(arr, 3));
  trails.geometry.computeBoundingSphere();
}
FLUX.slots = Array.from({ length: MAXSLOTS }, () => ({ idx: -1, s: 0, arr: false }));

const hitCaster = new THREE.Raycaster();
function hitLayers(px, py, pz, ux, uy, uz, len) {
  hitCaster.set(new THREE.Vector3(px, py, pz).addScaledVector(new THREE.Vector3(ux, uy, uz), 0.55),
    new THREE.Vector3(-ux, -uy, -uz));
  hitCaster.far = Math.max(1.0, len - 0.55);
  const hs = hitCaster.intersectObjects(barPickMeshes, false);
  return new Set(hs.map((h) => barPickLayer.get(h.object))).size;
}
function resetFlux() {
  FLUX.clock = 0; FLUX.played = 0; FLUX.arrived = 0; FLUX.four = 0; FLUX.next = 0;
  FLUX.slots.forEach((s) => { s.idx = -1; s.s = 0; s.arr = false; });
  setTrails();
  updateFluxStat();
}
function updateFluxStat() {
  const list = FLUX.lists[FLUX.src];
  const el = $('fluxstat');
  if (!el) return;
  el.innerHTML = fmtInt(list.n) + ' 4/4 · ' + list.rate_hz.toFixed(3) + ' Hz · ' +
    (list.exposure_s / 3600).toFixed(1) + ' h exposure<br>replayed ' + fmtInt(FLUX.played) +
    ' · ' + FLUX.eq() + ' · 4-layer lines ' + fmtInt(FLUX.four) + '/' + fmtInt(FLUX.arrived);
}
function updateFlux(dt) {
  const list = FLUX.lists[FLUX.src];
  FLUX.clock += dt * FLUX.speed;
  let guard = 0;
  while (FLUX.next < list.n && list.t[FLUX.next] <= FLUX.clock && guard++ < 600) {
    FLUX.played++;
    const free = FLUX.slots.find((s) => s.idx < 0);
    if (free) { free.idx = FLUX.next; free.s = 0; free.arr = false; }
    FLUX.next++;
  }
  if (FLUX.clock > list.exposure_s) { resetFlux(); }
  const pos = cometGeo.attributes.position.array, col = cometGeo.attributes.color.array;
  const hp = headGeo.attributes.position.array, hc = headGeo.attributes.color.array;
  const dist = Math.max(0.6, camera.position.length());
  const v = 0.55 * dist;
  const tail = Math.max(0.2, Math.min(24, 0.014 * dist * VIS.trailLen));
  for (let i = 0; i < MAXSLOTS; i++) {
    const sl = FLUX.slots[i];
    if (sl.idx < 0) {
      for (let k = 0; k < 6; k++) { pos[6 * i + k] = 0; col[6 * i + k] = 0; }
      hp[3 * i] = 0; hp[3 * i + 1] = 0; hp[3 * i + 2] = -1e4;
      hc[3 * i] = 0; hc[3 * i + 1] = 0; hc[3 * i + 2] = 0;
      continue;
    }
    const j = sl.idx;
    const L = list.L[j];
    sl.s += v * dt;
    if (!sl.arr && sl.s >= L) {
      sl.arr = true;
      FLUX.arrived++;
      if (hitLayers(list.pos[6 * j], list.pos[6 * j + 1], list.pos[6 * j + 2],
        list.dir[3 * j], list.dir[3 * j + 1], list.dir[3 * j + 2], L) === 4) FLUX.four++;
    }
    if (sl.s > L + 1.4) { sl.idx = -1; sl.s = 0; sl.arr = false; continue; }
    const s = Math.min(sl.s, L);
    // fade the last few metres so the arrivals do not saturate the detector
    const fade = Math.min(1, Math.max(0.10, (L - s) / 4.0));
    const hx = list.pos[6 * j] + list.dir[3 * j] * s;
    const hy = list.pos[6 * j + 1] + list.dir[3 * j + 1] * s;
    const hz = list.pos[6 * j + 2] + list.dir[3 * j + 2] * s;
    const st = Math.max(0, s - tail);
    pos[6 * i] = hx; pos[6 * i + 1] = hy; pos[6 * i + 2] = hz;
    pos[6 * i + 3] = list.pos[6 * j] + list.dir[3 * j] * st;
    pos[6 * i + 4] = list.pos[6 * j + 1] + list.dir[3 * j + 1] * st;
    pos[6 * i + 5] = list.pos[6 * j + 2] + list.dir[3 * j + 2] * st;
    col[6 * i] = 0.30 * fade; col[6 * i + 1] = 0.78 * fade; col[6 * i + 2] = 1.0 * fade;
    col[6 * i + 3] = 0; col[6 * i + 4] = 0.03; col[6 * i + 5] = 0.06;
    hp[3 * i] = hx; hp[3 * i + 1] = hy; hp[3 * i + 2] = hz;
    hc[3 * i] = 0.35 * fade; hc[3 * i + 1] = 0.90 * fade; hc[3 * i + 2] = 1.15 * fade;
  }
  cometGeo.attributes.position.needsUpdate = true;
  cometGeo.attributes.color.needsUpdate = true;
  headGeo.attributes.position.needsUpdate = true;
  headGeo.attributes.color.needsUpdate = true;
  if (FLUX.on) updateFluxStat();
}
function setFlux(on) {
  FLUX.on = !!on;
  VIS.flux = FLUX.on; saveVis();
  $('flux-on').checked = FLUX.on;
  fluxGroup.visible = FLUX.on;
  if (FLUX.on) resetFlux();
  updateFluxStat();
  syncVisualUi();
}
function setFluxSource(src) {
  if (!FLUX.lists[src]) return;
  FLUX.src = src;
  $('flux-src').value = src;
  if (FLUX.on) resetFlux();
  else { setTrails(); updateFluxStat(); }
}
function setFluxSpeed(mult) {
  FLUX.speed = Math.max(1, Math.min(20000, +mult));
  VIS.fluxSpeed = FLUX.speed; saveVis();
  $('flux-speed').value = FLUX.speed;
  $('flux-speed-val').textContent = '×' + fmtInt(FLUX.speed);
  syncVisualUi();
}
function getFluxStats() {
  const list = FLUX.lists[FLUX.src];
  return { src: FLUX.src, n: list.n, exposure_s: list.exposure_s,
    rate_hz: list.rate_hz, clock_s: FLUX.clock, played: FLUX.played,
    arrived: FLUX.arrived, four_layers: FLUX.four,
    active: FLUX.slots.filter((s) => s.idx >= 0).length };
}

// --------------------------------------------------------------- screenshot
function captureCanvas() {
  renderFrame();
  return canvas.toDataURL('image/png');
}
function screenshot() {
  const url = captureCanvas();
  const a = document.createElement('a');
  const ts = new Date().toISOString().replace(/[:.]/g, '-').slice(0, 19);
  a.download = 'megiddo_scene_' + MODE + (FLUX.on ? '_flux' : '') + '_' + ts + '.png';
  a.href = url;
  document.body.appendChild(a);
  a.click();
  a.remove();
  return url.length;
}
function setHud(show) { document.body.classList.toggle('nohud', !show); }

// ----------------------------------------------------------------- wiring
function makeAccordions() {
  document.querySelectorAll('#panel section').forEach((sec) => {
    const h2 = sec.querySelector('h2');
    if (!h2) return;
    let body = sec.querySelector(':scope > .sec-body');
    if (!body) {
      body = document.createElement('div');
      body.className = 'sec-body';
      let n = h2.nextSibling;
      while (n) {
        const nx = n.nextSibling;
        body.appendChild(n);
        n = nx;
      }
      sec.appendChild(body);
    }
    h2.classList.add('acc');
    const car = document.createElement('span');
    car.className = 'caret2';
    car.textContent = sec.classList.contains('collapsed') ? '▸' : '▾';
    h2.appendChild(car);
    h2.addEventListener('click', () => {
      sec.classList.toggle('collapsed');
      car.textContent = sec.classList.contains('collapsed') ? '▸' : '▾';
    });
  });
}
function wire() {
  buildRows();
  buildStudiesPanel();
  buildPresets();
  buildClips();
  renderChecks();
  renderInfo();
  makeAccordions();
  buildVisualPanel();
  $('terrain-op').addEventListener('input', (e) => setTerrainOpacity(e.target.value));
  $('shot').addEventListener('click', screenshot);
  $('badge').addEventListener('click', () => $('checks').classList.toggle('open'));
  $('checks-close').addEventListener('click', () => $('checks').classList.remove('open'));
  document.querySelectorAll('[data-mode]').forEach((b) =>
    b.addEventListener('click', () => setMode(b.dataset.mode)));
  document.querySelectorAll('input[name="heatvar"]').forEach((r) =>
    r.addEventListener('change', (e) => setHeatVar(e.target.value)));
  document.querySelectorAll('input[name="ptvar"]').forEach((r) =>
    r.addEventListener('change', (e) => setPointColour(e.target.value)));
  $('pt-size').addEventListener('input', (e) => setPointSize(e.target.value));
  $('pt-depth').addEventListener('change', (e) => setPointDepth(e.target.checked));
  $('xray-s').addEventListener('input', (e) => setXray(e.target.value));
  $('flux-on').addEventListener('change', (e) => setFlux(e.target.checked));
  $('flux-src').addEventListener('change', (e) => setFluxSource(e.target.value));
  $('flux-speed').addEventListener('input', (e) => setFluxSpeed(e.target.value));
  $('tel-fold').addEventListener('click', () => {
    $('telemetry').classList.toggle('folded');
    $('tel-fold').textContent = $('telemetry').classList.contains('folded') ? '+' : '–';
  });
  const detClose = $('det-close');
  if (detClose) detClose.addEventListener('click', () => {
    state.e02_detection = false;
    const cb = $('ly-e02_detection');
    if (cb) cb.checked = false;
    applyLayers();
  });
  const detFold = $('det-fold');
  if (detFold) detFold.addEventListener('click', () => {
    const b = $('det-body');
    b.classList.toggle('hidden');
    detFold.textContent = b.classList.contains('hidden') ? '+' : '–';
  });
  $('btn-tel').addEventListener('click', () => {
    document.body.classList.toggle('tel-open');
    document.body.classList.remove('panel-open');
  });
  const narrow = () => window.matchMedia('(max-width:760px)').matches;
  const setPanelOpen = (open) => {
    document.body.classList.toggle('panel-open', open);
    $('btn-menu').classList.toggle('on', open);
  };
  $('btn-menu').addEventListener('click', () => setPanelOpen(!document.body.classList.contains('panel-open')));
  $('fold').addEventListener('click', () => {
    if (narrow()) setPanelOpen(false);
    else {
      $('panel').classList.toggle('folded');
      $('fold').textContent = $('panel').classList.contains('folded') ? '+' : '–';
    }
  });
  window.addEventListener('keydown', (e) => {
    if (e.target && (e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT')) return;
    if (e.key === 'h' || e.key === 'H') setHud(document.body.classList.contains('nohud'));
  });
  window.addEventListener('resize', resize);
}

function resize() {
  const w = window.innerWidth, h = window.innerHeight;
  renderer.setSize(w, h, false);
  camera.aspect = w / h;
  camera.updateProjectionMatrix();
  makeTargets();
}

// -------------------------------------------------------------------- loop
let frames = 0, lastT = performance.now(), lastTel = 0;
function animate() {
  requestAnimationFrame(animate);
  const tnow = performance.now();
  const dt = Math.min(0.1, (tnow - lastT) / 1000);
  lastT = tnow;
  controls.update();
  if (scene.fog) {
    const d = camera.position.distanceTo(controls.target);
    const den = Math.max(0.1, VIS.fogDensity);
    fog.near = Math.max(0.05, d * 1.7 / den);
    fog.far = Math.max(fog.near + 1, d * 7.5 / den);
  }
  if (FLUX.on) updateFlux(dt);
  updateProbe();
  updateScale();
  renderFrame();
  fpsFrames++;
  if (tnow - fpsT > 1000) {
    fps = Math.round(fpsFrames * 1000 / (tnow - fpsT));
    fpsFrames = 0; fpsT = tnow;
  }
  if (tnow - lastTel > 400) { updateTelemetry(); lastTel = tnow; }
  if (frames === 2) {
    $('loading').style.display = 'none';
    window.__VIEWER_READY__ = true;
  }
  frames++;
}

// --------------------------------------------------------------------- API
function canvasHash() {
  const url = captureCanvas();
  let h = 2166136261;
  for (let i = 0; i < url.length; i += 3) {
    h ^= url.charCodeAt(i);
    h = Math.imul(h, 16777619);
  }
  return { hash: h >>> 0, len: url.length };
}
window.viewerApi = {
  setLayer: (id, on) => {
    state[id] = !!on;
    const cb = $('ly-' + id);
    if (cb) cb.checked = !!on;
    const cb2 = $('ly-e02-' + id);
    if (cb2) cb2.checked = !!on;
    syncVisFromLayers();
    applyLayers();
  },
  getLayer: (id) => !!state[id],
  toggleLayer: (id) => { viewerApi.setLayer(id, !state[id]); return !!state[id]; },
  getLayers: () => JSON.parse(JSON.stringify(LAYERS.map((d) => ({ id: d.id, study: d.study,
    group: d.group, parent: d.parent || null, label: d.label, kind: d.kind,
    badge: d.badge || null, pending: !!d.pending, on: !!state[d.id] })))),
  setStudy,
  getStudy: () => ({ active: STUD.active, E02: JSON.parse(JSON.stringify(
    { ...STUD.E02, toy: STUD.E02.toy ? { seed: STUD.E02.toy.seed, n: STUD.E02.toy.n,
      n3: STUD.E02.toy.n3, T: STUD.E02.toy.T, L: STUD.E02.toy.L } : null })) }),
  setStudyControl,
  setStudyLayer: (id, on) => viewerApi.setLayer(id, on),
  setExposure: (T) => { setExposure(T); return STUD.E02.T; },
  drawToy: (seed) => drawToy(seed),
  getToy: () => (STUD.E02.toy ? JSON.parse(JSON.stringify({ seed: STUD.E02.toy.seed,
    n: STUD.E02.toy.n, bsum: STUD.E02.toy.bsum, ssum: STUD.E02.toy.ssum,
    n3: STUD.E02.toy.n3, T: STUD.E02.toy.T, L: STUD.E02.toy.L,
    sigma: STUD.E02.toy.sigma, family: STUD.E02.toy.family })) : null),
  getMapStats: (q) => { const s = mapStats(q); return { unit: s.unit, vmax: s.vmax,
    ramp: s.ramp, pending: !!s.pending, kind: s.kind || null,
    family: s.family || null }; },
  getDetection: () => (D.capability ? JSON.parse(JSON.stringify({
    sizes: D.capability.sizes, tdet: D.capability.tdet.length,
    families: ['expected', 'measured'], bin_deg: D.capability.meta.bin_deg })) : null),
  setPreset,
  setCamera: (p, t) => {
    applyView(V(p[0], p[1], p[2]), V(t[0], t[1], t[2]));
    VIS.fov = camera.fov;
    saveVis();
    syncVisualUi();
  },
  setClip, setTerrainOpacity,
  setTerrainOverburden: (on) => viewerApi.setVisual('terrainColour',
    on ? 'overburden' : 'none'),
  setMode, getMode: () => MODE,
  setHeatVar, setPointSize, setPointColour, setPointDepth, setXray, setEffects,
  setFlux, setFluxSource, setFluxSpeed, getFluxStats,
  setVisual: (k, v) => {
    if (!(k in VIS_DEFAULTS)) throw new Error('unknown visual setting ' + k);
    setVis(k, v);
    return VIS[k];
  },
  getVisual: () => JSON.parse(JSON.stringify(VIS)),
  resetVisual: () => {
    resetVis();
    setMode(VIS.mode || 'rock');
    document.querySelectorAll('[data-vpreset]').forEach((b) => b.classList.remove('on'));
    applyVisual();
    syncVisualUi();
  },
  applyVisualPreset,
  setBarLayer: (l, on) => {
    VIS.barLayers[l] = !!on;
    saveVis();
    applyVisual();
    syncVisualUi();
    return VIS.barLayers[l];
  },
  getTelemetry: () => { updateTelemetry(); return JSON.parse(JSON.stringify(TEL)); },
  getChecks: () => D.checks.map((c) => ({ name: c.name, pass: !!c.pass, value: c.value })),
  getState: () => ({
    camera: camera.position.toArray(), target: controls.target.toArray(), up: camera.up.toArray(),
    fov: camera.fov, mode: MODE, tunnelMode: VIS.tunnelMode, flux: FLUX.on,
    effects: VIS.bloom, visual: JSON.parse(JSON.stringify(VIS)),
    autoRotate: controls.autoRotate, damping: controls.enableDamping,
    clips: JSON.parse(JSON.stringify(
      Object.fromEntries(CLIP_KEYS.map((k) => [k, { on: clipState[k].on, off: clipState[k].off,
        flip: clipState[k].flip }])))),
    activeClips: activeClips.length,
    layers: Object.fromEntries(LAYERS.map((d) => [d.id, !!state[d.id]])),
    visible3d: Object.fromEntries(LAYERS.map((d) => [d.id,
      LAYER_OBJ[d.id] ? LAYER_OBJ[d.id][0].visible : false])),
    bars: VIS.barLayers.map((v, l) => barLayerGroups[l].visible),
    env: envFace.visible,
  }),
  lineOfSight: (x, y, z) => lineOfSight(x, y, z),
  rateAt: (th, ph) => rateAt(th, ph),
  clearProbe: hideProbe,
  captureCanvas, canvasHash, screenshot, setHud,
  ready: true,
};

// ---------------------------------------------------------------------- go
try {
  [terrainMesh, terrainBack, terrainWire, terrainPts, tunnelMesh, tunnelPts]
    .forEach((o) => scene.add(o));
  wire();
  setHeatVar('opacity');
  setPointSize(PT.size);
  setPointColour('elev');
  setPointDepth(true);
  setXray(0.9);
  const savedFov = VIS.fov;
  setPreset('overview');
  VIS.fov = savedFov;
  camera.fov = Math.max(15, Math.min(110, savedFov));
  camera.updateProjectionMatrix();
  setFluxSource('rock');
  setFluxSpeed(VIS.fluxSpeed);
  setMode(VIS.mode || 'rock');
  applyVisual();
  refreshMuonLayers();
  applyLayers();
  if (VIS.flux) setFlux(true);
  updateClips();
  applyLayers();
  updateTelemetry();
  animate();
} catch (e) { fail(e); }
