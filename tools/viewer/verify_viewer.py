#!/usr/bin/env python3
"""Headless verification of reports/scene_viewer.html (viewer v4).

Loads the single self-contained page in Chromium (SwiftShader WebGL) with the
browser context set offline, so a successful run also proves that nothing is
fetched from the network.  Checks that it starts with no console/page errors,
that all 14 build-time geometry checks pass, then exercises the collapsible
"Visual" panel: every toggle and slider is driven programmatically through
viewerApi and a canvas hash proves that the rendered pixels change (or, for HUD
and camera controls, that the DOM/OrbitControls state changes).  It also checks
localStorage persistence and the Reset visuals button, the three visual presets
(Presentation / Analysis / Print), the four terrain modes, the independent
tunnel modes, clipping, view presets, the probe, the telemetry, the 4/4 flux
replay, the HUD-free screenshot and the desktop/phone layouts.

Viewer v4 adds the "Studies" section: every E02 void-scan layer is toggled and
pixel-checked, the pending-layer path is exercised (a temporary manifest with a
missing source is built and inspected), the exposure slider and the seeded
pseudo-experiment are run, and the detection panel is opened.

Viewer v5 adds the "Capability Explorer" shell: the start screen and the three
mode cards, mode 2 disabled with its milestone note, the mode 3 E06
geometry-only preview, the E02 verdict card (size + exposure sliders, sigma_sys
and template-family selectors, T_det table, deficit map, pseudo-experiment),
the guided tour, glossary tooltips, the "explain this number" popover, the spec
sheet with PNG export, and a five-task usability script whose answers are
checked against experiments/reviews/E02_results.md.

Writes reports/figures/viewer_*.png and removes any older viewer_*.png.

    uv run --with playwright python -m playwright install chromium
    uv run --with playwright python tools/viewer/verify_viewer.py

Chromium's system libraries are expected in .cache/pwlibs (copied from
/tmp/opencode/pwlibs on this host); the script adds
.cache/pwlibs/usr/lib/x86_64-linux-gnu to LD_LIBRARY_PATH by default.  PW_LIBS
overrides that path (see README.md).
"""

from __future__ import annotations

import json
import csv
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
PW_LIBS = Path(os.environ.get("PW_LIBS", ROOT / ".cache" / "pwlibs" /
                              "usr" / "lib" / "x86_64-linux-gnu"))
os.environ.setdefault("LD_LIBRARY_PATH", "")
if PW_LIBS.is_dir():
    os.environ["LD_LIBRARY_PATH"] = str(PW_LIBS) + ":" + os.environ["LD_LIBRARY_PATH"]

from playwright.sync_api import sync_playwright  # noqa: E402

HTML = ROOT / "reports" / "scene_viewer.html"
OUT = ROOT / "reports" / "figures"
URL = HTML.as_uri()
ARGS = ["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
        "--ignore-gpu-blocklist"]
PROBLEMS: list[str] = []
N_CHECKS = 14
N_FILES = 10
MAX_MB = 25.0
VIS_KEY = "megiddo.viewer.visual.v2"
SHOTS = ["viewer_start", "viewer_verdict", "viewer_tour", "viewer_spec",
         "viewer_rock", "viewer_experiments_e02", "viewer_experiments_e03",
         "viewer_experiments_e07", "viewer_atlas", "viewer_phone"]
N_VIS_CONTROLS = 50
N_E01_LAYERS = 9
N_E02_LAYERS = 24
N_GLOSSARY = 18
N_EXPERIMENTS = 7

# Base look used while exercising the visual settings: plain render, transparent
# terrain so tracks / gizmos underneath are visible, close overview camera.
BASE = {
    "bloom": False, "bloomStrength": 0.34, "fog": False, "fogDensity": 1.0,
    "floor": True, "tone": "none", "exposure": 1.0, "background": "void",
    "vignette": False, "vignetteStrength": 0.38,
    "mode": "rock",
    "terrainOpacity": 0.5, "terrainWire": False, "terrainShading": "smooth",
    "terrainColour": "none", "heatIso": True, "heatIsoStep": 100,
    "tunnelShow": True, "tunnelMode": "surface", "tunnelColour": "#5fd8ff",
    "tunnelOpacity": 0.55, "env": True, "bars": True, "barColour": "layer",
    "cone": True, "azArrow": True,
    "muonTrue": True, "muonReco": True, "muonSky": True,
    "muonColour": "category", "muonOpacity": 0.55, "muonMax": 400,
    "trailLen": 1.0,
    "north": True, "scale": True, "axes": False, "probe": True,
    "legend": True, "telemetry": True, "badge": True,
    "fov": 45, "autoRotate": False, "autoRotateSpeed": 1.0, "damping": True,
}
VIS_DEFAULTS = dict(BASE)
VIS_DEFAULTS.update({
    "bloom": True, "fog": True, "vignette": True, "tone": "aces",
    "exposure": 1.05, "terrainOpacity": 0.6, "muonSky": False,
    "muonOpacity": 0.4, "flux": False, "fluxSpeed": 500,
})
for _k in ("flux", "fluxSpeed"):
    BASE.setdefault(_k, VIS_DEFAULTS[_k])
VIS_DEFAULTS["barLayers"] = [True, True, True, True]
BASE["barLayers"] = [True, True, True, True]


def need(cond, msg):
    if not cond:
        PROBLEMS.append(msg)
        print("  PROBLEM:", msg)


def settle(page, ms: int = 300):
    page.wait_for_timeout(ms)
    page.evaluate("new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r)))")


def shot(page, name: str, js: str | None = None, ms: int = 600):
    if js:
        page.evaluate(js)
    settle(page, ms)
    page.screenshot(path=str(OUT / f"{name}.png"), timeout=120000)
    print("shot", name)


def state(page):
    return json.loads(page.evaluate("JSON.stringify(viewerApi.getState())"))


def visual(page):
    return json.loads(page.evaluate("JSON.stringify(viewerApi.getVisual())"))


def vhash(page):
    return page.evaluate("viewerApi.canvasHash().hash")


def setv(page, key, value):
    page.evaluate("([k,v])=>viewerApi.setVisual(k,v)", [key, value])


def setv_many(page, values):
    page.evaluate("(o)=>{for(const k of Object.keys(o)) viewerApi.setVisual(k,o[k]);}",
                  values)


def slider(page, sel: str, value):
    page.evaluate(f"(()=>{{const s=document.querySelector({json.dumps(sel)});"
                  f"s.value={value}; s.dispatchEvent(new Event('input'));}})()")


def boxes(page, sels):
    return json.loads(page.evaluate(
        "JSON.stringify(Object.fromEntries(" + json.dumps(sels) + ".map(id=>{"
        "const e=document.getElementById(id); if(!e) return [id,null];"
        "const r=e.getBoundingClientRect();const s=getComputedStyle(e);"
        "return [id,(s.display==='none'||s.visibility==='hidden')?null:"
        "{x:r.x,y:r.y,w:r.width,h:r.height,right:r.right,bottom:r.bottom}];})))"))


def overlap(a, b) -> bool:
    return not (a["right"] <= b["x"] or b["right"] <= a["x"] or
                a["bottom"] <= b["y"] or b["bottom"] <= a["y"])


def layout_checks(page, viewport: str):
    vw = page.evaluate("window.innerWidth")
    vh = page.evaluate("window.innerHeight")
    need(page.evaluate("document.documentElement.scrollWidth") <= vw + 1,
         f"{viewport}: horizontal overflow")
    need(page.evaluate("document.documentElement.scrollHeight") <= vh + 1,
         f"{viewport}: vertical overflow")
    bx = boxes(page, ["panel", "topright", "info", "scale", "legend", "telemetry",
                      "exppanel", "atlaslegend"])
    for k, b in bx.items():
        if b is None:
            continue
        need(b["x"] >= -1 and b["y"] >= -1 and b["right"] <= vw + 1 and b["bottom"] <= vh + 1,
             f"{viewport}: #{k} outside the viewport {b}")
    ids = [k for k, b in bx.items() if b]
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            need(not overlap(bx[ids[i]], bx[ids[j]]),
                 f"{viewport}: #{ids[i]} overlaps #{ids[j]}")


def pixel_check(page, label, change, restore):
    """Assert that `change` alters rendered pixels relative to the current base."""
    h0 = vhash(page)
    change()
    h1 = vhash(page)
    need(h0 != h1, f"visual control {label}: no pixel change")
    restore()


def pending_manifest_test():
    """A manifest layer with a missing source must build as PENDING.

    Writes a throwaway manifest next to E02.json, builds to a temporary file
    (the real reports/scene_viewer.html is untouched) and checks the embedded
    study payload, then removes both files.
    """
    probe = ROOT / "tools" / "viewer" / "studies" / "_verify_pending.json"
    out = Path("/tmp/opencode/viewer_pending_probe.html")
    man = {
        "id": "PENDING_PROBE", "label": "pending probe", "builder": "e02_void_scan",
        "note": "temporary verification manifest", "badge": "PENDING", "controls": [],
        "layers": [
            {"id": "probe_missing", "group": "Probe", "label": "missing source",
             "kind": "none", "badge": "PENDING",
             "sources": ["runs/__does_not_exist__/digi/tracks.npz"]},
            {"id": "probe_present", "group": "Probe", "label": "present source",
             "kind": "none", "badge": "VALID",
             "sources": ["runs/E02_void_centre.json"]},
        ],
    }
    probe.write_text(json.dumps(man))
    exp_probe = ROOT / "tools" / "viewer" / "studies" / "_verify_exp_pending.json"
    exp_man = {
        "id": "EXP_PENDING_PROBE", "panel": "experiments", "order": 99,
        "title": "pending probe", "badge": "PLANNED", "badge_class": "planned",
        "purpose": "temporary verification card", "status": "",
        "sources": ["runs/__does_not_exist__/summary.json"], "results": [],
    }
    exp_probe.write_text(json.dumps(exp_man))
    try:
        r = subprocess.run([sys.executable, str(ROOT / "tools" / "viewer" /
                                                "build_viewer.py"), "--out", str(out)],
                           capture_output=True, text=True, timeout=900)
        need(r.returncode == 0, f"pending-manifest build failed: {r.stderr[-500:]}")
        h = out.read_text() if out.exists() else ""
        need('"PENDING_PROBE"' in h, "probe study missing from the rebuilt HTML")
        need('"id":"probe_missing"' in h and '"pending":true' in h,
             "a missing manifest source did not produce a pending layer")
        need('"id":"probe_present"' in h, "present probe layer missing")
        need('"EXP_PENDING_PROBE"' in h and
             '"id":"EXP_PENDING_PROBE"' in h,
             "experiment probe card missing from the rebuilt HTML")
        need('runs/__does_not_exist__/summary.json' in h,
             "experiment probe does not report its missing source")
        need("experiments (1 pending)" in r.stdout,
             "build output does not report the pending experiment")
        print("pending-manifest rebuild OK")
    finally:
        probe.unlink(missing_ok=True)
        exp_probe.unlink(missing_ok=True)
        out.unlink(missing_ok=True)


def map_hash(page):
    return page.evaluate(
        "(()=>{const c=document.getElementById('cap-map');if(!c)return 0;"
        "const d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;"
        "let h=2166136261;for(let i=0;i<d.length;i+=53){h^=d[i];h=Math.imul(h,16777619);}"
        "return h>>>0;})()")


def start_screen_checks(page):
    """Start screen, mode cards, guided tour and the localStorage memory."""
    print("-- capability start screen")
    need(page.evaluate("getComputedStyle(document.getElementById('capstart')).display")
         != "none", "start screen is not shown on a fresh page")
    need(page.evaluate("document.querySelectorAll('#capstart .cs-mode').length") == 3,
         "start screen must offer three modes")
    need(page.evaluate("document.getElementById('mb-atlas').getAttribute('aria-disabled')")
         in (None, "false"), "mode 2 must be enabled")
    need(page.evaluate(
        "document.querySelector('#capstart .cs-mode[data-capmode=atlas]')"
        ".classList.contains('soon')") is False, "mode 2 start card still disabled")
    note = page.text_content("#cap-modenote") or ""
    need("E03" in note and "provisional" in note.lower() and "geometry-only" in note,
         f"mode note lacks the atlas/provisional/geometry explanation: {note!r}")
    need(page.evaluate("viewerApi.capGet().startVisible") is True,
         "capGet does not report the start screen")
    page.screenshot(path=str(OUT / "viewer_start.png"), timeout=120000)
    print("shot viewer_start")

    # guided tour: skippable, steps advance, remembered after skip
    page.click("#cs-tour")
    settle(page, 350)
    need(page.evaluate("viewerApi.capGet().tourOpen") is True, "tour did not open")
    need("1 / 6" in (page.text_content("#tour-n") or ""), "tour does not start at step 1")
    page.click("#tour-next")
    settle(page, 200)
    need("2 / 6" in (page.text_content("#tour-n") or ""), "tour did not advance")
    need(page.evaluate("document.querySelectorAll('#tour-dots i.on').length") == 1,
         "tour progress dots")
    page.screenshot(path=str(OUT / "viewer_tour.png"), timeout=120000)
    print("shot viewer_tour")
    page.click("#tour-skip")
    settle(page, 150)
    need(page.evaluate("viewerApi.capGet().tourOpen") is False, "tour did not close")
    need(page.evaluate("viewerApi.capGet().tourSeen") is True, "tourSeen not remembered")
    need(page.evaluate(
        "JSON.parse(localStorage.getItem('megiddo.viewer.cap.v1')).tourSeen") is True,
        "tourSeen not written to localStorage")
    need(page.evaluate("viewerApi.capGet().startVisible") is False, "start screen did not close")
    # re-openable with "?"
    page.click("#cap-help")
    settle(page, 200)
    need(page.evaluate("viewerApi.capGet().tourOpen") is True, "? did not re-open the tour")
    page.click("#tour-skip")
    settle(page, 150)


def capability_checks(page):
    """Every new control, the five scripted tasks and the spec sheet."""
    print("-- capability explorer")
    c = json.loads(page.evaluate("JSON.stringify(viewerApi.capGet())"))
    need(c["mode"] == "detect" and abs(c["L"] - 1.0) < 1e-9,
         f"capability defaults: {c}")
    n_gl = page.evaluate("Object.keys(viewerApi.capGlossary()).length")
    need(n_gl == N_GLOSSARY, f"glossary entries: {n_gl}")
    gl_text = page.evaluate(
        "Object.values(viewerApi.capGlossary()).map(x=>x[0]+' '+x[1]).join(' | ')")
    gl_low = gl_text.lower()
    for term in ("z (significance)", "t_det", "targeted", "blind", "σ_sys",
                 "opacity", "transmission", "mc-limited", "exposure", "deficit",
                 "grf", "stereo", "δz", "closure", "line-of-sight",
                 "lower limit", "viewer-safe"):
        need(term in gl_low, f"glossary does not cover {term!r}")

    # --- task 1: T_det for a 1.0 m void, targeted 3 sigma, sigma_sys = 0
    page.evaluate("viewerApi.capSetSigma('0'); viewerApi.capSetL(1.0);"
                  "viewerApi.capSetT(30*86400)")
    settle(page, 250)
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.capGet())"))
    t3_days = g["tdet"]["targeted3_s"] / 86400.0
    need(abs(t3_days - 53.46) < 0.3,
         f"task 1: 1.0 m targeted 3σ T_det = {t3_days:.2f} d (E02_results: 53.5 d)")
    need("53.5 d" in (page.text_content("#v-t3") or ""),
         f"task 1: the card does not show 53.5 d: {page.text_content('#v-t3')!r}")
    print(f"task 1: T_det(1.0 m, 3σ, σ=0) = {t3_days:.2f} d")

    # --- task 2: smallest void detectable in 30 days at the nominal 2 %
    page.evaluate("viewerApi.capSetSigma('0.02'); viewerApi.capSetT(30*86400);"
                  "viewerApi.capSetL(1.0)")
    settle(page, 250)
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.capGet())"))
    need(g["smallest"]["targeted3"] == 1.5,
         f"task 2: smallest targeted 3σ at 30 d = {g['smallest']} (E02_results: 1.5 m)")
    need("1.5 m" in (page.text_content("#v-small-target") or ""),
         "task 2: the card does not show 1.5 m")
    need(g["smallest"]["blind50"] is None,
         "task 2: blind reach at 2 % must be absent (E02_results: no blind row)")
    print("task 2: smallest targeted 3σ at 30 d (2 %) = 1.5 m; blind = none")

    # --- task 3: pseudo-experiment at T = 90 d, L = 1.5 m
    page.evaluate("viewerApi.capSetL(1.5); viewerApi.capSetT(90*86400)")
    settle(page, 200)
    h0 = vhash(page)
    page.click("#cap-toy")
    settle(page, 700)
    toy = json.loads(page.evaluate("JSON.stringify(viewerApi.capGet().toy)"))
    need(toy is not None and toy["n"] > 1000, f"task 3: no toy produced: {toy}")
    need(abs(toy["T"] - 90 * 86400) < 1 and abs(toy["L"] - 1.5) < 1e-9,
         f"task 3: toy T/L = {toy['T']}, {toy['L']}")
    need(page.evaluate("viewerApi.getState().layers.e02_toy") is True,
         "task 3: the toy layer is not drawn")
    need(vhash(page) != h0, "task 3: the toy did not change the 3D view")
    need("90.0 d" in (page.text_content("#cap-toy-out") or ""),
         "task 3: the toy read-out does not show 90 d")
    print(f"task 3: toy seed {toy['seed']}, {toy['n']} counts at 90 d, L 1.5 m")

    # --- task 4: explain a T_det number and see its run id
    btn = page.query_selector("#v-body .vexplain[data-ex='tdet_targeted_3']")
    need(btn is not None, "task 4: no explain button on T_det")
    btn.click()
    settle(page, 200)
    need(page.evaluate("document.getElementById('explain').classList.contains('open')"),
         "task 4: explain popover did not open")
    ex = page.text_content("#explain") or ""
    need("runs/E02_analysis_final/bin3p0_known" in ex,
         f"task 4: explain lacks the run id: {ex[:200]!r}")
    need("T_det" in ex and "Inputs" in ex, "task 4: explain lacks formula/inputs")
    print("task 4: explain shows run runs/E02_analysis_final/bin3p0_known")
    page.keyboard.press("Escape")
    settle(page, 150)

    # --- task 5: click an off-zenith location, get "not yet simulated"
    page.evaluate("viewerApi.setPreset('overview')")
    settle(page, 250)
    p = json.loads(page.evaluate("JSON.stringify(viewerApi.capProject([25,20,33]))"))
    need(p["visible"], f"task 5: the off-zenith point does not project on screen: {p}")
    x, y = p["x"], p["y"]
    need(200 < x < 900 and 150 < y < 820, f"task 5: projected point outside the free canvas: {p}")
    page.mouse.click(x, y)
    settle(page, 350)
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.capGet())"))
    need(g["location"]["kind"] == "off",
         f"task 5: click did not select an off-zenith location: {g['location']}")
    card = page.text_content("#v-body") or ""
    need("not yet simulated" in card.lower() and "E03" in card,
         f"task 5: no 'not yet simulated' message: {card[:200]!r}")
    need(page.query_selector("#cap-snap") is not None, "task 5: no snap button")
    print(f"task 5: off-zenith click at α = {g['location']['alpha']:.1f}° -> not yet simulated")
    page.click("#cap-snap")
    settle(page, 200)
    need(page.evaluate("viewerApi.capGet().location.kind") == "E02",
         "snap back to E02 failed")

    # --- sliders and selectors (live update + pixel change)
    page.evaluate("viewerApi.capSetL(1.0); viewerApi.capSetT(30*86400);"
                  "viewerApi.capSetSigma('0.02'); viewerApi.capSetFamily('expected')")
    settle(page, 250)
    h = vhash(page)
    slider(page, "#cap-L", 0)
    settle(page, 250)
    need(abs(page.evaluate("viewerApi.capGet().L") - 2.0) < 1e-9, "size slider did not set L")
    need(vhash(page) != h, "size slider: no pixel change (void box)")
    need("2.0 m" in (page.text_content("#cap-L-val") or ""), "size label did not update")
    slider(page, "#cap-T", 1.0)
    settle(page, 250)
    need(page.evaluate("viewerApi.capGet().T") > 1e8, "exposure slider did not move")
    need("yr" in (page.text_content("#cap-T-val") or ""), "exposure label did not update")
    before = page.text_content("#v-t3")
    page.select_option("#cap-sigma", "0")
    settle(page, 250)
    need(page.evaluate("viewerApi.capGet().sigma") == "0", "sigma selector did not set 0")
    need(page.text_content("#v-t3") != before, "sigma change did not update T_det")
    mh0 = map_hash(page)
    page.select_option("#cap-family", "measured")
    settle(page, 350)
    need(page.evaluate("viewerApi.capGet().family") == "measured",
         "family selector did not switch")
    need(map_hash(page) != mh0, "family selector did not redraw the deficit map")
    need("MC-LIMITED" in (page.text_content("#v-map-badge") or ""),
         "measured map lacks the MC-LIMITED badge")
    page.select_option("#cap-family", "expected")
    settle(page, 200)

    CLEAN = ("viewerApi.resetVisual(); viewerApi.setMode('rock');"
             "viewerApi.setTerrainOpacity(0.34);"
             "['terrain','tunnel','detector','north','floor']"
             ".forEach(k=>viewerApi.setLayer(k,true));"
             "['cone','muons','reco','sky'].forEach(k=>viewerApi.setLayer(k,false));"
             "document.getElementById('panel').classList.add('folded');"
             "document.getElementById('fold').textContent='+';")

    # the floor scenario must not leak a NaN into the advanced map
    page.select_option("#cap-sigma", "floor")
    settle(page, 250)
    need(page.evaluate("viewerApi.capGet().sigma") == "floor", "floor scenario not set")
    need("not calibrated" in (page.text_content("#v-blind-label") or ""),
         "floor scenario: blind row should be 'not calibrated'")
    page.click("#cap-map-3d")
    settle(page, 500)
    need(abs(page.evaluate("viewerApi.getStudy().E02.sigma") - 2) < 1e-9,
         "floor scenario: the dome sigma is not mapped to a numeric row")
    need(page.evaluate("Number.isFinite(viewerApi.getMapStats('z').vmax)"),
         "floor scenario: the Z map is not finite")
    page.evaluate("viewerApi.setStudy('E01')")
    settle(page, 200)

    # deficit map on the dome
    page.evaluate("viewerApi.capClearToy(); viewerApi.capSetSigma('0');"
                  "viewerApi.capSetL(2.0); viewerApi.capSetT(30*86400);")
    settle(page, 200)
    page.click("#cap-map-3d")
    settle(page, 700)
    need(page.evaluate("viewerApi.getStudy().active") == "E02",
         "show-on-dome did not switch to the E02 study")
    need(page.evaluate("viewerApi.getState().layers.e02_map_dr") is True,
         "the deficit map layer is not on")
    need(page.evaluate("viewerApi.getMapStats('dr').family") == "expected",
         "the dome map is not the expected family")
    page.evaluate(CLEAN + "viewerApi.setStudy('E02');"
                  "viewerApi.getLayers().filter(l=>l.study==='E02')"
                  ".forEach(l=>viewerApi.setStudyLayer(l.id,false));"
                  "viewerApi.setStudyLayer('e02_map_dr',true);"
                  "viewerApi.setLayer('terrain',false);"
                  "viewerApi.setStudyControl('proj','dome');"
                  "viewerApi.setCamera([26,-44,34],[0,0,14.2]);")
    settle(page, 600)
    need(vhash(page) != 0, "the E02 dome map did not draw")

    # full verdict card screenshot at the default question
    page.evaluate("viewerApi.setStudy('E01'); viewerApi.capSnapE02();"
                  "viewerApi.capSetSigma('0.02'); viewerApi.capSetL(1.0);"
                  "viewerApi.capSetT(30*86400);" + CLEAN +
                  "viewerApi.capClearToy(); viewerApi.setTerrainOpacity(0.22);"
                  "viewerApi.setPreset('void');"
                  "viewerApi.setCamera([34,-44,34],[0,0,12]);")
    settle(page, 500)
    page.screenshot(path=str(OUT / "viewer_verdict.png"), timeout=120000)
    print("shot viewer_verdict")
    need(page.evaluate("document.getElementById('v-body').scrollHeight") > 200,
         "verdict card body is empty")
    vb = boxes(page, ["verdict", "modebar", "telemetry", "topright", "panel"])
    for a, b in (("verdict", "topright"), ("verdict", "telemetry"),
                 ("modebar", "topright"), ("verdict", "modebar")):
        if vb[a] and vb[b]:
            need(not overlap(vb[a], vb[b]), f"desktop: #{a} overlaps #{b}")
    need(vb["verdict"]["right"] <= 1441 and vb["verdict"]["bottom"] <= 901,
         f"desktop: verdict outside the viewport: {vb['verdict']}")

    # toy shot at 90 d / 1.5 m
    page.evaluate("viewerApi.capSetL(1.5); viewerApi.capSetT(90*86400);"
                  "viewerApi.capSetSigma('0.02')")
    settle(page, 200)
    page.click("#cap-toy")
    settle(page, 700)
    page.evaluate(CLEAN + "viewerApi.setStudy('E02');"
                  "viewerApi.getLayers().filter(l=>l.study==='E02')"
                  ".forEach(l=>viewerApi.setStudyLayer(l.id,false));"
                  "viewerApi.setStudyLayer('e02_toy',true);"
                  "viewerApi.setLayer('terrain',false);"
                  "viewerApi.setStudyControl('proj','dome');"
                  "viewerApi.setCamera([26,-44,34],[0,0,14.2]);")
    settle(page, 500)
    need(page.evaluate("JSON.stringify(viewerApi.getToy()||null)") != "null",
         "the pseudo-experiment map was not built")

    # --- glossary tooltip
    page.mouse.move(0, 0)
    page.hover("#v-body .gl[data-g='T_det']")
    settle(page, 250)
    need(page.evaluate("getComputedStyle(document.getElementById('gloss-tip')).display")
         != "none", "glossary tooltip did not open")
    tip = page.text_content("#gloss-tip") or ""
    need("live time" in tip, f"glossary tooltip content: {tip!r}")
    print("glossary tooltip OK")

    # --- mode 3 preview (geometry only)
    page.click("#mb-deploy")
    settle(page, 900)
    need(page.evaluate("viewerApi.capGet().mode") == "deploy", "mode 3 did not activate")
    dep = page.text_content("#v-body") or ""
    need("GEOMETRY ONLY" in dep and "142" in dep and "57.5 %" in dep,
         f"deployment preview content: {dep[:200]!r}")
    need(page.evaluate("viewerApi.getState().mode") == "xray",
         "deployment preview should use the X-ray scene")
    page.click("#mb-detect")
    settle(page, 500)
    need(page.evaluate("viewerApi.capGet().mode") == "detect", "mode 1 did not restore")
    need(page.evaluate("document.getElementById('mb-detect').classList.contains('on')")
         and not page.evaluate(
             "document.getElementById('mb-deploy').classList.contains('on')"),
         "mode bar did not clear the deploy highlight")

    # --- spec sheet + PNG export
    page.click("#cap-spec-btn")
    settle(page, 300)
    need(page.evaluate("document.getElementById('specsheet').classList.contains('open')"),
         "spec sheet did not open")
    spec = page.text_content("#spec-body") or ""
    for word in ("4 × 23 bars", "3.05", "46.1", "C01", "s = 0.86", "0.1327",
                 "0.2172", "MC-LIMITED", "PENDING", "T_det table"):
        need(word in spec, f"spec sheet lacks {word!r}")
    page.screenshot(path=str(OUT / "viewer_spec.png"), timeout=120000)
    print("shot viewer_spec")
    with page.expect_download() as dl:
        page.click("#spec-png")
    d = dl.value
    need(d.suggested_filename.endswith(".png"), "spec PNG export name")
    print("spec PNG:", d.suggested_filename)
    page.click("#spec-close")
    settle(page, 150)
    need(not page.evaluate("document.getElementById('specsheet').classList.contains('open')"),
         "spec sheet did not close")

    # the mode bar's Layers & visuals button toggles the advanced panel
    folded = page.evaluate("document.getElementById('panel').classList.contains('folded')")
    page.click("#mb-layers")
    settle(page, 150)
    need(page.evaluate("document.getElementById('panel').classList.contains('folded')")
         != folded, "Layers & visuals button did not toggle the panel")
    page.click("#mb-layers")
    settle(page, 150)
    page.evaluate("document.getElementById('panel').classList.remove('folded');"
                  "document.getElementById('fold').textContent='–';")


def atlas_checks(page):
    """Mode 2: the E03 field, tasks 9-11, provisional styling and the shot."""
    print("-- where can we see? (E03 atlas)")
    h0 = vhash(page)
    page.evaluate("viewerApi.capSetMode('atlas')")
    settle(page, 900)
    need(page.evaluate("viewerApi.capGet().mode") == "atlas", "mode 2 did not activate")
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.atlasGet())"))
    need(len(g["cells"]) == 123, f"atlas cells: {len(g['cells'])}")
    need("1.2 m" in g["answer"] and "1.7 m" in g["answer"],
         f"atlas answer sentence: {g['answer']!r}")
    need("straight above" in g["answer"] and "30°" in g["answer"],
         "atlas answer does not state the zenith / 30° reach")
    need(page.evaluate(
        "getComputedStyle(document.getElementById('atlaslegend')).display") != "none",
        "the atlas colour legend is not shown")
    legend = page.text_content("#atlaslegend") or ""
    need("m" in legend and "nothing" in legend and "tilted station" in legend,
         f"atlas legend lacks the metre scale / grey / tilted note: {legend[:160]!r}")
    need(vhash(page) != h0, "mode 2 did not change the 3D view")

    # --- task 9: Q1 L_min at alpha = 30, 90 d, D/D_rock = 0.5, phi = 0
    csv_val = None
    with (ROOT / "runs" / "E03_atlas" / "e03_atlas.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            if (r["channel"] == "q1" and r["variant"] == "bp_d1l3"
                    and r["metric"] == "L_min_3sigma" and r["T_d"] == "90.0"
                    and r["alpha_deg"] == "30.0" and r["phi_deg"] == "0.0"
                    and abs(float(r["d_frac"]) - 0.5) < 1e-9):
                csv_val = float(r["value"])
    need(csv_val is not None, "task 9: csv row not found")
    page.evaluate("viewerApi.atlasSetQ2(false); viewerApi.atlasSetT(90);"
                  "viewerApi.atlasSetSigma(3); viewerApi.atlasSetD(0.5);"
                  "viewerApi.atlasSetFlux('nominal'); viewerApi.atlasSetPhi(0);"
                  "viewerApi.atlasClear();")
    settle(page, 400)
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.atlasGet())"))
    cell = [c for c in g["cells"] if c["a"] == 30 and c["p"] == 0
            and abs(c["d"] - 0.5) < 1e-9][0]
    need(abs(cell["v"] - csv_val) < 1e-5,
         f"task 9: atlas L_min {cell['v']} != csv {csv_val}")
    need(cell["safe"] is True, "task 9: the alpha=30 cell is not viewer-safe")
    sel = json.loads(page.evaluate("JSON.stringify(viewerApi.atlasSelect(30,0,0.5))"))
    need(sel and sel["a"] == 30, f"task 9: cell selection failed: {sel}")
    settle(page, 300)
    body = page.text_content("#v-body") or ""
    need(f"{csv_val:.2f}" in body, f"task 9: card does not show {csv_val:.2f} m: {body[:200]!r}")
    need("VALID" in body, "task 9: the viewer-safe cell is not badged VALID")
    need("runs/E03_atlas" in body, "task 9: card lacks the run provenance")
    need("S(X)" in body and "m.w.e." in body, "task 9: card lacks X / S(X)")
    need(page.evaluate(
        "(()=>{const c=document.getElementById('atlas-tdet'); if(!c) return 0;"
        "const d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;"
        "let n=0; for(let i=3;i<d.length;i+=4) if(d[i]) n++; return n;})()") > 100,
        "task 9: the T_det curve canvas is blank")
    print(f"task 9: Q1 L_min(α=30, 90 d, D=0.5, φ=0) = {cell['v']:.3f} m (csv {csv_val:.3f})")

    # --- explain a cell
    page.evaluate("document.querySelector('#v-body .vexplain[data-ex=atlas_cell]').click()")
    settle(page, 250)
    ex = page.text_content("#explain") or ""
    need("e03_atlas.csv" in ex and "E03_atlas" in ex,
         f"task 9: explain lacks the csv/run record: {ex[:180]!r}")
    page.keyboard.press("Escape")

    # --- task 10: Q2 provisional with intervals and a different style
    page.evaluate("viewerApi.atlasSetQ2(true)")
    settle(page, 600)
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.atlasGet())"))
    need(g["q2"] is True and all(c["q2"] for c in g["cells"]),
         "task 10: Q2 toggle did not switch the field")
    q2cell = [c for c in g["cells"] if c["a"] == 30 and c["p"] == 225
              and abs(c["d"] - 0.5) < 1e-9][0]
    need(q2cell["lo"] is not None and q2cell["hi"] is not None,
         f"task 10: Q2 cell has no interval: {q2cell}")
    need(q2cell["safe"] is False, "task 10: a Q2 row must never be viewer-safe")
    body = page.text_content("#v-body") or ""
    need("≈" in body and "[" in body and "–" in body,
         "task 10: the blind values are not shown with an interval")
    need("PROVISIONAL" in body.upper(), "task 10: no provisional badge")
    need("viewer-safe" in body.lower() and "linearisation" in body.lower(),
         "task 10: no reason line for the provisional blind branch")
    need(page.evaluate("document.querySelectorAll('#v-body .atlas-prov').length") >= 3,
         "task 10: the provisional values are not styled differently")
    need(page.evaluate("document.querySelectorAll('#v-body .atlas-reason').length") == 1,
         "task 10: the provisional reason box is missing")
    page.evaluate("viewerApi.atlasSelect(30,225,0.5)")
    settle(page, 250)
    body = page.text_content("#v-body") or ""
    need("PROVISIONAL" in body and f"[{q2cell['lo']:.2f}–{q2cell['hi']:.2f}]" in body,
         "task 10: the selected Q2 cell lacks its interval/badge")
    print(f"task 10: Q2 α=30, φ=225: ≈ {q2cell['v']:.2f} "
          f"[{q2cell['lo']:.2f}–{q2cell['hi']:.2f}] m, PROVISIONAL")

    # --- task 11: alpha = 50/60 needs a tilted station
    note = page.evaluate("viewerApi.atlasTiltCard()")
    settle(page, 300)
    body = page.text_content("#v-body") or ""
    need("needs a tilted station" in body and "50–60" in body,
         f"task 11: no tilted-station note: {body[:200]!r}")
    need("Part 2" in body, "task 11: the Part-2 note is missing")
    need("tilted station" in (note or ""), "task 11: API note missing")
    print("task 11: α = 50–60° card says 'needs a tilted station (Part 2)'")

    # --- Q1 alpha >= 40 is a lower limit, not a validated number
    page.evaluate("viewerApi.atlasSetQ2(false); viewerApi.atlasSelect(40,0,0.5)")
    settle(page, 300)
    body = page.text_content("#v-body") or ""
    need("LOWER LIMIT" in body, "α ≥ 40° cell is not badged LOWER LIMIT")
    need("≥" in body, "α ≥ 40° value is not printed as a lower limit")
    page.evaluate("viewerApi.atlasClear()")

    # --- controls: exposure, significance, depth, flux, slice
    for js, check in (
            ("viewerApi.atlasSetT(30)", lambda g: g["T"] == 30 and "30 d" in g["answer"]),
            ("viewerApi.atlasSetT(365.25)", lambda g: g["T"] == 365.25 and "1 yr" in g["answer"]),
            ("viewerApi.atlasSetSigma(5)", lambda g: g["sigma"] == 5),
            ("viewerApi.atlasSetD(0.25)", lambda g: abs(g["dfrac"] - 0.25) < 1e-9),
            ("viewerApi.atlasSetFlux('optimistic')",
             lambda g: g["flux"] == "optimistic" and "Optimistic" in g["answer"])):
        page.evaluate(js)
        settle(page, 150)
        gg = json.loads(page.evaluate("JSON.stringify(viewerApi.atlasGet())"))
        need(check(gg), f"atlas control failed after {js}: {gg['answer'][:120]}")
    h1 = vhash(page)
    page.evaluate("viewerApi.atlasSetPhi(180)")
    settle(page, 500)
    gg = json.loads(page.evaluate("JSON.stringify(viewerApi.atlasGet())"))
    need(gg["phi"] == 180, "the slice phi control did not rotate the fan")
    need(vhash(page) != h1, "the slice phi control did not change the 3D view")
    print("atlas controls: exposure / significance / depth / flux / slice OK")

    # --- clean desktop shot (Q1, 90 d, D 0.5, slice SW)
    page.evaluate("viewerApi.atlasSetQ2(false); viewerApi.atlasSetT(90);"
                  "viewerApi.atlasSetSigma(3); viewerApi.atlasSetD(0.5);"
                  "viewerApi.atlasSetFlux('nominal'); viewerApi.atlasSetPhi(225);"
                  "viewerApi.atlasClear(); viewerApi.expPanel(false);")
    settle(page, 900)
    layout_checks(page, "desktop")
    page.screenshot(path=str(OUT / "viewer_atlas.png"), timeout=120000)
    print("shot viewer_atlas")

    # --- the mode-2 tour gained one step
    page.evaluate("viewerApi.capTour(true)")
    settle(page, 250)
    need("1 / 1" in (page.text_content("#tour-n") or ""),
         "mode 2 tour is not a single step")
    need("Where can we see?" in (page.text_content("#tour-h") or ""),
         "mode 2 tour step does not name the atlas mode")
    need("sphere" in (page.text_content("#tour-b") or "").lower()
         and "slice" in (page.text_content("#tour-b") or "").lower(),
         "mode 2 tour step does not describe the field / slice")
    page.click("#tour-skip")
    settle(page, 150)

    # back to mode 1 for the rest of the suite
    page.evaluate("viewerApi.capSetMode('detect')")
    settle(page, 600)
    need(page.evaluate("viewerApi.capGet().mode") == "detect", "mode 1 did not restore")


def exp_rows(page, eid: str, needle: str):
    """Cells of the first results row of card `eid` containing `needle`."""
    return json.loads(page.evaluate(
        "(() => {const c=document.getElementById('expcard-" + eid + "');"
        "if(!c) return '[]';"
        "const tr=[...c.querySelectorAll('tr')].find(r=>r.textContent.includes(" +
        json.dumps(needle) + "));"
        "return JSON.stringify(tr ? [...tr.children].map(td=>td.textContent.trim()) : []);"
        "})()"))


def experiment_checks(page):
    """The Simulation Experiments section: cards, tasks 6-8, persistence, shots."""
    print("-- simulation experiments")
    page.evaluate("viewerApi.expClear(); viewerApi.expPanel(true);"
                  "viewerApi.setStudy('E01');"
                  "viewerApi.resetVisual(); viewerApi.setVisual('bloom',false);"
                  "viewerApi.setVisual('vignette',false);"
                  "['muons','reco','sky','north','cone'].forEach(k=>viewerApi.setLayer(k,false));"
                  "['terrain','tunnel','detector','floor'].forEach(k=>viewerApi.setLayer(k,true));"
                  "viewerApi.setMode('rock');")
    settle(page, 300)
    need(page.evaluate("getComputedStyle(document.getElementById('exppanel')).display")
         != "none", "the experiments panel is not shown on a desktop")
    exps = json.loads(page.evaluate("JSON.stringify(viewerApi.getExperiments())"))
    need(len(exps) == N_EXPERIMENTS, f"experiment cards: {len(exps)}")
    ids = [e["id"] for e in exps]
    print("experiments:", ids)
    need(ids == ["E02", "E04", "E06", "E07", "S01", "E03", "C01"],
         f"experiment order: {ids}")
    badges = {e["id"]: e["badge"] for e in exps}
    need(badges["E02"] == "VALID" and badges["E04"] == "PROVISIONAL"
         and badges["E06"] == "VALID" and badges["E07"] == "RUNNING"
         and badges["S01"] == "ACCEPTED" and badges["E03"] == "VALID"
         and badges["C01"] == "OPEN QUESTION", f"badges: {badges}")
    need(not any(e["pending"] for e in exps), "an experiment card is PENDING")
    need(page.evaluate("document.querySelectorAll('#exp-list .expcard').length")
         == N_EXPERIMENTS, "rendered cards do not match the payload")
    for e in exps:
        need(bool(e["purpose"]) and bool(e["title"]), f"card {e['id']} lacks a title/purpose")

    # --- E02: six void boxes + the deficit dome, results under the card
    h0 = vhash(page)
    page.evaluate("document.getElementById('expcard-E02').click()")
    settle(page, 700)
    e02 = json.loads(page.evaluate("JSON.stringify(viewerApi.expGet())"))
    need(e02["sel"] == ["E02"] and e02["visible"]["E02"], f"E02 selection: {e02}")
    need(vhash(page) != h0, "selecting E02 did not change the 3D view")
    dome = json.loads(page.evaluate("JSON.stringify(viewerApi.expDome('E02'))"))
    need(dome and dome["unit"] == "Hz" and dome["L"] == 1.5, f"E02 dome map: {dome}")
    cells = exp_rows(page, "E02", "1.0")
    need("33.5 h" in (page.text_content("#expcard-E02") or ""),
         "E02 T_det table does not show 33.5 h")
    need(len(cells) >= 2, "E02 T_det table row not found")
    shot(page, "viewer_experiments_e02", ms=900)

    # --- task 6: E04 blind L_min for delta = 1 %, ell = 3 m at 90 d
    page.evaluate("document.getElementById('expcard-E04').click()")
    settle(page, 400)
    row = exp_rows(page, "E04", "ℓ 3 m")
    print("task 6: E04 blind L_min row:", row)
    need(len(row) == 4, f"task 6: E04 row not found: {row}")
    need(row[0] == "δ 1 % · ℓ 3 m", f"task 6: wrong row: {row[0]}")
    need(row[1] == "2.00" and row[2] == "1.74" and row[3] == "1.73",
         f"task 6: blind L_min row is {row} (E04_results: 2.00 / 1.74 / 1.73)")
    btn = page.evaluate(
        "(() => {const c=document.getElementById('expcard-E04');"
        "const tr=[...c.querySelectorAll('tr')].find(r=>r.textContent.includes('ℓ 3 m'));"
        "const b=[...tr.querySelectorAll('button.vexplain')][1];"
        "if(!b) return null; b.click(); return true;})()")
    need(btn is True, "task 6: no explain button on the 90 d cell")
    settle(page, 250)
    ex = page.text_content("#explain") or ""
    need("E04_results.md" in ex and "runs/E04_main_r1" in ex,
         f"task 6: explain lacks the source/run: {ex[:160]!r}")
    page.evaluate("document.getElementById('explain').classList.remove('open')")

    # --- task 7: E07 layout (iii), five stations and its coverage number
    page.evaluate("document.getElementById('expcard-E07').click()")
    settle(page, 500)
    g0 = json.loads(page.evaluate("JSON.stringify(viewerApi.expGet())"))
    need(g0["groups"]["E07"] == "L1_two_stations", f"E07 default layout: {g0['groups']}")
    h1 = vhash(page)
    page.evaluate(
        "document.querySelector('#expcard-E07 button.expg[data-g=\"L3_tilted\"]').click()")
    settle(page, 700)
    g1 = json.loads(page.evaluate("JSON.stringify(viewerApi.expGet())"))
    need(g1["groups"]["E07"] == "L3_tilted", f"task 7: layout (iii) not selected: {g1}")
    e07 = json.loads(page.evaluate("JSON.stringify(viewerApi.getExperiments())"))[3]
    need(e07["group"] == "L3_tilted", "task 7: the card does not report layout (iii)")
    grp = [g for g in e07["groups"] if g["id"] == "L3_tilted"][0]
    need(grp["stations"] == 5, f"task 7: layout (iii) has {grp['stations']} stations")
    need(vhash(page) != h1, "task 7: switching the layout did not change the 3D view")
    row = exp_rows(page, "E07", "covered ≥ 2")
    print("task 7: layout (iii) row:", row)
    need(row and row[3] == "85.6 %", f"task 7: coverage row {row}")
    shot(page, "viewer_experiments_e07", ms=900)

    # --- task 8: C01 is an open question, not a number
    page.evaluate("document.getElementById('expcard-C01').click()")
    settle(page, 350)
    c01 = page.text_content("#expcard-C01") or ""
    need("OPEN QUESTION" in c01, "task 8: C01 badge missing")
    need("plane-spacing" in c01, f"task 8: C01 open question not stated")
    need("0.86" in c01 and "0.2172" in c01, "task 8: C01 findings missing")
    print("task 8: C01 shows the open question (s = 0.86, awaiting plane spacing)")

    # --- keep others: overlay, persistence, and the other experiment scenes
    page.evaluate("viewerApi.expKeep(true); viewerApi.expSelect('E02');"
                  "viewerApi.expSelect('E06');")
    settle(page, 700)
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.expGet())"))
    need(g["keep"] is True, "keep-others flag not set")
    need(set(g["sel"]) == {"C01", "E02", "E06"}, f"multi-select: {g['sel']}")
    need(g["visible"]["E02"] and g["visible"]["E06"], f"overlay visibility: {g['visible']}")
    e06 = json.loads(page.evaluate("JSON.stringify(viewerApi.getExperiments())"))[2]
    need(e06["groups"][0]["stations"] == 142, f"E06 candidates: {e06['groups']}")
    need("57.5 %" in (page.text_content("#expcard-E06") or ""),
         "E06 coverage numbers missing")
    stored = json.loads(page.evaluate(
        "localStorage.getItem('megiddo.viewer.experiments.v1')"))
    need(stored["keep"] is True and set(stored["sel"]) == {"C01", "E02", "E06"},
         f"experiment selection not persisted: {stored}")
    page.evaluate("viewerApi.expKeep(false); viewerApi.expClear();"
                  "viewerApi.expSelect('E03');")
    settle(page, 600)
    page.evaluate("document.getElementById('expcard-E03')"
                  ".scrollIntoView({block:'start'});")
    settle(page, 300)
    e3 = page.text_content("#expcard-E03") or ""
    need("Q1 targeted atlas" in e3 and "Q2 blind atlas" in e3,
         "E03 card lacks the Q1/Q2 headline tables")
    need("1.68" in e3 and "2.22" in e3,
         "E03 Q1 table does not show the 30°/45° L_min")
    need("PROVISIONAL" in e3.upper() and "≈ 2." in e3,
         "E03 Q2 table is not provisional with an interval")
    need(page.evaluate(
        "document.querySelectorAll('#expcard-E03 .expimg').length") == 3,
        "E03 card does not embed its three figures")
    need(page.evaluate(
        "document.querySelectorAll('#expcard-E03 table.etab.prov').length") == 1,
        "E03 Q2 table is not styled as provisional")
    exp_badge = [e for e in json.loads(
        page.evaluate("JSON.stringify(viewerApi.getExperiments())"))
        if e["id"] == "E03"][0]
    need("PROVISIONAL" in (exp_badge.get("badge_note") or "").upper()
         and "Q1" in (exp_badge.get("badge_note") or ""),
         f"E03 badge note: {exp_badge.get('badge_note')!r}")
    shot(page, "viewer_experiments_e03", ms=1000)
    page.evaluate("viewerApi.expSelect('S01')")
    settle(page, 500)
    s01 = page.text_content("#expcard-S01") or ""
    need("ACCEPTED" in s01, "S01 is not badged ACCEPTED")
    need("1.107" in s01 and "0.062" in s01,
         "S01 does not show the joint a = 1.107 ± 0.062")
    need("1.074" in s01 and "1.140" in s01,
         "S01 per-anchor table is missing the L4/L3 amplitudes")
    need("superseded" in s01.lower() and "1.67" in s01,
         "S01 does not mark the old 1.67 ± 0.53 joint as superseded")
    need(page.evaluate(
        "document.querySelectorAll('#expcard-S01 .expimg').length") == 1,
        "S01 amplitude figure missing")
    page.evaluate("viewerApi.expKeep(false); viewerApi.expClear();"
                  "viewerApi.expSelect('E06')")
    settle(page, 400)
    g = json.loads(page.evaluate("JSON.stringify(viewerApi.expGet())"))
    need(g["sel"] == ["E06"] and not g["visible"]["E02"] and g["visible"]["E06"],
         f"keep-others off did not isolate E06: {g}")

    # --- panel collapse and the mode-bar button
    page.evaluate("document.getElementById('exp-fold').click()")
    settle(page, 150)
    need(page.evaluate("document.getElementById('exppanel').classList.contains('folded')"),
         "the experiments panel did not collapse")
    need(page.evaluate("getComputedStyle(document.getElementById('exp-body')).display")
         == "none", "the collapsed experiments panel still shows its body")
    page.evaluate("document.getElementById('exp-fold').click()")
    settle(page, 150)
    page.evaluate("document.getElementById('mb-exp').click()")
    settle(page, 150)
    need(page.evaluate("getComputedStyle(document.getElementById('exppanel')).display")
         == "none", "the mode-bar button did not hide the experiments panel")
    page.evaluate("document.getElementById('mb-exp').click()")
    settle(page, 150)
    need(page.evaluate("getComputedStyle(document.getElementById('exppanel')).display")
         != "none", "the mode-bar button did not reopen the experiments panel")

    # --- the tour gained one step for the new section
    page.evaluate("viewerApi.capTour(true)")
    settle(page, 200)
    for _ in range(5):
        page.click("#tour-next")
        settle(page, 150)
    need("6 / 6" in (page.text_content("#tour-n") or ""), "the tour has no experiments step")
    need("Simulation Experiments" in (page.text_content("#tour-b") or ""),
         "the last tour step does not describe the experiments panel")
    page.click("#tour-skip")
    settle(page, 150)
    page.evaluate("viewerApi.expClear()")
    settle(page, 200)



def main() -> int:
    if not HTML.exists():
        raise SystemExit(f"missing {HTML}; run build_viewer.py first")
    html = HTML.read_text()
    for pat in (r"<script[^>]+\bsrc=", r"<link[^>]+\bhref=", r"@import",
                r"unpkg\.com", r"cdn\.jsdelivr", r"<base\b"):
        need(re.search(pat, html, re.I) is None, f"HTML is not self-contained: {pat}")
    for m in re.finditer(r"""(?:src|href)\s*=\s*["'](https?://[^"']+)""", html, re.I):
        need(False, f"HTML references an external resource: {m.group(1)}")
    size_mb = HTML.stat().st_size / 1e6
    print(f"HTML {size_mb:.2f} MB")
    need(size_mb <= MAX_MB, f"HTML larger than {MAX_MB} MB")
    need("importmap" not in html, "HTML still uses an import map")
    need(re.search(r"<script\s+type=[\"']module[\"']", html) is not None,
         "no inline module script found")
    need("megiddo.viewer.visual.v2" in html, "visual settings/localStorage hook missing")
    need("<section id=\"sec-visual\"" in html or "<section id='sec-visual'" in html,
         "Visual panel section missing from the template output")
    need("id=\"sec-studies\"" in html, "Studies section missing from the template output")
    need('"label":"E02 void scan"' in html, "E02 study payload missing")
    need("megiddo.viewer.studies.v1" in html, "study settings/localStorage hook missing")
    need('id="capstart"' in html, "Capability Explorer start screen missing")
    need('id="modebar"' in html and 'id="verdict"' in html and 'id="specsheet"' in html,
         "Capability Explorer shell elements missing")
    need("megiddo.viewer.cap.v1" in html,
         "Capability Explorer localStorage hook missing")
    need('"capability":{' in html, "capability payload missing from the page")
    need('"minL":' in html and '"blind":' in html and '"e06":' in html,
         "capability payload lacks minL/blind/E06 blocks")
    need("E03 off-zenith atlas" in html, "off-zenith atlas pointer missing")
    need('"atlas":{' in html, "atlas payload missing from the page")
    need('id="atlaslegend"' in html, "atlas legend element missing")
    need("needs a tilted station (Part 2)" in html,
         "tilted-station note missing from the page")
    need('id="exppanel"' in html, "Simulation Experiments panel missing")
    need("megiddo.viewer.experiments.v1" in html,
         "experiment selection localStorage hook missing")
    need('"experiments":[' in html, "experiments payload missing from the page")
    for eid in ("E02", "E04", "E06", "E07", "S01", "E03", "C01"):
        need('"id":"' + eid + '"' in html, f"experiment {eid} missing from the payload")
    need("geometry only" in html.lower(), "mode 3 geometry-only label missing")

    pending_manifest_test()

    for old in OUT.glob("viewer_*.png"):
        old.unlink()

    with sync_playwright() as p:
        browser = p.chromium.launch(args=ARGS)
        ctx = browser.new_context(viewport={"width": 1440, "height": 900},
                                  accept_downloads=True, offline=True)
        page = ctx.new_page()
        logs: list[tuple[str, str]] = []
        page.on("console", lambda m: logs.append((m.type, m.text)))
        page.on("pageerror", lambda e: logs.append(("pageerror", str(e))))
        page.on("requestfailed", lambda r: logs.append(("requestfailed", r.url)))
        page.goto(URL, timeout=120000)
        page.wait_for_function("window.__VIEWER_READY__===true", timeout=180000)
        settle(page)
        start_screen_checks(page)

        # ------------------------------------------------------- static checks
        badge = (page.text_content("#badge") or "").strip()
        print("badge:", badge)
        need(f"{N_CHECKS}/{N_CHECKS}" in badge and "✓" in badge,
             f"geometry checks badge: {badge!r}")
        need(page.evaluate("document.querySelectorAll('.chk.bad').length") == 0,
             "a build-time check is FAIL")
        page.click("#badge")
        settle(page, 150)
        need(page.evaluate("document.getElementById('checks').classList.contains('open')"),
             "checks badge did not expand the panel")
        need(page.evaluate("document.querySelectorAll('.chk').length") == N_CHECKS + 1,
             f"expected {N_CHECKS} checks (+1 info row)")
        need(page.evaluate("document.querySelectorAll('.file').length") == N_FILES,
             f"expected {N_FILES} embedded files")
        panel_text = page.text_content("#checks")
        need("sphere" in panel_text, "generator/world description missing")
        page.click("#checks-close")

        info = page.text_content("#info") or ""
        need("m.w.e." in info and "g/cm³" in info and "tunnel" in info,
             f"info line content: {info!r}")

        # ---------------------------------------------------- Visual accordion
        need(page.evaluate(
            "document.getElementById('sec-visual').classList.contains('collapsed')"),
            "Visual section must start collapsed")
        page.click("#sec-visual > h2")
        settle(page, 150)
        need(not page.evaluate(
            "document.getElementById('sec-visual').classList.contains('collapsed')"),
            "Visual section did not expand")
        n_controls = page.evaluate(
            "document.querySelectorAll('#visual-body input,#visual-body select').length")
        print("visual controls:", n_controls)
        need(n_controls == N_VIS_CONTROLS,
             f"expected {N_VIS_CONTROLS} visual controls, found {n_controls}")
        for cid in ("bloom", "bloomStrength", "fog", "fogDensity", "floor", "tone",
                    "exposure", "background", "vignette", "vignetteStrength",
                    "terrainMode", "terrainOpacity", "terrainWire", "terrainShading",
                    "terrainColour", "heatIso", "heatIsoStep",
                    "tunnelShow", "tunnelMode", "tunnelColour", "tunnelOpacity",
                    "env", "bars", "bar0", "bar1", "bar2", "bar3", "barColour",
                    "cone", "azArrow",
                    "muonTrue", "muonReco", "muonSky", "muonColour", "muonOpacity",
                    "muonMax", "flux", "fluxSpeed", "trailLen",
                    "north", "scale", "axes", "probe", "legend", "telemetry", "badge",
                    "fov", "autoRotate", "autoRotateSpeed", "damping"):
            need(page.evaluate(f"document.getElementById('v-{cid}') !== null"),
                 f"Visual control v-{cid} missing")
        need(page.evaluate("document.getElementById('v-reset') !== null"),
             "Reset visuals button missing")

        # ----------------------------------------------------------- layers
        layers = json.loads(page.evaluate("JSON.stringify(viewerApi.getLayers())"))
        ids = [l["id"] for l in layers]
        print("layers:", len(ids))
        need(len(ids) == N_E01_LAYERS + N_E02_LAYERS,
             f"layer list: {len(ids)} (expected {N_E01_LAYERS + N_E02_LAYERS})")
        need("floor" in ids and "tunnel" in ids and "sky" in ids and
             "e02_void_L2.0" in ids and "e02_map_dr" in ids, "layer list content")
        e01_layers = [l for l in layers if l["study"] == "E01"]
        e02_layers = [l for l in layers if l["study"] == "E02"]
        need(len(e01_layers) == N_E01_LAYERS, f"E01 layers: {len(e01_layers)}")
        need(len(e02_layers) == N_E02_LAYERS, f"E02 layers: {len(e02_layers)}")
        need([l["id"] for l in e02_layers if l["pending"]] == ["e02_e03"],
             "only the E03 placeholder should be PENDING")
        st = state(page)
        for l in e01_layers:
            need(st["layers"][l["id"]] == (l["id"] != "sky"),
                 f"layer {l['id']} default state wrong")
        need(not any(st["visible3d"][l["id"]] for l in e02_layers),
             "E02 layers must not be visible while Baseline is selected")
        for lid in ("muons", "reco", "cone", "north", "tunnel", "floor"):
            page.evaluate("(k)=>viewerApi.setLayer(k,false)", lid)
            need(not state(page)["layers"][lid], f"layer {lid} did not hide")
            page.evaluate("(k)=>viewerApi.setLayer(k,true)", lid)
            need(state(page)["layers"][lid], f"layer {lid} did not restore")
        # the Visual panel mirrors the layer rows
        need(page.evaluate("document.getElementById('v-tunnelShow').checked"),
             "Visual tunnel toggle did not mirror the layer row")
        page.evaluate("viewerApi.setVisual('tunnelShow',false)")
        need(not page.evaluate("document.getElementById('ly-tunnel').checked"),
             "layer row did not mirror the Visual tunnel toggle")
        page.evaluate("viewerApi.setVisual('tunnelShow',true)")

        # --------------------------------------------------------- geometry
        los = json.loads(page.evaluate("JSON.stringify(viewerApi.lineOfSight(0,0,10))"))
        need(abs(los["op"] - 66.15) < 1.0 and abs(los["L"] - 28.76) < 0.5,
             f"vertical LOS opacity {los}")
        rr = json.loads(page.evaluate("JSON.stringify(viewerApi.rateAt(4, 250))"))
        need(rr is not None and rr["hz"] >= 0, "R3 4/4 rate lookup failed")

        # ================================================= visual exercise
        # smaller viewport keeps the many render checks quick under SwiftShader
        page.set_viewport_size({"width": 800, "height": 520})
        settle(page, 300)
        page.evaluate("viewerApi.setMode('rock'); viewerApi.setPreset('overview');"
                      "viewerApi.setCamera([95,-120,72],[4,0,9]);"
                      "viewerApi.setFlux(false);")
        setv_many(page, BASE)
        settle(page, 300)

        # (a) appearance changes that must alter the scene
        base_h = vhash(page)
        simple = [
            ("terrainOpacity", 0.95), ("terrainOpacity", 0.18),
            ("terrainWire", True), ("terrainShading", "flat"),
            ("terrainColour", "elevation"), ("terrainColour", "overburden"),
            ("tunnelShow", False), ("tunnelMode", "xray"),
            ("tunnelMode", "points"), ("tunnelColour", "#ff8800"),
            ("tunnelOpacity", 0.95),
            ("env", False), ("bars", False), ("barColour", "single"),
            ("cone", False), ("azArrow", False), ("floor", False),
            ("north", False), ("axes", True),
        ]
        for key, val in simple:
            old = BASE[key]
            setv(page, key, val)
            h = vhash(page)
            need(h != base_h, f"visual control {key}={val}: no pixel change")
            setv(page, key, old)

        # (a2) muons and detector bars are clearest with the rock hidden
        page.evaluate("viewerApi.setLayer('terrain',false);"
                      "viewerApi.setLayer('tunnel',true);"
                      "viewerApi.setCamera([70,-85,50],[0,0,8])")
        settle(page, 250)
        line_base = vhash(page)
        for key, val in [
            ("muonTrue", False), ("muonReco", False), ("muonSky", False),
            ("muonColour", "energy"), ("muonColour", "zenith"),
            ("muonOpacity", 0.95), ("muonMax", 40),
        ]:
            old = BASE[key]
            setv(page, key, val)
            h = vhash(page)
            need(h != line_base, f"visual control {key}={val}: no pixel change")
            setv(page, key, old)
        # bar layers X1..Y2 and the master bars toggle
        for l in range(4):
            page.evaluate("(l)=>viewerApi.setBarLayer(l,false)", l)
            h = vhash(page)
            need(h != line_base, f"bar layer {l} toggle: no pixel change")
            need(not state(page)["bars"][l], f"bar layer {l} still visible")
            page.evaluate("(l)=>viewerApi.setBarLayer(l,true)", l)
        page.evaluate("viewerApi.setVisual('bars',false)")
        need(vhash(page) != line_base and state(page)["bars"] == [False] * 4,
             "bars master toggle")
        page.evaluate("viewerApi.setVisual('bars',true)")
        page.evaluate("viewerApi.setLayer('terrain',true);"
                      "viewerApi.setCamera([95,-120,72],[4,0,9])")
        settle(page, 200)
        base_h = vhash(page)

        # (b) post / environment effects
        setv(page, "bloom", True); setv(page, "bloomStrength", 0.34)
        h_bloom = vhash(page)
        need(h_bloom != base_h, "bloom on: no pixel change")
        setv(page, "bloomStrength", 1.25)
        need(vhash(page) != h_bloom, "bloom strength: no pixel change")
        setv(page, "bloomStrength", 0.34); setv(page, "bloom", False)

        setv(page, "fog", True)
        h_fog = vhash(page)
        need(h_fog != base_h, "fog on: no pixel change")
        setv(page, "fogDensity", 2.4)
        need(vhash(page) != h_fog, "fog density: no pixel change")
        setv(page, "fogDensity", 1.0); setv(page, "fog", False)

        setv(page, "tone", "aces")
        h_tone = vhash(page)
        need(h_tone != base_h, "ACES tone mapping: no pixel change")
        setv(page, "exposure", 1.9)
        need(vhash(page) != h_tone, "exposure: no pixel change")
        setv(page, "exposure", 1.0); setv(page, "tone", "none")

        # the background is only visible where the terrain does not fill the
        # frame, so use the wide overview for this pair
        page.evaluate("viewerApi.setCamera([155,-180,138],[0,0,7])")
        settle(page, 200)
        bg_base = vhash(page)
        setv(page, "background", "black")
        h_bg = vhash(page)
        need(h_bg != bg_base, "black background: no pixel change")
        setv(page, "background", "grey")
        need(vhash(page) != h_bg, "grey background: no pixel change")
        setv(page, "background", "void")
        need(vhash(page) == bg_base, "background did not return to the deep void")
        page.evaluate("viewerApi.setCamera([95,-120,72],[4,0,9])")
        settle(page, 200)
        base_h = vhash(page)

        setv(page, "vignette", True)
        h_vig = vhash(page)
        need(h_vig != base_h, "vignette on: no pixel change")
        setv(page, "vignetteStrength", 0.95)
        need(vhash(page) != h_vig, "vignette strength: no pixel change")
        setv(page, "vignetteStrength", 0.38); setv(page, "vignette", False)

        # (c) heatmap isolines + step (heat mode)
        page.evaluate("viewerApi.setMode('heat'); viewerApi.setTerrainOpacity(0.9);"
                      "viewerApi.setPreset('overview')")
        settle(page, 250)
        h_heat = vhash(page)
        setv(page, "heatIso", False)
        need(vhash(page) != h_heat, "heatmap isolines off: no pixel change")
        setv(page, "heatIso", True)
        setv(page, "heatIsoStep", 50)
        need(vhash(page) != h_heat, "isoline step 50: no pixel change")
        setv(page, "heatIsoStep", 200)
        need(vhash(page) != h_heat, "isoline step 200: no pixel change")
        setv(page, "heatIsoStep", 100)
        # heat variable (Scene row) and elevation colour on the surface
        page.evaluate("viewerApi.setHeatVar('elev')")
        need("elevation" in (page.text_content("#legend") or ""), "elevation legend")
        page.evaluate("viewerApi.setHeatVar('opacity')")
        need("line-of-sight" in (page.text_content("#legend") or ""), "opacity legend")
        page.evaluate("viewerApi.setMode('rock')")

        # (d) camera + HUD controls
        setv(page, "fov", 72)
        need(abs(state(page)["fov"] - 72) < 1e-6, "FOV slider did not reach the camera")
        need(vhash(page) != base_h, "FOV change: no pixel change")
        setv(page, "fov", 45)
        setv(page, "autoRotate", True)
        need(state(page)["autoRotate"], "auto-rotate did not switch on")
        setv(page, "autoRotate", False)
        need(not state(page)["autoRotate"], "auto-rotate did not switch off")
        setv(page, "autoRotateSpeed", 2.5)
        need(abs(visual(page)["autoRotateSpeed"] - 2.5) < 1e-9, "auto-rotate speed")
        setv(page, "autoRotateSpeed", 1.0)
        setv(page, "damping", False)
        need(not state(page)["damping"], "damping did not switch off")
        setv(page, "damping", True)

        # legend / scale / telemetry / badge are HUD-only
        setv(page, "legend", False)
        need(page.evaluate("getComputedStyle(document.getElementById('legend')).display")
             == "none", "legend toggle did not hide the legend")
        setv(page, "legend", True)
        setv(page, "scale", False)
        need(page.evaluate("getComputedStyle(document.getElementById('scale')).display")
             == "none", "scale toggle did not hide the scale bar")
        setv(page, "scale", True)
        setv(page, "telemetry", False)
        need(page.evaluate("document.body.classList.contains('no-tel')") and
             page.evaluate("getComputedStyle(document.getElementById('telemetry')).display")
             == "none", "telemetry toggle did not hide the panel")
        setv(page, "telemetry", True)
        setv(page, "badge", False)
        need(page.evaluate("document.body.classList.contains('no-badge')") and
             page.evaluate("getComputedStyle(document.getElementById('badge')).display")
             == "none", "badge toggle did not hide the checks badge")
        setv(page, "badge", True)

        # (e) probe on/off (hover read-out)
        page.evaluate("viewerApi.setPreset('overview'); viewerApi.setMode('rock');"
                      "viewerApi.setTerrainOpacity(0.6)")
        settle(page, 250)
        page.mouse.move(520, 300)
        page.mouse.move(530, 310)
        settle(page, 500)
        need("θ" in (page.text_content("#hud") or ""), "probe read-out missing")
        setv(page, "probe", False)
        page.mouse.move(540, 320)
        settle(page, 300)
        need(page.evaluate("getComputedStyle(document.getElementById('hud')).display")
             == "none", "probe line toggle did not disable the probe")
        setv(page, "probe", True)

        # (f) localStorage persistence + Reset visuals
        setv(page, "bloomStrength", 0.77)
        stored = page.evaluate(
            "JSON.parse(localStorage.getItem('megiddo.viewer.visual.v2')).bloomStrength")
        need(abs(stored - 0.77) < 1e-9, "visual setting not persisted in localStorage")
        page.click("#v-reset")
        settle(page, 250)
        got = visual(page)
        for k, v in VIS_DEFAULTS.items():
            if isinstance(v, list):
                need(got[k] == v, f"reset visuals: {k}={got[k]}")
            elif isinstance(v, float):
                need(abs(got[k] - v) < 1e-9, f"reset visuals: {k}={got[k]}")
            else:
                need(got[k] == v, f"reset visuals: {k}={got[k]}")
        stored2 = page.evaluate(
            "JSON.parse(localStorage.getItem('megiddo.viewer.visual.v2')).bloom")
        need(stored2 is True, "reset visuals did not write the defaults")

        # (g) three visual presets
        page.evaluate("viewerApi.applyVisualPreset('presentation')")
        settle(page, 200)
        v = visual(page)
        need(v["bloom"] and v["fog"] and v["vignette"] and v["legend"] is False and
             v["telemetry"] is False and v["badge"] is False and
             v["background"] == "void", f"presentation preset: {v}")
        page.evaluate("viewerApi.applyVisualPreset('analysis')")
        settle(page, 200)
        v = visual(page)
        need(not v["bloom"] and not v["fog"] and not v["vignette"] and
             v["legend"] and v["telemetry"] and v["badge"] and
             v["terrainShading"] == "flat" and v["axes"],
             f"analysis preset: {v}")
        page.evaluate("viewerApi.applyVisualPreset('print')")
        settle(page, 200)
        v = visual(page)
        need(v["background"] == "grey" and not v["bloom"] and not v["vignette"] and
             not v["fog"], f"print preset: {v}")
        need("light grey" in (page.text_content("#v-background") or " ").lower() or
             page.evaluate("document.getElementById('v-background').value") == "grey",
             "print preset background control")
        page.evaluate("viewerApi.resetVisual()")

        # (h) terrain modes + their options
        for mode in ("xray", "heat", "points", "rock"):
            page.evaluate("(m)=>viewerApi.setMode(m)", mode)
            settle(page, 150)
            need(page.evaluate("viewerApi.getMode()") == mode, f"mode {mode} not set")
            need(page.evaluate(
                f"document.querySelector('[data-mode={mode}]').classList.contains('on')"),
                f"mode button {mode} not highlighted")
            need(page.evaluate("document.getElementById('v-terrainMode').value") == mode,
                 f"Visual terrain mode select not synced for {mode}")
        page.evaluate("viewerApi.setMode('xray')")
        slider(page, "#xray-s", 1.3)
        need(page.text_content("#xray-val") == "1.30", "X-ray rim label")
        page.evaluate("viewerApi.setMode('points')")
        slider(page, "#pt-size", 3.5)
        need(page.text_content("#pt-size-val") == "3.5", "point size label")
        page.check("input[name=ptvar][value=over]")
        page.uncheck("#pt-depth")
        page.check("#pt-depth")
        need(state(page)["mode"] == "points", "point mode lost")
        page.check("input[name=ptvar][value=elev]")
        page.evaluate("viewerApi.setMode('rock')")
        # independent tunnel modes
        for tm in ("xray", "points", "surface"):
            setv(page, "tunnelMode", tm)
            need(visual(page)["tunnelMode"] == tm, f"tunnel mode {tm} not set")
        need(state(page)["mode"] == "rock", "tunnel mode changed the terrain mode")

        # ========================================================== studies
        page.set_viewport_size({"width": 1440, "height": 900})
        settle(page, 300)
        need(not page.evaluate(
            "document.getElementById('sec-studies').classList.contains('collapsed')"),
            "Studies section should start open")
        need(page.evaluate("document.querySelectorAll('#study-sel button').length") == 2,
             "study selector must have two entries")
        need(page.evaluate("viewerApi.getStudy().active") == "E01", "default study is not E01")
        page.click("[data-study='E02']")
        settle(page, 300)
        need(page.evaluate("viewerApi.getStudy().active") == "E02", "study selector did not switch")
        need(page.evaluate("document.getElementById('pane-E01').classList.contains('hidden')"),
             "Baseline pane did not hide")
        need(not page.evaluate("document.getElementById('pane-E02').classList.contains('hidden')"),
             "E02 pane did not show")
        n_rows = page.evaluate("document.querySelectorAll('#pane-E02 input[id^=ly-e02_]').length")
        need(n_rows == N_E02_LAYERS, f"E02 row toggles: {n_rows}")
        pane_text = page.text_content("#pane-E02") or ""
        for word in ("VALID", "MC-LIMITED", "PENDING"):
            need(word in pane_text, f"status badge {word} missing from the E02 pane")
        need(page.evaluate("document.getElementById('ly-e02_e03').disabled"),
             "pending E03 row should be disabled")
        need(page.evaluate("document.querySelectorAll('#pane-E02 .stbadge').length") >=
             N_E02_LAYERS, "E02 rows lack status badges")
        need("run:" in page.evaluate(
            "document.getElementById('ly-e02_void_L2.0').parentElement.parentElement.title"),
            "layer row has no provenance tooltip")
        need("exposure:" in page.evaluate(
            "document.getElementById('ly-e02_void_L2.0').parentElement.parentElement.title"),
            "provenance tooltip lacks exposure")

        # plain render, no terrain/tunnel, so every layer test is isolated
        page.evaluate("viewerApi.applyVisualPreset('analysis');"
                      "viewerApi.setStudyLayer('e02_detection',false);"
                      "['terrain','tunnel','detector','cone','north','floor']"
                      ".forEach(k=>viewerApi.setLayer(k,false));")
        page.evaluate("(()=>{viewerApi.getLayers().filter(l=>l.study==='E02'&&!l.pending)"
                      ".forEach(l=>viewerApi.setStudyLayer(l.id,false));})()")
        settle(page, 300)

        def e02_toggle(lid, cam, target):
            page.evaluate("([p,t])=>viewerApi.setCamera(p,t)", [list(cam), list(target)])
            settle(page, 150)
            h0 = vhash(page)
            page.evaluate("(k)=>viewerApi.setStudyLayer(k,true)", lid)
            settle(page, 80)
            h1 = vhash(page)
            need(h1 != h0, f"E02 layer {lid}: no pixel change")
            page.evaluate("(k)=>viewerApi.setStudyLayer(k,false)", lid)
            h2 = vhash(page)
            need(h1 != h2, f"E02 layer {lid}: hide did not change pixels")

        for L in (2.0, 1.5, 1.0, 0.7, 0.5, 0.3):
            e02_toggle(f"e02_void_L{L}", [8, -12, 18], [0, 0, 14.6])
        for lid in ("e02_gen_old", "e02_gen_chosen", "e02_gen_scan"):
            e02_toggle(lid, [0, -7, 2.2], [0, 0, 0.2])
        e02_toggle("e02_gen_targeted", [7, -10, 17], [0, 0, 14.6])
        e02_toggle("e02_gen_theta", [12, -16, 10], [0, 0, 7])
        for lid in ("e02_nested_points", "e02_nested_disk"):
            e02_toggle(lid, [2.5, -3.5, 1.4], [0, 0, 0.25])
        for lid in ("e02_mu_ref", "e02_mu_void", "e02_mu_flip", "e02_mu_cross"):
            e02_toggle(lid, [30, -40, 22], [0, 0, 8])
        for lid in ("e02_map_dr", "e02_map_z", "e02_map_null", "e02_map_occ"):
            e02_toggle(lid, [16, -34, 26], [0, 0, 15])

        # selected L and true/reco switch for the paired muons
        page.evaluate("viewerApi.setCamera([30,-40,22],[0,0,8]);"
                      "viewerApi.setStudyLayer('e02_mu_ref',true);"
                      "viewerApi.setStudyLayer('e02_mu_void',true)")
        settle(page, 200)
        h_true = vhash(page)
        page.evaluate("viewerApi.setStudyControl('L',0.3)")
        settle(page, 150)
        need(abs(page.evaluate("viewerApi.getStudy().E02.L") - 0.3) < 1e-9, "selected L")
        need(vhash(page) != h_true, "selected L did not change the muon payload")
        h_l03 = vhash(page)
        page.evaluate("viewerApi.setStudyControl('dir','reco')")
        settle(page, 150)
        need(vhash(page) != h_l03, "true/reco direction switch: no pixel change")
        page.evaluate("viewerApi.setStudyControl('dir','true');"
                      "viewerApi.setStudyControl('L',2.0)")
        page.evaluate("viewerApi.setStudyLayer('e02_mu_ref',false);"
                      "viewerApi.setStudyLayer('e02_mu_void',false)")

        # "show sizes" multi-select hides one void box
        page.evaluate("viewerApi.setCamera([8,-12,18],[0,0,14.6]);"
                      "viewerApi.setStudyLayer('e02_void_L2.0',true)")
        settle(page, 200)
        h_box = vhash(page)
        page.uncheck("[data-size='2']")
        settle(page, 150)
        need(not page.evaluate("viewerApi.getState().visible3d['e02_void_L2.0']"),
             "unchecking a size did not hide its void box")
        need(vhash(page) != h_box, "size multi-select: no pixel change")
        page.check("[data-size='2']")
        page.evaluate("viewerApi.setStudyLayer('e02_void_L2.0',false)")

        # map projection (dome <-> plane) and colour quantity
        page.evaluate("viewerApi.setCamera([13,-28,23],[0,0,14.6]);"
                      "viewerApi.setStudyControl('proj','dome');"
                      "viewerApi.setStudyLayer('e02_map_dr',true)")
        settle(page, 250)
        h_dome = vhash(page)
        page.evaluate("viewerApi.setStudyControl('proj','plane')")
        settle(page, 200)
        need(page.evaluate("viewerApi.getStudy().E02.proj") == "plane", "map projection")
        need(vhash(page) != h_dome, "dome/plane projection: no pixel change")
        page.evaluate("viewerApi.setStudyLayer('e02_map_dr',false);"
                      "viewerApi.setStudyLayer('e02_map_z',true);"
                      "viewerApi.setStudyControl('proj','dome')")
        settle(page, 200)
        h_z = vhash(page)
        page.evaluate("viewerApi.setStudyControl('sigma',5)")
        settle(page, 200)
        need(vhash(page) != h_z, "sigma_sys did not recolour the Z map")
        page.evaluate("viewerApi.setStudyControl('sigma',2)")

        # exposure slider
        page.evaluate("viewerApi.setExposure(7*86400)")
        settle(page, 200)
        need("7.0 d" in (page.text_content("#T-val") or ""), "exposure label at 7 d")
        need("Z" in (page.text_content("#T-z") or ""), "expected-Z read-out missing")
        h_t = vhash(page)
        page.evaluate("viewerApi.setExposure(365*86400)")
        settle(page, 200)
        need(vhash(page) != h_t, "exposure slider: no pixel change")
        page.evaluate("viewerApi.setExposure(3600)")
        need("1.0 h" in (page.text_content("#T-val") or ""), "exposure lower bound is not 1 h")
        page.evaluate("viewerApi.setExposure(3.156e8)")
        need("10.00 yr" in (page.text_content("#T-val") or ""),
             "exposure upper bound is not 10 yr")
        page.evaluate("viewerApi.setExposure(7*86400)")

        # seeded pseudo-experiment: same seed -> same toy, map is drawn
        need(page.evaluate("viewerApi.getMapStats('toy').pending") is True,
             "toy map should be unavailable before the first draw")
        page.evaluate("viewerApi.drawToy(20261205)")
        toy_a = json.loads(page.evaluate("JSON.stringify(viewerApi.getToy())"))
        page.evaluate("viewerApi.drawToy(20261205)")
        toy_b = json.loads(page.evaluate("JSON.stringify(viewerApi.getToy())"))
        need(toy_a["n"] == toy_b["n"] and toy_a["n3"] == toy_b["n3"],
             f"toy is not reproducible: {toy_a} vs {toy_b}")
        need(toy_a["T"] > 6 * 86400 and toy_a["n"] > 0, f"toy exposure/counts: {toy_a}")
        need(not page.evaluate("viewerApi.getMapStats('toy').pending"), "toy map pending")
        need(page.evaluate("viewerApi.getState().layers.e02_toy"), "toy layer not enabled")
        h_toy = vhash(page)
        page.evaluate("viewerApi.setStudyLayer('e02_toy',false)")
        settle(page, 150)
        need(vhash(page) != h_toy, "toy map did not change pixels")

        # detection panel: 2D overlay with a drawn Z_A chart and the T_det table
        shot_before = page.screenshot(timeout=120000)
        page.evaluate("viewerApi.setStudyLayer('e02_detection',true)")
        settle(page, 400)
        need(page.screenshot(timeout=120000) != shot_before,
             "detection panel toggle: no visible page change")
        need(page.evaluate("document.getElementById('detpanel').classList.contains('open')"),
             "detection panel did not open")
        need(page.evaluate(
            "(()=>{const c=document.getElementById('det-chart');"
            "const d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;"
            "let n=0; for(let i=3;i<d.length;i+=4) if(d[i]>0) n++; return n;})()") > 2000,
            "detection chart is blank")
        tab = page.text_content("#det-table") or ""
        need("T 3σ" in tab and "expected (validated-model)" in tab and
             "MC-LIMITED" in tab and "blind 50%" in tab and "opt." in tab,
             "T_det table content")
        page.evaluate("viewerApi.setStudyLayer('e02_detection',false)")
        settle(page, 150)
        need(not page.evaluate("document.getElementById('detpanel').classList.contains('open')"),
             "detection panel did not close")
        page.click("[data-study='E01']")
        settle(page, 250)
        need(page.evaluate("viewerApi.getStudy().active") == "E01", "back to Baseline")

        capability_checks(page)
        atlas_checks(page)
        experiment_checks(page)

        # ---------------------------------------------------------- clipping
        for k in ("x", "y", "z"):
            page.check(f".clip-on[data-plane='{k}']")
            slider(page, f".clip-off[data-plane='{k}']", 12)
            page.click(f"[data-flip='{k}']")
            cl = state(page)["clips"][k]
            need(cl["on"] and abs(cl["off"] - 12) < 1e-6 and cl["flip"], f"clip UI {k}: {cl}")
            page.fill(f".clip-num[data-plane='{k}']", "3.25")
            page.dispatch_event(f".clip-num[data-plane='{k}']", "change")
            need(abs(state(page)["clips"][k]["off"] - 3.25) < 1e-9, f"clip number box {k}")
            page.click(f"[data-flip='{k}']")
        need(state(page)["activeClips"] == 3, "three clip planes should be active")
        for k in ("x", "y", "z"):
            page.uncheck(f".clip-on[data-plane='{k}']")
        need(state(page)["activeClips"] == 0, "clip planes did not switch off")

        # ----------------------------------------------------------- presets
        for preset in ("top", "along", "tunnel", "detector", "reset", "plan", "side", "pov"):
            page.click(f"[data-preset='{preset}']")
            settle(page, 90)
        need(abs(state(page)["fov"] - 75) < 1e-6, "POV preset should use FOV 75")
        need(abs(float(page.evaluate("document.getElementById('v-fov').value")) - 75) < 1e-6,
             "FOV slider did not follow the POV preset")
        page.click("[data-preset='overview']")
        need(abs(state(page)["fov"] - 45) < 1e-6, "presets should restore FOV 45")

        # orbit + zoom
        settle(page, 200)
        c0 = page.evaluate("JSON.stringify(viewerApi.getState().camera)")
        page.mouse.move(650, 400)
        page.mouse.down()
        page.mouse.move(720, 440, steps=8)
        page.mouse.up()
        settle(page, 300)
        need(page.evaluate("JSON.stringify(viewerApi.getState().camera)") != c0,
             "orbit did not move the camera")
        dist = ("(()=>{const s=viewerApi.getState(),a=s.camera,b=s.target;"
                "return Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);})()")
        d0 = page.evaluate(dist)
        page.evaluate("document.getElementById('c').dispatchEvent(new WheelEvent('wheel',"
                      "{deltaY:-500,clientX:400,clientY:260,bubbles:true,cancelable:true}))")
        settle(page, 400)
        need(abs(d0 - page.evaluate(dist)) > 1e-6, "wheel zoom did not change the distance")

        # --------------------------------------------------------- telemetry
        page.evaluate("viewerApi.setPreset('overview')")
        tm = page.text_content("#tm") or ""
        need("m.w.e." in tm and "g/cm³" in tm and "cam xyz" in tm.lower()
             and "fps" in tm and "calls" in tm and "voids" in tm,
             f"telemetry content: {tm!r}")
        tel = json.loads(page.evaluate("JSON.stringify(viewerApi.getTelemetry())"))
        need(abs(tel["vertical_overburden_mwe"] - 66.15) < 0.5, "telemetry overburden")
        need(abs(tel["density"] - 2.3) < 1e-9, "telemetry density")
        need(tel["terrain_triangles"] > 100000 and tel["tunnel_triangles"] == 77848,
             "telemetry mesh counts")
        need(tel["draw_calls"] > 0 and tel["fps"] >= 0, "telemetry fps / draw calls")
        need(page.evaluate("getComputedStyle(document.getElementById('telemetry')).display")
             != "none", "telemetry should be open on desktop")
        page.click("#tel-fold")
        need(page.evaluate("document.getElementById('telemetry').classList.contains('folded')"),
             "telemetry did not collapse")
        page.click("#tel-fold")

        # ------------------------------------------------------- muon flux
        page.evaluate("viewerApi.setFluxSpeed(2000); viewerApi.setFlux(true)")
        settle(page, 7000)
        need(state(page)["flux"], "flux toggle did not switch on")
        fs = json.loads(page.evaluate("JSON.stringify(viewerApi.getFluxStats())"))
        print("flux rock:", fs)
        need(fs["n"] > 20000 and fs["rate_hz"] > 0.3, f"R3 4/4 flux set: {fs}")
        need(fs["played"] > 0 and fs["clock_s"] > 0, "flux replay clock did not advance")
        need(fs["arrived"] > 0, "no animated muon reached the detector")
        need(fs["four_layers"] >= 0.9 * fs["arrived"], f"straight lines miss layers: {fs}")
        need("eq" in (page.text_content("#fluxstat") or ""), "flux equivalent exposure")
        need(page.evaluate("document.getElementById('v-flux').checked"),
             "Visual flux toggle not synced")
        page.evaluate("viewerApi.setFluxSource('sky')")
        settle(page, 300)
        fs2 = json.loads(page.evaluate("JSON.stringify(viewerApi.getFluxStats())"))
        need(fs2["src"] == "sky" and fs2["n"] > 20000, f"sky flux source {fs2}")
        setv(page, "trailLen", 3.0)
        need(abs(visual(page)["trailLen"] - 3.0) < 1e-9, "flux trail length")
        setv(page, "trailLen", 1.0)
        page.evaluate("viewerApi.setFluxSource('rock'); viewerApi.setFluxSpeed(500);"
                      "viewerApi.setFlux(false)")

        # --------------------------------------------- HUD hide / screenshot
        page.keyboard.press("h")
        need(page.evaluate("document.body.classList.contains('nohud')"), "H did not hide the HUD")
        page.keyboard.press("h")
        need(not page.evaluate("document.body.classList.contains('nohud')"), "H did not restore")
        with page.expect_download() as dl:
            page.click("#shot")
        d = dl.value
        need(d.suggested_filename.endswith(".png"), "screenshot download name")
        print("screenshot:", d.suggested_filename)

        # ---------------------------------------------------------- desktop
        page.set_viewport_size({"width": 1440, "height": 900})
        settle(page, 400)
        page.evaluate("viewerApi.resetVisual();"
                      "['terrain','tunnel','detector','cone','north','muons','reco','floor']"
                      ".forEach(k=>viewerApi.setLayer(k,true));"
                      "viewerApi.setLayer('sky',false);"
                      "['x','y','z'].forEach(k=>viewerApi.setClip(k,false,k==='z'?20:0));"
                      "viewerApi.setFlux(false); viewerApi.setMode('rock');")
        settle(page, 300)
        layout_checks(page, "desktop")

        # ------------------------------------------------------------ shots
        # start / tour / verdict / spec / deploy / dome / toy were captured by
        # the capability checks above.  Two scene shots remain here.
        ROCK = ("viewerApi.expPanel(false); viewerApi.setStudy('E01');"
                "viewerApi.resetVisual();"
                "viewerApi.setMode('rock');"
                "viewerApi.setTerrainOpacity(0.62);"
                "viewerApi.setCamera([120,-145,105],[0,0,8]);"
                "document.getElementById('panel').classList.remove('folded');"
                "document.getElementById('fold').textContent='–';"
                "document.getElementById('sec-visual').classList.add('collapsed');"
                "document.getElementById('panel').scrollTop=0;")
        shot(page, "viewer_rock", ROCK, ms=1000)

        E02_OFF = ("(()=>{viewerApi.getLayers().filter(l=>l.study==='E02')"
                   ".forEach(l=>viewerApi.setStudyLayer(l.id,false));})();")
        E02_SCENE = ("viewerApi.setStudy('E02'); viewerApi.applyVisualPreset('analysis');"
                     "viewerApi.setMode('rock'); viewerApi.setTerrainOpacity(0.24);"
                     "viewerApi.setLayer('terrain',true); viewerApi.setLayer('tunnel',true);"
                     "viewerApi.setLayer('detector',true); viewerApi.setLayer('cone',false);"
                     "viewerApi.setLayer('north',true); viewerApi.setLayer('floor',true);"
                     "document.getElementById('panel').classList.remove('folded');"
                     "document.getElementById('fold').textContent='–';"
                     "document.getElementById('panel').scrollTop=0;")
        DOME = (E02_SCENE + E02_OFF +
                "viewerApi.setStudyLayer('e02_map_dr',true);"
                "viewerApi.setStudyLayer('e02_void_L2.0',true);"
                "viewerApi.setStudyLayer('e02_void_L0.3',true);"
                "viewerApi.setStudyControl('proj','dome');"
                "viewerApi.setCamera([13,-28,23],[0,0,14.6]);")
        DET = ("viewerApi.expPanel(false);" + DOME +
               "viewerApi.setStudyLayer('e02_detection',true);")
        page.evaluate(DET)
        settle(page, 1200)
        need(page.evaluate("document.getElementById('detpanel').classList.contains('open')"),
             "detection panel is not open")
        need(page.evaluate(
            "(()=>{const c=document.getElementById('det-minl');"
            "const d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;"
            "let n=0; for(let i=3;i<d.length;i+=4) if(d[i]>0) n++; return n;})()") > 500,
            "minimum-L chart is blank")
        page.evaluate("viewerApi.setStudyLayer('e02_detection',false);"
                      "viewerApi.setStudy('E01')")
        settle(page, 200)

        errors = [e for e in logs if e[0] in ("error", "pageerror", "requestfailed")]
        print("console errors:", errors)
        need(not errors, f"console/page/network errors: {errors[:3]}")

        # ---------------------------------------------------------- phone
        mctx = browser.new_context(viewport={"width": 390, "height": 844},
                                   device_scale_factor=2, is_mobile=True,
                                   has_touch=True, offline=True)
        mobile = mctx.new_page()
        mlogs: list[tuple[str, str]] = []
        mobile.on("console", lambda m: mlogs.append((m.type, m.text)))
        mobile.on("pageerror", lambda e: mlogs.append(("pageerror", str(e))))
        mobile.on("requestfailed", lambda r: mlogs.append(("requestfailed", r.url)))
        mobile.goto(URL, timeout=120000)
        mobile.wait_for_function("window.__VIEWER_READY__===true", timeout=180000)
        settle(mobile, 800)
        need(mobile.evaluate("getComputedStyle(document.getElementById('capstart')).display")
             != "none", "mobile: start screen is missing")
        mobile.evaluate("document.getElementById('cs-go').click()")
        settle(mobile, 500)
        need(mobile.evaluate("getComputedStyle(document.getElementById('panel')).display")
             == "none", "mobile: control panel should start collapsed")
        need(mobile.evaluate("getComputedStyle(document.getElementById('telemetry')).display")
             == "none", "mobile: telemetry should start collapsed")
        vb = boxes(mobile, ["verdict", "modebar", "topright", "info", "scale"])
        need(vb["verdict"] is not None, "mobile: verdict card is not shown")
        need(vb["verdict"]["bottom"] <= 844 + 1 and vb["verdict"]["x"] >= -1,
             f"mobile: verdict outside the viewport: {vb['verdict']}")
        need(not overlap(vb["verdict"], vb["topright"]),
             "mobile: verdict overlaps the top-right buttons")
        layout_checks(mobile, "mobile")
        mobile.click("#btn-menu")
        settle(mobile, 300)
        need(mobile.evaluate("getComputedStyle(document.getElementById('panel')).display")
             != "none", "mobile: menu button did not open the panel")
        need(mobile.evaluate(
            "document.getElementById('sec-visual').classList.contains('collapsed')"),
            "mobile: Visual section must start collapsed")
        need(not mobile.evaluate(
            "document.getElementById('sec-studies').classList.contains('collapsed')"),
            "mobile: Studies section must start open")
        mobile.evaluate(
            "[...document.querySelectorAll('#panel section')].forEach(s=>{"
            "if(s.id!=='sec-studies'){s.classList.add('collapsed');"
            "const c=s.querySelector('h2 .caret2'); if(c)c.textContent='▸';}});"
            "document.querySelector(\"[data-study='E02']\").click();"
            "document.getElementById('panel').scrollTop=0;"
            "viewerApi.setVisual('bloom',false);"
            "viewerApi.setVisual('vignette',false);")
        settle(mobile, 600)
        need(mobile.evaluate("viewerApi.getStudy().active") == "E02",
             "mobile: study selector did not switch to E02")
        need(mobile.evaluate(
            "document.querySelectorAll('#pane-E02 input[id^=ly-e02_]').length") ==
            N_E02_LAYERS, "mobile: E02 layer rows missing")
        layout_checks(mobile, "mobile-panel")
        # exercise two controls on the phone too
        mobile.evaluate("viewerApi.setStudyLayer('e02_void_L2.0',true)")
        need(mobile.evaluate("viewerApi.getState().layers['e02_void_L2.0']"),
             "mobile: E02 layer toggle failed")
        mobile.evaluate("viewerApi.setStudyLayer('e02_void_L2.0',false);"
                        "viewerApi.setVisual('background','grey')")
        settle(mobile, 250)
        need(mobile.evaluate("viewerApi.getVisual().background") == "grey",
             "mobile: visual toggle failed")
        mobile.evaluate("viewerApi.setVisual('background','void')")
        mobile.click("#btn-menu")
        mobile.click("#btn-tel")
        settle(mobile, 300)
        need(mobile.evaluate("getComputedStyle(document.getElementById('telemetry')).display")
             != "none", "mobile: Tel button did not open the telemetry")
        # the experiments section on the phone: full-width sheet, E02 selected
        mobile.evaluate("viewerApi.expSelect('E02'); viewerApi.expPanel(true)")
        settle(mobile, 900)
        need(mobile.evaluate(
            "getComputedStyle(document.getElementById('exppanel')).display") != "none",
            "mobile: the experiments panel did not open")
        need(mobile.evaluate("document.body.classList.contains('exp-open')"),
            "mobile: the experiments panel is not in the exp-open state")
        need(mobile.evaluate("viewerApi.expGet().sel") == ["E02"],
            "mobile: E02 is not selected")
        need(mobile.evaluate("document.querySelectorAll('#expcard-E02 .etab').length") >= 2,
            "mobile: the E02 result tables are missing")
        mobile.evaluate("viewerApi.expPanel(false)")
        settle(mobile, 300)
        mobile.evaluate("if(document.body.classList.contains('tel-open')){"
                        "document.getElementById('btn-tel').click();}")
        settle(mobile, 300)
        mobile.evaluate("document.getElementById('mb-atlas').click()")
        settle(mobile, 900)
        need(mobile.evaluate("viewerApi.capGet().mode") == "atlas",
             "mobile: mode 2 did not activate")
        need(mobile.evaluate(
            "getComputedStyle(document.getElementById('atlaslegend')).display") != "none",
            "mobile: the atlas legend is hidden")
        mb = boxes(mobile, ["verdict", "modebar", "topright", "info", "scale",
                            "atlaslegend"])
        need(mb["verdict"] is not None, "mobile atlas: verdict card missing")
        need(mb["atlaslegend"] is not None, "mobile atlas: legend missing")
        need(not overlap(mb["verdict"], mb["atlaslegend"]),
             "mobile atlas: legend overlaps the verdict card")
        layout_checks(mobile, "mobile-atlas")
        mobile.screenshot(path=str(OUT / "viewer_phone.png"), timeout=120000)
        print("shot viewer_phone")
        mobile.evaluate("viewerApi.expPanel(false)")
        merr = [e for e in mlogs if e[0] in ("error", "pageerror", "requestfailed")]
        need(not merr, f"mobile errors: {merr[:2]}")
        browser.close()

    produced = {p.name for p in OUT.glob("viewer_*.png")}
    need(produced == {f"{s}.png" for s in SHOTS}, f"screenshot set: {sorted(produced)}")
    need(len(produced) <= 10, f"more than 10 viewer screenshots: {sorted(produced)}")

    if PROBLEMS:
        print("FAILED:", *PROBLEMS, sep="\n  ")
        return 1
    print(f"OK: viewer verified offline, {N_CHECKS}/{N_CHECKS} checks, "
          f"{len(SHOTS)} screenshots")
    return 0


if __name__ == "__main__":
    sys.exit(main())
