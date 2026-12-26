#!/usr/bin/env python3
"""Regenerable short status report: HTML + PDF + figures.

Every number comes from a repository artifact through ``report_config.yaml``.
A missing or stale artifact renders as ``PENDING``; the build never crashes on
it.

    uv run --with playwright==1.65.2 python tools/report/build_status_report.py
    uv run python tools/report/build_status_report.py --no-pdf

Outputs (overwritten on every run):
    docs/status/status_report.html      self-contained (figures embedded)
    docs/status/status_report.pdf       A4, <= 2 pages
    docs/status/figures/*.png           five figures, one style
    docs/status/archive/status_<date>.{html,pdf}
    docs/status/GENERATION_LOG.md       one summary line appended per build
"""

from __future__ import annotations

import argparse
import base64
import csv
import html as html_mod
import json
import math
import os
import re
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = ROOT / "tools" / "report" / "report_config.yaml"

# ---------------------------------------------------------------------------
# PENDING handling
# ---------------------------------------------------------------------------


class Pending(Exception):
    """An artifact is missing, stale, or unusable."""


class _PendingFmt:
    def __format__(self, _spec: str) -> str:  # noqa: D105
        return "PENDING"

    def __str__(self) -> str:  # noqa: D105
        return "PENDING"


PENDING = _PendingFmt()


class SafeDict(dict):
    def __missing__(self, _key):  # noqa: D105
        return PENDING


def fmt(text: str, values: dict) -> str:
    return str(text).format_map(SafeDict(values))


# ---------------------------------------------------------------------------
# Artifact readers
# ---------------------------------------------------------------------------


def _parts(path: str) -> list[str]:
    """Split ``a.b["c d"].0`` into parts (dots and bracketed keys)."""
    out: list[str] = []
    buf = ""
    i = 0
    while i < len(path):
        ch = path[i]
        if ch == ".":
            if buf:
                out.append(buf)
                buf = ""
        elif ch == "[":
            if buf:
                out.append(buf)
                buf = ""
            end = path.index("]", i)
            key = path[i + 1 : end].strip()
            if len(key) >= 2 and key[0] == key[-1] and key[0] in "'\"":
                key = key[1:-1]
            out.append(key)
            i = end
        else:
            buf += ch
        i += 1
    if buf:
        out.append(buf)
    return out


def _dotted(obj, path: str):
    for part in _parts(path):
        if isinstance(obj, (list, tuple)):
            obj = obj[int(part)]
        else:
            if part not in obj:
                raise Pending(f"field {part!r} of {path!r} missing")
            obj = obj[part]
    return obj


def _match(cell, target) -> bool:
    if isinstance(target, (int, float)) and not isinstance(target, bool):
        try:
            value = float(cell)
        except (TypeError, ValueError):
            return False
        return abs(value - float(target)) <= 1e-9 * max(1.0, abs(float(target)))
    return str(cell) == str(target)


def _finite(value) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def _exposure_days(label: str) -> float:
    text = str(label).strip().lower()
    match = re.match(r"([0-9.]+)\s*(d|day|days|mo|month|months|yr|year|years)", text)
    if not match:
        raise Pending(f"cannot read exposure label {label!r}")
    value = float(match.group(1))
    unit = match.group(2)
    if unit.startswith("d"):
        return value
    if unit.startswith("mo"):
        return value * 30.4375
    return value * 365.25


class Resolver:
    """Resolve config entries against ``data_root`` with caching."""

    def __init__(self, data_root: Path, config: dict, now: float | None = None):
        self.data_root = Path(data_root)
        self.config = config
        self.now = time.time() if now is None else now
        self._default_max_age = config.get("meta", {}).get("default_max_age_days")
        self._json: dict[Path, object] = {}
        self._csv: dict[Path, list[dict]] = {}
        self._memo: dict[str, object] = {}

    def path(self, rel: str) -> Path:
        return self.data_root / rel

    def _checked(self, rel: str, spec: dict) -> Path:
        path = self.path(rel)
        if not path.exists():
            raise Pending(f"missing artifact {rel}")
        max_age = spec.get("max_age_days", self._default_max_age)
        if max_age is not None:
            age_days = (self.now - path.stat().st_mtime) / 86400.0
            if age_days > float(max_age):
                raise Pending(f"stale artifact {rel} ({age_days:.0f} d old)")
        return path

    def _ensure(self, rel: str) -> Path:
        """Existence plus the default staleness rule (figures bypass `resolve`)."""
        path = self.path(rel)
        if not path.exists():
            raise Pending(f"missing artifact {rel}")
        if self._default_max_age is not None:
            age_days = (self.now - path.stat().st_mtime) / 86400.0
            if age_days > float(self._default_max_age):
                raise Pending(f"stale artifact {rel} ({age_days:.0f} d old)")
        return path

    def json(self, rel: str):
        path = self._ensure(rel)
        if path not in self._json:
            self._json[path] = json.loads(path.read_text())
        return self._json[path]

    def csv_rows(self, rel: str) -> list[dict]:
        path = self._ensure(rel)
        if path not in self._csv:
            with path.open(newline="") as handle:
                self._csv[path] = list(csv.DictReader(handle))
        return self._csv[path]

    def resolve(self, spec: dict):
        kind = spec["kind"]
        if kind == "sum":
            return sum(self.resolve(entry) for entry in spec["of"])
        rel = spec["path"]
        path = self._checked(rel, spec)

        if kind == "json":
            value = _dotted(self.json(rel), spec["field"])
        elif kind == "jsonl":
            records = [
                json.loads(line)
                for line in path.read_text().splitlines()
                if line.strip()
            ]
            where = spec.get("where", {})
            selected = [
                rec
                for rec in records
                if all(_match(rec.get(key), val) for key, val in where.items())
            ]
            if not selected:
                raise Pending(f"no record in {rel} matching {where}")
            if len(selected) > 1 and spec.get("select") not in ("first", "last"):
                raise Pending(f"{len(selected)} records in {rel} match {where}")
            record = selected[0] if spec.get("select") != "last" else selected[-1]
            value = _dotted(record, spec["field"])
        elif kind == "cfg":
            pattern = re.compile(
                r"^\s*" + re.escape(spec["key"]) + r"\s*=\s*(.+?)\s*$"
            )
            value = None
            for line in path.read_text().splitlines():
                found = pattern.match(line)
                if found:
                    value = found.group(1)
                    break
            if value is None:
                raise Pending(f"key {spec['key']!r} not found in {rel}")
        elif kind == "csv_median":
            values = []
            for row in self.csv_rows(rel):
                if not all(
                    _match(row.get(key), val)
                    for key, val in spec.get("where", {}).items()
                ):
                    continue
                if spec.get("status_ok", True) and row.get("status", "ok") != "ok":
                    continue
                if _finite(row.get(spec["column"])):
                    values.append(float(row[spec["column"]]))
            if not values:
                raise Pending(f"no usable rows in {rel} for {spec.get('where')}")
            value = statistics.median(values)
        else:
            raise ValueError(f"unknown source kind {kind!r}")

        if spec.get("length"):
            value = len(value)
        if spec.get("scale") is not None:
            value = float(value) * float(spec["scale"])
        if spec.get("numeric"):
            value = float(value)
        if spec.get("regex_replace"):
            value = re.sub(spec["regex_replace"][0], spec["regex_replace"][1], str(value))
        return value


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

INK = "#16202b"
GRID = "#9aa7b4"
C_STAT = "#1f4e79"
C_NOM = "#4f86b8"
C_ALT = "#7b4f9e"
C_PROV = "#c55a11"
C_LOW = "#7f7f7f"
C_JOINT = "#b9c4cf"
C_FADE = "#b8c0c9"

PLT_STYLE = {
    "font.size": 7.6,
    "axes.titlesize": 8.6,
    "axes.labelsize": 7.6,
    "axes.titleweight": "bold",
    "xtick.labelsize": 7.0,
    "ytick.labelsize": 7.0,
    "legend.fontsize": 6.4,
    "legend.frameon": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.alpha": 0.28,
    "grid.linewidth": 0.45,
    "axes.edgecolor": "#8e9aa6",
    "axes.linewidth": 0.6,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "axes.labelcolor": INK,
    "lines.linewidth": 1.25,
    "lines.markersize": 3.8,
    "figure.dpi": 170,
    "savefig.dpi": 170,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
}

FIG_SIZE = (5.2, 4.0)


def _axes():
    return plt.subplots(figsize=FIG_SIZE, layout="constrained")


def _pending(ax, message: str) -> None:
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    ax.text(
        0.5,
        0.58,
        "PENDING",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold",
        color="#9a6a00",
    )
    ax.text(
        0.5,
        0.40,
        str(message),
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=6.6,
        color="#5f6b77",
        wrap=True,
    )
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#d8c9a8")


def _save(fig, path: Path) -> None:
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)


def _e03_tdet(
    res: Resolver, spec: dict, variant: str, d_frac: float | None = None
) -> dict[float, float]:
    """T_det(L) curve [days] for one E03 atlas slice and variant."""
    curve: dict[float, float] = {}
    target_d_frac = float(spec["d_frac"] if d_frac is None else d_frac)
    for row in res.csv_rows(spec["artifact"]):
        if row.get("channel") != spec["channel"]:
            continue
        if row.get("metric") != spec["metric"]:
            continue
        if row.get("variant") != variant:
            continue
        if abs(float(row["alpha_deg"]) - spec["alpha_deg"]) > 1e-6:
            continue
        if abs(float(row["d_frac"]) - target_d_frac) > 1e-6:
            continue
        if row.get("status") != "ok" or not _finite(row.get("value")):
            continue
        curve[float(row["L_m"])] = float(row["value"]) / 86400.0
    return curve


def _invert_curve(curve: dict[float, float], exposure_d: float) -> float | None:
    """Smallest L with T_det(L) <= exposure (log-log interpolation)."""
    pairs = sorted(
        (math.log(days), math.log(length))
        for length, days in curve.items()
        if days > 0 and length > 0
    )
    if len(pairs) < 2:
        return None
    xs = [item[0] for item in pairs]
    ys = [item[1] for item in pairs]
    x = math.log(exposure_d)
    if not (xs[0] <= x <= xs[-1]):
        return None
    return math.exp(float(np.interp(x, xs, ys)))


def fig_size(res: Resolver, spec: dict, out: Path, values: dict) -> dict:
    metrics: dict = {}
    fig, ax = _axes()
    ax.set_title(spec["title"], loc="left")
    try:
        a_scale = float(values["s01_a"])
        sigma_a = float(values["s01_sigma_a"])
        flux = float(values["flux_norm_pct"]) / 100.0

        central = _e03_tdet(res, spec, spec["variant"])
        reference = _e03_tdet(res, spec, spec["variant_ref"])
        common = sorted(set(central) & set(reference))
        if len(common) < 2:
            raise Pending("T_det curves do not overlap in L")
        # Response of T_det to a change of the signal amplitude.
        q = statistics.median(
            math.log(central[L] / reference[L]) / math.log(a_scale) for L in common
        )
        expo = -q
        eps = math.hypot(flux, sigma_a / a_scale)
        metrics["fig1_expo"] = expo
        metrics["fig1_band_pct"] = 100.0 * eps

        # Match the grey "no systematics" curve to the E02 void depth fraction.
        e02_depth = float(
            _dotted(
                res.json(spec["e02_void_artifact"]),
                spec["e02_void_depth_field"],
            )
        )
        by_d_frac: dict[float, list[float]] = defaultdict(list)
        for row in res.csv_rows(spec["artifact"]):
            if row.get("channel") != spec["channel"]:
                continue
            if row.get("metric") != spec["metric"]:
                continue
            if abs(float(row["alpha_deg"]) - float(spec["alpha_deg"])) > 1e-6:
                continue
            if row.get("status") != "ok" or not _finite(row.get("D_m")):
                continue
            by_d_frac[float(row["d_frac"])].append(float(row["D_m"]))
        if not by_d_frac:
            raise Pending("no E03 depth grid to match the E02 void")
        d_frac_nosys, matched_depth = min(
            (
                (d_frac, statistics.median(depths))
                for d_frac, depths in by_d_frac.items()
            ),
            key=lambda item: abs(item[1] - e02_depth),
        )
        if abs(matched_depth - e02_depth) > 1.0:
            raise Pending(
                f"no E03 depth fraction matches E02 depth {e02_depth:.2f} m"
            )
        nosys = _e03_tdet(
            res, spec, spec["variant_nosys"], d_frac=d_frac_nosys
        )
        if len(nosys) < 2:
            raise Pending("no-systematics E03 curve missing")
        metrics["fig1_nosys_d_frac"] = d_frac_nosys
        if abs(d_frac_nosys - 0.5) > 1e-6:
            metrics["fig1_nosys_note"] = (
                f"E02 void sits at D/D_rock = {d_frac_nosys:.3f} (not 0.50); "
                "the grey curve uses that depth"
            )
        else:
            metrics["fig1_nosys_note"] = (
                f"E02 void sits at D/D_rock = {d_frac_nosys:.3f}; "
                "the grey curve uses that depth"
            )

        t_lo = max(float(spec["t_min_d"]), min(central.values()))
        t_hi = min(float(spec["t_max_d"]), max(central.values()))
        if t_hi <= t_lo:
            raise Pending("T_det curve shorter than the exposure range")
        t_days = np.logspace(math.log10(t_lo), math.log10(t_hi), 260)
        curve = np.array([_invert_curve(central, t) for t in t_days], float)
        lower = np.array(
            [_invert_curve(central, t * (1.0 + eps) ** expo) for t in t_days], float
        )
        upper = np.array(
            [_invert_curve(central, t * (1.0 - eps) ** expo) for t in t_days], float
        )
        keep = np.isfinite(curve) & np.isfinite(lower) & np.isfinite(upper)
        if not keep.any():
            raise Pending("cannot invert the T_det curve")

        ax.fill_between(
            t_days[keep],
            lower[keep],
            upper[keep],
            color=C_NOM,
            alpha=0.24,
            linewidth=0,
            label=f"uncertainty band ({100 * eps:.0f} % on the signal)",
        )
        ax.plot(
            t_days[keep],
            curve[keep],
            "-",
            color=C_STAT,
            linewidth=1.5,
            label="fast model, realistic rock errors",
        )

        curve_nosys = np.array([_invert_curve(nosys, t) for t in t_days], float)
        keep_n = np.isfinite(curve_nosys)
        if not keep_n.any():
            raise Pending("cannot invert the no-systematics curve")
        ax.plot(
            t_days[keep_n],
            curve_nosys[keep_n],
            "--",
            color="#6f7d8a",
            linewidth=0.9,
            label="fast model, perfect rock",
            zorder=3,
        )

        block = _dotted(res.json(spec["e02_crosscheck"]["artifact"]),
                        spec["e02_crosscheck"]["field"])
        xs, ys, ratios = [], [], []
        for label, item in block.items():
            if not _finite(item.get("min_L_m")):
                continue
            days = _exposure_days(label)
            length = float(item["min_L_m"])
            xs.append(days)
            ys.append(length)
            model = _invert_curve(nosys, days)
            if model:
                ratios.append(length / model)
        if xs:
            ax.plot(
                xs,
                ys,
                "o",
                color=C_PROV,
                markersize=5.2,
                linestyle="none",
                zorder=4,
                label="Geant4, perfect rock",
            )
        if ratios:
            metrics["fig1_xcheck"] = f"{min(ratios):.1f}–{max(ratios):.1f}×"
            metrics["fig1_nosys_ratios"] = ratios

        ax.set_xscale("log")
        ax.set_xticks(spec["xticks"])
        ax.set_xticklabels(spec["xticklabels"])
        ax.set_xlim(t_lo * 0.9, t_hi * 1.1)
        ax.set_ylim(*spec["ylim"])
        ax.set_xlabel(spec["xlabel"])
        ax.set_ylabel(spec["ylabel"])
        ax.legend(loc="upper right", handlelength=2.0)
    except (Pending, OSError, KeyError, TypeError, ValueError) as exc:
        _pending(ax, f"{spec['artifact']} — {exc}")
    _save(fig, out)
    return metrics


def _e03_rows(res: Resolver, spec: dict) -> list[dict]:
    rows = res.csv_rows(spec["artifact"])
    alpha_max = spec.get("alpha_max_deg")
    selected = []
    for row in rows:
        if row.get("channel") != spec["channel"]:
            continue
        if row.get("metric") != spec["metric"]:
            continue
        if row.get("variant") != spec["variant"]:
            continue
        if _finite(row.get("T_d")) and abs(float(row["T_d"]) - spec["exposure_d"]) > 1e-6:
            continue
        if row.get("status") != "ok":
            continue
        if spec.get("viewer_safe") and row.get("viewer_safe") != "True":
            continue
        if alpha_max is not None and _finite(row.get("alpha_deg")):
            if float(row["alpha_deg"]) > float(alpha_max) + 1e-6:
                continue
        selected.append(row)
    return selected


def fig_direction(res: Resolver, spec: dict, out: Path, values: dict) -> dict:
    metrics = {"d_frac": spec["d_frac"], "exposure_d": spec["exposure_d"]}
    fig, ax = _axes()
    ax.set_title(spec["title"], loc="left")
    try:
        rows = _e03_rows(res, spec)
        by_alpha: dict[float, list[float]] = defaultdict(list)
        for row in rows:
            if abs(float(row["d_frac"]) - spec["d_frac"]) > 1e-6:
                continue
            if not _finite(row.get("value")):
                continue
            by_alpha[float(row["alpha_deg"])].append(float(row["value"]))
        if not by_alpha:
            raise Pending("no finite rows for the requested slice")

        alphas = sorted(by_alpha)
        med = {a: statistics.median(by_alpha[a]) for a in alphas}
        lo = {a: min(by_alpha[a]) for a in alphas}
        hi = {a: max(by_alpha[a]) for a in alphas}

        ax.fill_between(
            alphas,
            [lo[a] for a in alphas],
            [hi[a] for a in alphas],
            color=C_STAT,
            alpha=0.16,
            linewidth=0,
            label="min–max over azimuths",
        )
        if len(alphas) > 1:
            ax.plot(
                alphas,
                [med[a] for a in alphas],
                "-o",
                color=C_STAT,
                label="median over azimuths",
            )
        else:
            ax.plot(alphas, [med[a] for a in alphas], "o", color=C_STAT,
                    label="median over azimuths")

        metrics["n_az_max"] = max(len(v) for v in by_alpha.values())
        ax.set_xticks(alphas)
        ax.set_xlim(alphas[0] - 3, alphas[-1] + 3)
        ax.set_ylim(min(lo.values()) * 0.82, max(hi.values()) * 1.12)
        ax.set_xlabel(spec["xlabel"])
        ax.set_ylabel(fmt(spec["ylabel"], metrics))
        ax.legend(loc="upper left", handlelength=2.0)
    except (Pending, OSError, KeyError, TypeError, ValueError) as exc:
        _pending(ax, f"{spec['artifact']} — {exc}")
    _save(fig, out)
    return metrics


def _depth_ambiguity(
    res: Resolver, spec: dict
) -> tuple[float, float, float, float] | None:
    try:
        rows = res.csv_rows(spec["artifact"])
    except (Pending, OSError):
        return None
    alpha_max = spec.get("alpha_max_deg")
    by_cell: dict[tuple[float, float], list[float]] = defaultdict(list)
    for row in rows:
        if row.get("channel") != spec["channel"]:
            continue
        if row.get("metric") != spec["metric"]:
            continue
        if row.get("variant") != spec["variant"]:
            continue
        if row.get("status") != "ok" or not _finite(row.get("value")):
            continue
        if alpha_max is not None and float(row["alpha_deg"]) > float(alpha_max) + 1e-6:
            continue
        by_cell[(float(row["L_m"]), float(row["alpha_deg"]))].append(float(row["value"]))
    at_zero = [statistics.median(v) for (_, a), v in by_cell.items() if a == 0.0]
    alphas = sorted({a for _, a in by_cell})
    if not alphas:
        return None
    edge = alphas[-1]
    at_max = [statistics.median(v) for (_, a), v in by_cell.items() if a == edge]
    if not at_zero or not at_max:
        return None
    lengths = [length for length, _ in by_cell]
    return min(at_zero), max(at_max), min(lengths), max(lengths)


def _tunnel_inset(ax):
    """Small detector/rock/void schematic for the depth figure."""
    ins = ax.inset_axes([0.63, 0.04, 0.30, 0.30])
    ins.set_xlim(0, 1)
    ins.set_ylim(0, 1)
    ins.set_xticks([])
    ins.set_yticks([])
    ins.grid(False)
    for spine in ins.spines.values():
        spine.set_color("#d5dde5")
        spine.set_linewidth(0.6)
    ins.add_patch(
        plt.Rectangle((0.02, 0.20), 0.96, 0.70, fc="#eef2f6", ec="#8e9aa6",
                      lw=0.5, zorder=1)
    )
    ins.plot([0.02, 0.98], [0.90, 0.90], color="#6b7a52", lw=1.0, zorder=2)
    ins.text(0.5, 0.915, "surface", ha="center", va="bottom", fontsize=4.8,
             color="#4b5a3a")
    ins.add_patch(
        plt.Rectangle((0.24, 0.20), 0.52, 0.085, fc="white", ec="#5f6b77",
                      lw=0.55, zorder=2)
    )
    ins.add_patch(
        plt.Rectangle((0.465, 0.215), 0.07, 0.05, fc=INK, ec=INK, zorder=3)
    )
    ins.plot([0.5, 0.60], [0.265, 0.90], color="#5f6b77", lw=0.6,
             ls=(0, (2.2, 1.6)), zorder=2)
    vx, vy = 0.55, 0.58
    ins.plot([vx], [vy], "o", mfc="white", mec=C_PROV, mew=1.0, ms=6.0,
             linestyle="none", zorder=3)
    ins.text(vx + 0.075, vy, "void", fontsize=4.8, color=C_PROV, va="center")
    ins.text(0.5, 0.115, "detector", ha="center", va="top", fontsize=4.4,
             color="#3c4c5e")
    return ins


def fig_depth(res: Resolver, spec: dict, out: Path, values: dict,
              range_spec: dict | None = None) -> dict:
    metrics = {
        "exposure_d": spec["exposure_d"],
        "alpha_list": "/".join(f"{value:g}" for value in spec["alphas"]),
    }
    fig, ax = _axes()
    ax.set_title(spec["title"], loc="left")
    try:
        rows = _e03_rows(res, spec)
        colors = {0: C_STAT, 10: C_NOM, 20: C_ALT, 30: C_PROV}

        # Metres on the second tick line, from the matched rows themselves.
        depth_m: dict[float, float] = {}
        for d_frac in spec["d_fracs"]:
            values_m = [
                float(row["D_m"])
                for row in rows
                if abs(float(row["d_frac"]) - d_frac) < 1e-6 and _finite(row.get("D_m"))
            ]
            if values_m:
                depth_m[d_frac] = statistics.median(values_m)
        rock = [
            float(row["D_m"]) / float(row["d_frac"])
            for row in rows
            if _finite(row.get("D_m")) and float(row["d_frac"]) > 0
        ]
        if rock:
            metrics["drock_med_m"] = statistics.median(rock)
            metrics["drock_min_m"] = min(rock)
            metrics["drock_max_m"] = max(rock)
        if depth_m:
            metrics["d_near_m"] = depth_m[min(depth_m)]
            metrics["d_far_m"] = depth_m[max(depth_m)]

        for alpha in spec["alphas"]:
            xs, ys, elo, ehi = [], [], [], []
            for d_frac in spec["d_fracs"]:
                vals = [
                    float(row["value"])
                    for row in rows
                    if abs(float(row["alpha_deg"]) - alpha) < 1e-6
                    and abs(float(row["d_frac"]) - d_frac) < 1e-6
                    and _finite(row.get("value"))
                ]
                if not vals:
                    continue
                center = statistics.median(vals)
                xs.append(d_frac)
                ys.append(center)
                elo.append(center - min(vals))
                ehi.append(max(vals) - center)
            if xs:
                ax.errorbar(
                    xs,
                    ys,
                    yerr=[elo, ehi],
                    fmt="-o",
                    color=colors.get(alpha, "#555555"),
                    markersize=3.4,
                    capsize=2,
                    elinewidth=0.8,
                    label=f"α = {alpha:g}°",
                )

        ambiguity = _depth_ambiguity(res, range_spec) if range_spec else None
        if ambiguity:
            dmin, dmax, lmin, lmax = ambiguity
            metrics["depth_dmin"], metrics["depth_dmax"] = dmin, dmax
            metrics["depth_lmin"], metrics["depth_lmax"] = lmin, lmax

        ax.set_xticks(spec["d_fracs"])
        if depth_m:
            ax.set_xticklabels(
                [
                    f"{d:g}\n≈ {depth_m[d]:.0f} m" if d in depth_m else f"{d:g}"
                    for d in spec["d_fracs"]
                ]
            )
        ax.set_xlabel(spec["xlabel"])
        ax.set_ylabel(fmt(spec["ylabel"], metrics))
        ax.set_ylim(0, None)
        legend = ax.legend(loc="upper left", title="direction (zenith angle)")
        legend.get_title().set_fontsize(6.4)
        _tunnel_inset(ax)
    except (Pending, OSError, KeyError, TypeError, ValueError) as exc:
        _pending(ax, f"{spec['artifact']} — {exc}")
    _save(fig, out)
    return metrics


def fig_model(res: Resolver, spec: dict, out: Path, values: dict) -> dict:
    metrics: dict = {}
    fig, ax = _axes()
    ax.set_title(spec["title"], loc="left")
    try:
        z_min = float(spec["z_min"])
        points: list[dict] = []

        anchors = res.json(spec["anchors_artifact"])
        for cube in anchors.get("cubes", {}).values():
            excess = cube.get("excess_region")
            if not excess:
                continue
            exposure = _dotted(cube, "measured.t_void_s")
            if not (
                _finite(excess.get("predicted_hz"))
                and _finite(excess.get("excess_hz"))
                and _finite(excess.get("err_hz"))
            ):
                continue
            points.append(
                {
                    "label": f"L = {float(cube['L_m']):g} m",
                    "x": float(excess["predicted_hz"]) * float(exposure),
                    "y": float(excess["excess_hz"]) * float(exposure),
                    "yerr": float(excess["err_hz"]) * float(exposure),
                    "z": float(excess.get("z", 0.0)),
                }
            )

        e03 = res.json(spec["e03_anchor_artifact"])
        excess = e03["excess_region"]
        exposure = _dotted(e03, "measured.main.t_void_s")
        theta = _dotted(e03, "direction.theta_phi_deg.0")
        size = _dotted(e03, "void.size_m.0")
        points.append(
            {
                "label": f"L = {float(size):g} m, α = {float(theta):.0f}°",
                "x": float(excess["predicted_hz"]) * float(exposure),
                "y": float(excess["excess_hz"]) * float(exposure),
                "yerr": float(excess["err_hz"]) * float(exposure),
                "z": float(excess.get("z", 0.0)),
            }
        )

        exposure_e02 = float(
            res.resolve(
                {
                    "kind": "json",
                    "path": spec["e02_exposure_artifact"],
                    "field": spec["e02_exposure_field"],
                }
            )
        )
        for key, row in res.json(spec["e02_artifact"]).items():
            measured = float(row["measured_hz"])
            predicted = float(row["expected_hz"])
            rel = float(row["measured_rel_mc"])
            err = abs(measured) * rel
            points.append(
                {
                    "label": f"L = {float(key.lstrip('L')):g} m",
                    "x": predicted * exposure_e02,
                    "y": measured * exposure_e02,
                    "yerr": err * exposure_e02,
                    "z": (abs(measured) / err) if err > 0 else 0.0,
                }
            )

        plotted = [p for p in points if p["y"] > 0 and p["yerr"] > 0]
        solid = [p for p in plotted if p["z"] >= z_min]
        faded = [p for p in plotted if p["z"] < z_min]
        metrics["fig4_n_sig"] = len(solid)
        metrics["fig4_n_faded"] = len(faded)
        metrics["fig4_n_drop"] = len(points) - len(plotted)
        metrics["z_min"] = z_min
        if not plotted:
            raise Pending("no positive deficit anchors")

        lo = min(min(p["x"], p["y"] - p["yerr"]) for p in plotted)
        hi = max(max(p["x"], p["y"] + p["yerr"]) for p in plotted)
        lo = max(lo / 2.5, 1.0)
        hi = hi * 2.0
        grid = np.logspace(math.log10(lo), math.log10(hi), 40)

        for group, color, label in (
            (solid, C_STAT, f"measured ≥ {z_min:g}σ"),
            (faded, C_FADE, f"measured < {z_min:g}σ (faded)"),
        ):
            if not group:
                continue
            lower = [
                0.0 if p["y"] - p["yerr"] <= 0 else p["yerr"] for p in group
            ]
            upper = [p["yerr"] for p in group]
            ax.errorbar(
                [p["x"] for p in group],
                [p["y"] for p in group],
                yerr=[lower, upper],
                fmt="o",
                linestyle="none",
                color=color,
                ecolor=color,
                elinewidth=1.0,
                capsize=2,
                markersize=5.0 if group is solid else 4.4,
                label=label,
            )

        ax.plot(grid, grid, "--", color="#333333", linewidth=1.0,
                label="perfect agreement")
        amplitude = float(values["s01_a"])
        sigma = float(values["s01_sigma_a"])
        ax.fill_between(
            grid,
            grid * (amplitude - sigma),
            grid * (amplitude + sigma),
            color=C_JOINT,
            alpha=0.55,
            linewidth=0,
        )
        ax.plot(
            grid,
            grid * amplitude,
            "-",
            color="#6f7d8a",
            linewidth=1.3,
            label=f"joint scale {amplitude:.2f} ± {sigma:.2f}",
        )

        placements = {
            "L = 1 m": ((8, 5), "left", "bottom"),
            "L = 1.5 m": ((8, -11), "left", "top"),
            "L = 2 m": ((-6, -12), "right", "top"),
            "L = 3 m": ((7, 6), "left", "bottom"),
            "L = 3 m, α = 30°": ((7, 12), "left", "bottom"),
            "L = 4 m": ((-7, 6), "right", "bottom"),
        }
        for point in plotted:
            offset, ha, va = placements.get(
                point["label"], ((7, 5), "left", "bottom")
            )
            ax.annotate(
                point["label"],
                (point["x"], point["y"]),
                textcoords="offset points",
                xytext=offset,
                ha=ha,
                va=va,
                fontsize=5.9,
                color=INK if point["z"] >= z_min else "#7b858f",
            )

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel(spec["xlabel"])
        ax.set_ylabel(spec["ylabel"])
        ax.legend(loc="upper left", handlelength=2.0)
    except (Pending, OSError, KeyError, TypeError, ValueError) as exc:
        _pending(ax, f"{spec['anchors_artifact']} — {exc}")
    _save(fig, out)
    return metrics


def fig_stations(res: Resolver, spec: dict, out: Path, values: dict) -> dict:
    metrics: dict = {}
    fig, ax = _axes()
    ax.set_title(spec["title"], loc="left")
    try:
        block = res.json(spec["artifact"])
        stations = []
        for entry in block.get("stations", []):
            reco = entry.get("reco") or {}
            chi2 = reco.get("chi2_per_dof_at_k")
            if not _finite(chi2):
                continue
            frame = entry.get("frame") or {}
            region = entry.get("region") or {}
            overburden = entry.get("overburden") or {}
            frac = region.get("frac_bins_out_valid")
            if not _finite(frac):
                frac = overburden.get("frac_bins_outside_s_v2_in_region")
            p_value = reco.get("p_value_at_k")
            stations.append(
                {
                    "name": str(entry.get("station", "?")),
                    "chi2": float(chi2),
                    "tilt": float(frame.get("tilt_deg", 0.0)),
                    "frac_out": float(frac) if _finite(frac) else float("nan"),
                    "p": float(p_value) if _finite(p_value) else None,
                }
            )
        if not stations:
            raise Pending("no station closure entries")

        chi_max = float(spec["chi2_max_agree"])
        passing = [s for s in stations if s["chi2"] <= chi_max]
        failing = [s for s in stations if s["chi2"] > chi_max]
        if not passing:
            raise Pending("no station agrees with the fast model")
        values["e07_stations_pass"] = len(passing)
        values["e07_stations_total"] = len(stations)
        values["e07_chi2_min"] = min(s["chi2"] for s in passing)
        values["e07_chi2_max"] = max(s["chi2"] for s in passing)
        if all(s["p"] is not None for s in passing):
            n_sig = sum(1 for s in passing if s["p"] < 0.05)
            values["e07_p_sig"] = f"{n_sig}/{len(stations)}"
        else:
            values["e07_p_sig"] = "PENDING"
        metrics.update(values)

        for group, label, color, marker in (
            (
                [s for s in stations if s["tilt"] == 0.0],
                "untilted",
                C_STAT,
                "o",
            ),
            (
                [s for s in stations if s["tilt"] != 0.0],
                "tilted (±45°)",
                C_PROV,
                "s",
            ),
        ):
            xs = [stations.index(s) for s in group]
            if not xs:
                continue
            ax.plot(
                xs,
                [s["chi2"] for s in group],
                marker,
                color=color,
                markersize=5.6,
                linestyle="none",
                label=label,
                zorder=3,
            )
        ax.axhline(
            1.0,
            color="#333333",
            linestyle="--",
            linewidth=0.9,
            label="χ²/dof = 1",
            zorder=1,
        )

        chi_values = [s["chi2"] for s in stations]
        low, high = min(chi_values), max(chi_values)
        ax.set_yscale("log")
        ax.set_ylim(max(0.6, low * 0.7), high * 4.0)
        xs = list(range(len(stations)))
        ax.set_xticks(xs)
        ax.set_xticklabels(
            [s["name"] for s in stations],
            rotation=32,
            ha="right",
            rotation_mode="anchor",
        )
        ax.set_xlim(-0.6, len(stations) - 0.4)
        ax.set_xlabel(spec["xlabel"])
        ax.set_ylabel(spec["ylabel"])

        for station in failing:
            index = stations.index(station)
            ax.plot(
                [index],
                [station["chi2"]],
                "o",
                markerfacecolor="none",
                markeredgecolor="#8a2a1c",
                markersize=8.4,
                markeredgewidth=0.9,
                linestyle="none",
                zorder=4,
            )
            frac = station["frac_out"]
            if _finite(frac) and frac > 0:
                reason = (
                    "outside the fitted rock-thickness range "
                    f"({100.0 * frac:.0f} % of bins)"
                )
            else:
                reason = f"χ²/dof above {chi_max:g}"
            ax.annotate(
                f"{station['name']} fails:\n{reason}",
                (index, station["chi2"]),
                textcoords="offset points",
                xytext=(9, 5),
                ha="left",
                va="bottom",
                fontsize=5.9,
                color="#8a2a1c",
                arrowprops={"arrowstyle": "-", "color": "#8a2a1c", "lw": 0.6},
            )
        for station in stations:
            index = stations.index(station)
            p = station["p"]
            if p is None:
                label = "p=PENDING"
            elif p <= 0:
                label = "p=0"
            elif p < 1e-3:
                label = f"p={p:.1e}"
            elif p < 0.01:
                label = f"p={p:.3f}"
            else:
                label = f"p={p:.2f}"
            ax.annotate(
                label,
                (index, station["chi2"]),
                textcoords="offset points",
                xytext=(0, 7 if station not in failing else -13),
                ha="center",
                va="bottom" if station not in failing else "top",
                fontsize=5.4,
                color="#8a2a1c" if station in failing else "#3c4c5e",
            )
        ax.legend(loc="upper right", handlelength=1.8)
    except (Pending, OSError, KeyError, TypeError, ValueError) as exc:
        _pending(ax, f"{spec['artifact']} — {exc}")
    _save(fig, out)
    return metrics


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------


def fig_lmin(res: Resolver, spec: dict, out: Path, values: dict) -> dict:
    """E10: L_min vs exposure for 1/2/3 stations (fast model, air void, 3 sigma)."""
    cap = res.json(spec["artifact"])
    rows = cap["results"]

    def get(layout: str, t_label: str, case: str) -> float:
        for row in rows:
            if (row["layout"], row["T"], row["D"], row["case"]) == (
                layout, t_label, spec["depth_key"], case
            ):
                if row.get(spec["flag_key"], ""):
                    raise Pending(f"L_min outside grid for {layout} {t_label} {case}")
                return float(row[spec["value_key"]])
        raise Pending(f"no capability row {layout} {t_label} {case}")

    labels = spec["t_labels"]
    days = spec["t_days"]
    try:
        for item in spec["layouts"]:
            for case in (spec["case_stat"], spec["case_floor"]):
                for t in labels:
                    get(item["layout"], t, case)
    except Pending as exc:
        fig, ax = _axes()
        ax.set_title(spec["title"], loc="left")
        _pending(ax, str(exc))
        _save(fig, out)
        raise
    fig, ax = _axes()
    colours = spec["colours"]
    for item, colour in zip(spec["layouts"], colours):
        for case, style, text in (
            (spec["case_stat"], "-", "statistics only"),
            (spec["case_floor"], "--", "4 % floor"),
        ):
            ys = [get(item["layout"], t, case) for t in labels]
            ax.plot(days, ys, style, color=colour, marker="o",
                    label=item["label"] if style == "-" else None)
    ax.set_xscale("log")
    ax.set_xticks(days)
    ax.set_xticklabels(spec["xticklabels"])
    ax.minorticks_off()
    ax.set_title(spec["title"], loc="left")
    ax.set_xlabel(spec["xlabel"])
    ax.set_ylabel(spec["ylabel"])
    from matplotlib.lines import Line2D

    handles, names = ax.get_legend_handles_labels()
    handles += [
        Line2D([], [], color="k", ls="-", label="statistics only"),
        Line2D([], [], color="k", ls="--", label="with 4 % floor"),
    ]
    ax.legend(handles=handles, title=spec["legend_title"], loc="upper right",
              ncol=1, fontsize=6.0, title_fontsize=6.2)
    ax.set_ylim(*spec["ylim"])

    two = spec["two_station"]
    derived = {}
    for t, tag in zip(labels, spec["t_tags"]):
        derived[f"e10_lmin_stat_{tag}"] = get(two, t, spec["case_stat"])
        derived[f"e10_lmin_floor_{tag}"] = get(two, t, spec["case_floor"])
    f90 = get(two, labels[spec["t_tags"].index("90d")], spec["case_floor"])
    f1y = get(two, labels[spec["t_tags"].index("1yr")], spec["case_floor"])
    derived["e10_floor_gain_pct"] = 100.0 * (1.0 - f1y / f90)
    gains = res.json(spec["gain_artifact"])["gains"]
    derived["e10_gain3_pct"] = 100.0 * max(
        float(v) for k, v in gains.items() if k.startswith(spec["gain_prefix"])
        and "rho" not in k
    )
    _save(fig, out)
    return derived


def _as_list(value) -> list:
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _latest_review_path(res: Resolver, rel: str) -> Path | None:
    """Latest review round for a literal path or an ``_r*.md`` glob."""
    path = res.path(rel)
    if not any(ch in rel for ch in "*?["):
        return path if path.exists() else None
    matches = list(path.parent.glob(path.name))
    if not matches:
        return None

    def round_key(item: Path) -> tuple[int, float, str]:
        match = re.search(r"_r(\d+)\.md$", item.name)
        return (
            int(match.group(1)) if match else -1,
            item.stat().st_mtime,
            item.name,
        )

    return max(matches, key=round_key)


def _status(row: dict, res: Resolver, values: dict) -> str:
    for gate in _as_list(row.get("gate")):
        res._checked(gate, {})
    spec = row.get("status_from")
    if not spec:
        return str(row.get("status", "PENDING"))

    kind = spec["kind"]
    if kind == "text_contains":
        path = _latest_review_path(res, spec["path"])
        if path is None:
            return str(spec["false"])
        try:
            text = path.read_text()
        except OSError:
            return str(spec["false"])
        return str(spec["true"]) if spec["pattern"] in text else str(spec["false"])

    if kind == "json_bool_all":
        checks = []
        for entry in spec["paths"]:
            rel, field = entry.split(":", 1)
            checks.append(bool(res.resolve({"kind": "json", "path": rel, "field": field})))
        return spec["true"] if all(checks) else spec["false"]

    if kind == "run_plan":
        plan = res.json(spec["plan"])
        runs = plan["runs"]
        done = 0
        total_events = 0.0
        done_events = 0.0
        for run in runs:
            total_events += float(run["N"])
            meta = res.path(spec["runs_dir"]) / run["tag"] / "sim" / "rock.root.meta.json"
            if not meta.exists():
                continue
            try:
                events = json.loads(meta.read_text()).get("events")
            except (OSError, json.JSONDecodeError):
                continue
            if events == run["N"]:
                done += 1
                done_events += float(run["N"])
        values["e07_runs_done"] = done
        values["e07_runs_planned"] = len(runs)
        values["e07_events_m"] = total_events / 1e6
        values["e07_done_events_m"] = done_events / 1e6
        labels = spec["labels"]
        if done == 0:
            return labels["empty"]
        if done < len(runs):
            return labels["running"]
        return labels["complete"]

    raise ValueError(f"unknown status rule {kind!r}")


def _collect_sources(node, into: set[str]) -> None:
    if isinstance(node, dict):
        if isinstance(node.get("path"), str):
            into.add(node["path"])
        for key, value in node.items():
            if key in (
                "gate",
                "plan",
                "artifact",
                "grid_artifact",
                "anchors_artifact",
                "e03_anchor_artifact",
                "e02_artifact",
                "e02_exposure_artifact",
            ):
                for entry in _as_list(value):
                    if isinstance(entry, str):
                        into.add(entry)
            elif key == "paths":
                for entry in _as_list(value):
                    if isinstance(entry, str):
                        into.add(entry.split(":", 1)[0])
            elif key == "runs_dir":
                continue
            else:
                _collect_sources(value, into)
    elif isinstance(node, list):
        for item in node:
            _collect_sources(item, into)


def _git_commit() -> str:
    try:
        result = subprocess.run(
            ["git", "-C", str(ROOT), "rev-parse", "--short=12", "HEAD"],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        return result.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def _git_dirty() -> bool:
    try:
        result = subprocess.run(
            ["git", "-C", str(ROOT), "status", "--porcelain"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        return bool(result.stdout.strip())
    except (OSError, subprocess.SubprocessError):
        return False


def _b64_png(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


BADGE_CLASS = {
    "VALID": "b-valid",
    "ACCEPTED": "b-accepted",
    "PROVISIONAL": "b-provisional",
    "RUNNING": "b-running",
    "OPEN": "b-open",
    "PENDING": "b-pending",
    "PENDING REVIEW": "b-pending",
}

CSS = """
:root { color-scheme: light; }
* { box-sizing: border-box; }
body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto,
       "Helvetica Neue", Arial, sans-serif; max-width: 190mm; margin: 0 auto;
       padding: 7mm 2mm 6mm; color: #16202b; font-size: 9.4pt; line-height: 1.36; }
.kicker { font-size: 7.6pt; letter-spacing: .14em; text-transform: uppercase;
          color: #5b6b7c; font-weight: 650; }
h1 { font-size: 17.5pt; margin: .6mm 0 .8mm; letter-spacing: -.012em; font-weight: 700; }
.sub { color: #5b6b7c; font-size: 8.5pt; margin: 0 0 2.6mm; }
.purpose { font-size: 9.6pt; margin: 0 0 4mm; color: #26384c; }
h2 { font-size: 9.6pt; margin: 4.2mm 0 1.6mm; padding-bottom: .7mm;
     border-bottom: .45pt solid #d8dee6; letter-spacing: .09em;
     text-transform: uppercase; color: #26384c; font-weight: 650; }
p { margin: 0 0 1.5mm; }
table { border-collapse: collapse; width: 100%; font-size: 8.35pt; }
th, td { border-bottom: .45pt solid #e1e6ec; padding: 1.25mm 1.5mm;
         text-align: left; vertical-align: top; }
th { font-size: 7.1pt; text-transform: uppercase; letter-spacing: .07em;
     color: #5b6b7c; border-bottom: .8pt solid #c7d0da; font-weight: 650; }
td.id { font-weight: 700; white-space: nowrap; color: #1d3348; }
td.key { font-variant-numeric: tabular-nums; }
.badge { display: inline-block; padding: .35mm 1.7mm; border-radius: 2.2mm;
         font-size: 6.9pt; font-weight: 700; letter-spacing: .05em;
         white-space: nowrap; }
.b-valid { background: #dff0e4; color: #17692f; }
.b-accepted { background: #dceceb; color: #0f5d59; }
.b-provisional { background: #fbeccf; color: #8a5300; }
.b-running { background: #dde8f7; color: #1c4f8a; }
.b-open { background: #f6dfdc; color: #8a2a1c; }
.b-pending { background: #e9ecef; color: #4d5863; }
.figs { display: grid; grid-template-columns: 1fr 1fr; gap: 2.4mm 4mm; }
.defs { background: #f4f7fa; border-left: 2.2pt solid #c7d0da;
        border-radius: 1.2mm; padding: 1.8mm 3mm .6mm; margin: 0 0 2.8mm; }
.defs h2 { margin: 0 0 1.2mm; border-bottom: none; padding: 0; }
.defs p { font-size: 8.3pt; margin: 0 0 1.1mm; color: #26384c; }
.e10 { display: grid; grid-template-columns: 1.12fr 1fr; gap: 4mm; align-items: start; }
.e10 ul { margin-top: 0; }
.regen { font-size: 7.4pt; color: #5b6b7c; margin-top: 3.2mm; }
figure { margin: 0; break-inside: avoid; }
figure img { width: 100%; height: auto; display: block; border: .4pt solid #e3e8ee;
             border-radius: 1.4mm; }
figcaption { font-size: 7.05pt; color: #3c4c5e; margin-top: .9mm; line-height: 1.3; }
figcaption b { color: #1d3348; }
ul { margin: .8mm 0 0; padding-left: 4.6mm; }
li { margin: .9mm 0; }
footer { font-size: 6.55pt; color: #5b6b7c; border-top: .45pt solid #d8dee6;
         margin-top: 3.4mm; padding-top: 1.4mm; break-inside: avoid;
         line-height: 1.35; }
footer b { color: #3c4c5e; }
code { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
       font-size: 6.6pt; background: #f2f5f8; padding: 0 .7mm; border-radius: .8mm; }
@page { size: A4; margin: 9mm 11mm 9mm; }
@media print {
  .figs-page2 { break-before: page; page-break-before: always; }
  body { padding: 0; }
}
"""


def _html(cfg: dict, values: dict, rows: list[dict], figures: list[dict],
          provenance: dict) -> str:
    esc = html_mod.escape
    meta = cfg["meta"]

    data_html = "".join(f"<p>{esc(fmt(line, values))}</p>" for line in cfg["data"])

    table_rows = []
    for row in rows:
        badge = row["_status"]
        table_rows.append(
            "<tr>"
            f'<td class="id">{esc(row["id"])}</td>'
            f'<td>{esc(fmt(row["question"], values))}</td>'
            f'<td><span class="badge {BADGE_CLASS.get(badge, "b-pending")}">'
            f"{esc(badge)}</span></td>"
            f'<td class="key">{esc(fmt(row["key"], values))}</td>'
            "</tr>"
        )
    table_html = (
        "<table><thead><tr><th>Exp</th><th>Question</th><th>Status</th>"
        "<th>Key number</th></tr></thead><tbody>"
        + "".join(table_rows)
        + "</tbody></table>"
    )

    open_html = "".join(f"<li>{esc(fmt(item, values))}</li>" for item in cfg["open_items"])

    definitions = "".join(
        f"<p>{fmt(line, values)}</p>" for line in cfg.get("definitions", [])
    )

    fig_html = []
    e10_fig_html = ""
    for index, figure in enumerate(figures, start=1):
        img = _b64_png(figure["path"])
        block = (
            "<figure>"
            f'<img src="data:image/png;base64,{img}" alt="{esc(figure["title"])}">'
            f"<figcaption><b>Figure {index}.</b> "
            f"{esc(fmt(figure['caption'], values))}</figcaption>"
            "</figure>"
        )
        if figure.get("placement") == "e10":
            e10_fig_html = block
        else:
            fig_html.append(block)

    e10_html = ""
    e10_cfg = cfg.get("e10_section")
    if e10_cfg and values.get("e10_ok"):
        items = "".join(f"<li>{fmt(item, values)}</li>" for item in e10_cfg["items"])
        e10_html = (
            f"<section><h2>{esc(e10_cfg['heading'])}</h2>"
            f'<div class="e10"><ul>{items}</ul>{e10_fig_html}</div></section>'
        )

    generated = provenance["generated"]
    sources = provenance["sources"]
    source_line = " · ".join(
        f"<code>{esc(item['path'])}</code> ({esc(item['mtime'])})" for item in sources
    )
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(meta['title'])} — {esc(generated['date'])}</title>
<style>{CSS}</style>
</head>
<body>
<header>
  <div class="kicker">{esc(meta['kicker'])}</div>
  <h1>{esc(meta['title'])}</h1>
  <div class="sub">{esc(generated['long'])} · generated from repository artifacts</div>
  <p class="purpose">{esc(meta['purpose'])}</p>
</header>

<section>
<h2>Data &amp; method</h2>
{data_html}
</section>

<section>
<h2>What was tested</h2>
{table_html}
</section>

{e10_html}
<section>
<h2>Open items / next</h2>
<ul>{open_html}</ul>
<p class="regen">Regenerate with <code>scripts/make_status_report.sh</code> · notes in <code>docs/status/README.md</code>.</p>
</section>

<section class="figs-page2">
<div class="defs">
<h2>Definitions</h2>
{definitions}
</div>
<section class="figs">
{''.join(fig_html)}
</section>
</section>

<footer>
<b>Provenance.</b> Generated {esc(generated['long'])} ·
commit <code>{esc(provenance['commit'])}</code> ·
generator <code>tools/report/build_status_report.py</code> ·
config <code>tools/report/report_config.yaml</code>.<br>
<b>Sources</b> (artifact · mtime): {source_line}
</footer>
</body>
</html>
"""


def _render_pdf(html_path: Path, pdf_path: Path) -> None:
    libs = ROOT / ".cache" / "pwlibs" / "usr" / "lib" / "x86_64-linux-gnu"
    if libs.is_dir():
        os.environ["LD_LIBRARY_PATH"] = (
            str(libs) + ":" + os.environ.get("LD_LIBRARY_PATH", "")
        )
    try:
        from playwright.sync_api import sync_playwright
    except ImportError as exc:  # pragma: no cover - environment guard
        raise SystemExit(
            "playwright is not available; run the report through "
            "scripts/make_status_report.sh (uv run --with playwright ...)"
        ) from exc
    with sync_playwright() as play:
        browser = play.chromium.launch()
        page = browser.new_page()
        page.goto(html_path.resolve().as_uri(), wait_until="load")
        page.emulate_media(media="print")
        page.pdf(path=str(pdf_path), print_background=True, prefer_css_page_size=True)
        browser.close()


def _pdf_pages(path: Path) -> int:
    try:
        data = path.read_bytes()
    except OSError:
        return 0
    return len(re.findall(rb"/Type\s*/Page(?![s])", data))


def build(
    config_path: Path,
    data_root: Path,
    out_dir: Path | None,
    make_pdf: bool,
) -> dict:
    config = yaml.safe_load(Path(config_path).read_text())
    meta = config["meta"]
    out_dir = Path(out_dir) if out_dir else ROOT / meta["out_dir"]
    fig_dir = out_dir / meta["figures_subdir"]
    archive_dir = out_dir / meta["archive_subdir"]
    fig_dir.mkdir(parents=True, exist_ok=True)
    archive_dir.mkdir(parents=True, exist_ok=True)

    res = Resolver(data_root, config)
    values: dict = {}
    pending: dict[str, str] = {}

    for name, spec in config.get("sources", {}).items():
        try:
            values[name] = res.resolve(spec)
        except Pending as exc:
            pending[name] = str(exc)
        except (OSError, KeyError, ValueError, json.JSONDecodeError) as exc:
            pending[name] = f"{type(exc).__name__}: {exc}"

    # Statuses first: the table filter and the figure gates both need them.
    rows: list[dict] = []
    for row in config["table"]:
        entry = dict(row)
        try:
            entry["_status"] = _status(row, res, values)
        except Pending as exc:
            entry["_status"] = "PENDING"
            pending[f"status:{row['id']}"] = str(exc)
        except (OSError, KeyError, ValueError, json.JSONDecodeError) as exc:
            entry["_status"] = "PENDING"
            pending[f"status:{row['id']}"] = f"{type(exc).__name__}: {exc}"
        rows.append(entry)
    statuses = {row["id"]: row["_status"] for row in rows}
    allowed = set(config.get("table_filter", {}).get("statuses") or [])
    visible = [row for row in rows if not allowed or row["_status"] in allowed]
    if not visible:
        # Missing/stale artifacts make every badge PENDING: keep the rows so
        # the degrade is visible instead of silently emptying the table.
        visible = rows

    # Figures also supply caption placeholders and derived metrics.
    plt.rcParams.update(PLT_STYLE)
    figure_specs = config.get("figures", {})
    figures: list[dict] = []
    drawers = {
        "lmin": fig_lmin,
        "size": fig_size,
        "direction": fig_direction,
        "depth": fig_depth,
        "model": fig_model,
        "stations": fig_stations,
    }
    for name, drawer in drawers.items():
        spec = figure_specs.get(name)
        if not spec:
            continue
        path = fig_dir / spec["file"]
        required = _as_list(spec.get("experiments"))
        blocked = [
            exp for exp in required
            if allowed and statuses.get(exp, "PENDING") not in allowed
        ]
        if blocked and spec.get("omit_when_blocked"):
            continue
        try:
            if blocked:
                fig, ax = _axes()
                ax.set_title(spec["title"], loc="left")
                _pending(ax, "not shown: experiment not validated ("
                         + ", ".join(blocked) + ")")
                _save(fig, path)
                derived = {}
            elif name == "depth":
                derived = drawer(res, spec, path, values,
                                 figure_specs.get("range")) or {}
            else:
                derived = drawer(res, spec, path, values) or {}
        except Exception as exc:  # never let a figure kill the build
            derived = {}
            pending[f"figure:{name}"] = f"{type(exc).__name__}: {exc}"
        values.update(derived)
        if spec.get("placement") == "e10" and not blocked:
            values["e10_ok"] = True
        figures.append(
            {"path": path, "title": spec["title"], "caption": spec["caption"],
             "placement": spec.get("placement", "grid")}
        )

    # Provenance: every artifact referenced anywhere in the config.
    sources: set[str] = set()
    _collect_sources(config.get("sources", {}), sources)
    for spec in figure_specs.values():
        _collect_sources(spec, sources)
    for row in config["table"]:
        _collect_sources(row, sources)
        for gate in _as_list(row.get("gate")):
            sources.add(gate)
        status_from = row.get("status_from") or {}
        if status_from.get("kind") == "json_bool_all":
            for entry in status_from.get("paths", []):
                sources.add(entry.split(":", 1)[0])
        if status_from.get("kind") == "run_plan":
            sources.add(status_from["plan"])

    now = datetime.now(timezone.utc)
    source_list = []
    expanded: list[str] = []
    root_path = Path(data_root)
    for rel in sorted(sources):
        if any(ch in rel for ch in "*?["):
            for match in sorted(root_path.glob(rel)):
                try:
                    expanded.append(str(match.relative_to(root_path)))
                except ValueError:
                    expanded.append(str(match))
        else:
            expanded.append(rel)
    for rel in sorted(set(expanded)):
        path = Path(data_root) / rel
        if path.exists():
            stamp = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc)
            source_list.append({"path": rel, "mtime": stamp.strftime("%Y-%m-%d %H:%MZ")})
        else:
            source_list.append({"path": rel, "mtime": "missing"})
    commit = _git_commit()
    dirty = _git_dirty()
    provenance = {
        "generated": {
            "date": now.strftime("%Y-%m-%d"),
            "long": now.strftime("%Y-%m-%d %H:%M UTC"),
        },
        "commit": commit,
        "sources": source_list,
    }

    page = _html(config, values, visible, figures, provenance)
    html_path = out_dir / "status_report.html"
    html_path.write_text(page)

    # Dated archive copy; the live HTML is already self-contained.
    archive_stem = f"{meta['archive_stem']}_{now.strftime('%Y-%m-%d')}"
    archive_html = archive_dir / f"{archive_stem}.html"
    archive_pdf = archive_dir / f"{archive_stem}.pdf"
    archive_html.write_text(page)

    pdf_path = out_dir / "status_report.pdf"
    pages = 0
    if make_pdf:
        _render_pdf(html_path, pdf_path)
        pages = _pdf_pages(pdf_path)
        archive_pdf.write_bytes(pdf_path.read_bytes())

    def display(path: Path) -> str:
        try:
            return str(Path(path).resolve().relative_to(ROOT.resolve()))
        except ValueError:
            return str(path)

    outputs = [display(html_path)]
    if make_pdf:
        outputs.append(f"{display(pdf_path)} ({pages} pp)")
    outputs.append(f"{display(archive_html)}")
    if make_pdf:
        outputs.append(display(archive_pdf))
    outputs.append(f"{display(fig_dir)}/ ({len(figures)} figures)")

    visible_ids = {row["id"] for row in visible}
    included = ", ".join(
        f"{row['id']}({row['_status']})" for row in rows if row["id"] in visible_ids
    ) or "none"
    excluded = ", ".join(
        f"{row['id']}({row['_status']})" for row in rows if row["id"] not in visible_ids
    ) or "none"
    pending_text = "; ".join(
        f"{key}: {reason}" for key, reason in pending.items()
    ) or "none"
    pending_text = pending_text.replace("\n", " ")
    summary = (
        f"- {now.strftime('%Y-%m-%d %H:%M UTC')} | commit {commit} | "
        f"dirty: {'yes' if dirty else 'no'} | "
        f"outputs: {', '.join(outputs)} | "
        f"included: {included} | excluded: {excluded} | "
        f"pending: {pending_text}"
    )
    log_path = out_dir / meta.get("log_file", "GENERATION_LOG.md")
    if not log_path.exists():
        log_path.write_text("# Generation log\n\n")
    with log_path.open("a") as handle:
        handle.write(summary + "\n")

    result = {
        "html": html_path,
        "pdf": pdf_path if make_pdf else None,
        "figures": [item["path"] for item in figures],
        "pages": pages,
        "pending": pending,
        "sources": source_list,
        "commit": commit,
        "dirty": dirty,
        "summary": summary,
        "log": log_path,
    }
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument(
        "--data-root",
        type=Path,
        default=ROOT,
        help="root for artifact paths (tests use an empty tree)",
    )
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--no-pdf", action="store_true")
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args(argv)

    result = build(
        config_path=args.config,
        data_root=args.data_root,
        out_dir=args.out_dir,
        make_pdf=not args.no_pdf,
    )
    print(result["summary"])
    if not args.quiet:
        print(f"HTML  {result['html']}")
        if result["pdf"]:
            print(f"PDF   {result['pdf']}  ({result['pages']} page(s))")
        for figure in result["figures"]:
            print(f"FIG   {figure}")
        print(f"commit {result['commit']} · {len(result['sources'])} source artifacts")
        if result["pending"]:
            print("PENDING:")
            for key, reason in result["pending"].items():
                print(f"  - {key}: {reason}")
    if result["pdf"] and result["pages"] > 3:
        print(
            f"WARNING: PDF has {result['pages']} pages (target <= 2)",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
