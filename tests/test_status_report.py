"""Tests for the regenerable short status report (task 54, feedback round 2).

End-to-end builds:
  1. the current artifacts   -> complete report, no PENDING, only validated
     experiments in the table and the figures;
  2. an empty data root      -> every item PENDING, build still succeeds;
  3. a flipped status filter -> the table follows the config rule.
Plus unit checks for the E03 selection (viewer-safe, alpha <= 30) and for the
stale-artifact rule.
"""

from __future__ import annotations

import importlib.util
import re
import subprocess
import sys
import time
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "tools" / "report" / "build_status_report.py"
CONFIG = ROOT / "tools" / "report" / "report_config.yaml"


def _run(
    out_dir: Path, data_root: Path | None = None, config: Path | None = None
) -> subprocess.CompletedProcess:
    command = [
        sys.executable,
        str(SCRIPT),
        "--config",
        str(config or CONFIG),
        "--out-dir",
        str(out_dir),
        "--no-pdf",
        "--quiet",
    ]
    if data_root is not None:
        command += ["--data-root", str(data_root)]
    return subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=180)


def _table_ids(html: str) -> set[str]:
    return set(re.findall(r'<td class="id">([^<]+)</td>', html))


def _captions(html: str) -> str:
    return " ".join(
        re.sub("<[^>]+>", "", item)
        for item in re.findall(r"<figcaption>(.*?)</figcaption>", html, re.S)
    )


def test_build_from_current_artifacts(tmp_path: Path) -> None:
    result = _run(tmp_path / "out")
    assert result.returncode == 0, result.stderr
    out = tmp_path / "out"

    html = (out / "status_report.html").read_text()
    assert "PENDING" not in html
    assert html.count("<figure>") == 5

    # Only ACCEPTED / VALID experiments, per the config filter.
    assert _table_ids(html) == {"E02", "S01", "E03", "E06", "E10"}

    # Definitions box starts page 2, plain words only.
    assert "Definitions" in html
    assert "L_min" in html and "D / D_rock" in html
    assert "zenith angle" in html
    assert "Fast model" in html
    for title in (
        "Void size vs exposure",
        "Void size vs direction",
        "Void size vs depth",
        "Fast model vs Geant4",
    ):
        assert title in html

    # Artifact values, not defaults.
    assert "0.864" in html  # C01 slope scale (calibration line / open item)
    assert "1.107" in html  # S01 joint amplitude (9 anchors)
    assert "0.062" in html  # its uncertainty
    assert "9 terms" in html
    assert "1.19" in html  # E03 L_min at 90 d, alpha = 0
    assert "α ≤ 30°" in html  # E03 scope is stated
    assert "which checks the fast model" in html
    assert "E07" not in _table_ids(html)  # superseded by E10
    assert "Multi-station result (E10)" in html
    assert "1.243 ± 0.080" in html

    # No provisional content in the figure captions.
    captions = _captions(html).lower()
    assert "blind" not in captions
    assert "40°" not in captions

    figures = sorted((out / "figures").glob("*.png"))
    assert len(figures) == 5
    for figure in figures:
        assert figure.stat().st_size > 10_000

    # Self-contained: no external references, no scripts.
    assert "src=\"data:image/png;base64," in html
    assert "<script" not in html.lower()
    assert "http://" not in html and "https://" not in html

    archive = list((out / "archive").glob("status_*.html"))
    assert len(archive) == 1

    # Generation log: one appended line, same summary printed to stdout.
    log = out / "GENERATION_LOG.md"
    assert log.exists()
    entries = [line for line in log.read_text().splitlines()
               if line.startswith("- ")]
    assert len(entries) == 1
    line = entries[0]
    assert re.search(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2} UTC", line)
    assert "commit " in line and "dirty: " in line
    assert "outputs: " in line and "status_report.html" in line
    assert "included: E02(VALID), S01(ACCEPTED), E03(VALID), E06(VALID)" in line
    assert "E10(VALID)" in line
    assert "pending: none" in line
    assert line in result.stdout


def test_missing_artifacts_render_pending(tmp_path: Path) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()
    result = _run(tmp_path / "out", data_root=empty)
    assert result.returncode == 0, result.stderr
    out = tmp_path / "out"

    html = (out / "status_report.html").read_text()
    assert "PENDING" in html
    assert html.count("<figure>") == 4  # E10 figure is omitted when blocked
    # With nothing usable every badge is PENDING; the table stays (not empty)
    # so the degradation is visible rather than silently dropping everything.
    assert _table_ids(html) == {"C01", "E02", "S01", "E03", "E04", "E06", "E10"}

    figures = sorted((out / "figures").glob("*.png"))
    assert len(figures) == 4
    for figure in figures:
        assert figure.stat().st_size > 1_000


def test_table_filter_is_config_driven(tmp_path: Path) -> None:
    config = yaml.safe_load(CONFIG.read_text())
    config["table_filter"]["statuses"] = ["PROVISIONAL", "OPEN"]
    flipped = tmp_path / "config.yaml"
    flipped.write_text(yaml.safe_dump(config, sort_keys=False))

    result = _run(tmp_path / "out", config=flipped)
    assert result.returncode == 0, result.stderr
    html = (tmp_path / "out" / "status_report.html").read_text()
    ids = _table_ids(html)
    assert {"C01", "E04"} <= ids
    assert not ({"E02", "S01", "E03", "E06", "E10"} & ids)


def test_generation_log_appends_one_line_per_build(tmp_path: Path) -> None:
    out = tmp_path / "out"
    first = _run(out)
    assert first.returncode == 0, first.stderr
    second = _run(out)
    assert second.returncode == 0, second.stderr
    log = out / "GENERATION_LOG.md"
    entries = [line for line in log.read_text().splitlines()
               if line.startswith("- ")]
    assert len(entries) == 2
    assert entries[0] in first.stdout
    assert entries[1] in second.stdout


def test_e10_review_gate_both_ways(tmp_path: Path) -> None:
    config = yaml.safe_load(CONFIG.read_text())
    review = tmp_path / "E10_results_r1.md"
    review.write_text("VERDICT: CHANGES_REQUIRED\n")
    for row in config["table"]:
        if row["id"] == "E10":
            row["status_from"]["path"] = str(review)
    gated = tmp_path / "config.yaml"
    gated.write_text(yaml.safe_dump(config, sort_keys=False))

    closed_out = tmp_path / "closed"
    result = _run(closed_out, config=gated)
    assert result.returncode == 0, result.stderr
    html = (closed_out / "status_report.html").read_text()
    assert "E10" not in _table_ids(html)
    assert "Multi-station result" not in html
    assert html.count("<figure>") == 4
    log = (closed_out / "GENERATION_LOG.md").read_text()
    assert "E10(PENDING REVIEW)" in log

    review.write_text("VERDICT: APPROVE\n")
    open_out = tmp_path / "open"
    result = _run(open_out, config=gated)
    assert result.returncode == 0, result.stderr
    html = (open_out / "status_report.html").read_text()
    assert "E10" in _table_ids(html)
    assert "Multi-station result (E10)" in html
    assert "Use two stations" in html
    assert html.count("<figure>") == 5
    assert "PENDING" not in html
    log = (open_out / "GENERATION_LOG.md").read_text()
    assert "E10(VALID)" in log


def test_fig1_has_like_for_like_no_systematics_curve(tmp_path: Path) -> None:
    spec = importlib.util.spec_from_file_location("build_status_report", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    config = yaml.safe_load(CONFIG.read_text())
    resolver = module.Resolver(ROOT, config)
    values = {}
    for name, source in config["sources"].items():
        try:
            values[name] = resolver.resolve(source)
        except module.Pending:
            pass
    figure_spec = config["figures"]["size"]

    captured = []
    original_save = module._save
    module._save = lambda fig, _out: captured.append(fig)
    try:
        metrics = module.fig_size(
            resolver, figure_spec, tmp_path / "fig1.png", values
        )
    finally:
        module._save = original_save
    try:
        labels = [line.get_label() for line in captured[0].axes[0].get_lines()]
    finally:
        module.plt.close(captured[0])

    assert "fast model, perfect rock" in labels
    assert "Geant4, perfect rock" in labels
    assert metrics["fig1_nosys_d_frac"] == pytest.approx(0.4787, abs=1e-3)
    assert "not 0.50" in metrics["fig1_nosys_note"]
    ratios = metrics["fig1_nosys_ratios"]
    assert ratios and max(abs(ratio - 1.0) for ratio in ratios) < 0.5


def test_e03_figure_rows_are_viewer_safe_and_validated() -> None:
    spec = importlib.util.spec_from_file_location("build_status_report", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    config = yaml.safe_load(CONFIG.read_text())
    resolver = module.Resolver(ROOT, config)
    for name in ("direction", "depth"):
        rows = module._e03_rows(resolver, config["figures"][name])
        assert rows, name
        assert all(row["viewer_safe"] == "True" for row in rows)
        assert max(float(row["alpha_deg"]) for row in rows) <= 30.0


def test_stale_artifact_is_pending() -> None:
    spec = importlib.util.spec_from_file_location("build_status_report", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    config = yaml.safe_load(CONFIG.read_text())
    config["meta"]["default_max_age_days"] = 30
    now = time.time() + 400 * 86400  # everything is > 30 d old
    resolver = module.Resolver(ROOT, config, now=now)
    with pytest.raises(module.Pending):
        resolver.resolve(config["sources"]["c01_s"])
