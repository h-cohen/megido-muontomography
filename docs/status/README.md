# Status report — regenerate

The short status report is **generated from repository artifacts**, never
edited by hand. Every number is read through
`tools/report/report_config.yaml`; a missing or stale artifact renders as
`PENDING` (see the build log and the provenance footer) instead of failing.

## One command

```bash
scripts/make_status_report.sh
```

(HTML + figures only, no browser: `scripts/make_status_report.sh --no-pdf`.)

Outputs, overwritten on every run:

| path | content |
|---|---|
| `docs/status/status_report.html` | self-contained (figures embedded), opens offline |
| `docs/status/status_report.pdf` | A4, target ≤ 2 pages |
| `docs/status/figures/fig{1..4}_*.png` | the four figures |
| `docs/status/archive/status_YYYY-MM-DD.{html,pdf}` | dated copy |

The build prints the output paths, the PDF page count, the git commit, the
number of source artifacts and any `PENDING` item with its reason. The footer
of the report lists every source artifact and its mtime.

## What to change

* **Shown experiments** → `table_filter.statuses` in
  `tools/report/report_config.yaml`. Only experiments whose derived status is
  `ACCEPTED` or `VALID` appear in the table; each figure also names its
  experiments and is replaced by a PENDING panel if they are not validated.
  Rows for provisional experiments stay defined and reappear automatically
  when their status rule flips.
* **Artifact path / column / filter** → `tools/report/report_config.yaml`
  (`sources`, `metrics`, `figures`, `table`).
* **Definitions box** → the `definitions` list (plain words, placeholders
  allowed).
* **Open items / next** → the `open_items` list in the same file.
* **Layout / wording of a caption** → `figures.<name>.caption`; placeholders
  such as `{s01_a:.3f}` are filled from the artifacts.
* **Staleness** → `meta.default_max_age_days` or a per-entry `max_age_days`
  (days). Older artifacts become `PENDING`.

## Tests

```bash
uv run pytest tests/test_status_report.py -q
```

They build the report from the current artifacts (no `PENDING` allowed) and
from an empty data root (everything `PENDING`, build still succeeds).
