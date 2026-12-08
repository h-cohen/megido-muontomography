#!/usr/bin/env python3
"""Build the self-contained HTML setup report from reports/setup_report.md.

- Minimal Markdown subset: headings, paragraphs, tables, lists, blockquotes,
  fenced code, images, horizontal rules, inline code/bold/italic/links.
- Figures are downscaled to 1300 px wide and embedded as base64 data URIs.
- Responsive, phone-friendly typography; a generated table of contents.
"""

from __future__ import annotations

import base64
import io
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REPORT = os.path.join(ROOT, "reports")
SRC = os.path.join(REPORT, "setup_report.md")
DST = os.path.join(REPORT, "setup_report.html")

CSS = """
:root { color-scheme: light; }
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto,
               "Helvetica Neue", Arial, sans-serif;
  max-width: 980px; margin: 0 auto; padding: 28px 20px 80px;
  line-height: 1.58; color: #1d1d1f; font-size: 16.5px;
  -webkit-text-size-adjust: 100%;
}
h1 { font-size: 1.9em; line-height: 1.2; margin: 0 0 .3em; letter-spacing: -.01em; }
h2 { font-size: 1.38em; margin: 2.1em 0 .55em; padding-bottom: .22em;
     border-bottom: 1px solid #e2e2e2; letter-spacing: -.005em; }
h3 { font-size: 1.12em; margin: 1.6em 0 .4em; }
h1 + p, h2 + p, h3 + p { margin-top: .35em; }
p { margin: .65em 0; }
a { color: #0b57d0; text-decoration: none; }
a:hover { text-decoration: underline; }
strong { font-weight: 650; }
code { background: #f1f3f4; padding: 1px 5px; border-radius: 4px;
       font-size: .88em; font-family: ui-monospace, SFMono-Regular, Menlo,
       Consolas, monospace; }
pre { background: #f6f8fa; padding: 12px 14px; overflow-x: auto;
      border-radius: 8px; border: 1px solid #e6e8eb; font-size: .86em; }
pre code { background: none; padding: 0; }
blockquote { margin: 1.1em 0; padding: .55em 1em; border-left: 4px solid #c9d3e0;
             background: #f7f9fc; color: #333; border-radius: 0 6px 6px 0; }
blockquote p { margin: .3em 0; }
hr { border: 0; border-top: 1px solid #e2e2e2; margin: 2em 0; }
ul, ol { padding-left: 1.35em; margin: .5em 0; }
li { margin: .28em 0; }
figure { margin: 1.3em 0; }
figure img { width: 100%; height: auto; display: block; border-radius: 6px;
             border: 1px solid #ececec; background: #fff; }
.toc { background: #f7f9fc; border: 1px solid #e3e8ef; border-radius: 10px;
       padding: 14px 18px 10px; margin: 1.4em 0 2em; }
.toc h2 { border: 0; margin: .1em 0 .4em; font-size: 1.02em; }
.toc ol { margin: .2em 0 .4em; }
.toc li { margin: .18em 0; }
.tablewrap { width: 100%; overflow-x: auto; margin: .9em 0; }
table { border-collapse: collapse; width: 100%; min-width: 520px;
        font-size: .9em; }
th, td { border: 1px solid #dfe3e8; padding: 7px 9px; vertical-align: top;
         text-align: left; }
th { background: #f3f5f8; font-weight: 600; white-space: nowrap; }
tr:nth-child(even) td { background: #fbfcfd; }
.meta { color: #666; font-size: .9em; }
.top { position: fixed; right: 14px; bottom: 14px; background: #fff;
       border: 1px solid #d8dde3; border-radius: 20px; padding: 6px 12px;
       font-size: .8em; box-shadow: 0 1px 4px rgba(0,0,0,.08); }
@media (max-width: 640px) {
  body { font-size: 15.5px; padding: 16px 12px 64px; }
  h1 { font-size: 1.55em; }
  h2 { font-size: 1.24em; }
  table { font-size: .82em; min-width: 460px; }
  blockquote { padding: .4em .7em; }
}
@media print {
  body { max-width: none; font-size: 11pt; }
  .toc, .top { display: none; }
  figure img { border: 0; }
  h2 { page-break-after: avoid; }
}
"""


def slug(text):
    text = re.sub(r"<[^>]+>", "", text)
    text = text.lower()
    text = re.sub(r"[^\w\s-]", "", text)
    return text.strip().replace(" ", "-")


def esc(text):
    text = re.sub(r"&(?!#?\w+;)", "&amp;", text)
    return text.replace("<", "&lt;").replace(">", "&gt;")


def inline(text):
    """Inline markdown -> HTML (code, bold, italic, links)."""
    stash = []

    def keep(html):
        stash.append(html)
        return f"\x00{len(stash) - 1}\x00"

    text = re.sub(r"`([^`]+)`", lambda m: keep(f"<code>{esc(m.group(1))}</code>"),
                  text)
    text = re.sub(r"!\[([^\]]*)\]\(([^)]+)\)",
                  lambda m: keep(f'<img src="{m.group(2)}" alt="{esc(m.group(1))}">'),
                  text)
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)",
                  lambda m: keep(f'<a href="{m.group(2)}">{inline(m.group(1))}</a>'),
                  text)
    text = esc(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?![\w*])", r"<em>\1</em>", text)
    for i, html in enumerate(stash):
        text = text.replace(f"\x00{i}\x00", html)
    return text


def split_row(line):
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    return [c.strip() for c in line.split("|")]


def convert(md):
    lines = md.splitlines()
    out = []
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        s = line.strip()
        if not s:
            i += 1
            continue
        # fenced code
        if s.startswith("```"):
            lang = s[3:].strip()
            j = i + 1
            buf = []
            while j < n and not lines[j].strip().startswith("```"):
                buf.append(lines[j])
                j += 1
            out.append(f'<pre><code class="lang-{esc(lang)}">'
                       + esc("\n".join(buf)) + "</code></pre>")
            i = j + 1
            continue
        # headings
        m = re.match(r"^(#{1,6})\s+(.*)$", s)
        if m:
            level = len(m.group(1))
            html = inline(m.group(2).strip())
            anchor = slug(m.group(2))
            out.append(f'<h{level} id="{anchor}">{html}</h{level}>')
            i += 1
            continue
        # horizontal rule
        if re.match(r"^-{3,}\s*$", s):
            out.append("<hr>")
            i += 1
            continue
        # table
        if s.startswith("|") and i + 1 < n and re.match(r"^\|?[\s:|-]+\|?$",
                                                        lines[i + 1].strip()):
            header = split_row(s)
            j = i + 2
            rows = []
            while j < n and lines[j].strip().startswith("|"):
                rows.append(split_row(lines[j]))
                j += 1
            html = ['<div class="tablewrap"><table><thead><tr>']
            html += [f"<th>{inline(c)}</th>" for c in header]
            html.append("</tr></thead><tbody>")
            for row in rows:
                html.append("<tr>" + "".join(f"<td>{inline(c)}</td>"
                                             for c in row) + "</tr>")
            html.append("</tbody></table></div>")
            out.append("\n".join(html))
            i = j
            continue
        # blockquote
        if s.startswith(">"):
            buf = []
            while i < n and lines[i].strip().startswith(">"):
                buf.append(re.sub(r"^>\s?", "", lines[i].strip()))
                i += 1
            out.append("<blockquote>" + convert("\n".join(buf)) + "</blockquote>")
            continue
        # lists
        if re.match(r"^[-*+]\s+", s) or re.match(r"^\d+\.\s+", s):
            ordered = bool(re.match(r"^\d+\.\s+", s))
            tag = "ol" if ordered else "ul"
            items = []
            while i < n:
                t = lines[i].strip()
                m = re.match(r"^(?:[-*+]|\d+\.)\s+(.*)$", t)
                if not m:
                    break
                body = m.group(1)
                i += 1
                # continuation lines (indented)
                while i < n and lines[i].startswith(("  ", "\t")) and \
                        lines[i].strip() and not re.match(
                            r"^(?:[-*+]|\d+\.)\s+", lines[i].strip()):
                    body += " " + lines[i].strip()
                    i += 1
                items.append(f"<li>{inline(body)}</li>")
            out.append(f"<{tag}>" + "".join(items) + f"</{tag}>")
            continue
        # image alone on a line
        m = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)\s*$", s)
        if m:
            out.append(f'<figure><img src="{m.group(2)}" '
                       f'alt="{esc(m.group(1))}"></figure>')
            i += 1
            continue
        # paragraph
        buf = [s]
        i += 1
        while i < n:
            t = lines[i].strip()
            if (not t or t.startswith(("#", "|", ">", "```"))
                    or re.match(r"^(?:[-*+]|\d+\.)\s+", t)
                    or re.match(r"^-{3,}$", t)
                    or re.match(r"^!\[", t)):
                break
            buf.append(t)
            i += 1
        out.append("<p>" + inline(" ".join(buf)) + "</p>")
    return "\n".join(out)


def embed_images(html, base):
    def repl(m):
        src = m.group(1)
        path = src if os.path.isabs(src) else os.path.join(base, src)
        if not os.path.exists(path):
            print("missing figure:", path)
            return m.group(0)
        with open(path, "rb") as f:
            raw = f.read()
        mime = "image/png"
        try:
            from PIL import Image
            im = Image.open(io.BytesIO(raw))
            if im.width > 1300:
                im = im.resize((1300, round(im.height * 1300 / im.width)))
            buf = io.BytesIO()
            im.save(buf, format="PNG", optimize=True)
            raw = buf.getvalue()
        except Exception as exc:  # pragma: no cover - best effort
            print("image re-encode skipped:", exc)
        b64 = base64.b64encode(raw).decode("ascii")
        return f'src="data:{mime};base64,{b64}"'
    return re.sub(r'src="([^"]+)"', repl, html)


def toc(html):
    items = []
    for m in re.finditer(r'<h2 id="([^"]+)">(.*?)</h2>', html):
        if m.group(2).strip().lower() == "contents":
            continue
        items.append(f'<li><a href="#{m.group(1)}">{m.group(2)}</a></li>')
    return ('<nav class="toc"><h2>Contents</h2><ol>' + "".join(items)
            + "</ol></nav>")


def main():
    with open(SRC) as f:
        md = f.read()
    body = convert(md)
    body = embed_images(body, REPORT)
    # replace the hand-written TOC list with the generated nav
    body = re.sub(r"<h2 id=\"contents\">Contents</h2>\s*<ol>.*?</ol>",
                  toc(body), body, count=1, flags=re.S)
    title = "Megiddo muon tomography — setup verification report (E01)"
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>{CSS}</style>
</head>
<body>
{body}
<a class="top" href="#">↑ top</a>
</body>
</html>
"""
    with open(DST, "w") as f:
        f.write(html)
    print(f"wrote {os.path.relpath(DST, ROOT)} "
          f"({os.path.getsize(DST) / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
