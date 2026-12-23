"""Render a manuscript markdown file to PDF.

No new dependencies: markdown is converted here, and Edge in headless mode
does the printing, which is the same route the Malete proposals in this
workspace already use successfully on this machine.

Usage:  python docs/manuscript/build_pdf.py [methods.md]
"""
from __future__ import annotations

import html
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
EDGE = r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"

CSS = """
@page { size: A4; margin: 22mm 20mm 20mm 20mm; }
body { font-family: Georgia, 'Times New Roman', serif; font-size: 10.5pt;
       line-height: 1.52; color: #111; }
h1 { font-size: 17pt; margin: 0 0 2pt 0; line-height: 1.25; }
h2 { font-size: 12pt; margin: 20pt 0 5pt 0; page-break-after: avoid;
     border-bottom: 0.6pt solid #bbb; padding-bottom: 2pt; }
h3 { font-size: 10.8pt; margin: 14pt 0 3pt 0; font-style: italic;
     page-break-after: avoid; }
p { margin: 0 0 7pt 0; text-align: justify; }
em { font-style: italic; }
code { font-family: Consolas, monospace; font-size: 9pt;
       background: #f2f2f2; padding: 0 2px; }
table { border-collapse: collapse; width: 100%; margin: 8pt 0 11pt 0;
        font-size: 8.8pt; page-break-inside: avoid; }
th, td { border: 0.5pt solid #999; padding: 3.2pt 5pt; text-align: left;
         vertical-align: top; }
th { background: #ececec; font-weight: bold; }
ul { margin: 0 0 7pt 0; padding-left: 16pt; }
li { margin-bottom: 2.5pt; }
.statusnote { background: #f6f6f4; border-left: 2.5pt solid #777;
              padding: 7pt 10pt; margin: 0 0 14pt 0; font-size: 9.3pt;
              text-align: left; }
"""


def inline(text: str) -> str:
    """Escape, then re-apply the inline markup we actually use."""
    t = html.escape(text)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<!\*)\*([^*\n]+)\*(?!\*)", r"<em>\1</em>", t)
    return t


def convert(md: str) -> str:
    out: list[str] = []
    lines = md.split("\n")
    i, para, bullets = 0, [], []

    def flush_para() -> None:
        if para:
            joined = " ".join(para).strip()
            cls = (' class="statusnote"'
                   if joined.startswith("**Draft status") else "")
            out.append(f"<p{cls}>{inline(joined)}</p>")
            para.clear()

    def flush_bullets() -> None:
        if bullets:
            out.append("<ul>" + "".join(f"<li>{inline(b)}</li>"
                                        for b in bullets) + "</ul>")
            bullets.clear()

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            flush_para(); flush_bullets(); i += 1; continue

        m = re.match(r"^(#{1,3})\s+(.*)$", stripped)
        if m:
            flush_para(); flush_bullets()
            lvl = len(m.group(1))
            out.append(f"<h{lvl}>{inline(m.group(2))}</h{lvl}>")
            i += 1; continue

        # Pipe table: a header row followed by a separator row.
        if (stripped.startswith("|") and i + 1 < len(lines)
                and re.match(r"^\|[\s:|-]+\|$", lines[i + 1].strip())):
            flush_para(); flush_bullets()
            def cells(row: str) -> list[str]:
                return [c.strip() for c in row.strip().strip("|").split("|")]
            head = cells(stripped)
            i += 2
            body = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                body.append(cells(lines[i].strip()))
                i += 1
            out.append("<table><thead><tr>"
                       + "".join(f"<th>{inline(c)}</th>" for c in head)
                       + "</tr></thead><tbody>"
                       + "".join("<tr>" + "".join(f"<td>{inline(c)}</td>"
                                                  for c in r) + "</tr>"
                                 for r in body)
                       + "</tbody></table>")
            continue

        if stripped.startswith(("- ", "* ")):
            flush_para(); bullets.append(stripped[2:]); i += 1; continue

        if stripped.startswith("---"):
            flush_para(); flush_bullets(); i += 1; continue

        para.append(stripped)
        i += 1

    flush_para(); flush_bullets()
    return "\n".join(out)


# The manuscript in reading order. methods.md keeps its own filename because
# it was written before the sections were numbered.
SECTIONS = ["01_introduction.md", "methods.md", "03_results.md",
            "04_discussion.md"]


def main(argv: list[str]) -> int:
    names = argv or SECTIONS
    parts, missing = [], []
    for n in names:
        f = HERE / n
        if f.exists():
            parts.append(f.read_text(encoding="utf-8"))
        else:
            missing.append(n)
    if missing:
        print(f"missing section(s): {', '.join(missing)}", file=sys.stderr)
        return 2
    src = HERE / (names[0] if len(names) == 1 else "manuscript.md")
    src.write_text("\n\n".join(parts), encoding="utf-8")

    title = ("Euphorbia hirta constituents against the "
             "renin-angiotensin-aldosterone system: methods and validation")
    doc = (f"<!doctype html><html><head><meta charset='utf-8'>"
           f"<title>{html.escape(title)}</title><style>{CSS}</style></head>"
           f"<body>{convert(src.read_text(encoding='utf-8'))}</body></html>")

    hp = HERE / f"_{src.stem}.html"
    hp.write_text(doc, encoding="utf-8")
    pdf = HERE / f"Ehirta_RAAS_{src.stem}_draft.pdf"

    edge = pathlib.Path(EDGE)
    if not edge.exists():
        print(f"Edge not found at {EDGE}. HTML written to {hp}", file=sys.stderr)
        return 3

    subprocess.run([str(edge), "--headless", "--disable-gpu",
                    "--no-pdf-header-footer", f"--print-to-pdf={pdf}",
                    hp.as_uri()], check=True, capture_output=True, timeout=180)
    hp.unlink(missing_ok=True)
    size = pdf.stat().st_size if pdf.exists() else 0
    print(f"{pdf}  ({size / 1024:.0f} KB)")
    return 0 if size > 0 else 4


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
