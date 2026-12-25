"""Create an optional reader copy with portable tables and embedded figures."""

import base64
import re
from pathlib import Path

from markdown_it import MarkdownIt

p = Path(__file__).resolve().parent
markup = MarkdownIt("commonmark").enable("table")
s = (p / "INFORME.md").read_text()
s = s.replace("[Visor de las 935 señales](results/validation/visor.html) · ", "")
s = s.replace("[Borrador RNAAS](RNAAS.md)", "[Borrador RNAAS](#note)")
render = markup.render(s)
toc = []


def chapter(m):
    i = len(toc) + 1
    toc.append(f'<a href="#sec{i}">{m[1]}</a>')
    return f'<h2 id="sec{i}">{m[1]}</h2>'


render = re.sub(r"<h2>(.*?)</h2>", chapter, render)
render = render.replace(
    '<p><a href="results/validation/decisions.csv"',
    '<p class="files"><a href="results/validation/decisions.csv"',
)
render = render.replace(
    ' · <a href="README.md">Reproducción</a></p>',
    ' · <a href="README.md">Reproducción</a></p><details><summary>Ir a una sección</summary><nav>'
    + "".join(toc)
    + '<a href="#note">Research Note · English</a></nav></details>',
)
render += (
    '<article id="note" lang="en">'
    + markup.render((p / "RNAAS.md").read_text())
    + "</article>"
)


def image(name):
    return "data:image/png;base64," + base64.b64encode((p / name).read_bytes()).decode()


def inline(m):
    name = m[1]
    if name.startswith(("https:", "http:", "#")):
        return m[0]
    if name.endswith(".png"):
        return (
            '<details class="fig"><summary>'
            + m[2]
            + '</summary><img alt="'
            + m[2]
            + '" src="'
            + image(name)
            + '"></details>'
        )
    mimetype = (
        "text/csv"
        if name.endswith("csv")
        else "application/json"
        if name.endswith("json")
        else "text/markdown"
    )
    uri = (
        "data:"
        + mimetype
        + ";base64,"
        + base64.b64encode((p / name).read_bytes()).decode()
    )
    return f'<a href="{uri}" download="{Path(name).name}">{m[2]}</a>'


render = re.sub(r'<a href="([^"]+)">([^<>]+)</a>', inline, render)
render = re.sub(
    r'<img src="([^"]+)" alt="(.*?)" />',
    lambda m: (
        '<figure><img src="'
        + image(m[1])
        + '" alt="'
        + m[2]
        + '"><figcaption>'
        + m[2]
        + "</figcaption></figure>"
    ),
    render,
)
render = (
    render.replace("<p><figure>", "<figure>")
    .replace("</figure></p>", "</figure>")
    .replace('<p><details class="fig">', '<details class="fig">')
    .replace("</details></p>", "</details>")
)
render = render.replace("<table>", '<div class="scroll" tabindex="0"><table>').replace(
    "</table>", "</table></div>"
)
header = """<!doctype html><html lang="es"><head><title>Lost Light · Informe de validación</title>
<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; img-src data:;">
<style>
:root{--ink:#102a40;--quiet:#476276;--link:#006969;--ice:#eaf3f6}
*{box-sizing:border-box}
body{margin:0;font:17px/1.58 system-ui,sans-serif;color:var(--ink);border-top:7px solid #0f7079}
main{max-width:1024px;padding:34px 43px 72px;margin:0 auto}
h1{font:500 clamp(32px,4.65vw,54px)/1.1 Georgia,serif;letter-spacing:-.8px;margin:12px 0 20px}
h2{font-size:1.6em;font-weight:625;letter-spacing:-.5px;margin:1.6em 0 .6em;line-height:1.2}
h3{font-size:1.21em;margin:1.6em 0 .5em;color:#26577a}
p,li{max-width:79ch;overflow-wrap:anywhere}li{margin-bottom:12px}a,summary{color:var(--link);text-underline-offset:3px;text-decoration-thickness:1px}
h1+p,.files,details{font-size:.91em;color:var(--quiet)}details{padding:9px 0}summary{cursor:pointer;font-weight:600}nav a{display:block;padding-top:9px}
#sec1{margin-top:20px}#note{border-top:2px solid var(--link);padding-top:30px;margin-top:45px}
#note h1{font-size:2em}#note h2{font-size:1.28em}
.scroll{margin:18px 0 22px;overflow-x:auto;padding-bottom:6px}
table{border-spacing:0;line-height:1.39;font-size:.88em;font-variant-numeric:tabular-nums;min-width:100%}
td,th{text-align:left;padding:10px 12px;border-bottom:1px solid #dbe6eb}
td{white-space:nowrap}tr:nth-child(even) td{background:var(--ice)}
th{background:var(--ink);color:white;font-weight:550;min-width:92px}
th:first-child,td:first-child{position:sticky;left:0;max-width:160px}
td:first-child{background:white;font-weight:600;white-space:normal}
td:first-child:not(:empty){min-width:85px}
img{width:100%;height:auto;max-width:920px;display:block;margin:auto}figure{margin:26px 0}figcaption{font-size:.86em;color:var(--quiet)}
small{color:var(--quiet)}
@media(max-width:640px){body{font-size:16px;line-height:1.53}main{padding:15px 18px 50px}h2{font-size:1.38em}th,td{padding:8px 9px}td:first-child{white-space:nowrap}ul,ol{padding-left:20px}.scroll{border-right:2px solid #d6e3e9}th:first-child,td:first-child{max-width:134px}section{max-width:100%}#note h1{font-size:1.62em}}
@media print{.scroll{overflow:visible}table{font-size:9pt}figure,tr{break-inside:avoid}details,.files{display:none}main{padding:0}body{font-size:11pt}}
</style></head><body><main>"""
render = render.replace(
    "<details><summary>Ir a una sección",
    "<small>Desliza las tablas para ver más columnas. El visor de recortes se entrega por separado.</small><details><summary>Ir a una sección",
)
(p / "LECTURA.html").write_text(header + render + "</main></body></html>")
