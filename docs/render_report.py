from pathlib import Path
from markdown import markdown

folder = Path(__file__).resolve().parent
content = markdown(
    (folder / "results.md").read_text(encoding="utf-8"),
    extensions=["tables", "toc"],
)
html = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Liver cancer mortality results</title>
<style>
:root { color-scheme: light; --ink: #202d32; --accent: #155a66; --line: #d9e4e4; }
* { box-sizing: border-box; }
body { margin: 0; background: #f6f9f8; color: var(--ink); font: 16px/1.6 system-ui, sans-serif; }
main { max-width: 980px; margin: auto; padding: 4rem max(24px, 5vw); background: white; }
h1, h2, h3 { color: #12343d; line-height: 1.22; }
h1 { font-size: clamp(2.1rem, 5vw, 3.45rem); margin: 0 0 1rem; letter-spacing: -.035em; }
h2 { margin: 3.6rem 0 1.2rem; padding-top: 1.1rem; border-top: 1px solid var(--line); font-size: 1.65rem; }
h3 { margin: 2.4rem 0 .7rem; font-size: 1.16rem; }
p, ul { margin: .65rem 0 1rem; }
img { display: block; max-width: 100%; height: auto; margin: 1rem auto; }
a { color: var(--accent); text-underline-offset: .2em; }
table { display: block; max-width: 100%; overflow-x: auto; border-collapse: collapse; font-size: .92rem; }
th, td { text-align: left; padding: .46rem .68rem; border-bottom: 1px solid var(--line); }
th { background: #eaf2f1; }
li + li { margin-top: .35rem; }
@media print { main { padding: 0; } img { break-inside: avoid; } }
</style>
</head>
<body><main>
""" + content + """
</main></body>
</html>
"""
(folder / "index.html").write_text(html, encoding="utf-8", newline="\n")
