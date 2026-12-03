"""Generate textbook/chN.html from the chapter bodies in tools/chapters/chN.html.

Each body file starts with two lines:
    TITLE: <chapter title>
    LEDE: <one-sentence summary>
followed by the HTML of the chapter (text, controls, figures).
Run:  python3 tools/chapters.py   (from the site folder)
"""
import os, re, glob, html

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, 'tools', 'chapters')

HEAD = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{n}. {title_text}</title>
<link rel="icon" href="data:,">
<link rel="preconnect" href="https://fonts.googleapis.com"><link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Sans+3:wght@400;600&family=Source+Serif+4:opsz,wght@8..60,600&display=swap">
<link rel="stylesheet" href="vendor/katex/katex.min.css">
<link rel="stylesheet" href="css/style.css">
</head>
<body>
<nav class="top"><div class="wrap">
  <a class="brand" href="index.html">SUSY inversion · NN scattering</a>
  <a class="l" href="index.html">Home</a>
  <a class="l" href="sd.html">³S₁–³D₁ lab</a>
  <a class="l" href="textbook.html" aria-current="page">Textbook</a>
  <a class="l" href="method.html">Method &amp; data</a>
</div></nav>
<main><section class="band"><div class="wrap">
  <div class="ch-head"><span class="ch-num">Chapter {n}</span><a href="textbook.html" class="note">all chapters</a></div>
  <h1>{title}</h1>
  <p class="lede">{lede}</p>
"""
FOOT = """
  <div class="chnav">{prev}{next}</div>
</div></section></main>
<footer><div class="wrap">Textbook of the site “SUSY inversion of NN scattering”. Data references: <a href="method.html#data">Method &amp; data</a>.</div></footer>
<script src="vendor/d3.min.js"></script>
<script src="vendor/katex/katex.min.js"></script>
<script src="vendor/katex/auto-render.min.js"></script>
<script>{{try{{renderMathInElement(document.body,{{delimiters:[{{left:'\\\\(',right:'\\\\)',display:false}},{{left:'\\\\[',right:'\\\\]',display:true}}]}})}}catch(e){{}}}}</script>
<script type="module" src="js/ch{n}.js"></script>
</body>
</html>
"""

chapters = {}
for f in sorted(glob.glob(os.path.join(SRC, 'ch*.html'))):
    n = int(re.findall(r'ch(\d+)', f)[0])
    lines = open(f, encoding='utf-8').read().split('\n')
    title = lines[0].split(':', 1)[1].strip(); lede = lines[1].split(':', 1)[1].strip()
    chapters[n] = (title, lede, '\n'.join(lines[2:]))
for n, (title, lede, body) in chapters.items():
    prev = f'<a href="ch{n-1}.html">← {n-1}. {chapters[n-1][0]}</a>' if n - 1 in chapters else '<span></span>'
    nxt = f'<a href="ch{n+1}.html">{n+1}. {chapters[n+1][0]} →</a>' if n + 1 in chapters else '<a href="sd.html">³S₁–³D₁ lab →</a>'
    title_text = re.sub('<[^>]+>', '', title)
    out = HEAD.format(n=n, title=title, title_text=html.unescape(title_text), lede=lede) + body + FOOT.format(n=n, prev=prev, next=nxt)
    open(os.path.join(ROOT, f'ch{n}.html'), 'w', encoding='utf-8').write(out)
    print('wrote', f'ch{n}.html')
