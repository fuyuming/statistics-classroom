from pathlib import Path
import importlib.util
import json
import re
import shutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

BASE = Path(__file__).resolve().parents[1]
ASSETS = BASE / '文章配图'
SOURCE = BASE / '图源'
SOURCE.mkdir(exist_ok=True)
FORMULAS = {
    '01': ['P(H\\mid D)=\\frac{P(D\\mid H)P(H)}{P(D)}'],
    '02': ['P(H\\cap D)=P(D\\mid H)P(H)', '=P(H\\mid D)P(D)'],
    '03': ['P(D)=\\sum_j P(D\\mid H_j)P(H_j)'],
    '04': ['X\\mid p\\sim\\mathrm{Bin}(n,p)'],
    '05': ['L(p)=\\binom{100}{45}p^{45}(1-p)^{55}'],
    '06': ['f(p)=\\frac{p^{a-1}(1-p)^{b-1}}{B(a,b)}', '0<p<1,\\quad a>0,\\ b>0'],
    '06a': ['\\Gamma(z)=\\int_0^\\infty t^{z-1}e^{-t}\\,dt', 'z>0,\\quad\\Gamma(z+1)=z\\Gamma(z)'],
    '06b': ['B(a,b)=\\int_0^1t^{a-1}(1-t)^{b-1}\\,dt', '=\\frac{\\Gamma(a)\\Gamma(b)}{\\Gamma(a+b)}'],
    '06c': ['g(u)=\\frac{\\lambda^a}{\\Gamma(a)}u^{a-1}e^{-\\lambda u}', 'u>0,\\quad a>0,\\ \\lambda>0'],
    '06d': ['U\\sim\\mathrm{Gamma}(a,\\mathrm{rate}=\\lambda)', 'V\\sim\\mathrm{Gamma}(b,\\mathrm{rate}=\\lambda),\\quad U\\perp V', 'Z=\\frac{U}{U+V}\\sim\\mathrm{Beta}(a,b)'],
    '06e': ['E(p)=\\frac{a}{a+b}', '\\mathrm{Var}(p)=\\frac{ab}{(a+b)^2(a+b+1)}'],
    '06f': ['\\Pr(0.4\\leq p\\leq 0.6)', '=\\int_{0.4}^{0.6}6p(1-p)\\,dp=0.296'],
    '07': ['f(p\\mid x)=\\frac{L(p)f(p)}{\\int_0^1 L(u)f(u)\\,du}'],
    '08': ['f(p\\mid x)\\propto p^x(1-p)^{n-x}', '\\quad\\cdot p^{a-1}(1-p)^{b-1}', '\\propto p^{(a+x)-1}(1-p)^{(b+n-x)-1}'],
    '09': ['p\\mid x\\sim\\mathrm{Beta}(a+x,\\ b+n-x)', 'p\\mid(x=45)\\sim\\mathrm{Beta}(46,56)'],
    '10': ['\\Pr(0.3560\\leq p\\leq 0.5478\\mid x=45)\\approx 0.95'],
    '11': ['\\Pr(Y=y\\mid x)', '=\\int_0^1\\Pr(Y=y\\mid p)f(p\\mid x)\\,dp'],
}

# 目标为手机正文17 CSS px，图片3倍密度；每个公式保持同一基准字号。
plt.rcParams['mathtext.fontset'] = 'stix'
sizes = {}
for number, rows in FORMULAS.items():
    fontsize = 17 * 72 / 96
    fig = plt.figure(figsize=(4.6, .7 + .42 * (len(rows)-1)), dpi=288)
    texts = []
    for i, row in enumerate(rows):
        texts.append(fig.text(.5, 1-(i+.7)/(len(rows)+.4), '$'+row+'$', fontsize=fontsize, ha='center', va='center', color='#20242c'))
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [t.get_window_extent(renderer).transformed(fig.dpi_scale_trans.inverted()) for t in texts]
    from matplotlib.transforms import Bbox
    box = Bbox.union(boxes).expanded(1.07,1.22)
    fn = ASSETS / f'公式{number}.png'
    fig.savefig(fn, dpi=288, bbox_inches=box, facecolor='white', pad_inches=.04)
    plt.close(fig)
    width, height = Image.open(fn).size
    sizes[fn.name] = {'css_width': round(width/3,2), 'css_height': round(height/3,2)}
(SOURCE/'公式源.json').write_text(json.dumps(FORMULAS,ensure_ascii=False,indent=2))
(SOURCE/'公式显示尺寸.json').write_text(json.dumps(sizes,ensure_ascii=False,indent=2))

spec=importlib.util.spec_from_file_location('preview',SOURCE/'md2html_preview.py')
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
m.convert(BASE/'公众号稿.md', BASE/'手机预览.html',brand='明哥的微生物世界 · 统计课&贝叶斯统计')
h=(BASE/'手机预览.html').read_text()
for name, size in sizes.items():
    # 图片路径会经过URL编码，用解码后的文件名判断。
    from urllib.parse import unquote
    def style_formula(match):
        tag=match[0]
        if unquote(name) in unquote(tag):
            return tag[:-1]+f' style="width:{size["css_width"]}px;max-width:100%;height:auto;margin:18px auto 8px"'+'>'
        return tag
    h=re.sub(r'<img\b[^>]*>',style_formula,h)
h=h.replace('main > p > em:only-child','main > p.caption > em')
h=re.sub(r'<p><em>(.*?)</em></p>',r'<p class="caption"><em>\1</em></p>',h)
css='''<style>
body{background:#fff;color:#242830}main{max-width:680px;border-top:0}h1{color:#242830}h2,h3{color:#0000F5}p{text-align:left}sup{font-size:.7em;line-height:0}pre{white-space:pre-wrap;overflow-wrap:anywhere}pre code{font-size:12px}code{overflow-wrap:anywhere}table{display:table;table-layout:fixed;width:100%;font-size:13px}th,td{padding:8px 4px;overflow-wrap:anywhere;text-align:left;vertical-align:top}th:first-child{width:23%}th:nth-child(2){width:20%}th:nth-child(3){width:32%}th:nth-child(4){width:25%}table:first-of-type th:first-child{width:34%}table:first-of-type th:nth-child(2),table:first-of-type th:nth-child(3){width:33%}table:nth-of-type(2) th:first-child{width:12%}table:nth-of-type(2) th:nth-child(2){width:34%}table:nth-of-type(2) th:nth-child(3){width:54%}main>p img{border:0}main>p:has(img){margin-left:0;margin-right:0}main>p.caption>em{font-size:13px;color:#65717e;line-height:1.8}blockquote p{font-size:14px}.brand{color:#44505d}
@media(max-width:600px){main{padding:22px 18px 40px}h1{font-size:25px}h2{font-size:21px}h3{font-size:18px}p{font-size:16px}table{font-size:12px}}
</style>'''
h=h.replace('</head>',css+'</head>')
(BASE/'手机预览.html').write_text(h)

print(json.dumps({'formulas':sizes,'article_chars':len((BASE/'公众号稿.md').read_text())},ensure_ascii=False))
