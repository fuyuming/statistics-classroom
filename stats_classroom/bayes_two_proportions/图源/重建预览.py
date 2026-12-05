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
FORMULAS = json.loads((SOURCE/'公式源.json').read_text())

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
body{background:#fff;color:#242830}main{max-width:680px;border-top:0}h1{color:#242830}h2,h3{color:#0000F5}p{text-align:left}sup{font-size:.7em;line-height:0}pre{white-space:pre-wrap;overflow-wrap:break-word;word-break:normal}pre code{font-size:12px}code{overflow-wrap:anywhere}table{display:table;table-layout:fixed;width:100%;font-size:13px}th,td{padding:8px 4px;overflow-wrap:anywhere;text-align:left;vertical-align:top}main>p img{border:0}main>p:has(img){margin-left:0;margin-right:0}main>p.caption>em{font-size:13px;color:#65717e;line-height:1.8}blockquote p{font-size:14px}.brand{color:#44505d}
@media(max-width:600px){main{padding:22px 18px 40px}h1{font-size:25px}h2{font-size:21px}h3{font-size:18px}p{font-size:16px}table{font-size:12px}}
</style>'''
css += '<style>sub{font-size:.75em;line-height:0;vertical-align:sub}</style>'
h=h.replace('</head>',css+'</head>')
# 行内数学采用真正下标；代码块/代码标识符保留可运行的下划线写法。
display_text = re.sub(r'<pre\b[^>]*>.*?</pre>|<code\b[^>]*>.*?</code>', '', h, flags=re.S)
display_text = re.sub(r'<[^>]+>', '', display_text)
unformatted = re.findall(r'(?:X|p)_[AB]', display_text)
if unformatted:
    raise ValueError('正文仍有未排版的下标：' + ', '.join(sorted(set(unformatted))))
(BASE/'手机预览.html').write_text(h)

print(json.dumps({'formulas':sizes,'article_chars':len((BASE/'公众号稿.md').read_text())},ensure_ascii=False))
