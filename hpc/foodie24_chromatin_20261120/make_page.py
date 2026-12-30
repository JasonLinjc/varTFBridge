"""Render the marked report as a self-contained page from the verified Markdown."""
from html import escape
from pathlib import Path
import re

text=Path('review_zh.md').read_text().splitlines()
parts=['''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>FOODIE 候选的同细胞染色质峰注释</title><style>
body{font-family:"Source Sans 3",system-ui,sans-serif;max-width:1230px;margin:3rem auto;padding:0 1.25rem;color:#132a34;line-height:1.6}h1{font-size:1.8rem}h2{margin-top:2rem;font-size:1.3rem}p{max-width:100ch}
div{overflow-x:auto}table{border-collapse:collapse;margin:.8rem 0 1.2rem;width:100%;font-size:.87rem}td,th{padding:.36rem .52rem;border-bottom:1px solid #d3dce0;text-align:left;white-space:nowrap}th{background:#eef3f5}
td.y{color:#125a42;background:#eff8f3}td.warn{color:#81460e;background:#fff6e5}td.err{color:#912c38;background:#feedee}td.no{color:#65737b}
a{color:#155a78}@media print{body{margin:0;font-size:9pt}td,th{padding:.15rem}h2{break-after:avoid}tr{break-inside:avoid}}
</style><main>''']
table=False
for line in text+['']:
    if line.startswith('|'):
        if re.match(r'^\|[-:| ]+\|$',line):continue
        first=not table
        if first:
            parts.append('<div><table>')
            table=True
        parts.append('<tr>')
        for v in line.strip('|').split('|'):
            tag='th' if first else 'td'
            kind={'✓':'y','✓†':'warn','✓‡':'err','—':'no'}.get(v,'')
            parts.append(f'<{tag} class="{kind}">{escape(v)}</{tag}>')
        parts.append('</tr>')
        continue
    if table:
        parts.append('</table></div>')
        table=False
    if line.startswith('# '):
        parts.append('<h1>'+escape(line[2:])+'</h1>')
    elif line.startswith('## '):
        parts.append('<h2>'+escape(line[3:])+'</h2>')
    elif line:
        s=re.sub(r'\[([^\]]+)\]\(([a-zA-Z0-9_.-]+)\)',r'<a href="\2">\1</a>',escape(line))
        parts.append('<p>'+s+'</p>')
parts.append('</main></html>')
with open('review_zh.html','x') as f:
    f.write('\n'.join(parts))
