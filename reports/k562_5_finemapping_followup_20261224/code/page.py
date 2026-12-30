from pathlib import Path
import csv,sys,html
out=Path(sys.argv[1])
def rows(name):
    with (out/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def n(x):return f'{float(x):.4g}' if x!='NA' else '—'
def y(x):return x=='TRUE'
def span(x):return x if x!='NA' else '—'
summary=rows('five')
runs=rows('finemap')
notes=rows('interpretation')
doc=['''<!DOCTYPE html><html lang="zh-CN"><head><meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>五个变异的精细定位复核</title>
<style>
*{box-sizing:border-box} body{background:#f4f6f7;color:#172b39;margin:0;font:15px/1.62 -apple-system,BlinkMacSystemFont,"PingFang SC",sans-serif}
main{max-width:1170px;margin:auto;padding:32px 20px} a{color:#07598a;text-underline-offset:3px}
h1{font-size:clamp(24px,4vw,36px);line-height:1.25;letter-spacing:-.02em;margin:8px 0 12px}
h2{font-size:21px;margin:6px 0}small,.sub{color:#556776}small{font-size:13px}p{margin:6px 0 12px}
header{padding-bottom:18px}section{background:white;border:1px solid #d7e0e4;border-radius:10px;margin:0 0 20px;padding:20px;break-inside:avoid}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;white-space:nowrap;font-size:14px}
th,td{border-bottom:1px solid #e7ecee;text-align:right;padding:7px 9px}th{background:#edf3f6;color:#344d5a;font-size:13px}
td:first-child,th:first-child,td:last-child,th:last-child{text-align:left}
.scroll{overflow:auto;margin:12px 0}.hit{color:#006859;font-weight:600}.caution{color:#a84d00;font-weight:600}
.bad{background:#fff0ed;color:#943727}.bar{background:linear-gradient(90deg,#d3e8f8 var(--pct),transparent var(--pct))}
.tag{color:#465e6f;font-size:13px;font-weight:500} .large{font-size:16px;font-weight:550}nav{margin-top:12px}
summary{cursor:pointer;color:#095788}.line{border-left:3px solid #d0dde5;margin:10px 0;padding-left:12px}
@media(max-width:640px){main{padding:15px 10px}section{padding:12px}}@media print{main{padding:0}body{background:white}section{break-inside:avoid}td,th{padding:3px;font-size:11px}.scroll{overflow:visible}nav{display:none}}
</style></head><body><main id="top"><header><small>FOODIE · K562 &nbsp; / &nbsp; GRCh38 &nbsp; / &nbsp; 2026-12-24</small>
<h1>五个优先变异的精细定位复核</h1>
<p>先看目标变异的 PIP 与可信集，再看区域搜索是否稳定。原始分层保持不变。</p>
<nav><a href="../README.md">中文报告</a>　<a href="five.tsv">五位点简表</a>　<a href="finemap.tsv">全部 FINEMAP 记录</a>　<a href="susie.tsv">SuSiE 诊断</a>　<a href="rss.tsv">区域残差</a></nav></header>
<section><h2>改变 LD 参考的最低 MAC 后</h2><p class="sub">每个区域各 6 次 FINEMAP 搜索，MAC≥20 做 4 次，MAC≥50 做 2 次。点击变异查看原始搜索和针对性对照。</p>
<div class="scroll"><table><thead><tr><th>变异 · 性状</th><th>过滤后 PIP</th><th>入集</th><th>触及上限警戒</th><th>SuSiE PIP</th><th>SuSiE 集合</th><th>证据边界</th></tr></thead><tbody>''']
def cs(s):return s+' 个' if s!='NA' else '未入集'
for row in notes:
    r=next(x for x in summary if x['anchor']==row['anchor'])
    doc.append(f"""<tr><td><a href="#{r['anchor']}">{r['anchor']} · {r['trait']}</a></td><td>{r['filtered_range']}</td>
    <td>{r['filtered_CS']}/{r['filtered_n']}</td><td>{r['filtered_cap']}/{r['filtered_n']}</td><td>{n(r['su_pip'])}</td><td>{cs(r['su_size'])}</td><td>{row['short']}</td></tr>""")
doc.append('''</tbody></table></div><small>入集按后验最高的 k 所对应的 95% 可信集统计。上限警戒指 P(k = Kmax) ≥ 0.05。次数仅描述本轮设定，不能作为重复验证率。SuSiE 使用全区域输入，单独报告。</small></section>''')
for row in notes:
    t=row['anchor']
    r=next(x for x in summary if x['anchor']==t)
    doc.append(f"""<section id="{t}"><small>{r['original_tier']} · {r['variant_key']} · 参考 MAC {r['target_MAC']}</small>
    <h2>{t} · {r['trait']}　<span class="tag">{row['short']}</span></h2>
    <p class="large">{html.escape(row['takeaway'])}</p><p>{html.escape(row['evidence'])}</p>
    <div class="line">SuSiE（{'本轮补跑' if r['su_source']=='recovered' else '归档'}）　PIP {n(r['su_pip'])}　{cs(r['su_size'])}　首位 {span(r['su_lead'])}<br>
    区域 RSS 失配估计 s = {n(r['rss_s'])}　目标条件残差 {n(r['target_residual'])}</div>
    <div class="scroll"><table><thead><tr><th>FINEMAP 输入</th><th>Kmax</th><th>模态 k</th><th>P(k = Kmax)</th><th>目标 PIP</th><th>集合大小</th><th>集合首位</th><th>数值与上限检查</th></tr></thead><tbody>""")
    for a in sorted([x for x in runs if x['anchor']==t],key=lambda x: (['full','20','50','probe'].index(x['MAC_min']),int(x['cap']),int(x['rep']))):
        name={'base':'原始全区','repeat':'全区复跑','higher':'全区提高上限'}.get(a['run'],('定点移除' if a['MAC_min']=='probe' else 'MAC ≥ '+a['MAC_min'])+' · '+a['rep'])
        invalid=a['status']=='unusable'
        flag='不可用于稳健性判断' if invalid else ('数值警告' if a['status']=='flag' else '上限警戒' if y(a['cap_review']) else '未触发')
        doc.append(f"""<tr class="{'bad' if invalid else ''}"><td>{name}</td><td>{a['cap']}</td><td>{a['mode']}</td>
        <td class="{'caution' if y(a['cap_review']) else ''}">{n(a['cap_mass'])}</td>
        <td class="{'bar' if not invalid else ''}" style="--pct:{100*float(a['pip']):.3f}%">{n(a['pip'])}</td>
        <td class="{'hit' if y(a['member']) else ''}">{cs(a['size'])}</td><td>{span(a['lead'])}</td><td>{flag}</td></tr>""")
    doc.append(f"""</tbody></table></div><p>{html.escape(row['probe'])}</p><small>RSparsePro 自适应 {r['RSparsePro_adaptive']}　固定 0.001 为 {r['K10_v001']}　固定 0.01 为 {r['K10_v01']}　·　GCTB PIP {n(r['GCTB_PIP'])}（全局标志 {r['GCTB_global']}）</small>
    <nav><a href="#top">回到汇总 ↑</a>　<a href="matching.tsv">集合对照</a>　<a href="members.tsv">成员及代理</a>　<a href="pairs.tsv">搜索间差异</a></nav></section>""")
doc.append('''<p>✓ 与 × 分别表示 RSparsePro 入集与未入集。评分为效应分量最大后验。GCTB 的 R 表示全局 R̂ 异常，SD 表示参数标准差非有限。方法共用或重叠数据，不能相加、平均或当作独立重复。缺失值显示为 —。定点移除属于探索性诊断。</p></main></body></html>''')
with (out/'index.html').open('x') as f:f.write(''.join(doc))
