from pathlib import Path
import sys,html,csv
output=Path(sys.argv[1])
def data(name):
    with (output/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def num(v):return '—' if v=='NA' else f'{float(v):.5g}'
def flag(s):return '、'.join({'none':'未触发','perfect_proxy':'完全相关','z_LD':'残差高','cap':'上限','edge':'边界','unusable':'数值不可用','flag':'数值警告'}[v] for v in s.split(';'))
def sets(r):return r['size']+' · '+r['lead'] if r['member']=='TRUE' else '未入集'
fm=data('finemap');su=data('susie')
source=data('source');scope={'primary':'完整区域 · 双方 MAC ≥ 10','broad':'完整区域 · 全部共同多态变异','local':'目标 ±100 kb · 双方 MAC ≥ 10'}
ref={'uk':'UKB','kg':'1KGP'}
parts=['''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>外部 LD 复核 · FOODIE</title>
<style>
body{margin:0;background:#f4f6f7;color:#1e3343;font:15px/1.62 -apple-system,BlinkMacSystemFont,"PingFang SC",sans-serif}
main{max-width:1130px;padding:28px 16px;margin:auto}h1,h2{line-height:1.3}h1{font-size:30px;margin:10px 0}
h2{font-size:22px;margin:0 0 8px}h3{font-size:16px}a{color:#135789}article{margin:24px 0;padding:22px;border:1px solid #dce2e6;border-radius:12px;background:white}
.note{border-left:4px solid #c47231;padding:8px 15px;background:#fff6eb;margin-bottom:15px} .tbl{overflow:auto;margin:10px 0}
table{font-size:14px;border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;white-space:nowrap}td,th{padding:7px 9px;text-align:right;border-bottom:1px solid #e6e9eb}th{background:#eff4f7}td:first-child,th:first-child,td:last-child,th:last-child{text-align:left}
.kg{background:#ecf7f5}.alert{color:#9b450c}small{color:#586d7d;font-size:13px}button{font:inherit;padding:6px 14px;border-radius:6px;border:1px solid #9baebc;background:white;cursor:pointer;margin:2px}button[aria-pressed=true]{background:#1d536a;color:white}strong{font-weight:650}
@media print{body{background:white}main{padding:0}article{break-before:page}td,th{font-size:10px;padding:2px}nav,button{display:none}}
</style>
<main><small>FOODIE　/　K562　/　GRCh38　/　2026-12-24</small>
<h1>更换 LD 参考后，能否定位到同一个变异？</h1>
<p>两个位点都没有获得可靠的外部单点确认。每一对模型使用相同 GWAS、有序变异及模型样本量，LD 分别来自 UKB 24,986 人与 1000 Genomes（1KGP）489 人。</p>
<nav><a href="#rs533217053">rs533217053</a>　<a href="#rs112624009">rs112624009</a>　<a href="overview.tsv">汇总数据</a>　<a href="members.tsv">集合成员</a>　<a href="../METHODS.md">复核方法</a></nav>
<h3>选择比较范围</h3>''']
for k,s in scope.items():
    parts.append(f'<button data-scope="{k}" aria-pressed="{str(k=="primary").lower()}">{s}</button>')
parts.append('''<p><small>绿色底纹表示外部参考。PIP 为边际概率，集合列为成员数与首位变异。FINEMAP 采用模态 k 的条件 95% 集合。上限后验 ≥0.05 或固定 s=0.05 下的绝对条件残差 ≥5 会触发警戒。— 表示不适用。</small></p>''')
for x in source:
    t=x['anchor'];isdel=x['trait']=='MCH'
    if isdel:
        intro='21 bp 缺失只观察到 13 个拷贝。与 rs544453779 的剂量在所有 489 人中相同，因此外部 LD 不能区分二者。'
        competitor='rs544453779'
    else:
        intro='原始 FINEMAP 的四个成员都保留在配对输入中。外部全区模型触发严重失配，局部窗口的首位变异又随参考改变。'
        competitor='rs8103761'
    parts.append(f'''<article id="{t}"><h2>{t} · {x['trait']}</h2><small>{html.escape(x['variant_key'])}　|　GWAS N = {int(x['N']):,}　|　A1 = {x['A1']}，GWAS / UKB / 1KGP 频率分别为 {num(x['GWAS_AF'])} / {num(x['UKB_AF'])} / {num(x['ext_AF'])}</small>
    <p class="note">{intro}</p>''')
    for b,title in scope.items():
        subset=[r for r in fm+su if r['anchor']==t and r['scope']==b]
        parts.append(f'''<section data-view="{b}"><h3>{title}　<small>{int(subset[0]['n']):,} 个变异</small></h3>
        <div class="tbl"><table><thead><tr><th>方法 · Kmax / 重复</th><th>LD</th><th>目标 PIP</th><th>{competitor} PIP</th><th>95% 集合 · 首位</th><th>上限后验</th><th>残差</th><th>警戒</th></tr></thead><tbody>''')
        for r in subset:
            name='SuSiE · L=10' if r['method']=='su' else 'FINEMAP · '+r['cap']+' / '+r['rep']
            parts.append(f'''<tr class="{r['ref']}"><td>{name}</td><td>{ref[r['ref']]}</td><td><b>{num(r['pip'])}</b></td><td>{num(r['proxy_pip'])}</td><td>{sets(r)}</td>
            <td>{num(r.get('cap_mass','NA'))}</td><td>{float(r['residual_s0.05']):+.2f}</td><td class="{'alert' if r['review']!='none' else ''}">{flag(r['review'])}</td></tr>''')
        parts.append('</tbody></table></div></section>')
    parts.append('<h3>参考人数与 LD 分辨率</h3><div class="tbl"><table><tr><th>与目标比较</th><th>UKB 有符号 r</th><th>1KGP 有符号 r</th><th>UKB 抽 489 人的 r 范围¹</th><th>完全相关 / 可计算组数</th></tr>')
    for r in data('proxy_sampling'):
        if r['anchor']==t:parts.append(f"""<tr><td>{r['partner']}</td><td>{num(r['r_uk'])}</td><td>{num(r['r_kg'])}</td><td>{num(r['lo'])} 至 {num(r['hi'])}</td><td>{r['perfect']} / {r['valid']}</td></tr>""")
    check=next(r for r in data('size_check') if r['anchor']==t and r['ref']=='uk')
    parts.append(f'''</table></div><small>¹ 5,000 次抽样中可计算相关的组，取 2.5% 至 97.5% 分位数。</small>
    <p>另做的 UKB 同规模全区对照中，{check['valid']} 组有效抽样有 {check['abs_ge5']} 组触发残差警戒，中位残差为 {float(check['median']):+.2f}。此项诊断使用完整区域的主分析列表，不随上方窗口切换。</p></article>''')
parts.append('''<footer>模型显示原始数值。搜索异常、边界、上限和完全相关应分别解释。未平均 PIP，也未对缺失值补零。所有比较共享 UKB GWAS，未更改原始优先级。</footer></main>
<script>const buttons=document.querySelectorAll('button');function setView(v){for(const b of buttons)b.setAttribute('aria-pressed',String(b.dataset.scope===v));for(const s of document.querySelectorAll('section'))s.hidden=s.dataset.view!==v}for(const b of buttons)b.onclick=()=>setView(b.dataset.scope);setView('primary')</script></html>''')
with (output/'index.html').open('x') as f:f.write(''.join(parts))
