"""Produce additive manuscript overlays from the frozen per-site and per-fit results."""
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

root=Path(__file__).resolve().parents[2]
out=root/'reports/foodie23_hocomoco_jaspar_20261120'
old=root/'reports/foodie24_manuscript_selection_20261120'
def read(path):
    fn=gzip.open if path.suffix=='.gz' else open
    with fn(path,'rt') as f:return list(csv.DictReader(f,delimiter='\t'))
def save(name,rows):
    with (out/name).open('x') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
def names(rows,k):return ';'.join(sorted({r[k] for r in rows if r[k]}))
h=read(out/'spanning_FIMO_hits.tsv')
near=read(out/'nearby_FIMO_hits.tsv.gz')
floor=read(out/'jaspar_profile_floors.tsv')
explore=read(out/'short_at_floor_exploratory.tsv')
sites=read(out/'sites.tsv')
candidates=read(old/'candidate_selection.tsv')
fits=read(old/'fit_selection_qc.tsv')
control='rs4332427'
special={
control:('主文','红系 GATA 家族示例。GATA1/2 正对照复现；全库另有 TAL1 的重叠 profile 与 ChIP，保留复合物及多靶基因解释。'),
'rs4783187':('主文','与 rs4783186 同图。rs4783187 有 E2F 家族预测增强及多成员 ChIP，rs4783186 有 JASPAR KLF16/9 增强及 KLF16 ChIP；两枚 SNP 同一七成员集，同一组六个候选基因。'),
'rs34651':('主文简例','上调为红系启动子简例。血红蛋白分支为双法单成员；C>T 削弱 TAF1 profile 并有 TAF1 峰。TNPO1、FCHO2、ZNF366 及 TNPO1 5′ UTR 解释保留，血红蛋白 QTL 来自 LCL。'),
'rs34038797':('主文','保留为基因优先级示例。NINJ2 的同表型线索、竞争 B4GALNT3 和最近 NINJ2-AS1 TSS 保留；附近 MAZ 不能作为 SNP 直接扰动。'),
'rs1991401':('补充优先','TBP 的 HOCOMOCO 严格扰动、JASPAR 短矩阵达自身最优值、HepG2 TBP ChIP 同向支持启动子假说。白蛋白三成员集、DDX5/CEP95 双靶点、DDX5 UTR、缺肝组织达标 QTL 均保留。'),
'rs73260019':('补充','FOXA2 profile 跨 footprint 边界，SNP 本身在该 motif 内，HepG2 FOXA2 峰覆盖。可靠遗传定位，缺直接 HepG2 rE2G 靶基因。'),
'rs12978798':('补充','有跨边界 SP1 扰动及同细胞峰；保留单核细胞计数较宽可信集和 FINEMAP 上限后验 0.381。'),
'rs131805':('补充','跨边界 ZNF610 缺对应峰。靠近 SNP 的 MAZ 位点无该碱基。保留 MCV 的两法分歧和 SCO2、TYMP。'),
'rs112624009':('补充','NRF1 有峰且 motif 在原 footprint 内，但离 SNP 5 bp。保留 RDW 四成员、缺 SuSiE、CSNK1G2 及血液剪接 QTL。')}
def evidence(v):
    accepted=[r for r in h if r['rsid']==v and r['library']=='hoco' and r['passes_delta_strength']=='True']
    inside=[r for r in accepted if r['target_footprint']=='contained']
    edge=[r for r in accepted if r['target_footprint']=='boundary']
    n=[r for r in near if r['rsid']==v and r['library']=='hoco']
    chipnear=[r for r in n if r['cognate_ChIP']]
    dist=min((int(r['distance_bp']) for r in chipnear),default=None)
    short=[r for r in explore if r['rsid']==v]
    tier='区间内直接扰动+对应ChIP' if any(r['cognate_ChIP'] for r in inside) else '区间内直接扰动' if inside else '仅跨边界直接扰动' if edge else '无合格的直接扰动'
    return dict(scan_scope='previous_positive_control' if v==control else 'new23',HOCOMOCO_status=tier,
        direct_contained_TFs=names(inside,'TF'),direct_contained_cognate_ChIP=names(inside,'cognate_ChIP'),
        direct_gain=names([r for r in inside if float(r['delta_bits'])>0],'TF'),
        direct_loss=names([r for r in inside if float(r['delta_bits'])<0],'TF'),
        direct_boundary_TFs=names(edge,'TF'),direct_boundary_cognate_ChIP=names(edge,'cognate_ChIP'),
        nearby_nonspanning_motif_TFs=names(n,'TF'),nearby_nonspanning_cognate_ChIP=names(chipnear,'cognate_ChIP'),
        nearest_nonspanning_cognate_TF=names([r for r in chipnear if int(r['distance_bp'])==dist],'TF'),
        nearest_nonspanning_cognate_bp=dist,
        JASPAR_unattainable_at_floor_TFs=names(short,'TF'),JASPAR_at_floor_cognate_ChIP=names(short,'cognate_ChIP'))
annotations={}
for r in candidates:
    v=r['rsid']; placement,note=special.get(v,('补充',r['selection_reason']))
    annotations[v]=dict(**evidence(v),revised_placement=placement,revised_reason=note)
for stem,source in [('candidate_selection',candidates),('fit_selection_qc',fits)]:
    res=[dict(**r,**annotations[r['rsid']]) for r in source]
    assert all(all(r[k]==s[k] for k in s) for r,s in zip(res,source))
    save(stem+'.tsv',res)
new=[r for r in sites if r['rsid']!=control]
assert len(new)==23 and len(annotations)==24 and len(fits)==48
assert not [r for r in h if r['library']=='jaspar' and r['passes_delta_strength']=='True' and r['target_footprint']=='contained']
verified={r['profile']:(float(r['REF_FIMO_P']),float(r['ALT_FIMO_P'])) for r in h if r['rsid']==control and r['library']=='hoco' and r['cognate_ChIP'] in ('GATA1','GATA2') and r['target_footprint']=='contained' and r['passes_delta_strength']=='True'}
prior=read(root/'reports/rs4332427_gata_motif_20261120/HOCOMOCO_spanning_rescore.tsv')
assert verified=={r['profile']:(float(r['REF_FIMO_P']),float(r['ALT_FIMO_P'])) for r in prior if r['passes_three_cutoffs']=='True'}
assert {x['width'] for x in floor}==set(map(str,range(4,11)))
q=Counter(annotations[r['rsid']]['HOCOMOCO_status'] for r in new)
print(q,Counter(r['revised_placement'] for r in annotations.values()))
with (out/'review_zh.md').open('x') as f:
    def ln(s=''):print(s,file=f)
    ln('# 23 个候选的直接 motif 扰动、附近 motif 与同细胞 ChIP');ln()
    ln('三个原主文案例保留，另将 rs34651–血红蛋白列为主文启动子简例。rs1991401–白蛋白优先放在补充材料。全批 24 个原候选对应 4 个主文案例（含 1 个简例）、20 个补充案例。此处为论文选材，不代表因果后验。');ln()
    ln('|候选|细胞|完整位于原 footprint、直接跨 SNP 的 TF|其中有对应 ChIP|跨边界直接扰动且有对应 ChIP|最近仅在附近且有对应峰的 TF（距 SNP）|建议|')
    ln('|---|---|---|---|---|---|---|')
    for s in new:
        v=s['rsid'];z=annotations[v]
        ln('|'+ '|'.join([v,s['cell'],z['direct_contained_TFs'] or '—',z['direct_contained_cognate_ChIP'] or '—',
            z['direct_boundary_cognate_ChIP'] or '—',z['nearest_nonspanning_cognate_TF']+' · '+str(z['nearest_nonspanning_cognate_bp'])+' bp' if z['nearest_nonspanning_cognate_TF'] else '—',z['revised_placement']])+'|')
    ln();ln('## 论文解释');ln()
    for v,(tier,note) in special.items():ln(f'- **{v}（{tier}）** {note}')
    ln();ln('## 阈值与证据边界');ln()
    ln('每个位点在 hg38 REF/ALT 两种单变异序列的 ±1 kb、双链，用同一个 HPC FIMO 5.5.8 容器和默认 NRDB 背景扫描。23 个新位点之外，独立标记 rs4332427 阳性对照；另对 rs4783186 代理单独扫描，其结果不进任何候选分母。使用完整 HOCOMOCO v14 CORE 的 1,595 个 profile 和 JASPAR 2026 CORE vertebrates 非冗余 1,019 个 profile。HOCOMOCO 通过官方 TF master list 将 UniProt 名称映射到人类基因符号；同一 TF 的多个 profile、以及同族类似矩阵均不能按独立支持重复计数。JASPAR 以原 profile 标签标注，含非人来源及复合 profile；缺失物种元数据保持空白。')
    ln()
    ln('直接扰动要求 SNP 落入 motif、同位置同链较优等位基因的 FIMO P≤1e−5、归一化 PWM |Δ|≥0.1、较优等位基因分数≥共识最大分数的一半。归一化、伪计数 0.5、评分基线均沿用 rs4332427 复核；HOCOMOCO 用 MEME 概率乘 nsites 近似计数。原始 footprint 为 FOODIE260818 未扩展的细胞匹配区间。跨边界者仍可直接受 SNP 影响，但单列。附近 motif 没有跨 SNP，REF 和 ALT 相同；经逐行核验两者 P 相同。距离是 SNP 到 motif 最近碱基的 bp 数。汇总表将附近的严格序列匹配与直接扰动分开。中心配对表中未报告的较弱等位基因 P 表示未通过 0.051 的留存阈值。')
    ln()
    ln('逐库遍历 4–10 bp 的 651 个 JASPAR profile。对每种长度用 de Bruijn 序列一次覆盖所有不同碱基串，按原双链 FIMO 参数计算每个矩阵的最优 P。4–7 bp 全部 222 个不可达，8 bp 有 103/140 不可达，9–10 bp 的 289 个均可达。共 325/651 不可达。额外列出“达到自身最优 P、通过原强度及扰动门槛、完整位于原 footprint”的探索结果；该标记没有改动 P≤1e−5 的全项目阈值，也不会自动升级候选。')
    ln()
    ln('采用 2026-09-07 冻结的未改造 K562、HepG2、GM12878 ENCODE 峰快照。要求对应 TF 的峰完整包含该 motif，附近位点按其自身坐标查峰。峰只支持区域占据；家族成员、复合物、启动子基础转录因子与广泛占据不能仅据此确认等位基因特异结合。FIMO P 衡量固定序列匹配；这些探索性的多矩阵扫描没有校准全库发现率。24 个位点重现原 JASPAR 严格结果；rs4332427 三个既有过线 GATA1/2 profile 的 REF/ALT P 均精确复现。')
    ln()
    ln('逐变异论文选材、原 PIP、竞争基因和旧 QC 分别见 [24 个候选](candidate_selection.tsv) 和 [48 个原拟合](fit_selection_qc.tsv)。[跨 SNP 位点](spanning_FIMO_hits.tsv) 同时收录通过 FIMO 但未过效应门槛的记录。[附近位点](nearby_FIMO_hits.tsv.gz) 与 [代理复核](proxy_check/spanning_FIMO_hits.tsv) 单列。[短矩阵理论可达性](jaspar_profile_floors.tsv)、[达到自身最优 P 的探索结果](short_at_floor_exploratory.tsv)、[官方 TF 名称来源](https://hocomoco14.autosome.org/downloads_v14)。')
