"""Render gene context next to the measured chromatin and unchanged genetic QC."""
from html import escape
from position import old, read, Path

candidates=read('candidate_summary.tsv')
compare=read('comparison.tsv')
fits=read('fit_summary.tsv')
extra=[next(r for r in compare if r['rsid']=='rs4783186'),read('rs945631_pilot.tsv')[0]]
joint={r['rsid'] for r in fits if r['rE2G_and_OT_same_gene_v49']}
assert len(candidates)==24 and len(compare)==500 and len(joint)==5

header=(old/'review_zh.html').read_text().split('<main>',1)[0].replace('FOODIE 候选的同细胞染色质峰注释','FOODIE 候选的基因与染色质注释')
out=[header,'<main><h1>FOODIE 候选的基因与染色质注释</h1>',
     '<p>24 个候选中，18 个在 GENCODE v49 基因体内，9 个与至少一个转录本的 UTR 重叠，17 个距任一转录本的 TSS 不超过 2 kb。21 个有同细胞直接 CRE–Gene 链接；按全部 48 个拟合核查，5 个候选至少在一个性状有 rE2G 和 Open Targets 指向同一基因。</p>',
     '<p><a href="#genes">候选基因表</a> · <a href="#chrom">实测染色质峰</a> · <a href="#files">逐变异证据表</a></p>',
     '<h2 id="genes">候选的代表性状与基因解释</h2>',
     '<p>最近 TSS 考虑全部转录本，两方向均查；同距离基因全部列出。最后一列要求同表型、同信号的 Open Targets L2G ≥0.5、QTL H4 ≥0.8，并以稳定基因 ID 对齐 rE2G。组织及原始 QC 见外部证据表。每个候选在此按原代表性状展示，跨性状变化见逐拟合表。</p>']
classes={'intron':'内含子','exon_other':'外显子（未标 CDS/UTR）','5prime_UTR':'5′ UTR','3prime_UTR':'3′ UTR','intergenic':'基因间区','genic_between_transcripts':'基因体内、转录本间'}
def pretty(s):
    for a,b in classes.items():s=s.replace(a,b)
    return s.replace(';','；')
def table(rows,columns):
    out.append('<div><table><thead><tr>'+''.join('<th>'+escape(c)+'</th>' for c in columns)+'</tr></thead><tbody>')
    for row in rows:
        out.append('<tr>'+''.join('<td>'+escape(str(v))+'</td>' for v in row)+'</tr>')
    out.append('</tbody></table></div>')
def gene_table(group):
    data=[]
    for r in group:
        trait=r.get('example_trait') or r.get('trait','aspartate_aminotransferase')
        data.append([r['rsid'],r.get('cell','HepG2'),trait,pretty(r['gene_context']),
                     r['nearest_TSS_genes']+' · '+r['nearest_TSS_abs_bp'],r['rE2G_genes_v49'] or '无直接链接',
                     r['rE2G_and_OT_same_gene_v49'] or ('未覆盖' if 'scope' in r['OT_cache_status'] else '未见交集')])
    table(data,['变异','细胞','性状','锚点与转录本的位置','最近 TSS · 距离 (bp)','直接 rE2G 靶点','rE2G 与同表型 OT 共同基因'])
gene_table(candidates)
out.append('<h2>重点竞争变异与原 AST 示范</h2>')
gene_table(extra)
out.extend(['<p>rs34038797 位于 NINJ2 内含子，距 NINJ2-AS1 的 TSS 15 bp。淋巴细胞计数的联合基因证据指向 NINJ2，QTL 来自 CD4⁺ T 细胞和 CD8⁺ 记忆 T 细胞。GM12878 的两个 RNA 重复中，NINJ2 为 3.92/3.24 TPM，竞争靶点 B4GALNT3 为 0.80/0.67 TPM。</p>',
 '<p>rs4783187 和 rs4783186 均位于 GSE1 内含子，分别距其最近 TSS 24,769 和 24,665 bp，同一 K562 CRE 链接六个基因。GSE1 在两个 RNA 重复中为 32.54/28.16 TPM，GINS2 为 10.77/11.18 TPM；它们的表达与其他链接均保留。原链接名 FAM92B 的 v49 名称为 CIBAR2。</p>',
 '<p>rs34651 和 rs1991401 均距相应基因最近 TSS 6 bp，并分别与 TNPO1、DDX5 部分转录本的 5′ UTR 重叠。两者均需保留 DNA 调控与 RNA 层面的解释。</p>',
 '<h2 id="chrom">同细胞染色质峰</h2>'])
chrom=(old/'review_zh.html').read_text()
# Reuse the frozen legend and 24-candidate heat table; its source files are linked below.
first=chrom.index('<p>✓')
end=chrom.index('</table></div>',first)+len('</table></div>')
out.append(chrom[first:end])
out.append('<h2 id="files">数据与口径</h2><ul>')
for label,file in [('24 个候选（含染色质、基因与代表性状）','candidate_summary.tsv'),('48 个拟合（含原 PIP、QC）','fit_summary.tsv'),('500 条变异比较（含竞争 SNP）','comparison.tsv'),('rs945631–AST 示范的 4 枚变异','rs945631_pilot.tsv'),('转录本、MANE 标记、TSS、有符号距离、精确版本匹配 RNA TPM（压缩 TSV）','transcripts_RNA.tsv.gz'),('直接 CRE–Gene 链接、原始及 v49 基因名称、稳定 ID、分数及两个 RNA 重复','regulatory_gene_links.tsv'),('相同性状的 Open Targets 外部信号、组织、L2G、H4 和 QC（压缩 TSV）','same_trait_OT_evidence.tsv.gz'),('参考注释版本、路径和 SHA256','reference.json'),('上一版染色质峰坐标、来源及质控','../foodie24_chromatin_20261120/review_zh.html')]:
    out.append(f'<li><a href="{file}">{label}</a></li>')
out.extend(['</ul><p>采用 hg38 GENCODE v49（Ensembl 115）完整 GTF。按转录本区分基因体、内含子、外显子、UTR 和 CDS，以转录本链向和编码区边界区分 5′/3′ UTR。距离以 1-based 基因组坐标计算，有符号距离沿转录方向下游为正；最近 TSS 含未表达、非编码和替代转录本，±2 kb 只表示邻近。此处记录位置重叠，不预测编码或剪接的等位基因后果。</p>',
 '<p>402 个变异–细胞组合包括本轮 398 个以及示范 4 个。20 个尚未规范化的 indel 以原面板锚点注明，另列最长等位基因跨度覆盖的位置类别。RNA 来自原三细胞已验证 bulk RNA-seq 两个重复。基因以稳定 ID 匹配，转录本 TPM 要求版本完全一致；空值表示未匹配。外部基因证据复用 Open Targets 26.09 的已缓存变异–性状记录，缓存范围外单列。既有 GCTB、FINEMAP、SuSiE 及其他 QC 均沿用。</p></main></html>'])
with open('review_zh.html','x') as f:f.write('\n'.join(out))
