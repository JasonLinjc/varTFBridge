"""Make a compact, readable view and verify all frozen fields independently."""
from collections import Counter
import csv
from pathlib import Path

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))

old=Path('../foodie24_ld_competitors_20261120')
for name in ['candidate_summary','fit_summary','comparison']:
    a,b=read(old/(name+'.tsv')),read(name+'.tsv')
    assert len(a)==len(b) and all(all(new[k]==v for k,v in prev.items()) for prev,new in zip(a,b))
targets=read('candidate_summary.tsv')
full=read('comparison.tsv')
peaks=read('peak_overlaps.tsv')
long=read('variant_assay_qc.tsv')
files=read('track_manifest.tsv')
pilot=read('rs945631_pilot.tsv')
marks=['DNase','ATAC','H3K27ac','H3K4me1','H3K4me3','H3K27me3','H3K36me3','H3K9me3']
symbols={'hit':'✓','hit_FLAG':'✓†','hit_ERROR':'✓‡','no_peak':'—','not_assessed':'NA'}
def present(x):
    return x.startswith('hit')
peers={(r['key'],r['cell']):r for r in full if r['target_comparison']=='True' and r['rsid']!=r['candidate']}
assert len(peers)==198 and len(targets)==24 and len(full)==500
pair=[next(r for r in full if r['rsid']==rs) for rs in ['rs4783187','rs4783186']]
keys=[x['key'] for x in pair]
def same_peaks(label,k):
    return {(r['accession'],r['peak_start0'],r['peak_end0']) for r in peaks
            if r['cell']=='K562' and r['key']==k and r['track']==label and r['anchor_overlap']=='True'}
with open('review_zh.md','x') as f:
    def ln(s=''):
        print(s,file=f)
    ln('# FOODIE 候选的同细胞染色质峰注释')
    ln()
    ln('2026-11-20。每列比较相同细胞的 hg38 实测峰是否直接覆盖变异锚点。24 个候选、48 个原始拟合、500 条逐变异记录的原列和行序均逐项核验。另表列出 rs945631–AST 示范中的 4 枚变异。')
    ln()
    ln('✓ 表示至少一个命中文件的 ENCODE 元数据无 ERROR 或 NOT_COMPLIANT（仍可有 WARNING）。✓† 表示全部命中文件至少有一项 NOT_COMPLIANT 或 ERROR，其中至少一个无 ERROR。✓‡ 表示命中仅见于带 ERROR 的文件。— 表示有合格轨道但无峰重叠，NA 表示缺轨道。审计字段随 ENCODE 元数据保留，部分审计可涉及上游数据。')
    ln()
    ln('|候选|细胞|代表性状|'+'|'.join(marks)+'|')
    ln('|'+'---|'*(len(marks)+3))
    for r in targets:
        ln('|'+ '|'.join([r['rsid'],r['cell'],r['example_trait'],*[symbols[r[m+'_peak']] for m in marks]])+'|')
    ln()
    ln('## 同一分母下的数量')
    ln()
    ln('|实测项目|24 个候选命中|其中仅带 NOT_COMPLIANT 或 ERROR 的文件命中|其中仅带 ERROR 的文件命中|198 个同信号竞争变异命中|')
    ln('|---|---:|---:|---:|---:|')
    for m in marks:
        c=Counter(x[m+'_peak'] for x in targets)
        ln(f"|{m}|{sum(n for k,n in c.items() if present(k))}|{c['hit_FLAG']+c['hit_ERROR']}|{c['hit_ERROR']}|{sum(present(x[m+'_peak']) for x in peers.values())}|")
    ln()
    ln('198 个竞争变异来自候选自己的可信集或其高 LD 代理；区域 GWAS lead 独有的变异仅列入逐变异明细。候选本来已按 footprint 和 ChIP 覆盖筛选，上表用于描述染色质背景。')
    ln()
    ln('## 血小板压积的两个竞争 SNP')
    ln()
    ln('|项目|rs4783187|rs4783186|同时覆盖两者的同一峰存在|')
    ln('|---|---|---|---|')
    for m in marks:
        shared=same_peaks(m,keys[0]) & same_peaks(m,keys[1])
        ln('|'+ '|'.join([m,*[symbols[x[m+'_peak']] for x in pair],'是' if shared else '否'])+'|')
    ln()
    ln('## 口径及原始证据')
    ln()
    ln('每种细胞检查 DNase-seq、ATAC-seq、H3K27ac、H3K4me1、H3K4me3、H3K27me3、H3K36me3 和 H3K9me3。以 ENCODE 实验元数据筛选未列出处理或遗传改造的人源对应细胞、文件与分析状态均为 released 的 GRCh38 narrowPeak。DNase 用 peaks，ATAC 用跨生物学重复的 IDR thresholded peaks，组蛋白用跨重复的 replicated peaks。查询和文件筛选独立于候选位置。每种细胞与项目优先采用无 ERROR 文件，整组只有带 ERROR 的文件时保留并标记。同一实验的不同调用文件不作为独立重复。选入 44 个实验、76 个文件，全部验证 ENCODE MD5。')
    ln()
    ln('hg38 单碱基位点使用 [POS−1, POS)。20 个未规范化的非 SNV 保留面板锚点，并另行对两等位基因最大长度对应的区间检查重叠；variant_assay_qc.tsv 含锚点和扩展区间两个结果。核查仅涵盖选定 narrowPeak 调用，宽域修饰在其他峰型或连续信号中可能有不同覆盖。组蛋白修饰分列；H3K27me3 和 H3K9me3 命中不计作激活证据。区域可及性与组蛋白状态无法指定 TF、效应等位基因或靶基因。')
    ln()
    ln('逐变异与逐实验记录见 [变异×检测项目和质控](variant_assay_qc.tsv)、[峰坐标和文件编号](peak_overlaps.tsv)、[实验与文件清单](track_manifest.tsv) 及 [ENCODE 元数据查询](metadata_queries.tsv)。候选表见 [24 个候选](candidate_summary.tsv)、[48 个拟合](fit_summary.tsv)、[500 条比较](comparison.tsv)，先前示范见 [rs945631–AST](rs945631_pilot.tsv)。原始公开峰在 HPC 的 /__vartfbridge__/work/varTFBridge/foodie24_chromatin_20261120/tracks/。')
