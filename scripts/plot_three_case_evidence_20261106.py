"""Build publication figures from frozen small summaries; no inference or QC edits."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd

BLUE='#2066A8'; TEAL='#258D90'; PURPLE='#7861A8'; ORANGE='#C76424'
GRAY='#929AA3'; GREEN='#318367'; INK='#243342'; AMBER='#9A6B17'

CASE_CONFIG={
 'rs10133795':dict(genes=['HOMEZ','RNF212B','SLC7A8','PPP1R3E','SLC22A17','CEBPE'],
   motifs=['GATA1','TAL1::GATA1'], title='GATA/TAL1-associated gain on the ALT background',
   panel=[('HOMEZ','RNA'),('RNF212B','RNA'),('SLC7A8','RNA'),('HOMEZ','CAGE'),('RNF212B','CAGE')],
   genetics='MRV FINEMAP repeated PIP: 0.780–0.806.',
   measured='FOODIE footprint; prior regional GATA1/GATA2/TAL1/HMBOX1 ChIP evidence.',
   claim='Motif-region edits attenuate the predicted HOMEZ allelic contrast across all three shifts; RNF212B also responds.',
   gap='Unique TF and target unresolved; no significant qualified TF–gene Perturb-seq pair; cached erythroid/K562 colocalization gap.',
   qc='Scoped genetic sensitivity support; raw historical QC labels and GCTB warnings remain separate.',
   cn_claim='GATA/TAL1 匹配区的编辑在三个正向窗口中均削弱 HOMEZ 和 RNF212B 的预测等位基因差异。',
   cn_gap='不能写成 GATA1/TAL1 唯一介导 HOMEZ；保留 RNF212B、SLC7A8、HMBOX1 等竞争解释。'),
 'rs144204502':dict(genes=['TK1','AFMID'], motifs=['E2F8','TFDP1'],
   title='A shared E2F/TFDP-associated promoter: TK1 and AFMID',
   panel=[('TK1','RNA'),('AFMID','RNA'),('TK1','CAGE'),('AFMID','CAGE')],
   genetics='MCV FINEMAP PIP: 1.000 in 12 MAC-sensitivity searches.',
   measured='FOODIE footprint; prior regional E2F6/E2F8/TFDP1 ChIP evidence.',
   claim='Motif-region editing attenuates both TK1 and AFMID contrasts, supporting a shared-promoter model.',
   gap='Neither unique target nor E2F identity resolved; E2F6 prediction track absent; UTR/RNA mechanisms and tissue gap retained.',
   qc='MCV support is scoped; unusable other-trait branches and original QC labels are retained.',
   cn_claim='E2F/TFDP 匹配区编辑同时削弱 TK1 和 AFMID 的预测差异，支持共享启动子的序列依赖解释。',
   cn_gap='不能只指定 TK1，也不能凭 AFMID 较大衰减比例认定 AFMID 唯一；不能推出 E2F8 直接激活靶基因。'),
 'rs187500777':dict(genes=['HK1','HKDC1','TACR2','TSPAN15','C10orf35','NEUROG3','COL13A1'],
   motifs=['JUN','FOS::JUN','MAFK'], title='AP-1-associated loss with an alternative HK1 promoter',
   panel=[('HK1','RNA'),('HKDC1','RNA'),('TACR2','RNA'),('HK1','CAGE alt'),('HK1','CAGE')],
   genetics='RC FINEMAP repeated PIP: 0.397–0.408; MCV sensitivity failed.',
   measured='FOODIE footprint; prior published c-Jun binding/reporter reference (frozen literature ledger).',
   claim='Motif dependence extends to HK1 RNA and an expressed alternative-promoter annotation across all shifts.',
   gap='HKDC1/TACR2 remain model-supported competitors. MAFK→HK1 perturbation supports a different TF branch; COL13A1 is partly unassessable.',
   qc='Moderate RC genetic support; MCV failure and other original method/trait warnings retained.',
   cn_claim='AP-1 相关区域编辑影响 HK1 RNA 及近端替代启动子预测，三窗口一致；与既有文献参照方向相容。',
   cn_gap='不能排除 HKDC1/TACR2，不能以 MAFK Perturb-seq 验证 JUN 分支；MCV 失败和 COL13A1 部分缺失保留。')}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wrap(text,width=64):
    return '\n'.join(textwrap.wrap(text,width=width,break_long_words=False))


def style_axis(ax):
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color('#B8C0C8')
    ax.tick_params(axis='y',length=0,labelsize=9)
    ax.tick_params(axis='x',labelsize=8,color='#B8C0C8')
    ax.axvline(0,color='#B8C0C8',lw=.8,zorder=0)


def main(repo,out):
    out.mkdir(parents=True,exist_ok=False)
    old=repo/'reports/foodie_three_case_ism_20261106'
    new=repo/'reports/foodie_three_case_expression_ism_20261106'
    sources={
      'cases':old/'inputs/cases.json','motifs':old/'inputs/motifs.tsv',
      'links':old/'inputs/re2g_links.tsv',
      'RNA':old/'review_v2_20261106/all_competing_gene_RNA.tsv',
      'CAGE':old/'review_v2_20261106/all_CAGE_promoters.tsv',
      'conditional':new/'review_20261106_2332/primary_readouts_with_edit_stability.tsv',
      'evidence':new/'three_cases_preserved_evidence_overlay.tsv',
      'validation':new/'COLLECTION_VALIDATION.json',
      'review_validation':new/'review_20261106_2332/REVIEW_VALIDATION.json'}
    hashes={str(p):sha(p) for p in sources.values()}
    assert json.loads(sources['validation'].read_text())['tasks']==18
    assert json.loads(sources['review_validation'].read_text())['status']=='passed'
    cases=json.loads(sources['cases'].read_text())
    motif=pd.read_csv(sources['motifs'],sep='\t')
    links=pd.read_csv(sources['links'],sep='\t')
    rna=pd.read_csv(sources['RNA'],sep='\t')
    cage=pd.read_csv(sources['CAGE'],sep='\t')
    conditional=pd.read_csv(sources['conditional'],sep='\t')
    evidence=pd.read_csv(sources['evidence'],sep='\t',dtype=str,keep_default_na=False)
    evidence.to_csv(out/'original_evidence_preserved.tsv',sep='\t',index=False)
    assert pd.read_csv(out/'original_evidence_preserved.tsv',sep='\t',dtype=str,keep_default_na=False).equals(evidence)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none',
                         'axes.labelcolor':INK,'text.color':INK,'axes.titleweight':'bold',
                         'savefig.facecolor':'white','axes.unicode_minus':False})
    plotted=[];claims=[];figures=[]

    def get_cage(rsid,gene,alt=False):
        d=cage[cage.rsid.eq(rsid)&cage.gene.eq(gene)]
        d=d[d.nearest_TSS.eq(True)] if alt else d[d.has_MANE.eq(True)]
        assert len(d)==1,(rsid,gene,alt,len(d))
        return d.iloc[0]

    def get_cond(rsid,gene,kind,group):
        d=conditional[conditional.rsid.eq(rsid)&conditional.gene.eq(gene)&conditional.group.eq(group)]
        if kind=='RNA':
            idx=int(rna[rna.rsid.eq(rsid)&rna.gene.eq(gene)&rna.track_strand.ne('.')&rna.track_name.str.contains('polyA')].iloc[0].track_index)
            d=d[d.scorer.eq('RNA_SEQ')&d.track_index.eq(idx)]
        else:
            ep=get_cage(rsid,gene,kind=='CAGE alt').endpoint_id
            d=d[d.endpoint_id.eq(ep)]
        assert len(d)==1,(rsid,gene,kind,group)
        return d.iloc[0]

    def attenuation(ax,rsid,items,compact=False):
        for i,(gene,kind) in enumerate(items):
            for group,offset,color in [('motif_span',-.12,ORANGE),('flank',.12,GRAY)]:
                r=get_cond(rsid,gene,kind,group)
                lo,hi=100*r.fraction_min,100*r.fraction_max
                ax.hlines(i+offset,lo,hi,color=color,lw=3)
                ax.plot([lo,hi],[i+offset,i+offset],marker='|',ls='',color=color,ms=7)
                plotted.append(dict(figure=rsid,panel='conditional',gene=gene,endpoint_id=r.endpoint_id,
                                    track_index=r.track_index,group=group,lower=lo,upper=hi,
                                    statistic='range of mean allelic-contrast attenuation across three shifts; percent',
                                    stable_edits=r.stable_attenuators,measured_edits=r.measured_edits))
        ax.set_yticks(range(len(items)),[f'{g} | {k}' for g,k in items])
        ax.set_ylim(len(items)-.55,-.55);ax.set_xlim(-35,85)
        ax.set_xticks([-25,0,25,50,75])
        style_axis(ax)
        ax.set_xlabel('Attenuation of predicted allelic contrast (%)',fontsize=8 if compact else 9)
        ax.grid(axis='x',color='#E8EBEE',lw=.6)

    for case in cases:
        rsid=case['rsid'];cfg=CASE_CONFIG[rsid]
        assert set(cfg['genes'])==set(case['genes'])
        fig=plt.figure(figsize=(14,10),facecolor='white')
        fig.text(.055,.96,rsid,fontsize=21,fontweight='bold')
        fig.text(.25,.964,cfg['title'],fontsize=13)
        fig.text(.055,.934,f"K562 • hg38 {case['variant_key']} • 3 forward shifts • 1 AlphaGenome checkpoint",fontsize=10,color='#596675')
        fig.text(.055,.895,'A   Local footprint and motif hypotheses',fontsize=12,fontweight='bold')
        ax=fig.add_axes([.14,.68,.31,.17])
        focal=case['pos']-1
        xmin=case['scan_start0']-focal;xmax=case['scan_end0']-focal
        chosen=motif[motif.rsid.eq(rsid)&motif.TF.isin(cfg['motifs'])&motif.complete_in_fp.astype(str).str.lower().eq('true')]
        assert set(chosen.TF)==set(cfg['motifs'])
        ax.add_patch(Rectangle((case['fp_start0']-focal,-.24),case['fp_end0']-case['fp_start0'],.48,
                              facecolor='#D7EAE2',edgecolor=GREEN,lw=1.5))
        for a,b in [(case['scan_start0'],case['fp_start0']),(case['fp_end0'],case['scan_end0'])]:
            ax.add_patch(Rectangle((a-focal,-.24),b-a,.48,facecolor='#E7EAED',edgecolor=GRAY,hatch='///',lw=.6))
        names=['FOODIE / flanks']
        for i,tf in enumerate(cfg['motifs'],1):
            for h in chosen[chosen.TF.eq(tf)].itertuples():
                ax.add_patch(Rectangle((h.start0-focal,i-.2),h.end0-h.start0,.4,facecolor='#DCE8F4',edgecolor=BLUE,ls='--'))
            names.append(tf)
        ax.axvline(0,color='#B14444',lw=1.3)
        ax.set_xlim(xmin-1,xmax+1);ax.set_ylim(len(names)-.5,-.65)
        ax.set_yticks(range(len(names)),names);ax.tick_params(axis='both',labelsize=8,length=2)
        ax.spines[['top','left','right']].set_visible(False)
        ax.set_xlabel('Position relative to focal SNP (bp)',fontsize=8)
        fig.text(.055,.615,case['footprint_id']+' | raw footprint measured',fontsize=9,color=GREEN)
        fig.text(.055,.590,'Dashed motif spans: sequence annotations; focal SNP excluded from editing.',fontsize=8)
        fig.text(.055,.565,'Original footprint motif label: '+case['original_motif_status'],fontsize=8)
        fig.text(.055,.540,'Inference path: motif / footprint  ···  competing CRE–gene links  ···  trait',fontsize=9,color=BLUE)

        fig.text(.535,.895,'B   Original REF/ALT expression predictions',fontsize=12,fontweight='bold')
        axr=fig.add_axes([.585,.58,.135,.27]);axc=fig.add_axes([.805,.58,.135,.27])
        for j,gene in enumerate(cfg['genes']):
            d=rna[rna.rsid.eq(rsid)&rna.gene.eq(gene)&rna.track_strand.ne('.')]
            assert len(d)==2
            for row in d.itertuples():
                poly='polyA' in row.track_name;color=BLUE if poly else TEAL;off=-.08 if poly else .08
                if np.isfinite(row.effect):
                    axr.errorbar(row.effect,j+off,xerr=[[row.effect-row.effect_min],[row.effect_max-row.effect]],
                                 fmt='o' if poly else 's',ms=3,color=color,lw=1,capsize=2)
                elif poly:
                    axr.text(.5,j,'NA: full window',transform=axr.get_yaxis_transform(),ha='center',fontsize=7,color=GRAY)
                plotted.append(dict(figure=rsid,panel='original_RNA',gene=gene,endpoint_id=row.endpoint_id,
                                    track_index=row.track_index,center=row.effect,lower=row.effect_min,upper=row.effect_max,
                                    statistic='center and range across three shifts; log2(1+signal) ALT-REF'))
        axr.set_yticks(range(len(cfg['genes'])),cfg['genes']);axr.set_ylim(len(cfg['genes'])-.5,-.5)
        axr.set_xlim(-.55,.5);axr.set_xticks([-.5,0,.5]);axr.set_title('Stranded RNA',fontsize=10)
        style_axis(axr);axr.set_xlabel('ALT − REF score',fontsize=8)
        cage_items=[(g,False) for g in cfg['genes']]
        if rsid=='rs187500777':cage_items.insert(0,('HK1',True))
        labels=[]
        for j,(gene,alt) in enumerate(cage_items):
            row=get_cage(rsid,gene,alt)
            labels.append(gene+(' alt' if alt else ''))
            if np.isfinite(row.effect):
                axc.errorbar(row.effect,j,xerr=[[row.effect-row.effect_min],[row.effect_max-row.effect]],fmt='D',ms=3,color=PURPLE,lw=1,capsize=2)
                axc.text(1.04,j,f'{row.effect:+.3f}',transform=axc.get_yaxis_transform(),va='center',fontsize=7,color=PURPLE)
            else:axc.text(.5,j,'NA',transform=axc.get_yaxis_transform(),ha='center',color=GRAY,fontsize=8)
            plotted.append(dict(figure=rsid,panel='original_CAGE',gene=gene,endpoint_id=row.endpoint_id,track_index=row.track_index,
                                center=row.effect,lower=row.effect_min,upper=row.effect_max,
                                statistic='center and range across three shifts; log2(1+signal) ALT-REF'))
        axc.set_yticks(range(len(labels)),labels);axc.set_ylim(len(labels)-.5,-.5)
        axc.set_xlim(-3.8,.6);axc.set_xticks([-3,-2,-1,0]);axc.set_title('CAGE: MANE + HK1 alt',fontsize=9)
        style_axis(axc);axc.set_xlabel('ALT − REF score',fontsize=8)
        fig.text(.535,.535,'All competing genes shown. RNA: blue polyA, teal total. CAGE: purple.',fontsize=8)
        fig.text(.535,.517,'Whiskers = input-shift range, not confidence intervals. NA ≠ zero.',fontsize=8)

        fig.text(.055,.468,'C   Conditional motif editing versus local flanks',fontsize=12,fontweight='bold')
        axa=fig.add_axes([.16,.155,.32,.265]);attenuation(axa,rsid,cfg['panel'])
        axa.legend(handles=[Line2D([0],[0],color=ORANGE,lw=3,label='Motif-span edits'),
                            Line2D([0],[0],color=GRAY,lw=3,label='Flank edits')],loc='upper left',bbox_to_anchor=(-.02,-.23),
                   ncol=2,frameon=False,fontsize=8)
        fig.text(.055,.065,'Ranges across shifts; RNA here uses polyA. Total-RNA sensitivity is retained in source data.',fontsize=8)

        fig.text(.555,.468,'D   Evidence scope and manuscript interpretation',fontsize=12,fontweight='bold')
        y=.433
        blocks=[('Statistical evidence',cfg['genetics'],AMBER),('Measured / external evidence',cfg['measured'],GREEN),
                ('Supported model interpretation',cfg['claim'],BLUE),('Unresolved links',cfg['gap'],INK),
                ('Genetic QC retained',cfg['qc'],AMBER)]
        for heading,body,color in blocks:
            fig.text(.555,y,heading,fontsize=9,fontweight='bold',color=color);y-=.021
            lines=wrap(body,70)
            fig.text(.555,y,lines,fontsize=8.5,va='top',linespacing=1.35)
            y-=.020*len(lines.splitlines())+.019
        fig.text(.055,.025,'Model evidence is correlated across endpoints; no unique TF–gene mediation or endogenous causality is established.',fontsize=9,color='#5B6570')
        assert y>.04,(rsid,y)
        for ext in ['pdf','svg','png']:
            fig.savefig(out/f'{rsid}_evidence.{ext}',dpi=180 if ext=='png' else None)
        figures.append(fig)
        claims.append(dict(rsid=rsid,claim_en=cfg['claim'],claim_zh=cfg['cn_claim'],gap_en=cfg['gap'],gap_zh=cfg['cn_gap'],
                           genetic_scope=cfg['genetics'],QC_scope=cfg['qc']))
    with PdfPages(out/'three_cases_evidence.pdf') as pdf:
        for f in figures:pdf.savefig(f)
    for f in figures:plt.close(f)

    # Compact overview: identical x scale, all primary comparisons shown with
    # visible competition; the case pages retain every competing target.
    fig,axes=plt.subplots(3,1,figsize=(10,12),gridspec_kw={'hspace':.62})
    fig.subplots_adjust(left=.25,right=.96,top=.875,bottom=.115)
    fig.suptitle('Motif-region dependence of predicted allelic expression effects',fontsize=15,fontweight='bold',y=.97)
    for ax,case in zip(axes,cases):
        rid=case['rsid'];cfg=CASE_CONFIG[rid]
        attenuation(ax,rid,cfg['panel'],compact=True)
        ax.set_title(rid+'  |  '+{'rs10133795':'HOMEZ / RNF212B remain competitors','rs144204502':'TK1 and AFMID share support','rs187500777':'HK1 plus HKDC1 / TACR2 alternatives'}[rid],fontsize=11,loc='left',pad=10)
    fig.legend(handles=[Line2D([0],[0],color=ORANGE,lw=3,label='Motif-span edits'),Line2D([0],[0],color=GRAY,lw=3,label='Flank edits')],loc='upper center',bbox_to_anchor=(.5,.943),ncol=2,frameon=False,fontsize=10)
    fig.text(.04,.025,'Ranges = three forward input shifts; one checkpoint. Percentages describe contrast attenuation, not expression reduction.\nLocal flanks are comparison sequences, not a calibrated null. See case pages for original effects, all targets and retained QC.',fontsize=9)
    for ext in ['pdf','svg','png']:fig.savefig(out/f'overview.{ext}',dpi=180 if ext=='png' else None)
    plt.close(fig)
    pd.DataFrame(plotted).drop_duplicates().to_csv(out/'figure_source_data.tsv',sep='\t',index=False)
    pd.DataFrame(claims).to_csv(out/'claims_and_gaps.tsv',sep='\t',index=False)
    links.to_csv(out/'all_competing_CRE_gene_links.tsv',sep='\t',index=False)
    conditional.to_csv(out/'all_primary_endpoint_context_ranges.tsv',sep='\t',index=False)
    for path,digest in hashes.items():assert sha(Path(path))==digest,path
    (out/'VALIDATION.json').write_text(json.dumps(dict(status='passed',source_sha256=hashes,
        cases=len(cases),competing_genes=len(links),all_competing_genes_in_case_plots=True,
        original_evidence_columns_preserved=len(evidence.columns),prediction_QC_or_PIP_modified=False,
        inference_jobs_submitted=False,range_definition='min/max across three input shifts; not confidence intervals',
        image_files=[p.name for p in out.glob('*.png')]),indent=2)+'\n')
    caption='''Figure. Cell-matched sequence-model evidence connects annotated motif regions to predicted expression effects at three FOODIE candidates. (A) Raw FOODIE intervals and separately annotated motif spans; flanks extend 10 bp beyond each footprint. The focal SNP was excluded from non-focal editing. (B) Original REF/ALT AlphaGenome scores for all competing genes: stranded polyA and total RNA, and MANE-associated CAGE windows plus the expressed HK1 alternative-promoter annotation. Points denote the centered input; whiskers show the minimum and maximum across −128, 0 and +128 bp shifts, not confidence intervals. RNA and CAGE have separate common scales across cases. (C) Identical non-focal edits were introduced on REF and ALT backgrounds. Attenuation is 100 × (|D0| − mean |Dm|)/|D0|, where D0 is the original predicted allelic contrast and Dm the contrast after each edit. Motif and flank ranges span the three shifts; RNA displays polyA, with total RNA retained in source tables. Negative attenuation denotes amplification. These percentages do not measure expression reduction. Motif-edit sets contain 51, 24 and 27 substitutions, respectively; each flank set contains 60 substitutions. (D) Statistical, measured/external and predicted evidence are distinguished, and competing explanations and historical genetic QC are retained. Gene-level RNA uses merged exon unions; CAGE windows can overlap and do not uniquely establish transcript initiation. COL13A1 full-gene RNA is unavailable because its window is not fully covered; missing predictions are not zero. These are descriptive results from one checkpoint and three forward shifts, without calibrated enrichment tests or proof of unique TF mediation.'''
    (out/'caption_en.txt').write_text(caption+'\n')
    cards=[]
    for c in claims:
        rid=c['rsid'];svg=(out/f'{rid}_evidence.svg').read_text();svg=svg[svg.index('<svg'):]
        cards.append(f'<section id="{rid}"><h2>{rid}</h2><p><strong>可写：</strong>{html.escape(c["claim_zh"])}</p><p><strong>仍有缺口：</strong>{html.escape(c["gap_zh"])}</p>{svg}<p><a href="{rid}_evidence.pdf">PDF</a> · <a href="{rid}_evidence.svg">SVG</a></p></section>')
    overview=(out/'overview.svg').read_text();overview=overview[overview.index('<svg'):]
    page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>FOODIE 三候选统一证据图</title><style>body{font:16px/1.7 system-ui,sans-serif;color:#243342;max-width:1250px;margin:40px auto;padding:0 24px}h1,h2{line-height:1.3}section{border-top:1px solid #dce2e8;margin-top:36px;padding-top:24px}svg{width:100%;height:auto}a{color:#2066a8}aside{background:#f3f6f8;padding:18px;border-radius:8px}details{margin:20px 0}pre{white-space:pre-wrap;font:inherit}.caption{font-size:14px}</style><h1>三个 FOODIE 候选的统一证据图</h1><p>原始结果、PIP 和 QC 保留。18/18 任务、1,692 次编辑预测；这是模型内机制证据，不是新实验或完整因果链验证。</p><aside>绿色标注实测／已有外部证据，蓝色标注模型解释，棕色标注遗传统计与 QC。所有范围线均为三个输入窗口的最小值–最大值，不是置信区间。衰减比例衡量预测等位基因差异，不是基因表达量下降比例。</aside><p><a href="three_cases_evidence.pdf">下载三页 PDF</a> · <a href="figure_source_data.tsv">绘图数据</a> · <a href="claims_and_gaps.tsv">结论与缺口表</a> · <a href="original_evidence_preserved.tsv">原始证据与 QC</a></p>'''+overview+''.join(cards)+f'<section><h2>English figure legend</h2><p class="caption">{html.escape(caption)}</p></section><section><h2>共同不能写的结论</h2><ul><li>已经确定唯一 TF、唯一靶基因或完整 TF–footprint–Gene–trait 因果链。</li><li>把模型多个端点视为独立实验，或把输入位移范围视为统计置信区间。</li><li>声称 motif 编辑修复 ALT、表达下降相同比例，或已经通过背景校准的显著性检验。</li><li>用新的 AI 结果清除历史遗传 QC、MCV 失败或跨组织证据缺口。</li></ul></section></html>'
    (out/'index.html').write_text(page)
    print(json.dumps(dict(output=str(out),case_figures=3,overview=1,original_columns_preserved=len(evidence.columns))))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.repo,a.out)
