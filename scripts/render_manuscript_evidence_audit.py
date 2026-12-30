#!/usr/bin/env python3
"""Render bounded manuscript evidence and current search status; no inferred completion."""
import argparse
import csv
import datetime
import html
import json
from pathlib import Path


def table(headers, records):
    return '<div class="scroll"><table><thead><tr>' + ''.join('<th>'+html.escape(h)+'</th>' for h in headers) + '</tr></thead><tbody>' + ''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in r)+'</tr>' for r in records) + '</tbody></table></div>'


def render(root):
    stats = json.loads((root/'master_validation.json').read_text())
    original = json.loads((root/'original_three_locus_audit.json').read_text())
    current = json.loads((root/'stability_comparison.json').read_text())
    ledger = list(csv.DictReader((root/'literature_edge_ledger.tsv').open(), delimiter='\t'))
    timestamp = datetime.datetime.now(datetime.timezone.utc).isoformat()
    summaries = []
    for old in original:
        new = next(r for r in current if r['rsid']==old['rsid'])
        values = [r['posterior_at_cap'] for r in new['runs'] if r['cap']==10]
        summaries.append(dict(rsid=old['rsid'], trait=old['trait'],
            original_finemap_pip=old['finemap_target_pip'],
            original_gctb_pip=old['original_qc']['gctb_PIP'],
            existing_susie_pip=old['susie_target_pip'],
            finished_searches=new['finished_runs'], expected_searches=6,
            new_pip_min=new['target_pip_min'], new_pip_max=new['target_pip_max'],
            max_new_P_k10=max(values) if values else '',
            all_scheduled_searches_complete=new['run_set_complete'],
            gctb_global_warning=old['original_qc']['gctb_global_rhat_flags'],
            allele_frequency_difference=old['af_absolute_difference'],
            complete_LD_GWAS_validation=False))
    with (root/'genetic_stability_summary.tsv').open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(summaries[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(summaries)
    complete=sum(r['finished_searches'] for r in summaries)
    status='18次搜索全部完成；仍需按诊断解释科学有效性' if complete==18 else f'已完成 {complete}/18 次搜索，结果为阶段快照'
    md=f'''# 论文证据总表、遗传稳定性与文献账本

更新时间（UTC）：{timestamp}

## 完成范围

统一证据覆盖 {stats['unique_variants']} 个变异、{stats['candidate_cells']} 个变异–细胞组合、{stats['genetic_rows']} 条性状记录与 {stats['chains']} 条原候选链。14性状和三细胞范围保持不变；K562范围审查为373符合、66待核查、23排除。完整表在HPC，本地只保留六个位点的小表。既有PIP、QC、网络与实验方案未覆盖；新增搜索诊断独立回填，不平均或代填PIP。

{status}。三个区域各比较kmax=10/20、各3个新进程；相较原拟合，搜索停止规则加严。版本说明已更正：新旧运行日志均报告v1.4.1，当前二进制帮助页报告v1.4.2；这是标识不一致，不能据此认定更换了软件版本，原二进制校验和仍未确立。程序未暴露受控随机种子接口，重复进程不冒充可追溯的独立种子。

## 重要解释

- 现有SuSiE支持rs4332427和rs144204502各自的单变异可信集；rs10133795的SuSiE PIP约0.869，可信集含4个变异。SuSiE与FINEMAP使用相同GWAS/LD，不能当作独立数据复制。
- 目标PIP接近1不解除区域因果数上限和搜索不稳定警告。新搜索的后验因果数及模型条件可信集必须与PIP一起看。
- 三个目标GWAS与LD等位基因方向一致，频率差较小；这仅核查目标频率，不是完整的LD–GWAS兼容性证明。原SuSiE的RSS诊断仍标pending_large_locus。
- rs10133795继续保留MRV全局GCTB NumSnp2 Rhat=1.5312警告。全部原QC字段保持不变，不能将候选稳定性改写为全局模型收敛。
- rs4332427和rs10133795的原参考网络标记与后续等位基因motif扩展链属于不同层；总表分别保留，不把原network_variant=False当作不存在任何候选链。

## 文献逐环节核查

已建立6个位点、33条证据记录，区分身份、SNP→TF、TF→CRE、CRE→gene、gene→trait及框架对应情况。

- **rs187500777–HK1**：2009年研究分别测试-193G、-373C及双突变；单独-193G的reporter活性为WT的8%。EMSA/supershift支持c-Jun相关结合变化，普通ChIP支持区域占据。疾病病例含另一编码/剪接等位基因，不能把临床表型全部归于这个启动子SNP。见[原文Figures 1–4](https://haematologica.org/article/view/5341)。
- **rs57565032**：重新核对[Sadowski补充Figure S16](https://link.springer.com/article/10.1186/s13059-019-1728-x)后确认表达面板是**ULK1**，不是EP400。当前冻结K562网络只有EP400候选连接，且TF身份与文献CTCF不完全一致，应作为部分对应/不一致案例。补充图中的基因型表达关系不是单碱基编辑证据，亦不能概括为线性等位剂量效应。
- **rs73900579**：Thomas研究支持R1RE18/RUNX1调控区域及关联/计算解释；邻近R1RE21的其他SNP实验不能移用。见[原文3.4/3.6节](https://pmc.ncbi.nlm.nih.gov/articles/PMC8395016/)。
- **三个新候选**：本轮有界检索未核实同SNP完整机制实验。rs144204502的E2F–TK1启动子背景研究和其他性状统计文献另列，不作为该SNP结合已验证证据。不据此声称首次发现。

## 文件与使用方式

- `genetic_stability_summary.tsv`：三个代表性状的阶段摘要。
- `stability_comparison.json`：每次搜索、模型条件可信集、PIP差异及局限。
- `six_case_all_trait_evidence_with_audit.tsv`：六个位点的全部已收录性状证据，新旧字段并列。
- `six_case_candidate_summary.tsv`：FOODIE、motif/TF、竞争基因与AI覆盖。
- `literature_edge_ledger.tsv`：逐环节来源、实验背景、原文位置和解释边界。
- `master_validation.json`及`independent_table_validation.json`：分母、来源SHA256和原数值逐项核对。

首次运行因FINEMAP不接受master表CRLF行尾未进入搜索，失败日志保留；已修正为LF并在runs_v2重提。原科研输出未改动。新结果不自动覆盖现有论文版本或候选优先级。
'''
    (root/'result_review.md').write_text(md)
    main_table=table(['位点 / 性状','原FINEMAP / GCTB','现有SuSiE','新搜索完成','新PIP范围','新k=10边界后验最大值'],[
        [r['rsid']+' / '+r['trait'],str(r['original_finemap_pip'])+' / '+r['original_gctb_pip'],r['existing_susie_pip'],str(r['finished_searches'])+'/6',str(r['new_pip_min'])+'–'+str(r['new_pip_max']),r['max_new_P_k10']] for r in summaries])
    ledger_table=table(['位点','证据环节','文献等级','观察','原文位置','限制'],[[r['rsid'],r['edge'],r['literature_status'],r['observation'],r['source_locator'],r['limitation']] for r in ledger])
    page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>论文证据审查</title><style>body{font:16px/1.7 system-ui,sans-serif;color:#18312f;background:#f5f7f6;margin:0}main{max-width:1200px;margin:auto;padding:32px}h1{font-size:32px}h2{margin-top:36px}a{color:#087b70}.box{padding:18px;background:#fff3db;border-left:5px solid #c68b25}table{border-collapse:collapse;background:white;width:100%;font-size:14px}td,th{text-align:left;border-bottom:1px solid #dce4e2;padding:10px;vertical-align:top}th{background:#e1eeea}.scroll{overflow:auto}pre{white-space:pre-wrap;font:inherit;background:white;padding:22px}small{color:#506a64}</style><main><h1>论文证据总表与稳定性审查</h1>'''
    page+=f'<small>UTC {html.escape(timestamp)}</small><p class="box">{html.escape(status)}。高PIP不等于整个区域稳定；原QC与新诊断分别保存。</p>'
    page+='<p><a href="result_review.md">中文报告</a> · <a href="genetic_stability_summary.tsv">遗传稳定性摘要</a> · <a href="six_case_all_trait_evidence_with_audit.tsv">六位点性状总表</a> · <a href="literature_edge_ledger.tsv">逐环节文献账本</a></p>'
    page+='<h2>三个主图候选</h2>'+main_table+'<h2>审查说明</h2><pre>'+html.escape(md)+'</pre><h2>文献证据账本</h2>'+ledger_table+'</main></html>'
    (root/'index.html').write_text(page)
    print(status)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',required=True,type=Path)
    render(parser.parse_args().root)
