"""Render small collected diagnostics; no bulk data copied to the workstation."""
import json
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/expanded_region_background_20261110';S=OUT/'summary'
seed=json.loads((S/'SEED_VALIDATION.json').read_text())
ann=json.loads((S/'ANNOTATION_COMPLETE.json').read_text())
val=json.loads((S/'VALIDATION.json').read_text())
ready=pd.read_csv(S/'matching_readiness.tsv',sep='\t')
old=pd.read_csv(S/'previous_frozen_matching_readiness.tsv',sep='\t')
bal=pd.read_csv(S/'balance_and_AI_missingness.tsv',sep='\t')
ld=pd.read_csv(S/'LD_weight_diagnostics.tsv',sep='\t')
loo=pd.read_csv(S/'leave_chromosome_balance.tsv',sep='\t')
strict=pd.read_csv(OUT/'strict_ld_summary/matching_readiness.tsv',sep='\t')
strict_ld=pd.read_csv(OUT/'strict_ld_summary/LD_weight_diagnostics.tsv',sep='\t')
case_controls=pd.read_csv(S/'three_case_control_bottlenecks.tsv',sep='\t')


def md(df):
    def f(v):
        if pd.isna(v):return 'NA'
        return f'{v:.4g}' if isinstance(v,float) else str(v).replace('|','/')
    return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(f(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))


cols=['domain','total_FP','retained_FP','unique_controls','retained_fraction','max_abs_SMD','diagnostic_gate_pass']
comparison=pd.concat([old.assign(domain='frozen_previous_'+old.domain)[cols],ready[cols],
    strict.assign(domain='strict_LD_'+strict.domain)[cols]],ignore_index=True)
comparison.to_csv(OUT/'background_comparison.tsv',sep='\t',index=False)
features=['log_MAF','GC_501','log_DNase','log_TSS','log_association']
ls=loo.groupby('domain').agg(max_abs_SMD=('SMD',lambda s:s.abs().max()),min_remaining_targets=('remaining_targets','min')).reset_index()
parts=['# 同一批合格区域的可及SNP背景扩展',
'''## 实际结论

**扩大背景补足了部分对照，但没有使整个目标集合达到预设匹配资格。**

严格排除传递LD连通组依赖，并要求每个目标的3个对照来自不同连通组后：全部背景覆盖 **81/142（57.0%）**，相同协变量与LD规则的CS背景为46/142；既有AI缓存分支覆盖 **56/115（48.7%）**，相应CS分支为30/115。原冻结结果49/142、34/115继续单列。

严格扩展分支的五项匹配协变量最大|SMD|分别为 **0.115、0.111**，均来自DNase信号；目标覆盖仍不足80%，且|SMD|略高于0.1。没有通过预设诊断门槛，不把略高于阈值四舍五入成通过。

原扩展匹配各有1对同传递连通组匹配；严格敏感性分支已消除，覆盖数量没有减少。现有统计支持“扩大合格区域背景有效改善供给与平衡”，尚不支持对全部目标进行校准检验或宣称准确率提升。

三个主案例rs10133795、rs144204502、rs187500777在现行联合条件下均为0个合格对照。这是匹配校准的缺口，原遗传QC和各自的机制证据保持不变。
''',
f'''2026-11-10。本轮保留原结果与QC，只扩大背景并读取已有AI缓存，没有新增模型预测、fine-mapping重跑或湿实验。

## 扩展规模与资格

- 冻结原比较实际涉及的 **{seed['frozen_trait_region_n']}个性状–区域记录**，覆盖相同14性状；没有引入新区域。
- 找到 **{seed['eligible_member_n']:,}条合格遗传测量记录**、**{seed['all_accessible_unique_n']:,}个唯一可及SNV**。每条有实际FINEMAP PIP并通过原逐变异基础筛查；未设置低PIP筛选阈值，未知PIP不填0。
- 固定原来的 **142个FOODIE目标**。非FOODIE对照池由3,500增至 **{seed['nonFP_control_pool_n']:,}**，新增 **{seed['new_nonFP_n']:,}** 个。另有 **{seed['additional_FP_excluded_from_controls']:,}** 个FOODIE SNP作为单独记录保留，未混入非FOODIE对照。
- 所有原可信集PIP按性状、区域、变异键逐项核验不变；原始QC列和GCTB记录保留在逐成员表中，背景资格不使用GCTB PIP代填。
- “合格区域”仍指原artifact完整性及kmax10饱和筛查通过，不是所有区域独立搜索、LD一致性均已验证。原科学QC待核查标记继续有效。

## 一致注释与可比性

使用原冻结DNase峰并集、相同的101/501 bp GC与定量DNase窗口、GENCODE v49 TSS，以及全部发布的K562 DNase-only rE2G直接SNP重叠规则。LD参考MAF覆盖 **{ann['LD_MAF_measured']:,}/{ann['variants']:,}**，已有全基因组LD分组覆盖 **{ann['LD_units_measured']:,}/{ann['variants']:,}**；缺失仍为NA，不能进入要求完整协变量的匹配。

为公平比较，新的CS敏感性分支与扩展分支使用同一批区域测量聚合的GWAS强度、同一套区域anchor排除代理、同一CS域估计的距离尺度。原先49/142和34/115的冻结结果独立保留，未覆盖。

区域anchor并集是保守的排除代理，并不是新计算的逐SNP–anchor LD；同时保留已有全基因组r²=0.1单元及同染色体1 Mb距离排除。用标签连通组检查更广的依赖，不能将其等同于严格独立位点。

## AI缓存范围

只读取原来的五个冻结缓存来源，检查manifest哈希、模型检查点、1 Mb正向上下文、501 bp端点和分数算术。原3,642个变异的已有AI覆盖及数值均核验一致。扩展对照中有 **{val['expanded_AI_controls']:,}** 个已有相同ATAC/DNase分数；其余保留未覆盖。缓存原有GWAS/MAF选择偏差仍存在。

## 固定条件匹配结果

沿用原替换类型与启动子标记精确匹配，五项协变量caliper、每目标3个不同GW LD单元对照、单SNP最多复用5次、≥80%目标保留和最大|SMD|≤0.1的诊断门槛。没有依据新结果放宽阈值，也没有用AI效应或PIP高低选择对照。门槛是可行性诊断，不是因果QC或校准显著性。
''',md(comparison),
'## 匹配后协变量平衡\n\n'+md(bal[bal.comparison.str.endswith('_matched')&bal.feature.isin(features)][['comparison','feature','SMD']]),
'## LD权重与留出染色体\n\n'+md(ld),md(ls),
'## 严格传递LD敏感性\n\n原匹配不覆盖；下表为额外排除共享联合连通组、并要求3个对照的连通组各异的分支。连通组来自已有标签，仍不是新测量的成对LD。\n\n'+md(strict_ld),
'''## 三个案例的对照缺口诊断

只删除一个条件、其余保持不变的计数如下；没有实际放宽匹配，也没有用新对照检验AI效应。各限制之间可能有交互，不能把增加数相加。

- rs10133795：不限制DNase差值时出现18个不同连通组对照；不限制替换类型时出现8个。该案例尤其受可及性强度与替换类型联合限制。
- rs144204502：不限制关联强度时出现35个组，不限制MAF时出现4个。
- rs187500777：不限制关联强度时出现21个组，不限制MAF时出现9个。
- 放松LD或距离排除并未为这三个案例增加对照。不能以提高复用上限解决零个合格对照的问题。

完整计数见three_case_control_bottlenecks.tsv。关联强度是否应匹配，需要由下一步要回答的科学问题决定：若比较相似遗传支持下的FOODIE增量，应保留；若只研究同细胞TF序列扰动背景，则属于另一零假设，必须新建独立分析并说明差异，不能借改变背景挽救当前检验。
''',
'''## 结论边界

扩容能否用于下一步，需同时看目标覆盖、残余协变量差异、对照重复使用、LD集中程度与留出敏感性。即使主门槛通过，也只支持限定域内继续做组件信息增量分析，不证明模型准确率提高、背景完全可交换或非FOODIE变异是真阴性。

原三个代表案例的PIP、QC、竞争TF/靶基因解释不因本轮背景改变。新增FOODIE SNP没有自动升级为实验或主文候选。

## 复现与文件

HPC：`/__vartfbridge__/work/varTFBridge/expanded_region_background_20261110/`。
`traits_v2/`保留逐性状遗传记录与排除账本；`evidence/`保存全部成员、统一注释、额外FOODIE记录、缓存AI、匹配对和LD权重；本地仅保留摘要、收据和图。

首轮prepare任务因FOODIE表含footprint_id首列而按位置读取错误，在读取注释阶段失败；prepare_v2改用明确列名并写入独立目录，初次日志完整保留。未修改任何历史分析。
''']
(OUT/'review_zh.md').write_text('\n\n'.join(parts)+'\n')
fig,axes=plt.subplots(1,2,figsize=(10,4.4))
for i,(cache,title) in enumerate([(False,'All measured backgrounds'),(True,'Existing AI cache subset')]):
    frozen=old[old.domain.eq('common_cached_AI' if cache else 'all_DNase_SNV')].iloc[0]
    suffix='_cached' if cache else ''
    rows=[frozen,strict[strict.domain.eq('CS_paired'+suffix)].iloc[0],strict[strict.domain.eq('expanded'+suffix)].iloc[0]]
    ax=axes[i];tot=rows[0].total_FP
    ax.bar(range(3),[r.retained_FP for r in rows],color=['#94a3b8','#60a5fa','#2563eb'])
    for j,r in enumerate(rows):ax.text(j,r.retained_FP+2,f'{r.retained_FP}/{r.total_FP}\nSMD {r.max_abs_SMD:.3f}',ha='center',fontsize=9)
    ax.axhline(.8*tot,color='#b91c1c',linestyle='--',linewidth=1)
    ax.set_ylim(0,tot*1.17);ax.set_xticks(range(3),['Frozen CS','Strict LD\npaired CS','Strict LD\nexpanded']);ax.set_title(title);ax.set_ylabel('FOODIE targets with 3 controls')
fig.tight_layout();fig.savefig(OUT/'expanded_matching.png',dpi=170);fig.savefig(OUT/'expanded_matching.pdf')
