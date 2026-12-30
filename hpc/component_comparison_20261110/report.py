"""Build a small Chinese report from collected diagnostics."""
import json
from pathlib import Path

import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/component_comparison_20261110'
S=OUT/'summary'
v=json.loads((S/'VALIDATION.json').read_text())
coverage=pd.read_csv(S/'covariate_coverage.tsv',sep='\t')
domain=pd.read_csv(S/'domain_summary.tsv',sep='\t')
balance=pd.read_csv(S/'balance_and_AI_missingness.tsv',sep='\t')
ready=pd.read_csv(S/'matching_readiness.tsv',sep='\t')
ld=pd.read_csv(S/'LD_weight_diagnostics.tsv',sep='\t')
loo=pd.read_csv(S/'leave_chromosome_balance.tsv',sep='\t')


def md(df):
    def val(x):
        if pd.isna(x):return 'NA'
        if isinstance(x,float):return f'{x:.4g}'
        return str(x).replace('|','/')
    return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(val(a) for a in row)+' |' for row in df.itertuples(index=False,name=None))


parts=['# FOODIE／非FOODIE候选统一注释与匹配诊断',
'''## 本轮结论

**统一注释已完成；目前的背景仍不适合用来证明FOODIE＋AI提高准确率。**

- 所有3,642个变异均补齐主要匹配协变量，缺对照的主要问题不是此次注释缺失。
- 直接rE2G链接覆盖120/142个FOODIE SNP（84.5%）与1,428/3,500个非FOODIE SNP（40.8%）。这是未调整的覆盖差异，不是功能验证阳性率。两组原始DNase信号、GC、TSS距离差异很大（|SMD|分别1.665、0.817、0.896）。
- 全域仅49/142（34.5%）目标能配齐3个合格对照；共同AI域为34/115（29.6%）。匹配后DNase仍不平衡（|SMD|分别0.244、0.227），均未达到预设诊断门槛。
- 有AI与无AI组的关联强度差异明显，两个FP分组内SMD均约1.44；现有缓存确实具有选择偏差，不能将缺失分数解释为无效应。
- 单SNP实际最高复用3次，未触及预设5次上限；没有匹配对落入联合标签的同一传递LD连通组。因此提高复用上限或放松LD限制不是当前主要解法。留出染色体后的最大|SMD|约0.324/0.319，仍存在平衡不足。

**建议下一轮先评估“多成员可信集”是否限制了强DNase、相似GC和TSS距离的背景供给。**可从同一批通过QC的fine-mapping区域中所有有遗传测量的可及SNV建立独立扩展分支，保持原域作为敏感性分析；需先核对测量/QC覆盖，不能把未测PIP补0。若不扩展，现有结果可以用于描述信息增量，不应强行升级为性能或富集结论。
''',
'''2026-11-10。此次执行用户授权的第1、2步：统一注释、审查AI覆盖偏差和匹配可行性。没有新增AI预测或实验，没有改写原有结果、FINEMAP/GCTB PIP或QC。主任务及依赖任务状态另见collection.json。

## 分析域与数据来源

起点为14性状基础QC通过的多成员可信集，进一步限制到冻结K562 DNase峰并集内的SNV。142个FOODIE SNP、3,500个非FOODIE SNP，共3,642个唯一变异和7,023条性状/可信集成员记录。该集合不代表全基因组所有变异；非FOODIE不等于功能阴性。基础QC通过也不等于所有区域均通过重复搜索稳定性检查。

- 按标准化hg38 `key=chromosome:position:REF>ALT`连接。AI缓存中的variant_key可能为空，但遗传key完整；缺失AI与缺失PIP均不填零。
- 频率主协变量为原UKB25K EUR背景准备流程实际计算的LD参考MAF。另记录各原fine-mapping区域输入中的GWAS MAF、位置/等位基因一致性和关联强度；不把两种MAF混成一列。
- GC用hg38参考固定101/501 bp窗口重算，逐一核对焦点REF。定量DNase用与冻结峰共享alignment来源的两份read-depth normalized bigWig（ENCFF413AHU、ENCFF936BDN），SHA256与原下载收据一致。完整窗口存在缺失则保留NA，不隐式补零；两重复都可用才计算均值。
- 使用GENCODE v49蛋白编码转录本的最近TSS距离，以及预设±1 kb启动子邻近标记；这是位置注释，不是确定靶基因。
- 两组均直接与发布的K562 DNase-only rE2G ENCFF976OKL全部thresholded链接求交，保留竞争靶基因、CRE类别和原始Score。发布状态、版本和MD5沿用并核验项目缓存元数据；不称为最新发布。无重叠只表示该阈值化发布中无直接链接。
- 保留全部原始LD成员；附加已有全基因组r²=0.1/0.2分组，不重新计算成对LD。

## 覆盖与CRE–Gene链接
''',md(domain),
f'\n实际LD参考MAF覆盖 **{v["LD_MAF_measured"]}/{v["variant_n"]}**；统一获得 **{v["direct_edge_rows"]}** 条直接SNP–CRE–Gene链接行。逐字段缺失率见 `covariate_coverage.tsv`。',
'''\n## AI缺失不是随机对照

共同缓存分支为115个FOODIE和2,498个非FOODIE SNP：同一检查点、正向1 Mb上下文、501 bp ATAC/DNase端点，未使用候选多上下文中的最优分数。主缓存原先按MAF≥1%、任一14性状P≤5×10⁻⁸选取，另有补充来源。这里的GWAS强度仅是该变异已代表的可信集性状/区域中的最大−log10P，并非重建全部14性状的原始AI入选规则。

下表比较各组“有AI分数”与“缺失AI”的差异。SMD是标准化均值差，无p值解释；数值为正表示有分数组均值更高。
''',md(balance[balance.comparison.str.startswith('AI_available')][['comparison','feature','measured_a','measured_b','SMD']]),
'''\n## 固定条件的探索性匹配

匹配在全DNase SNV域和共同缓存AI域分别执行。未使用AI效应大小或GPN分数选择对照，也未根据结果放宽条件。

匹配DNase等特征回答的是“在相似可及性和基因组语境下，FOODIE还能增加什么信息”；它并不衡量FOODIE所包含的全部生物学信息。不能将匹配失败解释为FOODIE本身无价值，也不能把未经调整的可及性差异当作独立性能优势。

- 精确匹配互补链归一后的替换类型，以及蛋白编码TSS±1 kb标记。
- 预设差值上限：log10(LD MAF) 0.3、GC501 0.05、log1p(DNase501) 0.5、log10(1+TSS距离) 0.5、log1p(成员关联强度) 0.5。
- 排除共享可信集anchor LD组、共享全基因组r²=0.1单元，以及同染色体距离≤1 Mb的配对。每个目标选3个不同全基因组LD单元的对照；单对照SNP最多复用5次。
- 对照不足3个的目标不保留。按可用对照数、稳定key排序并确定性选择标准化距离最近对照。
- ≥80%目标保留且五个协变量的最大|SMD|≤0.1只是预设可行性门槛，不等于背景可交换性、独立性或因果QC通过。SMD分母为所比较样本的组内方差均值。
''',md(ready),
'''\n## LD依赖与染色体敏感性

再将所有共享anchor/GW标签的变异构建保守连通组，用于检查传递依赖。Kish ESS在SNP与组权重上分别计算，组权重ESS不等于严格独立样本数。即使单SNP权重受限，也可能存在同一大LD组主导。
''',md(ld),
'''\n留出染色体分析删除任何成员接触该染色体的整套匹配，保持目标和对照总权重对应；不重新匹配。以下汇总最大|SMD|及最少剩余目标，完整结果见leave_chromosome_balance.tsv。
''']
ls=loo.groupby('domain').agg(max_abs_SMD=('SMD',lambda s:s.abs().max()),min_remaining_targets=('remaining_targets','min')).reset_index()
parts.append(md(ls))
bp=pd.read_csv(S/'eligibility_bottlenecks.tsv',sep='\t')
parts.append('''
## 对照不足的条件拆解（诊断，不替换正式匹配）

下表每次只忽略一个条件，计算能找到至少3个不同GW LD单元对照的目标数；没有实际采用放宽后的对照，也没有检验AI结局。不同条件存在交互，不能将增加数相加或解释为独立贡献。

全域基线49个；只忽略DNase或关联强度限制均增至85，忽略替换类型至86、GC至79、TSS距离至77、MAF至76。忽略共享GW LD仅增至50，忽略anchor LD或1 Mb限制仍为49。共同AI域也呈类似模式。没有任何单项删除能达到80%目标保留，说明是背景分布与多条件共同约束，不是一个坏阈值或单SNP复用限制。
''')
parts.append(md(bp[['domain','omitted_condition','targets_with_3_GW_LD','median_control_SNP']]))
parts.append('''
## 结论使用边界与下一步

此次完成了共同注释表及可行性诊断，没有完成框架性能验证或网络遗传富集检验。无论匹配门槛是否满足，都不能把无FOODIE重叠当作功能阴性，更不能将覆盖差异解释为准确率提升。

1. 首先检查保留比例、协变量平衡、LD权重集中程度及留出敏感性；若未满足门槛，仅报告描述性信息增量，并定位限制背景的因素，不为获得显著结果自动放宽匹配。
2. 在共同直接CRE–Gene链接规则下，可以报告链接覆盖、竞争靶点数和缺失模式。原始FOODIE网络chain字段不能用作非FOODIE基线的“无链接”判定。
3. 若继续做组件贡献比较，先固定适用域和所需端点，再决定是否补齐未评分背景。现有缓存子集的结果不能直接外推到全部210候选。
4. 原有三个代表案例继续按各自遗传QC和证据边界报告；本轮诊断不改变其PIP或因果等级。

## 文件与复现

大型注释、逐链接、原始成员和匹配对表保留在HPC：
`/__vartfbridge__/work/varTFBridge/component_comparison_20261110/evidence/`。

主键与来源见HPC_STORAGE.json、summary/SOURCE_MANIFEST.json；完成核验见summary/VALIDATION.json与LD_VALIDATION.json。脚本在hpc/component_comparison_20261110/。既有输入未覆盖，所有原始列保存验证通过。
''')
(OUT/'review_zh.md').write_text('\n\n'.join(parts)+'\n')
