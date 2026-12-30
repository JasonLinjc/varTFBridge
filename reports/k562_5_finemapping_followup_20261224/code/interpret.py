import csv,sys
from pathlib import Path
out=Path(sys.argv[1])
def read(name):
    with (out/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
data=read('five')
def case(task):return next(r for r in data if r['task']==str(task))
def runs(task):return [r for r in read('finemap') if r['task']==str(task)]
def probs(task):return '、'.join(f"{float(r['pip']):.4g}" for r in runs(task) if r['MAC_min']=='probe')
def members(task):return '、'.join(r['size'] if r['member']=='TRUE' else '未入集' for r in runs(task) if r['MAC_min']=='probe')
def susie(task):
    r=case(task)
    if r['su_converged']!='TRUE':return 'SuSiE 未收敛，不计入支持证据。'
    hit=r['su_size']+' 个成员，首位为 '+r['su_lead'] if r['su_member']=='TRUE' else '未入集'
    return f"SuSiE 的 PIP 为 {float(r['su_pip']):.4g}，{hit}。"
rows=[]
def add(task,short,takeaway,evidence,probe):
    rows.append(dict(anchor=case(task)['anchor'],short=short,takeaway=takeaway,evidence=evidence,probe=probe))
add(37,'低 PIP，入集敏感',
    '原全区 Kmax=15 的结果不可用于稳健性判断。目标在 6 次 MAC 过滤中入集 3 次，每次均为 4 成员集合，首位是 rs10739693。',
    '原异常搜索保存的 50,000 个配置中有 36,289 个负 h²、49,980 个标准差非有限，两类重叠。首位配置最小特征值约 1.03×10⁻⁸。24,981 名共同非缺失者中，rs199659049 的 A1 剂量均等于 rs139842836 与 rs77375089 之和，只有 9 人在任一位点非零。三者与目标的最大 |r| 仅约 0.012。',
    '仅移除 rs199659049 后，两次 Kmax=15 均恢复到原 4 成员集合，PIP 分别为 '+probs(37)+'。原配置还存在其他近零方向，不能据此判定唯一原因。')
add(9,'全区搜索敏感',
    '异常的全区 Kmax=10 复跑中，PIP 从 0.2924 降至 2.49×10⁻⁸，且上限后验达到 1。6 次过滤搜索均入集，集合为 17 或 18 个成员，首位均为 rs736820。',
    '异常配置中，最小特征值方向的 5 个主要成员参考 MAC 为 4–8，与目标的最大 |r| 约 0.0074。这 5 个成员同时出现的保存配置概率之和约 0.928。全区绝对条件残差最高的是这 5 个成员中的 rs113159311（−15.29，MAC=8），目标自身为 −1.11。',
    '仅去掉这 5 个成员后，两次 Kmax=10 的 PIP 为 '+probs(9)+'，对应集合大小为 '+members(9)+'。补跑的 SuSiE 中，目标边际 PIP 为 0.774，主要来自 L7。该分量在纯度筛选前的 95% 集合有 234 个成员，27,261 对中 24,521 对的 |r| 低于 0.5，最终未入集。原始全区的搜索分歧仍须披露。')
add(13,'FINEMAP 四成员稳定',
    '6 次 MAC 过滤和 2 次定点对照中与原 FINEMAP 的 4 个成员完全一致，目标始终排第一。可保留集合和首位排序证据，单点 PIP 应报告范围。新补的 SuSiE 集合保留这 4 个成员并多出 rs744385，最低 |r| 为 0.878，目标仍为首位。',
    '原始与同上限复跑的首位配置中，rs112832462 和 rs57586121 的 |r| 约为 0.944，两者与目标的最大 |r| 约为 0.0041。该对的参考 MAC 为 293 和 327，两个过滤阈值都会保留。',
    '仅移除这对变异后，两次 Kmax=10 的 PIP 为 '+probs(13)+'。与历史全区 PIP 0.527–0.702 一起看，最高概率不能代表所有设置。')
add(6,'单点强，区域不稳',
    '这处 21 bp 缺失在全部原始搜索和 MAC 过滤搜索中都单独成集。6 次 MAC 过滤中有 5 次触发上限警戒。RSparsePro 自适应未入集，两个固定分支均入集。',
    '复跑首位配置中，rs8014409 的 A1 剂量近似等于 rs45542836 与 rs112017048 的剂量之和，24,985 名完整样本中仅 5 人不满足。原始首位配置中另一个三元组有 39/24,958 例不满足。两个组合都由参考 MAC 高于 50 的变异构成。',
    '只去掉两个近似和项 rs8014409、rs10140036 后，两次 Kmax=10 的 PIP 为 '+probs(6)+'，对应集合大小为 '+members(6)+'。两次的模态 k 均降至 5，上限后验均报告为 0。这些对照不能解除原有 LD 模型依赖标记。')
add(30,'弱且依赖筛选',
    '原全区的 101 成员集合纳入目标，两次全区复跑均未纳入。MAC≥20 时 0/4 入集，MAC≥50 时 2/2 入集且各有 100 个成员。所有 FINEMAP PIP 都低于 0.05。',
    'MAC≥20 的两次 Kmax=10 搜索中，与原集合最相似的集合仍共享 98 个成员，却均未保留目标。集合整体相似不保证目标仍是成员。',
    '三个全区首位配置的最小特征值均高于 0.28，未见类似的近奇异组合，因此只做 MAC 与搜索敏感性检查。保留原始筛选记录，避免作为定位稳健的案例。')
with (out/'interpretation.tsv').open('x') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
rss=read('rss'); fits=read('finemap'); su=read('susie')
assert all(x['reported_convergence']=='TRUE' for x in fits)
assert [(x['task'],x['run']) for x in fits if x['status']=='unusable']==[('37','higher')]
assert all(x['converged']=='TRUE' for x in su)
assert all(x['negative']=='0' for x in rss)
brief=['# 五个异常位点的精细定位复核','',
    '[离线浏览逐次结果](results/index.html) · [五位点简表](results/five.tsv) · [44 条保留原列的复核表](results/audited_S2_followup.tsv) · [方法、阈值和字段解释](METHODS.md)','',
    '2026-12-24 · K562 FOODIE260818 · GRCh38 · UKB REGENIE · UKB Random25K EUR GEL LD，24,986 名非亲缘个体','',
    '**建议保留原始分层。** rs533217053 的单点统计支持最强，但区域模型仍有上限警戒。rs112624009 的 FINEMAP 四成员集合和首位排序可保留。rs731499 的全区搜索和跨方法集合证据存在分歧，rs28605390 与 rs2281479 不宜用作稳定的单点案例。','',
    '## 过滤后的定位表现','',
    '| 变异 · 性状 | MAC≥20 PIP | MAC≥50 PIP | 入集 | 上限警戒 | 全区 SuSiE PIP | SuSiE 95% 集合 |',
    '|---|---:|---:|---:|---:|---:|---|']
for note in rows:
    r=next(x for x in data if x['anchor']==note['anchor'])
    size='未入集'
    if r['su_member']=='TRUE':size=r['su_size']+' 个成员'
    brief.append(f"| {r['anchor']} · {r['trait']} | {r['MAC20']} | {r['MAC50']} | {r['filtered_CS']}/6 | {r['filtered_cap']}/6 | {float(r['su_pip']):.5g} | {size} |")
brief.extend(['','MAC 为参考面板中的次要等位基因计数。两档分别有 4 次和 2 次 FINEMAP 搜索，覆盖 Kmax=10 和 15。入集按模态 k 的 95% 条件可信集统计，上限后验 ≥0.05 触发警戒。表中次数不含全区原始搜索或探索性定点对照。SuSiE 使用完整区域，本轮补跑 RBC 和 RBCDW，其他三处沿用归档。以上均为同源数据的敏感性分析。','',
'## 逐个判断',''])
for note in rows:
    r=next(x for x in data if x['anchor']==note['anchor'])
    j=r['task']
    brief.extend([f"### {r['anchor']} · {r['trait']}　{note['short']}",'',
                  note['takeaway']+susie(j),'',note['evidence'],'',note['probe'],'',
                  '过滤搜索间，在共同变异中变化最大的是 '+r['filtered_worst']+'，最大 PIP 差为 '+f"{float(r['filtered_max_delta']):.6f}。该量反映区域变化。",''])
brief+=['## 结果能支持到哪一步','',
        f"共核查 [53 次 FINEMAP 搜索](results/finemap.tsv)，包括原始 15 次、两档过滤的 30 次和 [8 次探索性定点移除](code/probe.md)。按事先设定的标准，原始 IRF 的 Kmax=15 不能用于稳健性判断。其数值仍保留在表中。模型报告收敛与通过科学 QC 分开记录。",'',
        f"[5 个全区的 RSS 诊断](results/rss.tsv)给出的 s 范围为 {min(float(r['s']) for r in rss):.4f}–{max(float(r['s']) for r in rss):.4f}，五个目标中最大的绝对条件残差为 {max(abs(float(r['target_resid'])) for r in rss):.3f}。与上轮三个固定 s 的 Cholesky 计算相比，目标残差最大差值为 {max(float(r['max_delta_cholesky']) for r in rss):.2g}。区域其余变异中仍存在绝对残差 ≥5 的记录。",'',
        'RSparsePro 自适应与固定分支、GCTB PIP 及全局警告保留在[简表](results/five.tsv)。未合并不同方法的概率，未将缺失计作零。本轮没有更换独立 LD 参考或 GWAS 队列，也没有评估调控机制。保留冻结 S2 的原始记录与分层，未修改主稿或图。','',
        '## 复核入口','','- [RBC 效应分量](receipts/RBC_effects.tsv) · [RBC 集合纯度复核](receipts/RBC_purity.json)',
        '- [集合成员与代理](results/members.tsv) · [原始集合重叠](results/matching.tsv) · [分 k 条件集合](results/per_k.tsv) · [SuSiE 诊断](results/susie.tsv)',
        '- [分组摘要](results/groups.tsv) · [逐对比较](results/pairs.tsv) · [原生基因型核验](results/joint_ld.tsv) · [前五配置诊断](results/top5.tsv)',
        '- [输入哈希](results/inputs.tsv) · [作业回执](jobs.tsv) · [结果核验](collection_receipt.json) · [复建说明](REBUILD.md) · [校验清单](SHA256SUMS.txt)','']
with (out.parent/'README.md').open('x') as f:f.write('\n'.join(brief))
