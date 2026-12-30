"""Join the local small exports. One row is always tied to its original fit and cell."""
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

root = Path(__file__).resolve().parents[2]
out = root / 'reports' / 'foodie24_ld_competitors_20261120'


def read(name):
    opener = gzip.open if name.endswith('.gz') else open
    with opener(out / name, 'rt') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def save(name, rows):
    with (out / name).open('x') as f:
        w = csv.DictWriter(f, rows[0], delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def labels(rows):
    return ';'.join(sorted({r['rsid'] for r in rows}))


ann = {(a['key'], a['cell']): a for a in read('annotation.tsv')}
search = {r['i']: r for r in read('search_qc.tsv')}
span = {(r['key'],r['cell']):r for r in read('indel_span.tsv')}
members = defaultdict(list)
joined = []
for r in read('members.tsv.gz'):
    k = (r['key'], r['cell'])
    extra = span.get(k, {})
    row = {**r, **ann[k], 'indel_span_FP':extra.get('span_FP',''),
           'indel_span_ChIP_targets':extra.get('span_ChIP_targets','')}
    joined.append(row)
    members[r['i']].append(row)
save('comparison.tsv', joined)

fits = []
index = defaultdict(list)
for q in json.loads((out / 'fit_qc.json').read_text()):
    i = q['i']
    rows = members[i]
    target = next(r for r in rows if r['rsid'] == r['candidate'])
    assert target['raw_FP']=='True' and int(target['chip_n'])>0 and target['motif_assessed']=='True'
    assert not any(target[k] for k in ['raw_motif_TFs','boundary_motif_TFs','CDS_genes'])
    peers = [r for r in rows if r['target_comparison']=='True' and r is not target]
    fm = max(peers,key=lambda r:float(r['FINEMAP_PIP']),default={})
    su = max((r for r in peers if r['SuSiE_PIP']),key=lambda r:float(r['SuSiE_PIP']),default={})
    f = {k:q[k] for k in ['i','rsid','trait','cell','panels','locus_id','lead','anchor_r2','region_scope','MAP_k',
                           'target_MAP_CS_n','target_SuSiE_CS_n','target_other_proxies','lead_other_proxies',
                           'susie_status','frozen_candidate_qc','frozen_audit_usable','prior_qc','shared_gene','ld']}
    f.update(FINEMAP_PIP=target['FINEMAP_PIP'],SuSiE_PIP=target['SuSiE_PIP'],
             target_CS_sensitivity_across_reported_k=json.dumps({k:len(v) for k,v in q['alt_target_sets'].items()}),
             other_target_signal_variants=len(peers),other_target_signal_FP=labels(r for r in peers if r['raw_FP']=='True' or r['indel_span_FP']),
             other_target_signal_FP_strict_motif=labels(r for r in peers if r['raw_motif_TFs']),
             other_target_signal_CDS_anchor=labels(r for r in peers if r['CDS_genes']),
             highest_FINEMAP_peer=fm.get('rsid',''),highest_peer_FINEMAP_PIP=fm.get('FINEMAP_PIP',''),
             highest_SuSiE_peer=su.get('rsid',''),highest_peer_SuSiE_PIP=su.get('SuSiE_PIP',''),
             lead_only_variants=sum(r['target_comparison']=='False' for r in rows),
             direct_rE2G=target['direct_genes'],UTR=target['UTR_genes'],chip_targets_n=target['chip_n'],
             FINEMAP_converged=search[i]['converged'],k_max=search[i]['k_max'],cap_mass=search[i]['cap_mass'],
             diagnostics=json.dumps(q['diagnostics'],sort_keys=True))
    fits.append(f)
    index[q['rsid']].append(f)
save('fit_summary.tsv',fits)

# Choose a single declared representative fit for each candidate, keeping all other fits accessible.
choices = [
 (0,'主文：红系代表','RDW 两法单成员；高 LD 代理 PIP 很低。早期较宽松的 GATA 证据保留，靶基因未定。'),
 (3,'主文：跨细胞对照','淋巴细胞计数及比例均为两法单成员，区域内无高 LD 代理；NINJ2 有两路基因线索，B4GALNT3 竞争。'),
 (38,'主文：功能竞争对照','rs4783186 与目标均在七成员可信集；两者均有 footprint，代理有 KLF16/9 motif 和 KLF16 ChIP。'),
 (7,'补充：多性状与 UTR','血红蛋白信号集中。血小板计数的 BOLT 与 REGENIE 结果有差异；保留 UTR、FCHO2 和 ZNF366。'),
 (36,'补充：HepG2 基因竞争','白蛋白两法三成员；CEP95、DDX5 均有基因线索，并有 DDX5 UTR 解释。'),
 (1,'补充：定位集中','PDW 两法单成员；K562 代理细胞，多个 rE2G 靶点。'),
 (2,'补充：定位集中','单核细胞计数两法单成员；ATF7 为 CRE 链接靶点，尚缺同表型联合基因证据。'),
 (4,'补充：定位集中','血小板计数双法单成员；有 GP1BB 链接，同时保留重叠转录本 UTR。'),
 (5,'补充：跨性状差异','网织红细胞体积两法支持；MCV 的 SuSiE PIP 极低，SCO2 的同表型外部线索见 MCV 行。'),
 (12,'补充：定位集中','IGF-1 两法单成员，HepG2 无直接 rE2G 靶点。'),
 (13,'补充：定位集中','白蛋白两法单成员；总蛋白亦获支持。HepG2 无直接 rE2G 靶点。'),
 (27,'补充：定位集中','白细胞计数两法单成员；NUP88/RPAIN 和 RPAIN UTR 均需保留。'),
 (28,'补充：多成员','MPV 的两成员中优先于 rs7912035，但血小板压积分支接近共享，KLF6 为靶基因线索。'),
 (32,'补充：多成员','AST 两法三成员；MCL1 既是 CRE 链接靶点，也存在 UTR 解释。'),
 (30,'暂缓主文','高荧光网织红细胞比例缺 SuSiE。rs533217053 位于另一个区域信号；保留搜索与 LD 复核标记。'),
 (33,'暂缓主文','RDW 有 CSNK1G2 联合线索，缺 SuSiE，FINEMAP 四成员且已有遗留 QC。'),
 (24,'暂缓主文','尿酸的两法严重分歧，k=10 上限后验 0.374，另有 RBM8A UTR 解释。'),
 (34,'暂缓主文','血小板压积两法严重分歧，另有 LYL1 UTR 解释。'),
 (37,'暂缓主文','IGF-1 可信集较宽，两法 PIP 差异大，无直接 HepG2 链接。'),
 (39,'暂缓主文','rs149290349 与 ZFP36L2 编码区重叠且有相当 PIP，另有目标自身 UTR 解释。'),
 (40,'暂缓主文','嗜酸性粒细胞计数及比例与 rs77962418 共享信号。'),
 (45,'暂缓主文','单核细胞计数可信集较宽，k=10 上限后验 0.381。'),
 (46,'暂缓主文','MPV 有 rs10898811 竞争，保留 NUMA1 UTR 和 IL18BP 链接。'),
 (47,'暂缓主文','AST 两成员 PIP 几乎均分，多个 HepG2 靶点。')]
rows=[]
for i,tier,note in choices:
    f=fits[i]
    assert str(i)==f['i']
    group=index[f['rsid']]
    rows.append(dict(rsid=f['rsid'],placement=tier,rationale=note,cell=f['cell'],example_trait=f['trait'],
                     example_panel=f['panels'],example_fit_id=i,example_FINEMAP_PIP=f['FINEMAP_PIP'],
                     example_SuSiE_PIP=f['SuSiE_PIP'],example_FINEMAP_CS_n=f['target_MAP_CS_n'],
                     example_SuSiE_CS_n=f['target_SuSiE_CS_n'],example_other_proxies=f['target_other_proxies'],
                     example_highest_FINEMAP_peer=f['highest_FINEMAP_peer'],example_peer_PIP=f['highest_peer_FINEMAP_PIP'],
                     example_chip_targets_n=f['chip_targets_n'],example_direct_genes=f['direct_rE2G'],
                     example_shared_gene=f['shared_gene'],example_UTR=f['UTR'],fits=len(group),
                     trait_list=';'.join(sorted({x['trait'] for x in group})),
                     fits_missing_SuSiE=';'.join(x['i'] for x in group if x['susie_status']!='converged'),
                     fits_with_inherited_review=';'.join(x['i'] for x in group if x['frozen_candidate_qc'])))
assert len({r['rsid'] for r in rows})==len(index)==len(rows)==24 and len(fits)==48
save('candidate_summary.tsv',rows)
