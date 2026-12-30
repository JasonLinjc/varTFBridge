"""Create readable, filterable review and the audit disposition columns."""

import csv, json, sys, collections, html, math
from pathlib import Path

q = Path(__file__).resolve().parents[1]
d = Path(sys.argv[1])


def read(f):
    with (d / f).open() as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(f, rr):
    with (d / f).open("x", newline="") as h:
        w = csv.DictWriter(h, list(rr[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rr)


def num(x):
    return None if x in (None, "NA", "–", "") else float(x)


def fm(x):
    if x in (None, "NA", "–", ""):
        return "—"
    v = float(x)
    if 0 < v < 0.001:
        return f"{v:.2g}"
    if 0.9995 <= v < 1:
        return f"{v:.6f}".rstrip("0")
    return f"{v:.3f}"


e = html.escape
overlay = read("overlay_44.tsv")
cases = read("figure_cases.tsv")
regions = read("regions.tsv")
diag = read("target_diagnostics.tsv")
by = {(r["rsid"], r["trait"]): r for r in diag}
assert len(by) == 46
native = {}
configs = {}
source = []
for j in range(43):
    for x in json.loads((q / f"small/{j}.source.json").read_text()):
        source.append(x)
        native[x["rsid"], x["trait"]] = x
    for x in json.loads((q / f"small/{j}.config.json").read_text()):
        configs[x["locus_id"], x["run"]] = x
assert len(native) == 46 and len(configs) == 129
for x in source:
    x["index_ids"] = ";".join(x["index_ids"])
write("source_trace.tsv", source)
write("configurations.tsv", list(configs.values()))
runs = read("finemap_runs.tsv")
metrics = collections.Counter()
for u in runs:
    assert (u["locus_id"], u["run"]) in configs
case_detail = {
    (
        "rs563995",
        "MCHC",
    ): "MCHC 三种区域方法均支持单成员集合。该结果只解释冻结分层，不能转用到 IRF。",
    (
        "rs563995",
        "IRF",
    ): "IRF 的 FINEMAP 与 SuSiE 均更支持 rs563995。固定 mismatch 0.01 时 RSparsePro 排序反转，优先解释共同足迹。",
    (
        "rs649540",
        "IRF",
    ): "与 rs563995 在同一 32 bp 足迹中，两个变异随 RSparsePro 参数改变交换排序。保留双候选。",
    (
        "rs187500777",
        "RC",
    ): "与 rs182898363 参考 LD 完全相同。两者均留在双成员集合中，遗传数据无法单独选定 rs187500777。",
    (
        "rs182898363",
        "RC",
    ): "遗传支持较高的配对变异。RC 的双成员集合和完全 LD 要求保留两者。",
    (
        "rs144204502",
        "MCV",
    ): "单成员结果在三个 FINEMAP 搜索中保留。全区条件残差对收缩敏感，既往低 MAC 配置异常仍需披露。遗传定位不能判定 TK1 与 AFMID。",
    (
        "rs10133795",
        "MRV",
    ): "初始 K=10 已收敛，仅一个效应组达标。回退至 K=1 后评分降低。多种设置仍保留候选，靶基因需独立证据。",
}
notes = json.loads((q / "code/notes.json").read_text())
assert len(notes) == 39


def fmt_cs(x):
    return "未入集" if x == "–" else ("未获得" if x in ("NA", None) else x)


def tri(val):
    return "是" if val == "True" else "否" if val == "False" else "—"


def g(r, name):
    return r.get(name, "NA")


def evidence(r):
    t = r["rsid"]
    tr = r["trait"]
    key = (t, tr)
    f = []
    labels = []
    regflags = []

    def add(code, label):
        f.append(code)
        labels.append(label)
        metrics[code] += 1

    def regional(code, label):
        regflags.append(code)
        labels.append(label)
        metrics[code] += 1

    if r["reported_search_convergence"] != "True":
        regional("search", "有搜索未收敛")
    if t == "rs28605390":
        regional("invalid_higher", "Kmax=15 数值异常，退出稳健性判断")
    if r["fm_any_warning"] == "True":
        regional("warning", "搜索报告数值警告")
    if int(r["config_hashes"]) < 3:
        regional("duplicate", "配置文件哈希重复")
    if max(float(r[k]) for k in ["cap10_base", "cap10_repeat", "cap15"]) >= 0.05:
        regional("cap", "模型上限后验≥0.05")
    if float(r["regional_max_delta"]) >= 0.1:
        regional("regional", "区内最大 PIP 极差≥0.10")
    cfg = [configs[r["locus_id"], k] for k in ("base", "repeat", "higher")]
    if any(k["warning_examples"] for k in cfg):
        regional("config", "配置有负 h² 或非有限值")
    if r["su_boundary"] == "TRUE":
        regional("susie_region", "SuSiE 区域边界提示")
    if r["su_limit"] == "TRUE":
        regional("susie_limit", "SuSiE 触及效应上限")
    if float(r["fm_range"]) >= 0.1:
        add("pip", "候选 PIP 极差≥0.10")
    if r["fm_cross_01"] == "True":
        add("cross", "候选 PIP 跨 0.10")
    if r["fm_cs_flip"] == "True":
        add("cs_flip", "候选在模态可信集进出")
    elif r["fm_cs_change"] == "True":
        add("cs_change", "模态可信集成员有变化")
    if r["base_member"] == "False":
        add("no_fm", "基线 FINEMAP 未入集")
    if float(r["abs_af_delta"]) >= 0.05:
        add("af", "A1 频率差≥0.05")
    if float(r["ld_mac_obs"]) < 20:
        add("mac", "参考 MAC<20")
    if float(r["max_abs_resid"]) >= 5:
        add("zld", "全区条件残差绝对值≥5")
    if (num(r["max_pair_resid"]) or 0) >= 5:
        add("pair", "高 LD 对残差绝对值≥5")
    if int(r["n_exact"]) > 0:
        add("exact", "存在完全 LD 代理")
    elif int(r["n_proxy99"]) > 0:
        add("proxy99", "存在 r²≥0.99 代理")
    if r["su_fit"] != "TRUE":
        add("no_su", "SuSiE 缺失")
    elif r["su_member"] == "False":
        add("su_out", "SuSiE 收敛但未入集")
    if r["adaptive_K"] == "1":
        add("K1", "自适应回退 K=1")
    if r["adaptive_member"] == "False":
        add("adaptive_out", "自适应未入集")
    tests = [
        b
        for b in ("zero_control", "fixed_0.001", "fixed_0.01")
        if num(g(r, b + "_score")) is not None
    ]
    if any(r[b + "_converged"] != "True" for b in tests):
        add("rsp_failed", "有对照未收敛")
    if any(
        r[b + "_member"] != r["adaptive_member"]
        for b in tests
        if r[b + "_converged"] == "True"
    ):
        add("rsp_flip", "RSparsePro 成员资格改变")
    if any(
        set(r[b + "_lead"].replace("/", ";").split(";"))
        != set(r["adaptive_lead"].replace("/", ";").split(";"))
        for b in tests
        if r[b + "_converged"] == "True"
        and r[b + "_member"] == r["adaptive_member"] == "True"
    ):
        add("lead_flip", "RSparsePro 领先者变化或并列")
    if key in case_detail:
        rec = case_detail[key]
    elif t in notes:
        rec = notes[t]
    elif set(f) & {"pip", "cross", "cs_flip", "zld", "pair", "af", "mac"}:
        rec = "保留探索性记录。复查候选稳定性与输入一致性后再作定位主张。"
    elif "rsp_flip" in f or "adaptive_out" in f or "rsp_failed" in f:
        rec = "按模型分别报告。当前证据依赖参数或模型，不声称跨方法一致。"
    elif set(f) & {"proxy99", "exact", "lead_flip"}:
        rec = "与竞争变异一起报告。现有遗传信息不足以唯一定位。"
    elif set(f) & {"su_out", "no_su", "no_fm"}:
        rec = "保留可用方法的证据，并列出缺失或未入集的方法。"
    elif regflags:
        rec = "候选层面结果可保留。解释局部信号前需披露区域诊断。"
    elif r["base_sizes"] == r["su_sizes"] == "1":
        rec = "两个主要可信集均为单成员。仍只支持该性状内的遗传定位。"
    else:
        rec = "保留候选及同一信号的其他成员。按方法分别报告支持范围。"
    return f, regflags, labels, rec


short = []
cards = []
extra = []
for row in overlay:
    r = by[row["rsid"], row["trait"]]
    f, reg, labels, rec = evidence(r)
    t = r["rsid"]
    tr = r["trait"]
    s = native[t, tr]
    assert s["locus_id"] == r["locus_id"] and int(s["source_N"]) == int(r["n"])
    source_flags = ";".join(f) or "none"
    region_flags = ";".join(reg) or "none"
    qc = "；".join(labels) or "所列筛查未触发提示"
    if t == "rs28605390":
        usable_pips = [float(r[b + "_pip"]) for b in ("base", "repeat")]
        usable_reg = next(x for x in regions if x["locus"] == r["locus_id"])[
            "base_repeat_max_delta"
        ]
        usable_flip = r["base_member"] != r["repeat_member"]
    else:
        usable_pips = [float(r[b + "_pip"]) for b in ("base", "repeat", "higher")]
        usable_reg = r["regional_max_delta"]
        usable_flip = r["fm_cs_flip"] == "True"
    item = dict(
        audit_fm_n_without_invalid_config=len(usable_pips),
        audit_fm_range_without_invalid_config=max(usable_pips) - min(usable_pips),
        audit_cs_flip_without_invalid_config=usable_flip,
        audit_regional_delta_without_invalid_config=usable_reg,
        audit_target_flags=source_flags,
        audit_region_flags=region_flags,
        audit_review_zh=qc,
        audit_interpretation_zh=rec,
        audit_clump_role=s["clump_role"],
        audit_merged_clumps=s["merged_clumps"],
        audit_source_id=s["source_id"],
    )
    row.update(item)
    flags = " ".join(f + reg)
    roles = " ".join(
        [
            r["figure"],
            r["tier"],
            s["clump_role"],
            "core" if r["figure"] != "other" else "noncore",
            "global" if r["gctb_global"] != "none" else "",
            "regional_flag" if reg else "",
        ]
    )
    names = ["base", "repeat", "higher"]
    ps = [fm(r[b + "_pip"]) for b in names]
    if "invalid_higher" in reg:
        ps[-1] += "†"
    css = [fmt_cs(r[b + "_sizes"]) for b in names]
    su = fm(r["su_pip"]) + " / " + fmt_cs(r["su_sizes"])

    def rs(b):
        if g(r, b + "_converged") == "NA":
            return "—"
        if r[b + "_converged"] != "True":
            return "未收敛"
        return fm(r[b + "_score"]) + (" ✓" if r[b + "_member"] == "True" else " ×")

    rsps = " · ".join(rs(b) for b in ("adaptive", "fixed_0.001", "fixed_0.01"))
    short.append(
        dict(
            rsid=t,
            trait=tr,
            tier=r["tier"],
            figure=r["figure"],
            variant=r["variant_key"],
            locus_id=r["locus_id"],
            FINEMAP_baseline=r["base_pip"],
            FINEMAP_repeat=r["repeat_pip"],
            FINEMAP_cap15_raw=r["higher_pip"],
            cap15_numeric_status="unusable"
            if "invalid_higher" in reg
            else "no_config_flag",
            FM_CS_sizes=" / ".join(css),
            SuSiE_PIP=r["su_pip"],
            SuSiE_CS=fmt_cs(r["su_sizes"]),
            SuSiE_status=r["su_fit"],
            RSparsePro_K=r["adaptive_K"],
            RSparsePro_adaptive=rs("adaptive"),
            K10_v0_control=rs("zero_control"),
            K10_v001=rs("fixed_0.001"),
            K10_v01=rs("fixed_0.01"),
            GCTB_PIP=r["gctb_rechecked"],
            GCTB_variant_R=r["gctb_snp_rhat"],
            GCTB_global=r["gctb_global"],
            target_flags=source_flags,
            region_flags=region_flags,
            review=qc,
            interpretation=rec,
        )
    )
    detail = [
        (
            "代表性性状与等位基因",
            f"{s['source_id']} · A1 {r['allele1']} · β(ALT) {fm(r['effect_beta_alt'])} · SE {fm(r['se'])} · N {int(r['n']):,}",
        ),
        (
            "区域与纳入",
            f"{r['locus_id']} · {s['clump_role']} · {s['merged_clumps']} 个 clumps · {r['raw_n']} → {r['fitted_n']}",
        ),
        (
            "频率与 LD",
            f"GWAS / 参考 A1 频率 {float(r['effect_allele_frequency']):.6f} / {float(r['ld_empirical_a1']):.6f} · 参考 MAC {r['ld_mac_obs']} · r²≥0.8 代理 {r['n_proxy80']}，其中完全 LD {r['n_exact']}",
        ),
        (
            "条件残差 s = .01 / .05 / .10",
            " / ".join(fm(r[k]) for k in ("resid_s0.01", "resid_s0.05", "resid_s0.1")),
        ),
        (
            "FINEMAP",
            f"候选极差 {fm(r['fm_range'])} · 区域最大极差 {fm(r['regional_max_delta'])} · 上限后验 "
            + " / ".join(fm(r[b]) for b in ("cap10_base", "cap10_repeat", "cap15")),
        ),
        ("SuSiE", f"{r['su_fit']} · 目标集合最小 |r| {g(r, 'su_min_r')}"),
        (
            "RSparsePro",
            f"自适应 K={r['adaptive_K']}，vare={r['adaptive_vare']} · 额外 K=10、vare=0 对照 {rs('zero_control')} · 目标集首位（自适应 / .001 / .01） "
            + " / ".join(
                g(r, b + "_lead") for b in ("adaptive", "fixed_0.001", "fixed_0.01")
            ),
        ),
        (
            "GCTB 独立列示",
            f"PIP {fm(r['gctb_rechecked'])} · 单变异 R̂ {fm(r['gctb_snp_rhat'])} · 性状级提示 {r['gctb_global']}",
        ),
        ("复核意见", rec),
    ]
    badge = r["figure"] if r["figure"] != "other" else r["tier"]
    cells = [
        f"<b>{e(t)}</b> · {tr}<br><small>{badge}</small>",
        " / ".join(ps) + "<br><small>CS " + " / ".join(css) + "</small>",
        su,
        rsps,
        e(qc),
    ]
    cards.append(
        (
            r["figure"] == "other",
            f'<details data-tags="{roles} {flags}"><summary>'
            + "".join("<span>" + v + "</span>" for v in cells)
            + "</summary><dl>"
            + "".join(f"<dt>{k}</dt><dd>{e(v)}</dd>" for k, v in detail)
            + "</dl></details>",
        )
    )
write("review_44.tsv", short)
write("audited_S2.tsv", overlay)
print("flags", metrics)
(d / "flag_counts.json").write_text(json.dumps(metrics, indent=2))


head = """<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>FOODIE · 44 个优先变异的精细定位复核</title>
<style>
*{box-sizing:border-box}body{margin:auto;max-width:1460px;padding:32px 4vw 68px;color:#183044;background:white;font:15px/1.62 -apple-system,BlinkMacSystemFont,"PingFang SC",Arial,sans-serif}
header{display:flex;justify-content:space-between;font-size:13px;color:#0757a9;letter-spacing:.06em;border-bottom:1px solid #b4c5d5;padding-bottom:9px}
h1{font-size:clamp(24px,3vw,36px);letter-spacing:-.02em;line-height:1.32;margin-bottom:10px}
h2{margin-top:30px;font-size:21px}p{margin:8px 0 12px;max-width:78em}
a{color:#065cb7;text-underline-offset:3px}table{border-collapse:collapse;width:100%;font-size:14px}
td,th{text-align:left;padding:10px 12px;vertical-align:top;border-bottom:1px solid #dbe3ea}th,.head{background:#eaf3fc;color:#143f68}
.note{border-left:3px solid #bd5057;background:#fff7f6;padding:10px 16px;margin-top:16px}
.bar{display:flex;gap:10px;align-items:center;flex-wrap:wrap;padding:9px 0 13px}input,select,button{font:inherit;padding:6px 10px;border:1px solid #adbbca;border-radius:5px;background:white;color:#173444}
button,summary,select{cursor:pointer}button:hover,details:hover{background:#f5f9ff}
#count{margin-left:auto;color:#0057a9}
.head,summary{display:grid;gap:14px;grid-template-columns:1.07fr 1.22fr .8fr 1.33fr 2fr;align-items:center;padding:11px 14px;font-size:14px;font-variant-numeric:tabular-nums}
summary{list-style:none;overflow-wrap:anywhere}summary::-webkit-details-marker{display:none}summary b::before{content:'＋ ';color:#0066cc}details[open] summary b::before{content:'− '}
details{border-bottom:1px solid #dde5ed}details[open] summary{background:#f0f6fc}details[data-tags~="config"] summary,details[data-tags~="pip"] summary{border-left:3px solid #bd5057;padding-left:11px}small{color:#586e82;font-size:13px}dl{margin:10px 32px 20px;display:grid;grid-template-columns:200px 1fr;gap:5px 12px;font-size:14px}
dt{font-weight:600}dd{margin:0;overflow-wrap:anywhere}dt:last-of-type,dd:last-child{color:#0051a3}
@media(max-width:900px){.head{display:none}summary{grid-template-columns:1fr 1fr;gap:6px}summary span:last-child{grid-column:1/-1}dl{display:block;margin:10px}dt{margin-top:8px}summary span:nth-child(2):before{content:'FM  '}summary span:nth-child(3):before{content:'SuSiE  '}summary span:nth-child(4):before{content:'RSP  '}.scroll{overflow:auto}table{min-width:785px}}
</style>
<header><b>FOODIE &nbsp; / &nbsp; K562</b><span>2026.12.24 &nbsp;·&nbsp; GRCh38</span></header>
<h1>44 个优先变异的精细定位复核</h1>
<p>14 个性状，43 个性状–区域，42 个足迹。下表保留原分层。点击变异可查看输入、条件残差、竞争者、各方法的结果及复核意见。</p>
<p><a href="review_zh.md">完整复核报告</a>　<a href="review_44.tsv">逐项简表</a>　<a href="audited_S2.tsv">保留 S2 原列的复核表</a>　<a href="members_proxies.tsv">可信集与 LD 代理</a>　<a href="finemap_runs.tsv">搜索记录</a></p>
<h2>主图中的四个信号</h2>
<div class="scroll"><table><thead><tr><th>图与性状</th><th>遗传证据</th><th>正文建议</th></tr></thead><tbody>
<tr><td>3c · IRF<br><i>KCNN4</i></td><td>rs563995 的 FINEMAP PIP 为 0.641–0.658，rs649540 为 0.186–0.200。SuSiE 双成员集。固定 mismatch 0.01 时 RSparsePro 排序反转。</td><td>保留同一 32 bp 足迹内的两个候选。冻结表里 rs563995 的单成员结果属于 MCHC。</td></tr>
<tr><td>4a · RC<br><i>HK1</i></td><td>rs187500777 与 rs182898363 的参考 r² 约为 1。三次搜索均为双成员集，前者 PIP 为 0.352–0.396。</td><td>足迹区分功能候选，遗传证据保留两者。两种固定设置的评分均并列。</td></tr>
<tr><td>5a · MCV<br><i>TK1 / AFMID</i></td><td>rs144204502 在三次搜索中均为单成员，PIP 报告为 1。全区条件残差随收缩从 8.51 降至 4.27。</td><td>保留定位，披露低 MAC 配置与残差警示。两基因仍有竞争。</td></tr>
<tr><td>5d · MRV<br><i>HOMEZ</i></td><td>rs10133795 的 FINEMAP PIP 为 0.806–0.808。自适应回退 K=1 得 0.7323，零 mismatch 的 K=10 对照得 0.9162。</td><td>K=10 已收敛，仅一个效应组达到覆盖标准。多成员集合仍需保留。</td></tr>
</tbody></table></div>
<div class="note"><b>优先复查</b>　rs731499、rs112624009 的 FINEMAP PIP 极差超过 0.10。rs28605390 的 Kmax=15 搜索有严重数值异常，† 对应原始记录，不用于稳健性判断。rs533217053 的高 PIP 伴随上限饱和。</div>
<h2>逐项查看冻结的 44 个变异</h2>
<p>FINEMAP 依次为原始 Kmax=10、重复 Kmax=10、Kmax=15。CS 为对应模态 k 下的目标可信集大小。SuSiE 列显示边际 PIP 与集合大小。RSparsePro 依次为自适应、固定 0.001、固定 0.01 的评分。✓ 表示入集，× 表示有结果但未入集，— 表示缺失或不适用。指标均独立列示。</p>
<div class="bar"><input id="find" aria-label="检索" type="search" placeholder="rsID、性状或区域"><select id="filter" aria-label="筛选">
<option value="">全部记录</option><option value="core">主图相关冻结记录</option><option value="pip">候选 PIP 极差 ≥ 0.10</option><option value="cs_flip">可信集进出</option><option value="regional">区域内 PIP 变化 ≥ 0.10</option><option value="cap">上限后验 ≥ 0.05</option><option value="no_su">SuSiE 缺失</option><option value="su_out">SuSiE 未入集</option><option value="K1">自适应回退 K=1</option><option value="rsp_flip">RSparsePro 成员变化</option><option value="exact">完全 LD 代理</option><option value="global">GCTB 全局提示</option></select><button id="clear">重置</button><output id="count"></output></div>
<div class="head"><b>变异 · 性状</b><b>FINEMAP PIP</b><b>SuSiE / CS</b><b>RSparsePro 评分</b><b>需要注意的证据</b></div>"""
tail = """<script>
const rows=Array.from(document.querySelectorAll('details')),input=document.querySelector('#find'),kind=document.querySelector('#filter');
function update(){let n=0;for(const r of rows){const tags=r.dataset.tags.split(' ');r.hidden=!r.textContent.toLowerCase().includes(input.value.toLowerCase().trim())||!!kind.value&&!tags.includes(kind.value);if(!r.hidden)n++}document.querySelector('#count').textContent=n+' / '+rows.length}
input.oninput=kind.onchange=update;document.querySelector('#clear').onclick=()=>{input.value=kind.value='';rows.forEach(r=>r.open=false);update()};update()
</script></html>"""
(d / "index.html").write_text(
    head + "".join(s for _, s in sorted(cards, key=lambda p: p[0])) + tail
)
