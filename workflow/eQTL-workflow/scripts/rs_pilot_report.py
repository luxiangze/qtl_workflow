#!/usr/bin/env python
"""Render the pilot Figure 1C comparisons, a Chinese report and consistency checks."""
from __future__ import annotations

import argparse
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binom
import yaml

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = next(p for p in SCRIPT_DIR.parents if (p / "pixi.toml").exists())
DEFAULT_INSTANCE = ROOT / "workflow/eQTL-workflow_20261106"
CONFIG = Path(os.environ.get("RS_PILOT_CONFIG", DEFAULT_INSTANCE / "config/experiments/rs-pilot.yaml"))
OUT = DEFAULT_INSTANCE / "work/tu-eqtl/rs_optimization_pilot"
RESULTS = DEFAULT_INSTANCE / "results/tu-eqtl/rs_optimization_pilot"
CJK_FONT = OUT / "assets/DroidSansFallbackFull.ttf"
CHROMS = [f"pseudochromosome_{i}" for i in (1, 2, 3)]


def _resolve_path(value, default: Path) -> Path:
    if not value:
        return default
    path = Path(value)
    return path if path.is_absolute() else ROOT / path


def configure(config_path=None):
    """Load report paths and CJK font path from rs-pilot.yaml."""
    global CONFIG, OUT, RESULTS, CJK_FONT
    if config_path is not None:
        CONFIG = Path(config_path)
    if CONFIG.is_file():
        cfg = yaml.safe_load(CONFIG.read_text()) or {}
        work = _resolve_path(cfg.get("work_dir"), DEFAULT_INSTANCE / "work/tu-eqtl")
        OUT = work / "rs_optimization_pilot"
        RESULTS = _resolve_path(cfg.get("results_dir"), DEFAULT_INSTANCE / "results/tu-eqtl/rs_optimization_pilot")
        CJK_FONT = _resolve_path(cfg.get("cjk_font"), OUT / "assets/DroidSansFallbackFull.ttf")


configure()
LABELS = {
    "baseline": "原方法",
    "strict_blocks": "严格标记＋原区块",
    "hmm_current": "严格标记＋概率分型",
    "hmm_controlled": "受控剪接＋概率分型",
    "hmm_current_wasp": "当前剪接＋WASP＋概率分型",
    "hmm_controlled_wasp": "受控剪接＋WASP＋概率分型",
}
COLORS = dict(zip(LABELS, ["#747e87", "#c2944c", "#3b6da0", "#a86c42", "#647f49", "#087c79"]))
REGIONS = {
    CHROMS[0]: [(8.85, "既有高峰"), (28.15, "既有低谷")],
    CHROMS[1]: [(3.75, "既有低谷")],
    CHROMS[2]: [(7.4, "既有低谷"), (16.384729, "比对异常例")],
}


def setup_plot():
    shared_font = CJK_FONT if CJK_FONT.is_file() else OUT / "assets/DroidSansFallbackFull.ttf"
    if shared_font.is_file():
        font_manager.fontManager.addfont(str(shared_font))
        family = font_manager.FontProperties(fname=str(shared_font)).get_name()
    else:
        names = {f.name for f in font_manager.fontManager.ttflist if Path(f.fname).is_file()}
        choices = ["Noto Sans CJK SC", "Source Han Sans SC", "WenQuanYi Zen Hei", "DejaVu Sans"]
        family = next(n for n in choices if n in names)
    plt.rcParams.update({"font.family": ["DejaVu Sans", family],
                         "axes.unicode_minus": False, "pdf.fonttype": 42,
                         "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(RESULTS / f"{stem}.{ext}", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def method_plot(method, ratio, density):
    fig = plt.figure(figsize=(11, 12))
    gs = fig.add_gridspec(6, 1, height_ratios=[3, .8]*3, hspace=.55)
    for i, chrom in enumerate(CHROMS):
        r = ratio[(ratio.method == method) & (ratio.chromosome == chrom)]
        d = density[(density.method == method) & (density.chromosome == chrom)]
        x = r.position.to_numpy()/1e6
        ax = fig.add_subplot(gs[2*i])
        ax.set_ylim(0, 1)
        ax.set_xlim(0, max(x))
        n = r.called.to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            low, high = binom.ppf(.025, n, .5)/n, binom.ppf(.975, n, .5)/n
        ax.fill_between(x, low, high, color="#e5e8eb", alpha=.8, label="1∶1 分离的点位抽样参考带")
        right = ax.twinx()
        right.spines["top"].set_visible(False)
        right.fill_between((d.start+d.end)/2e6, d.events, color="#e79a6b", alpha=.28)
        right.set_ylim(0, max(1, float(density[density.chromosome.eq(chrom)].events.max())*1.3))
        right.set_ylabel("200 kb 内状态转换数", color="#9d633d")
        right.set_zorder(ax.get_zorder()-1)
        ax.patch.set_visible(False)
        ax.plot(x, r.RS_fraction, color=COLORS[method], lw=1.3, label="RS /（SS＋RS）")
        ax.axhline(.5, color="#25333f", ls="--", lw=.8)
        for at, label in REGIONS[chrom]:
            if at > max(x):
                continue
            ax.axvline(at, color="#88949d", ls=":", lw=.7)
            ax.text(at, .99, label, rotation=90, va="top", ha="right", fontsize=7, color="#657078")
        ax.set_ylabel("RS 比例")
        ax.set_title(chrom.replace("pseudochromosome_", "Chr"), loc="left", fontweight="bold")
        ax.tick_params(labelbottom=False)
        if i == 0:
            fig.legend(*ax.get_legend_handles_labels(), loc="upper center", frameon=False,
                       fontsize=8, ncol=2, bbox_to_anchor=(.5, .955))
        small = fig.add_subplot(gs[2*i+1], sharex=ax)
        small.stackplot(x, r.SS/32, r.RS/32, r.uncertain/32,
                        colors=["#b6c6d3", "#4d9e97", "#e7e7e7"], labels=["SS", "RS", "不确定"])
        small.set_ylim(0, 1)
        small.set_yticks([0, 1], ["0", "32"])
        small.set_ylabel("家系", fontsize=8)
        small.set_xlabel("染色体位置（Mb）" if i == 2 else "")
        if i == 0:
            small.legend(loc="upper right", ncol=3, frameon=False, fontsize=7)
    fig.suptitle(f"Figure 1C｜{LABELS[method]}｜32 家系", fontsize=15, y=.98)
    save(fig, f"figure1C_{method}")


def comparison_plot(ratio):
    fig, axes = plt.subplots(3, 2, figsize=(13, 10), gridspec_kw={"width_ratios": [3, 1.6]})
    for i, chrom in enumerate(CHROMS):
        ax, coverage = axes[i]
        for method in LABELS:
            r = ratio[(ratio.method == method) & (ratio.chromosome == chrom)]
            ax.plot(r.position/1e6, r.RS_fraction, color=COLORS[method],
                    lw=1.4 if method in ("baseline", "hmm_controlled_wasp") else .8,
                    alpha=1 if method in ("baseline", "hmm_controlled_wasp") else .65, label=LABELS[method])
            coverage.plot(r.position/1e6, r.call_rate, color=COLORS[method], lw=.8)
        ax.axhline(.5, color="#25333f", ls="--", lw=.8)
        coverage.axhline(.8, color="#78838c", ls=":", lw=.8)
        for at, label in REGIONS[chrom]:
            if at <= ratio[ratio.chromosome.eq(chrom)].position.max()/1e6:
                ax.axvline(at, color="#a6afb5", ls=":", lw=.6)
                ax.text(at, .99, label, rotation=90, va="top", ha="right",
                        fontsize=7, color="#657078")
        for a in (ax, coverage):
            a.set_ylim(0, 1.02)
            a.set_xlim(0, ratio[ratio.chromosome.eq(chrom)].position.max()/1e6)
            a.set_xlabel("染色体位置（Mb）")
            a.set_title(chrom.replace("pseudochromosome_", "Chr"), loc="left")
        ax.set_ylabel("RS /（SS＋RS）")
        coverage.set_ylabel("可判定家系比例")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5, 1.015))
    fig.tight_layout(rect=[0, 0, 1, .94])
    save(fig, "figure1C_comparison")


def summary_plot(summary):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    x = np.arange(3)
    width = min(.2, .8/len(LABELS))
    for j, method in enumerate(LABELS):
        s = summary[summary.method.eq(method)].set_index("chromosome").loc[CHROMS]
        offset = (j-(len(LABELS)-1)/2)*width
        axes[0].bar(x+offset, s.RS_fraction_length_weighted, width, color=COLORS[method], label=LABELS[method])
        axes[1].bar(x+offset, s.call_rate_length_weighted, width, color=COLORS[method])
    for ax, title in zip(axes, ["染色体长度加权 RS 比例", "可判定长度比例"]):
        ax.set_xticks(x, ["Chr1", "Chr2", "Chr3"])
        ax.set_ylim(0, 1)
        ax.set_title(title)
    axes[0].axhline(.5, ls="--", color="#25333f", lw=.8)
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=3, loc="lower center", frameon=False, bbox_to_anchor=(.5, -.12))
    fig.tight_layout()
    save(fig, "chromosome_summary")


def region_summary(ratio):
    records = []
    for chrom, regions in REGIONS.items():
        for at, name in regions:
            for method in LABELS:
                sub = ratio[ratio.chromosome.eq(chrom) & ratio.method.eq(method)]
                row = sub.iloc[int(np.abs(sub.position.to_numpy()-at*1e6).argmin())]
                records.append(dict(region=name, requested_Mb=at, **row.to_dict()))
    out = pd.DataFrame(records)
    out.to_csv(RESULTS / "focus_regions.tsv", sep="\t", index=False)
    return out


def comparison_details(summary, regions, target):
    lines = ["## 有效覆盖与重点区域", "",
             "固定 32 家系分母时，不确定区段对应的 RS 比例范围及有效覆盖如下：", "",
             "| 染色体 | RS 下界～上界 | 可判定≥80%的长度 | RS 为40%～60%且可判定≥80%的长度 |",
             "|---|---:|---:|---:|"]
    for row in summary[summary.method.eq(target)].itertuples():
        lines.append(f"| {row.chromosome.replace('pseudochromosome_', 'Chr')} | "
                     f"{row.RS_lower:.1%}～{row.RS_upper:.1%} | "
                     f"{row.length_callrate_ge80/1e6:.2f} Mb | "
                     f"{row.length_RS40to60_and_callrate_ge80/1e6:.2f} Mb |")
    lines += ["", "在同一家系、同一位置均可判定的范围内，长度加权比例及重新判定数量如下：", "",
              "| 染色体 | 原方法RS | 对照方法RS | SS→RS网格数 | RS→SS网格数 |",
              "|---|---:|---:|---:|---:|"]
    matched = pd.read_table(RESULTS / "matched_callability_comparison.tsv")
    for row in matched[matched.method.eq(target)].itertuples():
        lines.append(f"| {row.chromosome.replace('pseudochromosome_', 'Chr')} | "
                     f"{row.old_RS_on_common:.1%} | {row.new_RS_on_common:.1%} | "
                     f"{row.SS_to_RS:,} | {row.RS_to_SS:,} |")
    lines += ["", "网格计数按“家系×50 kb位置”累计。共同可判定范围用于衡量判定变化；"
              "全范围与共同范围的原方法比例差异反映可判定范围变化的影响。"]
    lines += ["", "既有重点区域采用最近的 50 kb 网格，括号内为可判定家系数：", "",
              "| 区域 | 原方法 RS | 对照方法 RS | 与50%距离的变化 |",
              "|---|---:|---:|---:|"]
    base = regions[regions.method.eq("baseline")].set_index(["chromosome", "requested_Mb"])
    for row in regions[regions.method.eq(target)].itertuples():
        old = base.loc[(row.chromosome, row.requested_Mb)]
        distance_change = (abs(row.RS_fraction-.5)-abs(old.RS_fraction-.5))*100
        lines.append(f"| {row.chromosome.replace('pseudochromosome_', 'Chr')} "
                     f"{row.position/1e6:.2f} Mb，{row.region} | "
                     f"{old.RS_fraction:.1%}（{int(old.called)}/32） | "
                     f"{row.RS_fraction:.1%}（{row.called}/32） | {distance_change:+.1f} 个百分点 |")
    lines += ["", "距离变化为负表示更接近50%，为正表示偏离增加。"
              "区域证据量、支持基因单元数和后验概率可分别在逐位置计数与逐家系分型表中查看。",
              "可判定家系少于26个的位置按低覆盖区域解释；这类位置的RS曲线容易受分母变化影响。",
              "", "## 验证家系的区块稳定性", "",
              "从模型中留出约20%的完整基因单元后，比较共同可判定的50 kb网格。"
              "边界稳定性按完整证据边界附近250 kb内是否仍有同类状态转换衡量：", "",
              "| 方法 | 共同可判定网格一致性 | 完整证据可判定率 | 留出后可判定率 | 边界附近仍有转换 |",
              "|---|---:|---:|---:|---:|"]
    stability = pd.read_table(RESULTS / "block_stability.tsv")
    for method, sub in stability[stability.split.eq("validation")].groupby("method", sort=False):
        common = sub.jointly_called.sum()
        agree = 1-sub.discordant.sum()/common if common else np.nan
        n = sub.grid_points.sum()
        boundaries = sub.full_boundaries.sum()
        stable = sub.full_boundaries_with_neighbor_250kb.sum()/boundaries if boundaries else np.nan
        lines.append(f"| {LABELS[method]} | {agree:.2%}（{int(sub.discordant.sum())}/{int(common):,} 点不一致） | "
                     f"{sub.full_called.sum()/n:.1%} | {sub.heldout_called.sum()/n:.1%} | "
                     f"{stable:.1%}（{int(boundaries)} 个边界） |")
    lines += ["", "相邻网格共享连锁及RNA证据，一致性用于衡量留出基因后的稳定程度。"
              "逐家系、染色体结果见 [block_stability.tsv](block_stability.tsv)，"
              "训练和验证家系的可判定率见 [callability_by_family.tsv](callability_by_family.tsv)。", ""]
    return "\n".join(lines)


def simulation_details():
    simulation = pd.read_table(RESULTS / "simulation_selected_summary.tsv")
    lines = ["所选参数在已知真值模拟中的表现：", "",
             "| 真实 RS 比例 | RNA 中 R 均值 | 推断 RS | 可判定比例 |",
             "|---:|---:|---:|---:|"]
    for row in simulation.itertuples():
        lines.append(f"| {row.realized_true_RS_fraction:.0%} | {row.RNA_R_mean:.3f} | "
                     f"{row.inferred_RS_fraction:.1%} | "
                     f"{row.call_rate:.1%} |")
    lines += ["", "每个场景由8条30 Mb模拟染色体构成，每条采用2～4组SS/RS区块、随机区块长度和起点，固定真实RS比例。"
              "R均值0.005为极强等位表达偏倚的压力场景，单独展示。"
              "此时RS与SS的RNA读数分布重合，模型将绝大多数真实RS判为SS；"
              "这类区域需要后代DNA证据完成遗传分型。常规模拟校准范围为R均值≥0.10的场景。"
              "逐场景两类误判率见 [simulation_selected_summary.tsv](simulation_selected_summary.tsv)。", ""]
    return "\n".join(lines)


def markdown_report(summary, regions, selected):
    table = []
    for method in LABELS:
        s = summary[summary.method.eq(method)].set_index("chromosome").loc[CHROMS]
        vals = [f"{r.RS_fraction_length_weighted:.1%}（{r.call_rate_length_weighted:.1%}）"
                for r in s.itertuples()]
        table.append("| "+LABELS[method]+" | "+" | ".join(vals)+" |")
    base = summary[summary.method.eq("baseline")].set_index("chromosome")
    opt = summary[summary.method.eq("hmm_controlled_wasp")].set_index("chromosome")
    comparisons = []
    for c in CHROMS:
        b, o = base.loc[c], opt.loc[c]
        change = (o.RS_fraction_length_weighted-b.RS_fraction_length_weighted)*100
        comparisons.append(f"- **{c.replace('pseudochromosome_', 'Chr')}：**"
                           f"{b.RS_fraction_length_weighted:.1%} → {o.RS_fraction_length_weighted:.1%}，"
                           f"变化 {change:+.1f} 个百分点；优化后可判定长度 {o.call_rate_length_weighted:.1%}。")
    all_near = bool(opt.RS_fraction_length_weighted.between(.4, .6).all())
    statement = ("三条染色体的长度加权 RS 比例均进入 40%～60% 区间。局部分离模式见逐位置曲线。"
                 if all_near else "优化后，三条染色体的实际 RS 比例见下表；仍有染色体处于 40%～60% 区间之外。")
    sim_line = ("所选参数通过了常规模拟中两类确定判定误判率各≤1%的校准条件。"
                if selected["simulation_pass"] else
                "所有候选参数均有模拟场景未达到两类误判率各≤1%的条件；本次所选结果按模拟误判率和留出预测表现排序，作为探索性分型展示。")
    val = pd.read_table(RESULTS / "heldout_gene_validation.tsv")
    validation_rows = []
    for method, sub in val[val.split.eq("validation")].groupby("method", sort=False):
        compared, discordant = sub.compared.sum(), sub.discordant.sum()
        agree = 1-discordant/compared if compared else np.nan
        validation_rows.append(f"| {LABELS[method]} | {int(sub.genes.sum()):,} | {agree:.1%} |")
    text = f"""# 32 家系 RS 分型优化与 Figure 1C

分析日期：{datetime.now().astimezone().date().isoformat()}。对象：固定的 32 个 F3 家系，覆盖 7 个测序交付批次；24 个训练家系、8 个验证家系。样本及分组见 [samples.tsv](samples.tsv)。

## 优化后是否接近 50%

{statement}

以下变化采用“受控剪接＋WASP＋概率分型”与相同家系的原方法比较：

{chr(10).join(comparisons)}

| 方法 | Chr1 RS（可判定长度） | Chr2 RS（可判定长度） | Chr3 RS（可判定长度） |
|---|---|---|---|
{chr(10).join(table)}

以上为 50 kb 采样网格的长度加权汇总。逐位置曲线同时保留各区域高峰、低谷及局部不确定范围。试点按批次、比对率和深度分层，并纳入已有诊断案例；统计对象为这 32 个家系。

![Figure 1C 方法对照](figure1C_comparison.png)

[对照图 PDF](figure1C_comparison.pdf) · [染色体汇总图](chromosome_summary.png) · [汇总图 PDF](chromosome_summary.pdf)

{comparison_details(summary, regions, "hmm_controlled_wasp")}

## 各方法图在哪里

每张 Figure 1C 上方为 RS 比例与状态转换密度，下方为固定 32 家系中的 SS、RS、不确定组成。

| 方法 | 图片 | PDF |
|---|---|---|
""" + "\n".join(f"| {label} | [PNG](figure1C_{method}.png) | [PDF](figure1C_{method}.pdf) |"
               for method, label in LABELS.items()) + f"""

灰色带为按各位置有效家系数计算的 `Binomial(n, 0.5)` 2.5%～97.5% 分位参考带，表示独立家系及 1∶1 分离假设下的点位抽样波动。橙色区域为 200 kb 窗口中的状态转换数，窗口步长 100 kb；概率分型仅统计相邻有效标记、距离≤500 kb、两端状态均确定的转换。

## 比例与不确定区段

- RS 比例：`RS / (SS + RS)`。
- 可判定比例：`(SS + RS) / 32`。
- 固定分母下界：`RS / 32`；上界：`(RS + 不确定) / 32`。
- 长度加权 RS 比例：各网格 `RS数 × 网格长度` 之和，除以各网格 `(SS数+RS数) × 网格长度` 之和。
- 图中状态为 RNA 联合证据推断；后代 DNA 分型可用于外部准确率校准。

[genotype_ratio.tsv](genotype_ratio.tsv) 保存逐位置的三类家系数、RS 比例、可判定率和上下界。[matched_callability_comparison.tsv](matched_callability_comparison.tsv) 在原方法与优化方法共同可判定的位置比较 SS→RS、RS→SS 及 RS 比例，以评估分母变化的影响。[focus_regions.tsv](focus_regions.tsv) 汇总既有高峰、低谷和 Chr3 比对异常案例的邻近网格结果。

## 方法与参数

亲本 R 为 22i，S 为 SSi。亲本标记要求 A/C/G/T 纯合差异 SNP，双亲各自 `DP≥10`、`GQ≥30`、相应等位基因 AD 占比≥98%。[marker_audit.tsv.gz](marker_audit.tsv.gz) 保存全部 346,928 个候选标记的筛选结果，以及复杂变异附近、已有近邻冲突案例等风险标签。

[marker_risk_annotations.tsv.gz](marker_risk_annotations.tsv.gz) 汇总复杂变异附近5 bp、既有近邻标记冲突案例及可疑剪接端点附近150 bp的标签。可疑剪接定义为两个外显子侧锚点缺少共同注释基因，范围为训练家系支持表中的连接。风险标签用于定位复核区域。

RNA 计数要求 `BQ≥30`、`MAPQ≥20`、`NH=1`、正确配对，按片段名称合并同一位点的双端支持；双端碱基冲突单独统计。过滤计数单位为“片段或比对与位点的组合”，一个片段可以覆盖多个 SNP。详见 [count_filter_audit.tsv](count_filter_audit.tsv)。

受控剪接库基于 GTF 索引，并加入训练家系中至少 3 个家系支持、各自至少 5 条唯一比对读段、跨接长度≥12 bp 的同基因标准剪接连接。固定 STAR 2.7.11b、最大内含子长度 30,000 bp、索引 overhang 149；受控方案采用单遍比对及固定连接库。STAR 仍可发现新的剪接比对。[junction_audit.tsv.gz](junction_audit.tsv.gz) 保存连接筛选结果，[alignment_qc.tsv](alignment_qc.tsv) 保存各家系的新比对指标。

WASP 交换亲本差异 SNP 的等位基因并重比对；本次计数要求 `vW=1`。这一步评估等位碱基替换下的定位稳定性。多变异、重比对位置变化和缺少通过标签等损失分别记录。

概率模型为距离依赖的 SS/RS 两状态 Beta-binomial HMM。重叠基因合并为一个基因单元，每个单元选择一个总有效深度最高的 SNP；相同深度按位置排序。模型计入深度上限 50，R 支持按比例折算并取最近整数。SS 发射均值 0.005、浓度 200；对称转移概率为 `(1-exp(-2×rate×距离Mb))/2`，初始两状态等权。

所选参数：最低 RNA 深度 **{selected['parameters']['min_depth']}**，RS 状态中 R 读段比例均值 **{selected['parameters']['rs_mean']}**，分布浓度 **{selected['parameters']['concentration']}**，每 Mb 切换率 **{selected['parameters']['rate']}**。确定判定要求后验概率≥0.99，且 ±250 kb 内至少有 3 个独立基因单元提供有效证据。其余状态为不确定。群体基因型比例由输入证据决定。

参数使用训练家系的整基因留出预测和模拟校准选择。留出基因按基因单元标识 SHA256 的固定规则划分，全部标记共同留出。{sim_line}

[parameter_comparison.tsv](parameter_comparison.tsv) 保存全部 24 组候选参数；[selected_parameters.json](selected_parameters.json) 保存选择依据和训练、验证清单。相同锁定参数用于四种比对证据，便于评估比对条件的影响。

## 验证结果

模拟使用真实 RS 比例 20%、50%、80%，并覆盖 RNA R 比例均值 0.10、0.25、0.50、随机缺失及连续 1 Mb 缺口。强烈 R 表达降低的 0.005 场景单独列出。模拟中的遗传状态为已知真值；真实 RNA 数据采用相邻基因预测和内部一致性检查。

{simulation_details()}

8 个验证家系的留出基因结果：

| 方法 | 留出基因数（按家系、染色体累计） | 确定判定与高支持 RNA 标签的一致性 |
|---|---:|---:|
{chr(10).join(validation_rows)}

高支持 RNA 标签定义：有效深度≥20，R=0 时为 SS 支持；R、S 各≥3 且 R 比例为 10%～90% 时为 RS 支持。该一致性衡量 RNA 内部证据；强烈等位沉默及一致性的错误定位仍需要独立遗传证据评估。

## 数据文件

| 文件 | 用途 |
|---|---|
| [chromosome_summary.tsv](chromosome_summary.tsv) | 各方法、染色体的 RS 比例、可判定长度、40%～60% 有效覆盖长度 |
| [genotypes_50kb.tsv.gz](genotypes_50kb.tsv.gz) | 每家系、方法、50 kb 网格的 0/1/NA、后验概率和支持基因数 |
| [gene_evidence_calls.tsv.gz](gene_evidence_calls.tsv.gz) | 选入模型的 SNP、R/S 读数、原始深度、折算深度、基因单元及基因型 |
| [state_transitions.tsv](state_transitions.tsv) | 状态转换中点及两侧支持标记 |
| [recombination_density.tsv](recombination_density.tsv) | Figure 1C 的 200 kb 窗口转换数 |
| [heldout_gene_validation.tsv](heldout_gene_validation.tsv) | 训练和验证家系的逐染色体预测分数与一致性 |
| [simulation_results.tsv](simulation_results.tsv) | 按模拟分离概率、RNA 等位比例、参数及真实状态的错误和可判定数 |
| [simulation_calibration.tsv](simulation_calibration.tsv) | 常规模拟的两类误判率及可判定率汇总 |
| [methods.json](methods.json) | 标记、剪接库数量、输入参考摘要与试点配置 |
| [code/](code/) | 本次分析脚本与配置快照 |
| [verification.json](verification.json) | 数据计数、比例、队列和绘图输出的一致性核验 |
| [SHA256SUMS](SHA256SUMS) | 交付文件校验和 |

表格为制表符文本，`.gz` 表示 gzip 压缩。位点、网格和区块坐标采用 1 起始；密度表 `start/end` 为 0 起始半开窗口。`group` 为重叠基因合并组，`RS_mean` 等模型参数描述 RNA 读数分布。代码快照中的复现入口依赖分析环境及原始测序输入。

方法来源：Ji et al. (2023), Nature Communications, DOI `10.1038/s41467-023-40778-w`；WASP 原始论文 van de Geijn et al. (2015), Nature Methods, DOI `10.1038/nmeth.3582`；STAR 2.7.11b 官方 WASP 实现与参数文档。
"""
    (RESULTS / "README.md").write_text(text)


def strict_report(summary, regions, selected):
    rows = []
    for method, label in LABELS.items():
        sub = summary[summary.method.eq(method)].set_index("chromosome").loc[CHROMS]
        values = [f"{r.RS_fraction_length_weighted:.1%}（{r.call_rate_length_weighted:.1%}）"
                  for r in sub.itertuples()]
        rows.append("| "+label+" | "+" | ".join(values)+" |")
    params = selected["parameters"]
    status = ("通过" if selected["simulation_pass"] else "部分场景未达到")
    near = summary[summary.method.eq("hmm_current")
                   & summary.RS_fraction_length_weighted.between(.4, .6)].chromosome.tolist()
    near_text = "、".join(c.replace("pseudochromosome_", "Chr") for c in near) or "尚无染色体"
    validation = pd.read_table(RESULTS / "heldout_gene_validation.tsv")
    validation = validation[validation.split.eq("validation")]
    compared = int(validation.compared.sum())
    discordant = int(validation.discordant.sum())
    agreement = 1-discordant/compared if compared else np.nan
    text = f"""# 32 家系：严格标记与概率分型对照

分析日期：{datetime.now().astimezone().date().isoformat()}。固定 32 个家系，覆盖 7 个批次；24 个训练家系、8 个验证家系。该目录保存使用现有 RNA 比对、严格清理亲本 SNP 和概率分型的阶段结果。

## RS 比例

概率分型后，**{near_text}** 的长度加权RS比例进入40%～60%区间。各区域的分离形状和有效覆盖见下图及重点区域表。

该结果表明，分型方法能够改变RS比例估计，同时保留了明显的区域高峰和低谷。遗传分离与RNA等位表达对这些区域的贡献，需要结合后代DNA分型区分。

各列显示长度加权 RS 比例，括号内为可判定长度比例：

| 方法 | Chr1 | Chr2 | Chr3 |
|---|---|---|---|
{chr(10).join(rows)}

![Figure 1C 对照](figure1C_comparison.png)

[对照图 PDF](figure1C_comparison.pdf) · [染色体汇总图](chromosome_summary.png)

{comparison_details(summary, regions, "hmm_current")}

"""
    for method, label in LABELS.items():
        text += f"- {label}：[PNG](figure1C_{method}.png)、[PDF](figure1C_{method}.pdf)。\n"
    text += f"""

RS 比例为 `RS/(SS+RS)`；图的下方及右侧展示可判定范围。50% 虚线为理论参考，灰色带为各位置有效家系数对应的二项分布 95% 点位抽样参考带。32 家系按批次、比对率和深度分层，并纳入已有诊断案例。

## 方法

亲本 R 为 22i，S 为 SSi。使用 215,879 个严格 SNP：A/C/G/T 纯合差异，双亲各自 DP≥10、GQ≥30、AD 支持比例≥98%。RNA 计数要求 BQ≥30、MAPQ≥20、NH=1、正确配对，并按片段名称合并双端支持，冲突单列。

概率模型先将重叠基因合并为一个基因单元，再从每个单元选择一个有效深度最高的 SNP，计入模型的深度上限为 50。所选最低深度为 {params['min_depth']}，RS 状态中 R 读段比例均值为 {params['rs_mean']}，浓度为 {params['concentration']}，每 Mb 切换率为 {params['rate']}。SS 发射均值固定为 0.005、浓度 200。确定判定要求后验概率≥0.99，且 ±250 kb 内有至少 3 个独立基因单元支持。

参数按已知遗传状态模拟与训练家系的整基因留出预测选择。常规模拟的“两类确定判定误判率各≤1%”条件：**{status}**。完整设置见 [selected_parameters.json](selected_parameters.json)，24 组候选结果见 [parameter_comparison.tsv](parameter_comparison.tsv)。

模拟真实 RS 比例包含 20%、50%、80%；RNA 等位比例、测序深度、随机缺失和连续缺口分别变化。极强 R 表达降低单独评估。真实数据的高支持标签和邻近预测衡量 RNA 内部一致性；后代 DNA 可提供外部准确率校准。

8个验证家系中，达到高支持条件且可比较的留出基因共 **{compared:,}** 个，预测与RNA标签一致性为 **{agreement:.2%}**，其中 **{discordant}** 个标签不一致。高支持条件为深度≥20；R=0提供SS支持，R、S各≥3且R占10%～90%提供RS支持。

{simulation_details()}

## 数据在哪里

- [样本与分组](samples.tsv)：32 个家系、7 个批次、训练及验证分组。
- [染色体汇总](chromosome_summary.tsv)：RS 比例、可判定范围及接近 50% 的有效覆盖长度。
- [逐位置计数](genotype_ratio.tsv)：每 50 kb 的 SS、RS、不确定数量、可判定率和固定分母上下界。
- [共同可判定位置比较](matched_callability_comparison.tsv)：SS→RS、RS→SS 与比例变化。
- [重点区域](focus_regions.tsv)：既有高峰、低谷和比对异常案例。
- [逐家系分型](genotypes_50kb.tsv.gz)：0=SS、1=RS、空值=不确定，含后验概率和支持基因数。
- [模型输入与基因判定](gene_evidence_calls.tsv.gz)：所选 SNP、基因单元、R/S 读数及判定。
- [留出基因验证](heldout_gene_validation.tsv)：分别列出训练、验证家系。
- [模拟详情](simulation_results.tsv)、[模拟校准](simulation_calibration.tsv)。
- [标记审计](marker_audit.tsv.gz)、[标记风险标签](marker_risk_annotations.tsv.gz)、[计数过滤](count_filter_audit.tsv)、[代码快照](code/)。
- [核验记录](verification.json)、[校验和](SHA256SUMS)。

同一批家系的受控剪接及 WASP 全量读段重比对结果将保存在上一级结果目录，便于继续比较各步骤的影响。
"""
    (RESULTS / "README.md").write_text(text)


def verify(ratio, summary):
    samples = pd.read_table(RESULTS / "samples.tsv")
    calls = pd.read_table(RESULTS / "genotypes_50kb.tsv.gz")
    parameters = json.loads((RESULTS / "selected_parameters.json").read_text())
    checks = {
        "exactly_32_families": len(samples) == 32 and samples["sample"].nunique() == 32,
        "seven_batches": samples.batch.nunique() == 7,
        "24_training_8_validation": samples.split.value_counts().to_dict() == {"training": 24, "validation": 8},
        "only_locked_families": set(calls["sample"]) == set(samples["sample"]),
        "expected_methods": set(calls.method) == set(LABELS),
        "no_duplicate_calls": not calls.duplicated(["sample", "method", "chromosome", "position"]).any(),
        "32_rows_per_grid": bool(calls.groupby(["method", "chromosome", "position"]).size().eq(32).all()),
        "valid_states": set(calls.genotype.dropna()) <= {0, 1},
        "fixed_denominator": bool((ratio.SS + ratio.RS + ratio.uncertain).eq(32).all()),
        "RS_denominator": bool(np.allclose(ratio.RS_fraction, ratio.RS/ratio.called.replace(0, np.nan), equal_nan=True)),
        "bounds": bool((ratio.RS_lower <= ratio.RS_upper).all() and ratio.RS_upper.le(1).all()),
        "all_chromosomes": set(ratio.chromosome) == set(CHROMS) and len(summary) == len(LABELS)*3,
        "population_ratio_excluded_from_selection": parameters["population_RS_fraction_used_for_selection"] is False,
        "figure_files": all((RESULTS / f"figure1C_{m}.{e}").is_file() for m in LABELS for e in ["png", "pdf"]),
    }
    # Reconstruct the plotting counts directly from individual genotype rows.
    reconstructed = calls.assign(is_rs=calls.genotype.eq(1), is_ss=calls.genotype.eq(0)).groupby(
        ["method", "chromosome", "position"])[["is_rs", "is_ss"]].sum()
    indexed = ratio.set_index(["method", "chromosome", "position"]).loc[reconstructed.index]
    checks["plot_counts_reconstructed"] = bool(np.array_equal(reconstructed.is_rs, indexed.RS)
                                               and np.array_equal(reconstructed.is_ss, indexed.SS))
    checks["regular_50kb_grid"] = all(
        group.position.min() == 1 and (np.diff(np.sort(group.position.unique())) == 50000).all()
        for _, group in ratio.groupby(["method", "chromosome"]))
    model_calls = calls[calls.method.str.startswith("hmm_") & calls.genotype.notna()]
    checks["posterior_and_local_support"] = bool(
        model_calls.support_genes.ge(3).all()
        and model_calls.loc[model_calls.genotype.eq(0), "posterior_RS"].le(.01).all()
        and model_calls.loc[model_calls.genotype.eq(1), "posterior_RS"].ge(.99).all())
    weights = ratio.set_index(["method", "chromosome", "position"]).cell_length
    weighted = calls.join(weights, on=["method", "chromosome", "position"])
    summary_checks = []
    for row in summary.itertuples():
        sub = weighted[weighted.method.eq(row.method) & weighted.chromosome.eq(row.chromosome)]
        rs = sub.loc[sub.genotype.eq(1), "cell_length"].sum()
        ss = sub.loc[sub.genotype.eq(0), "cell_length"].sum()
        total = sub.cell_length.sum()
        fraction = rs/(ss+rs) if ss+rs else np.nan
        summary_checks.append(np.allclose(
            [fraction, (rs+ss)/total, rs/total, (total-ss)/total],
            [row.RS_fraction_length_weighted, row.call_rate_length_weighted, row.RS_lower, row.RS_upper],
            equal_nan=True))
    checks["weighted_summary_from_families"] = bool(all(summary_checks))
    links = re.findall(r"\]\(([^)]+)\)", (RESULTS / "README.md").read_text())
    checks["relative_links"] = all(not p.startswith("/") and (RESULTS / p).exists()
                                  for p in links if p != "verification.json" and p != "SHA256SUMS")
    result = dict(passed=all(checks.values()), checks=checks,
                  sample_count=32, method_count=len(LABELS), genotype_rows=len(calls),
                  verified_links=len(links))
    (RESULTS / "verification.json").write_text(json.dumps(result, indent=2)+"\n")
    if not result["passed"]:
        raise ValueError(result)
    lines = []
    for path in sorted(RESULTS.rglob("*")):
        if path.is_file() and path.name != "SHA256SUMS":
            lines.append(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.relative_to(RESULTS)}")
    (RESULTS / "SHA256SUMS").write_text("\n".join(lines)+"\n")
    print(json.dumps(result, indent=2))


def main():
    global RESULTS, LABELS
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", help="Path to rs-pilot.yaml configuration")
    parser.add_argument("--strict-only", action="store_true")
    args = parser.parse_args()
    if args.config:
        configure(args.config)
    if args.strict_only:
        RESULTS = RESULTS / "strict_only"
        LABELS = {k: v for k, v in LABELS.items() if k in ["baseline", "strict_blocks", "hmm_current"]}
    setup_plot()
    ratio = pd.read_table(RESULTS / "genotype_ratio.tsv")
    summary = pd.read_table(RESULTS / "chromosome_summary.tsv")
    density = pd.read_table(RESULTS / "recombination_density.tsv")
    for method in LABELS:
        method_plot(method, ratio, density)
    comparison_plot(ratio)
    summary_plot(summary)
    regions = region_summary(ratio)
    selected = json.loads((RESULTS / "selected_parameters.json").read_text())
    if args.strict_only:
        strict_report(summary, regions, selected)
    else:
        markdown_report(summary, regions, selected)
    verify(ratio, summary)


if __name__ == "__main__":
    main()
