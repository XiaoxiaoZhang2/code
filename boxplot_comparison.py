#!/usr/bin/env python3
"""
compare_scores_phase.py

Usage:
    python compare_scores_phase.py -b benign.tsv -p pathogenic.tsv -o output_prefix

Produces:
 - <output_prefix>_trusted_phase_boxplot.png
 - <output_prefix>_stats.tsv
"""

import argparse
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
import sys

# -----------------------
# 参数解析
# -----------------------
parser = argparse.ArgumentParser(description="Compare Before/After trusted scores by Phase (Phase-0 / Phase-1/2)")
parser.add_argument("-b", "--benign", required=True, help="Benign input file (tsv or csv)")
parser.add_argument("-p", "--pathogenic", required=True, help="Pathogenic input file (tsv or csv)")
parser.add_argument("-o", "--output", required=True, help="Output prefix")
args = parser.parse_args()

# -----------------------
# 读取表（自动识别分隔符）
# -----------------------
def read_table(path):
    try:
        # pandas can infer separators with sep=None using python engine
        df = pd.read_csv(path, sep=None, engine="python")
    except Exception:
        # fallback to tab
        df = pd.read_csv(path, sep="\t", engine="python")
    return df

try:
    benign = read_table(args.benign)
    patho = read_table(args.pathogenic)
except Exception as e:
    print(f"[ERROR] Failed to read input files: {e}", file=sys.stderr)
    sys.exit(1)

# -----------------------
# 必需列检查
# -----------------------
required = ["BeforeScore_trusted", "AfterScore_trusted", "FrameStatus"]
missing_b = [c for c in required if c not in benign.columns]
missing_p = [c for c in required if c not in patho.columns]
if missing_b:
    print(f"[ERROR] Benign file missing columns: {missing_b}", file=sys.stderr)
    sys.exit(1)
if missing_p:
    print(f"[ERROR] Pathogenic file missing columns: {missing_p}", file=sys.stderr)
    sys.exit(1)

# -----------------------
# FrameStatus 映射
# -----------------------
status_map = {
    "In-frame": "Phase-0 exon",
    "in-frame": "Phase-0 exon",
    "IN-FRAME": "Phase-0 exon",
    "Out-of-shift": "Phase-1/2 exon",
    "out-of-shift": "Phase-1/2 exon",
    "OUT-OF-SHIFT": "Phase-1/2 exon",
    # 若存在其他小写/不同拼写可一并加入
}

def map_frame_status(df):
    df = df.copy()
    # ensure string
    df["FrameStatus"] = df["FrameStatus"].astype(str)
    df["FrameStatus"] = df["FrameStatus"].replace(status_map)
    return df

benign = map_frame_status(benign)
patho = map_frame_status(patho)

# -----------------------
# 数据清理
# -----------------------
def clean_df(df):
    df2 = df.copy()
    df2 = df2.dropna(subset=["BeforeScore_trusted", "AfterScore_trusted", "FrameStatus"])
    # reset index to avoid duplicate-index problems later
    df2 = df2.reset_index(drop=True)
    return df2

benign = clean_df(benign)
patho = clean_df(patho)

# -----------------------
# 良性抽样 10%（至少 50）
# -----------------------
if len(benign) == 0:
    print("[WARN] Benign dataset is empty after cleaning.", file=sys.stderr)
    benign_sample = benign.copy()
else:
    samp_n = max(int(len(benign) * 0.10), 50)
    samp_n = min(samp_n, len(benign))
    benign_sample = benign.sample(n=samp_n, random_state=42).reset_index(drop=True)

# -----------------------
# 添加类型标签并合并
# -----------------------
benign_sample["Type"] = "Benign"
patho["Type"] = "Pathogenic"

combined = pd.concat([benign_sample, patho], ignore_index=True)

# -----------------------
# 构造 Group 列： "Benign - Phase-0 exon" 等
# -----------------------
combined["FrameStatus"] = combined["FrameStatus"].astype(str)
combined["Group"] = combined["Type"] + " - " + combined["FrameStatus"]

# 期望顺序（优先 Benign then Pathogenic, 每者 Phase-0 then Phase-1/2）
preferred = [
    "Benign - Phase-0 exon",
    "Benign - Phase-1/2 exon",
    "Pathogenic - Phase-0 exon",
    "Pathogenic - Phase-1/2 exon"
]

# 仅保留存在的组，按 preferred 顺序排列
existing = [g for g in preferred if g in combined["Group"].unique()]
if not existing:
    print("[ERROR] No matching groups found after mapping FrameStatus.", file=sys.stderr)
    sys.exit(1)

# set categorical with order
combined = combined[combined["Group"].isin(existing)].copy()
combined["Group"] = pd.Categorical(combined["Group"], categories=existing, ordered=True)

# -----------------------
# 安全 Wilcoxon（配对）函数
# -----------------------
def safe_wilcoxon(before, after, min_n=3):
    b = pd.Series(before).astype(float).reset_index(drop=True)
    a = pd.Series(after).astype(float).reset_index(drop=True)
    mask = np.isfinite(b) & np.isfinite(a)
    b = b[mask]
    a = a[mask]
    if len(b) < min_n:
        return np.nan
    diff = a - b
    # 如果差值几乎全为0（数值上无差异），返回 nan
    if np.isclose(diff, 0, atol=1e-12).all():
        return np.nan
    try:
        p = wilcoxon(b, a).pvalue
    except Exception:
        p = np.nan
    return p

# -----------------------
# 统计每组 p, delta_median, n
# -----------------------
stats = []
for grp in existing:
    sub = combined[combined["Group"] == grp]
    n = len(sub)
    if n == 0:
        stats.append({"Group": grp, "p": np.nan, "delta_median": np.nan, "n": 0})
        continue
    p = safe_wilcoxon(sub["BeforeScore_trusted"], sub["AfterScore_trusted"])
    delta_median = sub["AfterScore_trusted"].median() - sub["BeforeScore_trusted"].median()
    stats.append({"Group": grp, "p": p, "delta_median": delta_median, "n": n})

stats_df = pd.DataFrame(stats).set_index("Group").reindex(existing)

# -----------------------
# 构建绘图长表（Before/After）
# -----------------------
before_df = combined[["Group", "BeforeScore_trusted"]].rename(columns={"BeforeScore_trusted": "Score"})
before_df["Condition"] = "WT"
after_df = combined[["Group", "AfterScore_trusted"]].rename(columns={"AfterScore_trusted": "Score"})
after_df["Condition"] = "SNV"
plot_df = pd.concat([before_df, after_df], ignore_index=True)
plot_df["Group"] = pd.Categorical(plot_df["Group"], categories=existing, ordered=True)

# -----------------------
# 绘图：箱线图（不显示离群点），减少 x 轴字体大小
# -----------------------
sns.set(style="whitegrid", font_scale=1.05)
plt.figure(figsize=(10, 6))

# 指定颜色映射（避免 palette 警告）
palette = {"WT": sns.color_palette("Set2")[0], "SNV": sns.color_palette("Set2")[1]}

ax = sns.boxplot(
    x="Group",
    y="Score",
    hue="Condition",
    data=plot_df,
    showfliers=False,
    palette=palette,
    width=0.6
)

# -----------------------
# 统一注释高度（p, Δmedian, n），防止重叠：固定三个高度
# -----------------------
ymax = plot_df["Score"].max()
ymin = plot_df["Score"].min()
yrange = ymax - ymin if (ymax - ymin) != 0 else 1.0
base = ymax + 0.08 * yrange
gap = 0.04 * yrange
p_h = base
d_h = base - gap
n_h = base - 2*gap

# 在每个组上方添加三行注释（按绘图顺序 existing）
for i, grp in enumerate(existing):
    row = stats_df.loc[grp]
    p = row["p"]
    delta = row["delta_median"]
    n = int(row["n"])

    # p 文本格式
    if pd.isna(p):
        p_text = "p = n.s."
    elif p < 1e-3:
        p_text = f"p = {p:.1e}"
    else:
        p_text = f"p = {p:.3f}"

    d_text = f"Δmedian = {delta:.3f}" if not pd.isna(delta) else "Δmedian = n/a"
    n_text = f"n = {n}"

    ax.text(i, p_h, p_text, ha="center", va="bottom", fontsize=9, color="black")
    ax.text(i, d_h, d_text, ha="center", va="bottom", fontsize=9, color="black")
    ax.text(i, n_h, n_text, ha="center", va="bottom", fontsize=9, color="gray")

# 美化与图例放置
ax.set_xlabel("")
ax.set_ylabel("Trusted Score")
plt.xticks(rotation=15, fontsize=9)
ax.legend(title="", loc='upper left', bbox_to_anchor=(1.02, 1))
plt.tight_layout(rect=[0, 0, 0.85, 1.0])

# -----------------------
# 输出图像与统计表
# -----------------------
out_png = f"{args.output}_trusted_phase_boxplot.png"
out_stats = f"{args.output}_stats.tsv"
plt.savefig(out_png, dpi=300, bbox_inches="tight")
plt.close()

stats_df.to_csv(out_stats, sep="\t", float_format="%.6g")

print(f"[OK] Plot saved to: {out_png}")
print(f"[OK] Stats saved to: {out_stats}")
print(stats_df)
