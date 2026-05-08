#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import wilcoxon
import argparse

# ----------------------
# 辅助函数
# ----------------------
def classify_frame(length):
    return "In-frame" if length % 3 == 0 else "Out-of-shift"

def classify_distance(row):
    dist_start = abs(row["Position"] - row["ExonStart"])
    dist_end = abs(row["Position"] - row["ExonEnd"])
    min_dist = min(dist_start, dist_end)
    if min_dist <= 3:
        return "<=3bp"
    elif min_dist <= 69:
        return "3~69bp"
    else:
        return ">69bp"

def plot_framewise_box(df, before_col, after_col, output_file, title_suffix=""):
    """
    在同一张图中绘制 In-frame 与 Out-of-shift 的 Before/After 箱线图
    """
    df_long = []
    for _, row in df.iterrows():
        if pd.notna(row[before_col]) and pd.notna(row[after_col]):
            df_long.append({"FrameStatus": row["FrameStatus"], "State": "Before", "Score": row[before_col]})
            df_long.append({"FrameStatus": row["FrameStatus"], "State": "After", "Score": row[after_col]})
    df_long = pd.DataFrame(df_long)

    plt.figure(figsize=(8,6))
    sns.boxplot(
        x="FrameStatus", y="Score", hue="State",
        data=df_long, palette=["skyblue", "lightgreen"]
    )
    sns.swarmplot(
        x="FrameStatus", y="Score", hue="State",
        data=df_long, dodge=True, color=".25", alpha=0.6
    )

    # 去除重复图例
    handles, labels = plt.gca().get_legend_handles_labels()
    plt.legend(handles[:2], labels[:2], title="State")

    # 分别计算每个FrameStatus的p值
    p_texts = []
    for frame_type in df["FrameStatus"].unique():
        sub = df[df["FrameStatus"] == frame_type]
        sub = sub.dropna(subset=[before_col, after_col])
        if len(sub) > 0:
            stat, p = wilcoxon(sub[before_col], sub[after_col])
            p_texts.append(f"{frame_type}: p={p:.3e} (n={len(sub)})")

    plt.title(f"{title_suffix} NI Score Change\n" + "\n".join(p_texts))
    plt.ylabel("NI Score")
    plt.xlabel("Exon Frame Status")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


# ----------------------
# 主程序
# ----------------------
def main():
    parser = argparse.ArgumentParser(description="SNV Exon Analysis with Frame-wise NI Score Boxplot")
    parser.add_argument("--csv", required=True, help="Input CSV file with SNV info")
    parser.add_argument("--tsv", required=True, help="Input TSV file with NI scores")
    parser.add_argument("-o", "--output_prefix", required=True, help="Output file prefix")
    args = parser.parse_args()

    # ----------------------
    # 1. 读取 CSV
    # ----------------------
    df = pd.read_csv(args.csv)
    df["ExonLength"] = (df["ExonEnd"] - df["ExonStart"]).abs()
    df["FrameStatus"] = df["ExonLength"].apply(classify_frame)
    df["SNV_Distance_Class"] = df.apply(classify_distance, axis=1)

    # ----------------------
    # 2. 饼图绘制
    # ----------------------
    # (1) SNV Distance 使用全部 SNV
    dist_counts_all = df["SNV_Distance_Class"].value_counts()
    plt.figure(figsize=(5,5))
    plt.pie(dist_counts_all, labels=dist_counts_all.index, autopct="%1.1f%%")
    plt.title(f"SNV Distance to Exon Boundaries (All SNVs, N={len(df)})")
    plt.savefig(f"{args.output_prefix}_snv_distance_distribution.png", dpi=300)
    plt.close()

    # (2) 过滤 distance >3bp
    filtered_df = df[df["SNV_Distance_Class"] != "<=3bp"].copy()

    # Frame 饼图使用过滤后数据
    frame_counts = filtered_df["FrameStatus"].value_counts()
    plt.figure(figsize=(5,5))
    plt.pie(frame_counts, labels=frame_counts.index, autopct="%1.1f%%")
    plt.title(f"Exon Frame Distribution (Distance>3bp, N={len(filtered_df)})")
    plt.savefig(f"{args.output_prefix}_exon_frame_distribution.png", dpi=300)
    plt.close()

    # ----------------------
    # 3. 输出过滤结果
    # ----------------------
    filtered_df.to_csv(f"{args.output_prefix}_filtered_distance_gt3.csv", index=False)

    # ----------------------
    # 4. 合并 NI Score 数据
    # ----------------------
    ni_df = pd.read_csv(args.tsv, sep="\t")
    merged_df = pd.merge(filtered_df, ni_df, on="AlleleID", how="inner")
    merged_df["Delta_trusted"] = merged_df["AfterScore_trusted"] - merged_df["BeforeScore_trusted"]

    merged_df.to_csv(f"{args.output_prefix}_filtered_score.csv", index=False)
    merged_df.to_csv(f"{args.output_prefix}_filtered_score.tsv", sep="\t", index=False)

    # ----------------------
    # 5. 绘制箱线图（Frame分类）
    # ----------------------
    # Trusted
    plot_framewise_box(
        merged_df,
        before_col="BeforeScore_trusted",
        after_col="AfterScore_trusted",
        output_file=f"{args.output_prefix}_frame_trusted_boxplot.png",
        title_suffix="Trusted"
    )

    # All
    plot_framewise_box(
        merged_df,
        before_col="BeforeScore_all",
        after_col="AfterScore_all",
        output_file=f"{args.output_prefix}_frame_all_boxplot.png",
        title_suffix="All"
    )

    print(f"✅ 绘图完成：\n- Trusted 与 All 均包含 In-frame / Frameshift 比较箱线图")


if __name__ == "__main__":
    main()
