#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
import subprocess
import tempfile
import os
import matplotlib.pyplot as plt

# ======================
# 调用 MaxEntScan 的函数
# ======================
def run_maxentscan(seq, splice_type="donor"):
    """运行 MaxEntScan，返回分值"""
    seq = seq.upper()
    script = "score5.pl" if splice_type == "donor" else "score3.pl"

    # 写入临时文件
    with tempfile.NamedTemporaryFile("w+", delete=False) as tmp:
        tmp.write(seq + "\n")
        tmp_path = tmp.name

    try:
        result = subprocess.run(
            ["perl", script, tmp_path],
            capture_output=True, text=True, check=True
        )
        score = result.stdout.strip().split()[-1]
        return float(score)
    except Exception as e:
        print(f"⚠️ MaxEntScan 计算失败 ({splice_type}): {e}")
        return None
    finally:
        os.remove(tmp_path)


# ======================
# 主处理函数
# ======================
def process_file(file, splice_type):
    print(f"\n📂 正在处理 {file} ({splice_type}) ...")
    df = pd.read_csv(file)

    ref_scores, alt_scores = [], []

    for _, row in df.iterrows():
        ref_seq = row["SpliceSeq_Ref"]
        alt_seq = row["SpliceSeq_Alt"]

        if not isinstance(ref_seq, str) or not isinstance(alt_seq, str):
            ref_scores.append(None)
            alt_scores.append(None)
            continue

        ref_score = run_maxentscan(ref_seq, splice_type)
        alt_score = run_maxentscan(alt_seq, splice_type)

        ref_scores.append(ref_score)
        alt_scores.append(alt_score)

    df["Score_Ref"] = ref_scores
    df["Score_Alt"] = alt_scores

    outfile = file.replace(".csv", "_withScore.csv")
    df.to_csv(outfile, index=False)
    print(f"✅ 结果已保存到 {outfile}")

    return df


# ======================
# 绘制柱状图
# ======================
def plot_scores(donor_df, acceptor_df):
    fig, axes = plt.subplots(2, 1, figsize=(8, 10), sharex=True)

    for ax, (df, title) in zip(axes, [(donor_df, "Donor"), (acceptor_df, "Acceptor")]):
        categories = ["Pathogenic", "Benign", "Other"]
        x = range(len(categories))

        ref_means, alt_means, diffs = [], [], []
        for cat in categories:
            sub = df[df["ClinClass"] == cat]
            ref_mean = sub["Score_Ref"].mean()
            alt_mean = sub["Score_Alt"].mean()
            ref_means.append(ref_mean)
            alt_means.append(alt_mean)
            diffs.append(alt_mean - ref_mean)

        width = 0.35
        ax.bar([i - width/2 for i in x], ref_means, width, label="Ref")
        ax.bar([i + width/2 for i in x], alt_means, width, label="Alt")

        # 添加均值标签
        for i, (r, a, d) in enumerate(zip(ref_means, alt_means, diffs)):
            if pd.notna(r):
                ax.text(i - width/2, r, f"{r:.2f}", ha="center", va="bottom", fontsize=8)
            if pd.notna(a):
                ax.text(i + width/2, a, f"{a:.2f}", ha="center", va="bottom", fontsize=8)
            ax.text(i, max(r, a) + 0.5, f"Δ={d:.2f}", ha="center", va="bottom", fontsize=8, color="red")

        ax.set_title(f"Average score comparison of {title}")
        ax.set_xticks(x)
        ax.set_xticklabels(categories)
        ax.set_ylabel("MaxEntScan Score")
        ax.legend()

    plt.tight_layout()
    plt.savefig("SpliceScore_comparison.png")
    print("📊 图像已保存为 SpliceScore_comparison.png")


# ======================
# 主入口
# ======================
if __name__ == "__main__":
    donor_df = process_file("SNVs_donor_withseq.csv", "donor")
    acceptor_df = process_file("SNVs_acceptor_withseq.csv", "acceptor")
    plot_scores(donor_df, acceptor_df)
