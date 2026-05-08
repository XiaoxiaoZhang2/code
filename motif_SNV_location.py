import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import logomaker
import os

# -----------------------------
# 1. 读取数据并转换为大写
# -----------------------------
df = pd.read_csv("acceptor_sequence.csv", sep="\t")
df["SpliceSeq_Ref_upper"] = df["SpliceSeq_Ref"].str.upper()
df["SpliceSeq_Alt_upper"] = df["SpliceSeq_Alt"].str.upper()

# 创建保存目录
os.makedirs("motif_plots", exist_ok=True)
os.makedirs("SNV_position_plots", exist_ok=True)

# -----------------------------
# 2. 绘制并保存Motif图
# -----------------------------
classes = df["ClinClass"].unique()

for c in classes:
    subset = df[df["ClinClass"] == c]
    
    for col in ["SpliceSeq_Ref_upper", "SpliceSeq_Alt_upper"]:
        sequences = subset[col].tolist()
        
        # 构建计数矩阵
        counts_matrix = pd.DataFrame([list(seq) for seq in sequences])
        counts_matrix = counts_matrix.apply(lambda x: pd.Series(x).value_counts(), axis=0).fillna(0)
        
        # 绘制motif
        plt.figure(figsize=(12,4))
        logo = logomaker.Logo(counts_matrix.T)
        plt.title(f"{c} - {col}")
        plt.tight_layout()
        
        # 保存图像
        filename = f"motif_plots/{c}_{col}.png"
        plt.savefig(filename, dpi=300)
        plt.close()

# -----------------------------
# 3. 统计SNV位置占比并保存柱状图
# -----------------------------
position_counts = {c: [] for c in classes}

for c in classes:
    subset = df[df["ClinClass"] == c]
    pos_list = []
    for seq in subset["SpliceSeq_Ref"].tolist():
        pos = [i for i, s in enumerate(seq) if s.islower()]
        pos_list.extend(pos)
    position_counts[c] = pos_list

# 绘制柱状图
plt.figure(figsize=(12,4))
for c in classes:
    counts = np.bincount(position_counts[c])
    freqs = counts / counts.sum()
    plt.bar(np.arange(len(freqs)), freqs, alpha=0.5, label=c)

plt.xlabel("SNV location")
plt.ylabel("percent")
plt.title("Distribution of different ClinClass SNV positions")
plt.legend()
plt.tight_layout()

# 保存柱状图
plt.savefig("SNV_position_plots/SNV_position_distribution.png", dpi=300)
plt.close()

