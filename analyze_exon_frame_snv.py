import pandas as pd
import matplotlib.pyplot as plt
import sys
# ======================
# 读入 SNP + Exon 信息
# ======================
input_file = sys.argv[1]
df = pd.read_csv(input_file)  # 这里替换为真实文件名

# ====================================
# 1. 计算 Exon 长度 & 判断是否 3n
# ====================================
df["ExonLength"] = (df["ExonEnd"] - df["ExonStart"]).abs()
df["FrameStatus"] = df["ExonLength"].apply(lambda x: "In-frame (3n)" if x % 3 == 0 else "Out-of-frame")

# ====================================
# 2. 计算 SNV 到 Exon 边界的距离分类
# ====================================
df["dist_to_start"] = (df["Position"] - df["ExonStart"]).abs()
df["dist_to_end"] = (df["Position"] - df["ExonEnd"]).abs()

def classify_distance(row):
    if row["dist_to_start"] <= 3 or row["dist_to_end"] <= 3:
        return "<=3bp"
    elif (3 < row["dist_to_start"] <= 69) or (3 < row["dist_to_end"] <= 69):
        return "3~69bp"
    else:
        return ">69bp"

df["SNV_Distance_Class"] = df.apply(classify_distance, axis=1)

# ========================
# 3. 绘制饼图 1: Frame 状态
# ========================
frame_counts = df["FrameStatus"].value_counts()
total_n1 = frame_counts.sum()

plt.figure(figsize=(5, 5))
plt.pie(frame_counts, labels=frame_counts.index, autopct='%1.1f%%')
plt.title(f"In-frame vs Out-of-frame (N={total_n1})")
plt.savefig("exon_frame_status_pie.png", dpi=300)
plt.close()

# ==============================
# 4. 绘制饼图 2: SNV 距离分类
# ==============================
dist_counts = df["SNV_Distance_Class"].value_counts()
total_n2 = dist_counts.sum()

plt.figure(figsize=(5, 5))
plt.pie(dist_counts, labels=dist_counts.index, autopct='%1.1f%%')
plt.title(f"SNV Distance to Exon Boundaries (N={total_n2})")
plt.savefig("snv_distance_class_pie.png", dpi=300)
plt.close()

print("✅ 完成！生成以下文件：")
print(" - exon_frame_status_pie.png")
print(" - snv_distance_class_pie.png")
