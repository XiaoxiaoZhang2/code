import pandas as pd
import sys

# ===== 文件路径 =====
file1 = sys.argv[1]  
file2 = sys.argv[2]  
output_file = sys.argv[3]

# ===== 读取数据 =====
df1 = pd.read_csv(file1)
df2 = pd.read_csv(file2)

# ===== 标准化字段名称和格式 =====
df1["Transcript_ID"] = df1["gene_transcript"]
df1["Start"] = df1["Start"].astype(int)
df1["End"] = df1["End"].astype(int)

df2["Start"] = df2["Start"].astype(int)
df2["End"] = df2["End"].astype(int)

# ===== 构造主键用于匹配 =====
key_cols = ["Chrom", "Start", "End", "Transcript_ID"]

df1["key"] = df1[key_cols].astype(str).agg("_".join, axis=1)
df2["key"] = df2[key_cols].astype(str).agg("_".join, axis=1)

# ===== 构建映射表并替换 =====
iri_map = df2.set_index("key")["IRI"].to_dict()
matched_count = df1["key"].isin(iri_map).sum()

df1["Predicted_Splicing_Rate"] = df1["key"].map(iri_map).combine_first(df1["Predicted_Splicing_Rate"])

# ===== 清理辅助列并保存 =====
df1.drop(columns=["key", "Transcript_ID"], inplace=True)
df1.to_csv(output_file, index=False)

# ===== 输出信息 =====
print(f"✅ 已完成替换，保存至：{output_file}")
print(f"🔍 在文件2中找到并替换的 intron 数量为：{matched_count} / {len(df1)}")
