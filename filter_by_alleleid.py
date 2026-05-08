#!/usr/bin/env python3
import pandas as pd
import argparse

# ---------------- Argument Parser ----------------
parser = argparse.ArgumentParser(description="Filter CSV rows based on AlleleID list from TSV file")
parser.add_argument("tsv_file", help="Input TSV file containing AlleleID column")
parser.add_argument("csv_file", help="Input CSV file containing AlleleID column")
parser.add_argument("output_csv", help="Output CSV file for filtered results")
args = parser.parse_args()

# ---------------- Read Files ----------------
# 读取 TSV 文件（含 AlleleID）
df_tsv = pd.read_csv(args.tsv_file, sep="\t")

# 读取 CSV 文件
df_csv = pd.read_csv(args.csv_file)

# ---------------- Extract Matching IDs ----------------
# 获取 TSV 中的 AlleleID 列表
allele_ids = df_tsv['AlleleID'].unique()

# 筛选 CSV 文件中 AlleleID 属于该列表的行
df_filtered = df_csv[df_csv['AlleleID'].isin(allele_ids)].copy()

# ---------------- Output ----------------
df_filtered.to_csv(args.output_csv, index=False)

print(f"✅ 输出完成：{args.output_csv}")
print(f"原始 CSV 行数: {len(df_csv)} | 匹配行数: {len(df_filtered)}")
