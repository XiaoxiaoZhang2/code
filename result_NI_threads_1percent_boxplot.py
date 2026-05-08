#!/usr/bin/env python
# -*- coding: utf-8 -*-

import argparse
import logging
import random
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq, MutableSeq
from tqdm import tqdm
import matplotlib.pyplot as plt


# ---------------- 日志 ----------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
)


# ---------------- 读取基因组 ----------------
def load_genome(fasta_file):
    logging.info("📥 加载基因组序列...")
    genome = SeqIO.to_dict(SeqIO.parse(fasta_file, "fasta"))
    logging.info(f"✅ 加载完成，共 {len(genome)} 条染色体/contig")
    return genome


# ---------------- 读取 NI 表 ----------------
def load_ni_table(ni_file):
    logging.info("📥 加载 NI 打分表...")
    ni_df = pd.read_csv(
        ni_file, sep="\t", header=None, names=["Hexamer", "Score", "Trusted"], dtype=str
    )
    ni_df["Score"] = pd.to_numeric(ni_df["Score"], errors="coerce")
    ni_df["Trusted"] = pd.to_numeric(ni_df["Trusted"], errors="coerce")
    ni_dict = ni_df.set_index("Hexamer").to_dict(orient="index")
    logging.info(f"✅ 加载完成，共 {len(ni_dict)} 个 hexamers")
    return ni_dict


# ---------------- 读取 ClinVar ----------------
def load_clinvar_file(clinvar_file):
    logging.info("📥 加载 ClinVar 文件...")
    df = pd.read_csv(clinvar_file, sep="\t", dtype=str, low_memory=False)
    # 去重，防止 set_index 报错
    df = df.drop_duplicates(subset=["#AlleleID"], keep="first")
    df = df.rename(columns={"#AlleleID": "AlleleID"})
    return df.set_index("AlleleID").to_dict(orient="index")


# ---------------- 病原性分类 ----------------
def classify_significance(sig):
    pathogenic = ["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"]
    benign = ["Benign", "Likely benign", "Benign/Likely benign"]

    if sig in pathogenic:
        return "Pathogenic"
    elif sig in benign:
        return "Benign"
    else:
        return "Other"


# ---------------- 计算 hexamer 平均分 ----------------
def calc_hexamer_score(seq, ni_dict, trusted_only=False):
    seq = seq.upper()
    scores = []
    for i in range(len(seq) - 5):
        hexamer = seq[i : i + 6]
        if hexamer in ni_dict:
            s = ni_dict[hexamer]["Score"]
            t = ni_dict[hexamer]["Trusted"]
            if trusted_only and t != 0:
                continue
            scores.append(s)
    return np.mean(scores) if scores else np.nan


# ---------------- 单个 SNV 处理 ----------------
def process_single_snv(row, genome, ni_dict, trusted_only=False):
    try:
        allele_id = str(row["AlleleID"])
        chrom = f"chr{row['Chromosome']}" if not str(row["Chromosome"]).startswith("chr") else str(row["Chromosome"])
        pos = int(row["Position"])
        exon_start = int(float(row["ExonStart"]))
        exon_end = int(float(row["ExonEnd"]))
        strand = row.get("Strand", "+")

        if chrom not in genome:
            return None

        exon_seq = genome[chrom][exon_start - 1 : exon_end]
        if strand == "-":
            exon_seq = exon_seq.reverse_complement()

        ref_base = row.get("ReferenceAlleleVCF", "")
        alt_base = row.get("AlternateAlleleVCF", "")

        snv_pos = pos - exon_start
        if snv_pos < 0 or snv_pos >= len(exon_seq):
            return None

        # 替换碱基
        exon_seq_alt = MutableSeq(str(exon_seq))
        exon_seq_alt[snv_pos] = alt_base
        exon_seq_alt = Seq(str(exon_seq_alt))  # ✅ 修复 tomutable/toseq 的 bug

        # 提取 SNV ±5bp
        left = max(0, snv_pos - 5)
        right = min(len(exon_seq), snv_pos + 6)
        ref_window = exon_seq[left:right]
        alt_window = exon_seq_alt[left:right]

        # NI 分数
        ref_score = calc_hexamer_score(str(ref_window), ni_dict, trusted_only)
        alt_score = calc_hexamer_score(str(alt_window), ni_dict, trusted_only)

        return {
            "AlleleID": allele_id,
            "ExonID": row["ExonID"],
            "TranscriptID": row["TranscriptID"],
            "ClinicalSignificance": row.get("ClinicalSignificance", "NA"),
            "Class": classify_significance(row.get("ClinicalSignificance", "")),
            "BeforeScore": ref_score,
            "AfterScore": alt_score,
        }
    except Exception as e:
        logging.error(f"❌ 单个 SNV 处理失败 ({row}): {e}")
        return None


# ---------------- 主分析 ----------------
def analyze_snvs(snv_file, clinvar_file, fasta_file, ni_file, output_prefix, threads=8, fraction=1.0):
    logging.info("📥 加载输入文件...")
    snv_df = pd.read_csv(snv_file, dtype=str)
    if fraction < 1.0:
        snv_df = snv_df.sample(frac=fraction, random_state=42)
    logging.info(f"📉 抽样后 SNV 数: {len(snv_df)}")

    clinvar_dict = load_clinvar_file(clinvar_file)
    snv_df["ClinicalSignificance"] = snv_df["AlleleID"].map(lambda x: clinvar_dict.get(str(x), {}).get("ClinicalSignificance", "NA"))
    snv_df["ReferenceAlleleVCF"] = snv_df["AlleleID"].map(lambda x: clinvar_dict.get(str(x), {}).get("ReferenceAlleleVCF", "N"))
    snv_df["AlternateAlleleVCF"] = snv_df["AlleleID"].map(lambda x: clinvar_dict.get(str(x), {}).get("AlternateAlleleVCF", "N"))

    genome = load_genome(fasta_file)
    ni_dict = load_ni_table(ni_file)

    results = []
    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = {executor.submit(process_single_snv, row, genome, ni_dict, False): idx for idx, row in snv_df.iterrows()}
        for future in tqdm(as_completed(futures), total=len(futures), desc="🔄 处理 SNVs"):
            res = future.result()
            if res:
                results.append(res)

    results_df = pd.DataFrame(results)
    logging.info(f"✅ SNV 处理完成, 结果大小: {results_df.shape}")
    results_df.to_csv(f"{output_prefix}_results.csv", index=False)

    # ---------------- 绘图 ----------------
    if not results_df.empty:
        results_df["DeltaScore"] = results_df["AfterScore"] - results_df["BeforeScore"]

        # 柱状图 (平均值)
        plot_df = results_df.groupby("Class")["DeltaScore"].mean().reindex(["Pathogenic", "Benign", "Other"])
        plt.figure(figsize=(6, 5))
        plot_df.plot(kind="bar", color=["red", "green", "gray"])
        plt.ylabel("Average NI Score Change (After - Before)")
        plt.title("Average NI Score Change by ClinVar Class")
        plt.xticks(rotation=0)
        plt.tight_layout()
        plt.savefig(f"{output_prefix}_avg_change.png")
        logging.info(f"📊 柱状图完成: {output_prefix}_avg_change.png")

        # 箱线图 (分布)
        plt.figure(figsize=(6, 5))
        results_df.boxplot(column="DeltaScore", by="Class", grid=False,
                           boxprops=dict(color="black"),
                           medianprops=dict(color="red"),
                           whiskerprops=dict(color="black"),
                           capprops=dict(color="black"))
        plt.ylabel("NI Score Change (After - Before)")
        plt.title("Distribution of NI Score Changes")
        plt.suptitle("")  # 去掉默认标题
        plt.tight_layout()
        plt.savefig(f"{output_prefix}_boxplot.png")
        logging.info(f"📊 箱线图完成: {output_prefix}_boxplot.png")


# ---------------- 主程序入口 ----------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="NI 分数分析 (支持多线程 + 抽样)")
    parser.add_argument("--snv", required=True, help="SNV 输入文件 (含 exon 信息)")
    parser.add_argument("--clinvar", required=True, help="ClinVar 文件")
    parser.add_argument("--fasta", required=True, help="基因组 fasta 文件")
    parser.add_argument("--ni", required=True, help="NI 打分表")
    parser.add_argument("--out", required=True, help="输出前缀")
    parser.add_argument("--threads", type=int, default=8, help="线程数")
    parser.add_argument("--fraction", type=float, default=1.0, help="抽样比例 (0-1)")
    args = parser.parse_args()

    analyze_snvs(args.snv, args.clinvar, args.fasta, args.ni, args.out, args.threads, args.fraction)

