#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import logging
import pandas as pd
import numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed
from tqdm import tqdm
from Bio import SeqIO
from Bio.Seq import Seq, MutableSeq


# ---------------- 日志设置 ---------------- #
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s"
)

# ---------------- 加载 NI 表 ---------------- #
def load_ni_table(ni_file: str) -> dict:
    ni_df = pd.read_csv(ni_file, sep="\t", header=None, names=["Hexamer", "Score", "Trusted"])
    return ni_df.set_index("Hexamer").to_dict(orient="index")

# ---------------- 加载 ClinVar 表 ---------------- #
def load_clinvar_file(clinvar_file: str) -> dict:
    df = pd.read_csv(clinvar_file, sep="\t", dtype=str, low_memory=False)

    if "#AlleleID" in df.columns:
        df = df.rename(columns={"#AlleleID": "AlleleID"})

    cols = ["AlleleID", "ClinicalSignificance", "ReferenceAlleleVCF", "AlternateAlleleVCF"]
    df = df[cols]

    # 🔹 处理重复 AlleleID：合并多个注释
    df = df.groupby("AlleleID").agg(lambda x: ";".join(x.dropna().unique())).reset_index()

    return df.set_index("AlleleID").to_dict(orient="index")

# ---------------- 加载基因组 ---------------- #
def load_fasta(fasta_file: str) -> dict:
    genome = {}
    for record in SeqIO.parse(fasta_file, "fasta"):
        chrom = record.id.split()[0]  # 处理 ">chr1 1"
        genome[chrom] = record.seq.upper()
    return genome

# ---------------- 分类函数 ---------------- #
def classify_significance(significance: str) -> str:
    if significance is None or pd.isna(significance):
        return "Other"
    significance = significance.lower()
    if any(x in significance for x in ["pathogenic", "likely pathogenic"]):
        return "Pathogenic"
    elif any(x in significance for x in ["benign", "likely benign"]):
        return "Benign"
    else:
        return "Other"

# ---------------- 计算 NI 分数 ---------------- #
def calc_hexamer_score(seq: str, ni_dict: dict, trusted_only=False) -> float:
    scores, trusteds = [], []
    for i in range(len(seq) - 5):
        hexamer = seq[i:i+6]
        if hexamer in ni_dict:
            scores.append(ni_dict[hexamer]["Score"])
            trusteds.append(ni_dict[hexamer]["Trusted"])
    if not scores:
        return np.nan
    if trusted_only:
        trusted_scores = [s for s, t in zip(scores, trusteds) if t == "0"]
        return np.mean(trusted_scores) if trusted_scores else np.nan
    return np.mean(scores)

# ---------------- 单个 SNV 处理 ---------------- #

def process_single_snv(row, genome, ni_dict, trusted_only=False):
    try:
        allele_id = str(row["AlleleID"])
        chrom = f"chr{row['Chromosome']}" if not str(row['Chromosome']).startswith("chr") else str(row['Chromosome'])
        pos = int(row["Position"])
        exon_start = int(float(row["ExonStart"]))
        exon_end = int(float(row["ExonEnd"]))
        strand = row.get("Strand", "+")  # 默认正链

        if chrom not in genome:
            logging.warning(f"⚠️ 染色体 {chrom} 不在基因组文件中，跳过 {allele_id}")
            return None

        exon_seq = genome[chrom][exon_start-1:exon_end]
        if strand == "-":
            exon_seq = exon_seq.reverse_complement()

        ref_base = row.get("ReferenceAlleleVCF", "")
        alt_base = row.get("AlternateAlleleVCF", "")

        snv_pos = pos - exon_start  # 相对于 exon 起始的索引
        if snv_pos < 0 or snv_pos >= len(exon_seq):
            logging.warning(f"⚠️ {allele_id} SNV 不在 exon 范围内，跳过")
            return None

        # 替换碱基（使用 MutableSeq + Seq 修复）
        exon_seq_alt = MutableSeq(str(exon_seq))
        exon_seq_alt[snv_pos] = alt_base
        exon_seq_alt = Seq(str(exon_seq_alt))  # ✅ 转换为 Seq 对象

        # 取突变点 ±5bp 范围
        left = max(0, snv_pos-5)
        right = min(len(exon_seq), snv_pos+6)
        ref_window = exon_seq[left:right]
        alt_window = exon_seq_alt[left:right]

        # 计算 NI 分数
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










































# ---------------- 主函数 ---------------- #
def analyze_snvs(snv_file, clinvar_file, fasta_file, ni_file, output_prefix, threads=4, fraction=1.0):
    logging.info("📥 加载输入文件...")

    snv_df = pd.read_csv(snv_file, dtype=str)
    if fraction < 1.0:
        snv_df = snv_df.sample(frac=fraction, random_state=42)
        logging.info(f"📉 抽样后 SNV 数: {len(snv_df)} ({fraction*100:.2f}%)")

    clinvar_dict = load_clinvar_file(clinvar_file)
    genome = load_fasta(fasta_file)
    ni_dict = load_ni_table(ni_file)

    snv_df["ClinicalSignificance"] = snv_df["AlleleID"].map(
        lambda x: clinvar_dict.get(str(x), {}).get("ClinicalSignificance", "NA")
    )
    snv_df["ReferenceAlleleVCF"] = snv_df["AlleleID"].map(
        lambda x: clinvar_dict.get(str(x), {}).get("ReferenceAlleleVCF", "NA")
    )
    snv_df["AlternateAlleleVCF"] = snv_df["AlleleID"].map(
        lambda x: clinvar_dict.get(str(x), {}).get("AlternateAlleleVCF", "NA")
    )

    results = []
    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = {executor.submit(process_single_snv, row, genome, ni_dict, False): idx
                   for idx, row in snv_df.iterrows()}
        for future in tqdm(as_completed(futures), total=len(futures), desc="🔄 处理 SNVs"):
            res = future.result()
            if res:
                results.append(res)

    result_df = pd.DataFrame(results)
    logging.info(f"✅ SNV 处理完成, 结果大小: {result_df.shape}")

    output_file = f"{output_prefix}_results.csv"
    result_df.to_csv(output_file, index=False)
    logging.info(f"💾 结果保存至: {output_file}")

# ---------------- 命令行 ---------------- #
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="SNV NI-score analysis with multithreading")
    parser.add_argument("--snv", required=True, help="SNV 文件 (CSV)")
    parser.add_argument("--clinvar", required=True, help="ClinVar 文件 (TXT)")
    parser.add_argument("--fasta", required=True, help="参考基因组 fasta")
    parser.add_argument("--ni", required=True, help="NI 分数表")
    parser.add_argument("--out", required=True, help="输出前缀")
    parser.add_argument("--threads", type=int, default=4, help="线程数")
    parser.add_argument("--fraction", type=float, default=1.0, help="抽样比例 (0-1)")
    args = parser.parse_args()

    analyze_snvs(args.snv, args.clinvar, args.fasta, args.ni, args.out, args.threads, args.fraction)

