import sys
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import ttest_rel, wilcoxon, shapiro
import numpy as np

# -------------------------
# I/O & 合并
# -------------------------
def merge_snv_files(snv_file, clinvar_file):
    snv_df = pd.read_csv(snv_file)
    clinvar_df = pd.read_csv(clinvar_file, sep="\t", low_memory=False)
    if "#AlleleID" in clinvar_df.columns:
        clinvar_df = clinvar_df.rename(columns={"#AlleleID": "AlleleID"})
    expected = ["AlleleID", "ClinicalSignificance", "ReferenceAlleleVCF", "AlternateAlleleVCF"]
    for c in expected:
        if c not in clinvar_df.columns:
            raise ValueError(f"ClinVar 文件缺少必要列: {c}")
    clinvar_df = clinvar_df[expected]
    merged_df = pd.merge(snv_df, clinvar_df, on="AlleleID", how="left")
    return merged_df

# -------------------------
# FASTA / NI 读取
# -------------------------
def load_fasta(fasta_file):
    fasta = {}
    for record in SeqIO.parse(fasta_file, "fasta"):
        fasta[record.id] = record
    return fasta

def load_ni_scores(ni_file):
    ni_scores = {}
    with open(ni_file) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) != 3:
                continue
            seq, score, trusted = parts
            try:
                ni_scores[seq] = (float(score), int(trusted))
            except:
                continue
    return ni_scores

# -------------------------
# 染色体名标准化
# -------------------------
def normalize_chrom(chrom, fasta_keys):
    chrom = str(chrom)
    if chrom in fasta_keys:
        return chrom
    if f"chr{chrom}" in fasta_keys:
        return f"chr{chrom}"
    if chrom.isdigit():
        for fk in fasta_keys:
            if fk.startswith("NC_") and chrom.zfill(2) in fk:
                return fk
    return None

# -------------------------
# 提取 6bp 窗口 & 计算 NI（支持链方向）
# -------------------------
def get_6bp_windows(seq, pos, ref, alt, strand="+"):
    idx = int(pos) - 1
    start = max(0, idx - 5)
    end = min(len(seq), idx + 6)
    context = seq[start:end]

    if strand == "-":
        # 取互补链
        context_seq = str(Seq(context).reverse_complement())
        # 替换突变碱基也需互补
        ref_rc = str(Seq(ref).complement())
        alt_rc = str(Seq(alt).complement())
        rc_idx = len(context_seq) - 1 - (idx - start)
        alt_seq = list(context_seq)
        alt_seq[rc_idx] = alt_rc
        context_after = "".join(alt_seq)
        windows_before = [context_seq[i:i+6] for i in range(len(context_seq)-5)]
        windows_after = [context_after[i:i+6] for i in range(len(context_after)-5)]
    else:
        alt_seq = list(context)
        alt_seq[idx - start] = alt
        context_after = "".join(alt_seq)
        windows_before = [context[i:i+6] for i in range(len(context)-5)]
        windows_after = [context_after[i:i+6] for i in range(len(context_after)-5)]

    return windows_before, windows_after

def compute_ni_score(windows, ni_scores, trusted_only=False):
    scores = []
    trusted_flags = []
    for w in windows:
        if w in ni_scores:
            score, trusted = ni_scores[w]
            trusted_flags.append(trusted)
            if trusted_only:
                scores.append(score if trusted==1 else 0)
            else:
                scores.append(score)
    if not scores:
        return None, None
    return sum(scores)/len(scores), max(trusted_flags) if trusted_flags else None

# -------------------------
# 分类函数
# -------------------------
def classify_clinical_significance(sig):
    pathogenic = ["Pathogenic"]
    benign = ["Benign"]
    likely_pathogenic = ["Likely pathogenic", "Pathogenic/Likely pathogenic"]
    likely_benign = ["Likely benign", "Benign/Likely benign"]

    if pd.isna(sig):
        return "Other"
    s = str(sig)
    if any(k in s for k in pathogenic):
        return "Pathogenic"
    if any(k in s for k in likely_pathogenic):
        return "Likely pathogenic"
    if any(k in s for k in benign):
        return "Benign"
    if any(k in s for k in likely_benign):
        return "Likely benign"
    return "Other"

# -------------------------
# SNV处理
# -------------------------
def process_snvs(merged_df, fasta, ni_scores):
    results = []
    fasta_keys = set(fasta.keys())
    chrom_map_log = {}

    for _, row in merged_df.iterrows():
        chrom_raw = row.get("Chromosome", None)
        chrom = normalize_chrom(chrom_raw, fasta_keys)
        if chrom is None:
            continue
        if chrom_raw not in chrom_map_log:
            print(f"[映射] {chrom_raw} -> {chrom}")
            chrom_map_log[chrom_raw] = chrom

        pos = row.get("Position", None)
        ref = row.get("ReferenceAlleleVCF", None)
        alt = row.get("AlternateAlleleVCF", None)
        strand = row.get("Strand", "+")
        if pd.isna(pos) or pd.isna(ref) or pd.isna(alt) or pd.isna(strand):
            continue

        seq_record = fasta[chrom]
        seq = str(seq_record.seq)
        windows_before, windows_after = get_6bp_windows(seq, pos, ref, alt, strand=strand)

        before_score_all, _ = compute_ni_score(windows_before, ni_scores, trusted_only=False)
        after_score_all, _ = compute_ni_score(windows_after, ni_scores, trusted_only=False)
        before_score_trusted, _ = compute_ni_score(windows_before, ni_scores, trusted_only=True)
        after_score_trusted, _ = compute_ni_score(windows_after, ni_scores, trusted_only=True)

        results.append({
            "AlleleID": row.get("AlleleID"),
            "ExonID": row.get("ExonID"),
            "ClinicalSignificance": row.get("ClinicalSignificance"),
            "Class": classify_clinical_significance(row.get("ClinicalSignificance")),
            "BeforeScore_all": before_score_all,
            "AfterScore_all": after_score_all,
            "BeforeScore_trusted": before_score_trusted,
            "AfterScore_trusted": after_score_trusted
        })

    return pd.DataFrame(results)

# -------------------------
# p值统计
# -------------------------
def p_to_star(p):
    if p is None:
        return "NA"
    try:
        p = float(p)
    except:
        return "NA"
    if p < 1e-4: return "****"
    if p < 1e-3: return "***"
    if p < 1e-2: return "**"
    if p < 0.05: return "*"
    return "ns"

def compute_group_pvalues(df, score_before, score_after, groups_order=None):
    groups = groups_order if groups_order else sorted(df["Class"].unique())
    records = []
    for g in groups:
        sub = df[df["Class"] == g].dropna(subset=[score_before, score_after])
        n = len(sub)
        if n < 3:
            records.append({"Class": g, "p_value": None, "star": "NA", "n": n})
            continue
        before = sub[score_before].values
        after = sub[score_after].values
        diff = before - after
        if np.allclose(diff, 0):
            p = 1.0
        else:
            use_t = len(diff) >= 3 and shapiro(diff).pvalue > 0.05
            try:
                if use_t:
                    p = ttest_rel(before, after).pvalue
                else:
                    p = wilcoxon(before, after).pvalue
            except:
                p = None
        records.append({"Class": g, "p_value": p, "star": p_to_star(p), "n": n})
    return pd.DataFrame.from_records(records)

# -------------------------
# 绘图函数
# -------------------------
def plot_boxplot_with_pvalues(df, score_before, score_after, output_png, output_pvalues_tsv, trusted_only=False, groups_order=None):
    data = df.copy()
    suffix = "_trusted" if trusted_only else "_all"
    df_long = pd.melt(data, id_vars=["AlleleID","Class"], value_vars=[score_before, score_after],
                      var_name="State", value_name="Score")
    df_long["State"] = pd.Categorical(df_long["State"], categories=[score_before, score_after], ordered=True)
    if groups_order:
        df_long["Class"] = pd.Categorical(df_long["Class"], categories=groups_order, ordered=True)

    # p值统计
    pvals_df = compute_group_pvalues(df, score_before, score_after, groups_order)
    pvals_df.to_csv(output_pvalues_tsv, sep="\t", index=False)
    print(f"✔ 保存 P 值表: {output_pvalues_tsv}")

    # 绘图
    plt.figure(figsize=(12,6))
    ax = sns.boxplot(data=df_long, x="Class", y="Score", hue="State", showfliers=False)

    y_min, y_max = df_long["Score"].min(), df_long["Score"].max()
    y_offset = (y_max - y_min) * 0.08
    ax.set_ylim(y_min, y_max + y_offset * 3)

    ax.legend(loc='lower right', bbox_to_anchor=(1, 0.02))

    for i, row in pvals_df.iterrows():
        cls = row["Class"]
        x_pos = groups_order.index(cls) if groups_order else list(df_long["Class"].cat.categories).index(cls)
        y = df_long[df_long["Class"]==cls]["Score"].max() + y_offset
        ax.text(x_pos, y, f"p={row['p_value']:.4g} {row['star']}" if row["p_value"] is not None else "NA", ha="center", va="bottom", fontsize=10)

    ax.set_title(f"NI score change ({'Trusted only' if trusted_only else 'All'})")
    plt.tight_layout()
    plt.savefig(output_png, dpi=300)
    plt.close()
    print(f"✔ 保存箱线图: {output_png}")

# -------------------------
# 主流程
# -------------------------
def analyze_snvs(snv_file, clinvar_file, fasta_file, ni_file, output_prefix):
    merged_df = merge_snv_files(snv_file, clinvar_file)
    fasta = load_fasta(fasta_file)
    ni_scores = load_ni_scores(ni_file)
    result_df = process_snvs(merged_df, fasta, ni_scores)
    result_df.to_csv(f"{output_prefix}_scores.tsv", sep="\t", index=False)
    print(f"✔ 保存结果表: {output_prefix}_scores.tsv")

    groups_order = ["Pathogenic", "Likely pathogenic", "Benign", "Likely benign", "Other"]

    plot_boxplot_with_pvalues(result_df, "BeforeScore_trusted", "AfterScore_trusted",
                              f"{output_prefix}_trusted_boxplot.png", f"{output_prefix}_trusted_pvalues.tsv",
                              trusted_only=True, groups_order=groups_order)
    plot_boxplot_with_pvalues(result_df, "BeforeScore_all", "AfterScore_all",
                              f"{output_prefix}_all_boxplot.png", f"{output_prefix}_all_pvalues.tsv",
                              trusted_only=False, groups_order=groups_order)

# -------------------------
# 脚本入口
# -------------------------
if __name__ == "__main__":
    if len(sys.argv) != 6:
        print("用法: python result_NI.py <snv_file.csv> <clinvar_file.txt> <fasta.fa> <NI.txt> <output_prefix>")
        sys.exit(1)
    snv_file, clinvar_file, fasta_file, ni_file, output_prefix = sys.argv[1:]
    analyze_snvs(snv_file, clinvar_file, fasta_file, ni_file, output_prefix)
