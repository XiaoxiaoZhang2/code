
import pandas as pd
import numpy as np
from Bio import SeqIO
from Bio.Seq import reverse_complement
from sklearn.preprocessing import StandardScaler
import sys, os, joblib, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import warnings
warnings.filterwarnings("ignore")

# ===== 参数输入 =====
intron_file = sys.argv[1]
fasta_file = sys.argv[2]
gtf_file = sys.argv[3]
ni_file = sys.argv[4]
model_file = sys.argv[5]
scaler_file = sys.argv[6]
output_prefix = sys.argv[7]
THREADS = 30

# ===== 加载基因组 & GTF =====
fasta = SeqIO.to_dict(SeqIO.parse(fasta_file, "fasta"))
print(f"🧬 加载参考基因组序列：{len(fasta)} 条染色体")

gtf = pd.read_csv(gtf_file, sep="\t", comment="#", header=None,
                  names=["Chrom", "Source", "Feature", "Start", "End", "Score", "Strand", "Frame", "Info"])
gtf = gtf[gtf["Feature"] == "exon"]
gtf["gene_id"] = gtf["Info"].str.extract(r'gene_id "([^"]+)"')
gtf["transcript_id"] = gtf["Info"].str.extract(r'transcript_id "([^"]+)"')

# ===== NI Motif =====
ni_df = pd.read_csv(ni_file, sep="\t", header=None, names=["6mer", "Score", "Valid"])
ni_dict = ni_df.set_index("6mer")[["Score", "Valid"]].to_dict(orient="index")

def fetch_seq(chrom, start, end, strand="+"):
    if chrom not in fasta or start < 0 or end > len(fasta[chrom]):
        return ""
    seq = fasta[chrom].seq[start:end]
    return str(seq.reverse_complement() if strand == "-" else seq).upper()

def run_maxent(seqs, script_path):
    with tempfile.NamedTemporaryFile(mode="w+", delete=False) as tmp:
        for s in seqs:
            tmp.write(s.strip().upper() + "\n")
        tmp.flush()
        result = subprocess.run(["perl", script_path, tmp.name], capture_output=True, text=True)
        scores = [float(line.strip().split()[-1]) if line.strip() else None for line in result.stdout.strip().split("\n")]
    os.unlink(tmp.name)
    return scores

def calc_ni_score(seq):
    total = 0
    for i in range(len(seq) - 5):
        mer = seq[i:i + 6]
        if mer in ni_dict and ni_dict[mer]["Valid"] == 1:
            total += ni_dict[mer]["Score"]
    return total / len(seq) if len(seq) > 0 else 0

def process_chunk(chunk):
    local_feat = []
    for i, row in chunk.iterrows():
        try:
            chrom = row["Chrom"]
            start = int(row["Start"])
            end = int(row["End"])
            strand = row["Strand"]
            bp_score = row["branchpoint_score"]
            transcript = row["Transcript_ID"]

            donor = fetch_seq(chrom, start - 3, start + 6, strand)
            acceptor = fetch_seq(chrom, end - 21, end + 2, strand)
            if len(donor) != 9 or len(acceptor) != 23:
                continue

            exon_seq = ""
            matched = gtf[(gtf["transcript_id"] == transcript) & (gtf["Chrom"] == chrom) & (gtf["Strand"] == strand)]
            if strand == "+":
                downstream = matched[matched["Start"] == end]
            else:
                downstream = matched[matched["End"] == start]
            if not downstream.empty:
                e = downstream.iloc[0]
                exon_seq = fetch_seq(chrom, e["Start"] - 1, e["End"], strand)

            ese_ess_score = calc_ni_score(exon_seq) if exon_seq else 0
            ppt_region = fetch_seq(chrom, end - 31, end - 1) if strand == "+" else reverse_complement(fetch_seq(chrom, start + 1, start + 31))
            ppt_score = ppt_region.count("T") / len(ppt_region) if len(ppt_region) > 0 else 0

            local_feat.append({
                "Index": i,
                "donor_seq": donor,
                "acceptor_seq": acceptor,
                "Branchpoint_score": bp_score,
                "PPT_score": ppt_score,
                "ESE_ESS_score": ese_ess_score
            })

            if i % 100 == 0:
                print(f"✅ Thread {os.getpid()} - 处理第 {i} 条数据")

        except Exception:
            continue

    return local_feat

# ===== 加载 intron 表格 =====
df = pd.read_csv(intron_file, sep="\t")
df["Transcript"] = df["Attribute"].str.extract(r'gene_id "([^"]+)"')
df[["Gene", "Transcript_ID", "Intron_Index"]] = df["Transcript"].str.extract(r'(ENSG\d+\.\d+)_?(ENST\d+\.\d+)\.?(\d+)?')
print(f"📄 输入 intron 数量: {len(df)}")

# ===== 多线程计算 =====
chunks = np.array_split(df, THREADS)
with ThreadPoolExecutor(max_workers=THREADS) as executor:
    results = executor.map(process_chunk, chunks)

features = []
for res in results:
    features.extend(res)

print(f"✅ 特征提取完成，共 {len(features)} 个 intron")

# ===== MaxEnt打分 =====
donor_seqs = [f["donor_seq"] for f in features]
acceptor_seqs = [f["acceptor_seq"] for f in features]
donor_scores = run_maxent(donor_seqs, "/disk/sk/MaxEntScan/fordownload/score5.pl")
acceptor_scores = run_maxent(acceptor_seqs, "/disk/sk/MaxEntScan/fordownload/score3.pl")

for i in range(len(features)):
    features[i]["5ss_Score"] = donor_scores[i]
    features[i]["3ss_Score"] = acceptor_scores[i]

# ===== 预测剪接速率 =====
df_feat = pd.DataFrame(features)
df_feat = df_feat.sort_values(by="Index")
X = df_feat[["5ss_Score", "3ss_Score", "Branchpoint_score", "PPT_score", "ESE_ESS_score"]]

scaler = joblib.load(scaler_file)
model = joblib.load(model_file)
X_scaled = scaler.transform(X)
y_pred = model.predict(X_scaled)

# ===== 合并保存 =====
df_result = df.iloc[df_feat["Index"]].reset_index(drop=True)

# ⬇️ 确保这些关键列存在于最终结果中
final_cols = ["Chrom", "Start", "End", "Strand", "Gene", "Transcript_ID"]
for col in final_cols:
    if col not in df_result.columns:
        print(f"⚠️ 缺失列: {col}，将跳过")
        df_result[col] = ""

# 拼接所有结果
df_result[["5ss_Score", "3ss_Score", "Branchpoint_score", "PPT_score", "ESE_ESS_score"]] = X.reset_index(drop=True)
df_result["Predicted_Splicing_Rate"] = y_pred

# 最终保存
df_result.to_csv(f"{output_prefix}_predicted.csv", index=False)
print(f"📁 已保存预测文件：{output_prefix}_predicted.csv")