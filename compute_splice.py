###本代码使用的数据从上游featurecounts得到的计数文件开始，且gtf需要用处理后的区分转录本的intron注释文件
#步骤一，持续到第46行
import pandas as pd

file_name  = "N137/transcript"

# 读取 counts 文件（确保列索引正确）
counts = pd.read_csv("C:/Users/86156/Desktop/project/CHAR/{}/intron.txt".format(file_name), sep="\t", header=None, names=["Gene_Intron", "Chrom", "Start", "End", "Strand", "Intron_Length", "Count1", "Count2"])

# 提取 "基因_转录本" 作为新的列
counts["Gene"] = counts["Gene_Intron"].apply(lambda x: "_".join(x.split("_")[:-1]))

# 计算每个转录本的总外显子长度
transcript_lengths = counts.groupby("Gene")["Intron_Length"].sum().reset_index()
transcript_lengths.columns = ["Gene", "Total_Length"]

# 保存 transcript_lengths.txt
transcript_lengths.to_csv("C:/Users/86156/Desktop/project/CHAR/{}/gene_lengths.txt".format(file_name), sep="\t", index=False, header=False)

print("gene_lengths.txt 生成完成")

# 读取 transcript_lengths.txt
transcript_lengths = pd.read_csv("C:/Users/86156/Desktop/project/CHAR/{}/gene_lengths.txt".format(file_name), sep="\t", header=None, names=["Gene", "Total_Length"])

# 合并 counts 数据和 transcript_lengths 数据
df = counts.merge(transcript_lengths, on="Gene")

# 设定总 mapped reads 数量（手动指定）
total_reads1 = 56366508  # 第一组样本总 mapped reads
total_reads2 = 49223739  # 第二组样本总 mapped reads

# 计算 FPKM
df["FPKM1_Gene"] = (df["Count1"] * 1e9) / (df["Total_Length"] * total_reads1)
df["FPKM2_Gene"] = (df["Count2"] * 1e9) / (df["Total_Length"] * total_reads2)

df["FPKM1_Intron"] = df["FPKM1_Gene"] / df["Intron_Length"]
df["FPKM2_Intron"] = df["FPKM2_Gene"] / df["Intron_Length"]

# 处理单外显子转录本，使 FPKM1_Exon = FPKM1_Transcript
df.loc[df["Total_Length"] == df["Intron_Length"], "FPKM1_Intron"] = df["FPKM1_Gene"]
df.loc[df["Total_Length"] == df["Intron_Length"], "FPKM2_Intron"] = df["FPKM2_Gene"]

# 保存结果
df.to_csv("C:/Users/86156/Desktop/project/CHAR/{}/FPKM_results.txt".format(file_name), sep="\t", index=False)

print("FPKM 计算完成，结果已保存为 FPKM_results.txt")

#步骤二，持续到第77行

import pandas as pd

file_name  = "N137/transcript"

# 读取 FPKM 计算结果
df = pd.read_csv("C:/Users/86156/Desktop/project/CHAR/{}/FPKM_results.txt".format(file_name), sep="\t")

# 计算每个转录本的总 FPKM（所有外显子的 FPKM 之和）
transcript_fpkm = df.groupby(["Gene", "Chrom", "Strand", "Total_Length"]).agg(
    Intron_Count=("Gene_Intron", "count"),  # 计算外显子数目
    FPKM1=("FPKM1_Gene", "sum"),  # 样本1的转录本总FPKM
    FPKM2=("FPKM2_Gene", "sum"),  # 样本2的转录本总FPKM
    Count1=("Count1", "sum"),  # 样本1的总 counts
    Count2=("Count2", "sum")   # 样本2的总 counts
).reset_index()

# 只保留外显子数大于 1 的转录本
transcript_fpkm_filtered = transcript_fpkm[transcript_fpkm["Intron_Count"] > 1]

# 按 FPKM1 从大到小排序
transcript_fpkm_filtered = transcript_fpkm_filtered.sort_values(by="FPKM1", ascending=False)

# 保存结果，仅包含指定列
transcript_fpkm_filtered[["Gene", "Chrom", "Strand", "Total_Length", "Intron_Count", "Count1", "Count2", "FPKM1", "FPKM2"]].to_csv(
    "C:/Users/86156/Desktop/project/CHAR/{}/FPKM_Gene_results_with_counts.txt".format(file_name), sep="\t", index=False
)

print("转录本 FPKM 计算完成，内含子大于1且包含 counts 的结果已保存为 FPKM_Gene_results_with_counts.txt")


#步骤三，持续到第125行

#以基因的总FPKM为单位过滤

import pandas as pd
import numpy as np

file_name = "N137/transcript"

# 读取数据
df = pd.read_csv(
    "C:/Users/86156/Desktop/project/CHAR/{}/FPKM_Gene_results_with_counts.txt".format(file_name),
    sep="\t"
)

# 从 Gene 字段中提取 gene_id（例如：ENSG00000278996.1_ENST00000623664.1 -> ENSG00000278996.1）
df["gene_id"] = df["Gene"].apply(lambda x: x.split("_")[0])

# 对每个 gene_id 聚合，计算其所有转录本的 FPKM1 和 FPKM2 总和
gene_fpkm_sum = df.groupby("gene_id")[["FPKM1", "FPKM2"]].sum()
gene_fpkm_sum["FPKM_total"] = gene_fpkm_sum["FPKM1"] + gene_fpkm_sum["FPKM2"]

# 设置阈值
threshold = 1.0
qualified_genes = gene_fpkm_sum[gene_fpkm_sum["FPKM_total"] > threshold].index

# 筛选出属于这些 gene_id 的所有转录本
df_filtered = df[df["gene_id"].isin(qualified_genes)]

# 计算 FPKM 均值用于排序
df_filtered["FPKM_mean"] = df_filtered[["FPKM1", "FPKM2"]].mean(axis=1)

# 按 FPKM_mean 从高到低排序
df_filtered = df_filtered.sort_values(by="FPKM_mean", ascending=False)

# 仅保留指定列
df_filtered = df_filtered[[
    "Gene", "Chrom", "Strand", "Total_Length", "Intron_Count",
    "Count1", "Count2", "FPKM1", "FPKM2", "FPKM_mean"
]]

# 保存最终结果
output_path = "C:/Users/86156/Desktop/project/CHAR/{}/gene_filter/FPKM_filtered_by_gene_sum.txt".format(file_name)
df_filtered.to_csv(output_path, sep="\t", index=False)

print(f"筛选完成，结果已保存至 {output_path}")

###此处需要使用两组python代码来计算junction_reads与IRI对应的两组剪接速率，需要在linux环境下运行，且junction_reads计算代码的运行时间会比较久###

#两组linux内的python脚本运行完成后进行步骤四，持续到第187行

import pandas as pd

def filter_experimental_data(con1_path, con2_path, output1_path, output2_path):
    """
    过滤实验数据：
    - 当单个外显子的 `Total_Junction_Reads` >= 40 时保留该外显子
    - `Intron_Length` 需要大于等于 100
    """
    try:
        # 读取数据
        con1 = pd.read_csv(con1_path, sep=',', header=0)
        con2 = pd.read_csv(con2_path, sep=',', header=0)
        
        print("con1 文件列名：", con1.columns)
        print("con2 文件列名：", con2.columns)
        
        # 确保数据包含必要的列
        required_columns = ['Transcript_ID', 'Junction_Reads', 'Intron_Length', 'Intron_Reads']
        for df, name in zip([con1, con2], ['con1', 'con2']):
            missing_columns = [col for col in required_columns if col not in df.columns]
            if missing_columns:
                print(f"错误：{name} 文件缺少必要列 {missing_columns}")
                return
        
        # 直接筛选符合条件的外显子
        con1_filtered = con1[(con1['Junction_Reads'] > 40) & (con1['Intron_Length'] >= 100) & (con1['Intron_Length'] <= 5000) & (con1['Intron_Reads'] >= 40)]
        con2_filtered = con2[(con2['Junction_Reads'] > 40) & (con2['Intron_Length'] >= 100) & (con1['Intron_Length'] <= 5000) & (con1['Intron_Reads'] >= 40)]
        
        
        # 保存筛选后的数据
        con1_filtered.to_csv(output1_path, sep=',', index=False)
        con2_filtered.to_csv(output2_path, sep=',', index=False)
        
        print(f"过滤后的数据已保存: {output1_path}, {output2_path}")
        return output1_path, output2_path
    except Exception as e:
        print(f"过滤实验数据时出错: {str(e)}")
        raise

# ===== 主程序 =====
if __name__ == "__main__":
    file_name = "N137/transcript/gene_filter"
    con1_path = f"C:/Users/86156/Desktop/project/CHAR/{file_name}/con1_split.csv"
    con2_path = f"C:/Users/86156/Desktop/project/CHAR/{file_name}/con2_split.csv"
    output1_path = f"C:/Users/86156/Desktop/project/CHAR/{file_name}/max1125/con1_filtered.csv"
    output2_path = f"C:/Users/86156/Desktop/project/CHAR/{file_name}/max1125/con2_filtered.csv"
    
    try:
        # 过滤实验数据
        filtered_con1_path, filtered_con2_path = filter_experimental_data(con1_path, con2_path, output1_path, output2_path)
        print("数据过滤完成。")
    except Exception as e:
        print("程序执行失败，请检查：")
        print("1. 文件路径是否正确")
        print("2. 输入文件格式是否符合要求")
        print("3. 数据列名是否匹配")
        print(f"错误详情：{str(e)}")

#步骤五，持续到第260行

import pandas as pd
import numpy as np

file_name = "N137/transcript/gene_filter"

# 输入文件路径
file1 = "C:/Users/86156/Desktop/project/CHAR/{}/con1_IRI.csv".format(file_name)
file2 = "C:/Users/86156/Desktop/project/CHAR/{}/con2_IRI.csv".format(file_name)
output_file = "C:/Users/86156/Desktop/project/CHAR/{}/max1125/filtered_IRI_result.csv".format(file_name)

def process_data(file1, file2):
    # 读取数据
    df1 = pd.read_csv(file1)
    df2 = pd.read_csv(file2)
    
    # 合并数据
    merged = pd.merge(
        df1, df2,
        on=["Transcript_ID", "Chromosome", "Intron_Index", "Strand", 
            "Intron_Start", "Intron_End", "Exon_Length", "Intron_Length"],
        suffixes=('_con1', '_con2')
    )
    
    # 第一步过滤：任一文件的Exon_Reads <40 则删除
    filtered = merged[
        (merged["Exon_Reads_con1"] >= 40) & 
        (merged["Exon_Reads_con2"] >= 40) &
        (merged["Intron_Reads_con1"] >= 40) &
        (merged["Intron_Reads_con2"] >= 40)
    ]
    
    # 第二步过滤：内含子长度 >=100bp
    filtered = filtered[(filtered["Intron_Length"] >= 100) & (filtered["Intron_Length"] <= 5000)]
    
    # 计算变异系数(CV)
    def calculate_cv(row):
        values = [row["IRI_con1"], row["IRI_con2"]]
        std = np.std(values)
        mean = np.mean(values)
        return std/mean if mean != 0 else np.inf
    
    filtered["CV"] = filtered.apply(calculate_cv, axis=1)
    
    # 第三步过滤：CV <=0.3
    final = filtered[filtered["CV"] <= 0.3]
    
    # 计算最终Intron_Index均值
    final["IRI_result"] = final[["IRI_con1", "IRI_con2"]].mean(axis=1)
    
    # 整理输出列
    output_cols = [
        "Transcript_ID", "Chromosome", "Intron_Index", "Strand",
        "Intron_Start", "Intron_End", "Exon_Length", "Intron_Length",
        "IRI_con1", "IRI_con2", 
        "CV", "IRI_result"
    ]
    
    return final[output_cols].round({
        "IRI_con1": 4,
        "IRI_con2": 4,
        "CV": 3,
        "IRI_result": 4
    })

# 执行处理
result_df = process_data(file1, file2)

# 保存结果
result_df.to_csv(output_file, index=False)
print(f"过滤后保留 {len(result_df)} 条记录，结果已保存至 {output_file}")

#步骤六，持续到368行

#得到初步的相关性结果，后续需要过滤掉批次效应较高的部分以及存在可变剪接的部分

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

file_name = "N137/transcript/gene_filter/max1125"

# 文件路径配置
iri_file = "C:/Users/86156/Desktop/project/CHAR/{}/filtered_IRI_result.csv".format(file_name)
sr_files = ["C:/Users/86156/Desktop/project/CHAR/{}/con1_filtered.csv".format(file_name), 
            "C:/Users/86156/Desktop/project/CHAR/{}/con2_filtered.csv".format(file_name)]
output_csv = "C:/Users/86156/Desktop/project/CHAR/{}/correlation_result.csv".format(file_name)
output_plot = "C:/Users/86156/Desktop/project/CHAR/{}/correlation_plot.png".format(file_name)

# ===== 数据加载与预处理 =====
# 读取IRI数据
iri_df = pd.read_csv(iri_file)

# 读取剪接速率数据并合并
sr_dfs = [pd.read_csv(f) for f in sr_files]
merged_sr = pd.merge(
    sr_dfs[0], sr_dfs[1],
    on=["Transcript_ID", "Chromosome", "Intron_Index", "Strand", 
        "Intron_Start", "Intron_End", "Intron_Length"],
    suffixes=('_con1', '_con2')
)

# 计算平均剪接速率
merged_sr["Mean_Splicing_Rate"] = merged_sr[["Splicing_Rate_con1", "Splicing_Rate_con2"]].mean(axis=1)
merged_sr["Mean_Junction_Reads"] = merged_sr[["Junction_Reads_con1", "Junction_Reads_con2"]].mean(axis=1)

# ===== 数据整合 =====
# 合并两个数据集
final_df = pd.merge(
    iri_df,
    merged_sr[["Transcript_ID", "Chromosome", "Intron_Index", "Strand",
               "Intron_Start", "Intron_End", "Mean_Junction_Reads","Mean_Splicing_Rate"]],
    on=["Transcript_ID", "Chromosome", "Intron_Index", "Strand",
        "Intron_Start", "Intron_End"],
    how="inner"
)

# ===== 数据过滤与标准化 =====
# 四分位法去除离群值
final_df['IRI_result'] = 1 - final_df['IRI_result'] 
Q1 = final_df['IRI_result'].quantile(0.25)
Q3 = final_df['IRI_result'].quantile(0.75)
IQR = Q3 - Q1
filtered = final_df[
    (final_df['IRI_result'] >= Q1 - 1.5*IQR) &
    (final_df['IRI_result'] <= Q3 + 1.5*IQR)
]

# 最小-最大归一化
def minmax_scale(series):
    return (series - series.min()) / (series.max() - series.min())

filtered['IRI_normalized'] = minmax_scale(filtered['IRI_result'])
filtered['SR_normalized'] = minmax_scale(filtered['Mean_Splicing_Rate'])

# ===== 相关性分析 =====
# 计算相关系数

corr, p_value = stats.pearsonr(filtered['IRI_normalized'], filtered['SR_normalized'])

# ===== 结果保存 =====
# 添加相关系数信息
filtered['Pearson_Correlation'] = corr
filtered['P_value'] = p_value
filtered.to_csv(output_csv, index=False)

# ===== 可视化 =====
plt.figure(figsize=(10, 6))
sns.set_style("whitegrid")

ax = sns.regplot(
    x="IRI_normalized",
    y="SR_normalized",
    data=filtered,
    scatter_kws={'alpha':0.5, 's':30},
    line_kws={'color':'red', 'lw':2}
)

plt.title(f"Splicing Rate Correlation (r = {corr:.3f}, p = {p_value:.2e})",
          fontsize=14)
plt.xlabel("(Exon - Intron)/Exon FPKM Ratio", fontsize=12)
plt.ylabel("Mature/Pre-mRNA FPKM Ratio", fontsize=12)

# 添加统计信息框
textstr = '\n'.join((
    f'Number of exons: {len(filtered)}',
    f'Pearson r = {corr:.3f}',
    f'p-value = {p_value:.2e}'))
plt.gca().text(0.05, 0.95, textstr, transform=plt.gca().transAxes,
               fontsize=12, verticalalignment='top',
               bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

plt.tight_layout()
plt.savefig(output_plot, dpi=300)
plt.close()

print(f"分析完成！\n结果保存至：{output_csv}\n可视化结果保存至：{output_plot}")

#步骤七，持续到450行

import pandas as pd

# 输入文件路径
correlation_file = "C:/Users/86156/Desktop/project/CHAR/N137/transcript/gene_filter/max1125/correlation_result.csv"
intron_file = "C:/Users/86156/Desktop/project/CHAR/N137/transcript/intron.txt"
output_file = "C:/Users/86156/Desktop/project/CHAR/N137/transcript/gene_filter/max1125/filtered_intron.txt"

# 步骤1：读取correlation_result.csv并提取关键字段
try:
    df_corr = pd.read_csv(correlation_file)
    # 确保列名正确，处理可能的空格
    df_corr.columns = [col.strip() for col in df_corr.columns]
    # 提取需要的列并转换为整数
    correlation_keys = df_corr[['Chromosome', 'Strand', 'Intron_Start', 'Intron_End']].astype({
        'Intron_Start': int,
        'Intron_End': int
    })
except Exception as e:
    print(f"读取CSV文件出错: {str(e)}")
    exit()

# 步骤2：构建intron.txt的索引字典
intron_index = {}
with open(intron_file, 'r') as f:
    for line in f:
        parts = line.strip().split('\t')
        if len(parts) < 5:
            continue  # 跳过不完整的行
        chrom = parts[1].strip()
        strand = parts[4].strip()
        try:
            start = int(parts[2])
            end = int(parts[3])
        except ValueError:
            continue  # 跳过无效数字的行
        # 创建唯一键
        key = (chrom, strand, start, end)
        # 存储整行内容（保留原始格式）
        intron_index[key] = line

# 步骤3：匹配并收集结果
matched_lines = []
missing_records = []

for index, row in correlation_keys.iterrows():
    chrom = row['Chromosome'].strip()
    strand = row['Strand'].strip()
    start = row['Intron_Start']
    end = row['Intron_End']
    
    search_key = (chrom, strand, start, end)
    
    if search_key in intron_index:
        matched_lines.append(intron_index[search_key])
    else:
        missing_records.append({
            'Chromosome': chrom,
            'Strand': strand,
            'Start': start,
            'End': end
        })

# 步骤4：输出匹配结果
with open(output_file, 'w') as f:
    f.writelines(matched_lines)

# 输出统计信息
print(f"匹配完成！共处理 {len(correlation_keys)} 条记录")
print(f"成功匹配 {len(matched_lines)} 条")
print(f"未找到匹配 {len(missing_records)} 条")

# 可选：保存未匹配记录供检查
if missing_records:
    pd.DataFrame(missing_records).to_csv("unmatched_records.csv", index=False)
    print("未匹配记录已保存至 unmatched_records.csv")

# 验证示例输出
print("\n示例匹配结果：")
print(matched_lines[0] if matched_lines else "无匹配结果")

#步骤八，持续到542行

import pandas as pd

# ==== 1. 读取数据 ====
filtered_intron_file = "C:/Users/86156/Desktop/project/CHAR/N137/transcript/gene_filter/max1125/filtered_intron.txt"
all_transcript_intron_file = "C:/Users/86156/Desktop/project/CHAR/N137/transcript/intron.txt"
output_file = "C:/Users/86156/Desktop/project/CHAR/N137/transcript/gene_filter/max1125/filtered_intron_final.txt"

# 读取 filtered_intron
filtered_df = pd.read_csv(filtered_intron_file, sep="\t", 
                            header=None,  
                            names=["Transcript_ID", "Chrom", "Start", "End", "Strand", 
                                   "Value", "Sample1_CPM", "Sample2_CPM"])

# 读取 transcript_intron
all_intron_df = pd.read_csv(all_transcript_intron_file, sep="\t", 
                            header=None,  
                            names=["Gene_Transcript_ID", "Chrom", "Start", "End", "Strand", 
                                   "Intron_Length", "Sample1_CPM", "Sample2_CPM"])


# 提取 gene_id、transcript_id
all_intron_df["Gene_ID"] = all_intron_df["Gene_Transcript_ID"].apply(lambda x: x.split("_")[0])
all_intron_df["Transcript_ID"] = all_intron_df["Gene_Transcript_ID"].apply(lambda x: x.split("_")[1])

filtered_df["Gene_ID"] = filtered_df["Transcript_ID"].apply(lambda x: x.split("_")[0])

# ==== 2. 建立辅助索引：每个 gene 下所有转录本的覆盖区间 ====
# 获取每个 Transcript 的 min(start) 和 max(end)
transcript_ranges = (
    all_intron_df.groupby(["Gene_ID", "Transcript_ID"])
    .agg(T_start=("Start", "min"), T_end=("End", "max"))
    .reset_index()
)

# ==== 3. 开始逐个 gene-intron 检查 ====
result_rows = []

grouped = filtered_df.groupby(["Gene_ID", "Start"])

for (gene_id, start), group in grouped:
    intron_start = start
    intron_end = group["End"].iloc[0]   # filtered_intron 中起始唯一，所以取第一个 end 即可
    chrom = group["Chrom"].iloc[0]

    # 当前 gene 所有 transcript 涉及的 introns
    gene_intron_data = all_intron_df[all_intron_df["Gene_ID"] == gene_id]

    # 该 gene 涉及的 transcript list
    transcripts = transcript_ranges[transcript_ranges["Gene_ID"] == gene_id]

    # 检查每一个 transcript
    all_good = True
    for idx, row in transcripts.iterrows():
        tid = row["Transcript_ID"]
        t_start = row["T_start"]
        t_end = row["T_end"]

        # 在该 transcript 中找有没有这个 intron
        matched = gene_intron_data[
            (gene_intron_data["Transcript_ID"] == tid) &
            (gene_intron_data["Start"] == intron_start)
        ]

        if not matched.empty:
            # 存在，且起点一致，✅
            continue
        else:
            # 该 transcript 没有记录到这个 intron
            # 那么它的转录本范围是否和 intron 有交集？
            if (t_end >= intron_start) and (t_start <= intron_end):
                # 有交集，❌ 不符合要求
                all_good = False
                break
            else:
                # 无交集，✅
                continue

    # 如果该 intron 通过所有 transcript 检查，保留
    if all_good:
        result_rows.append(group)

# ==== 4. 保存结果 ====
if result_rows:
    final_df = pd.concat(result_rows)
    final_df.drop(columns=["Gene_ID"], inplace=True)
    final_df.to_csv(output_file, sep="\t", index=False)
    print(f"✅ 完成，最终保留 intron 数量: {len(final_df)}")
else:
    print("❌ 没有符合条件的 intron 被保留下来。")

#步骤九

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

# ===== 文件路径配置 =====

file_name = "N137/transcript/gene_filter/max1125"
filtered_intron_file = "C:/Users/86156/Desktop/project/CHAR/{}/filtered_intron_final.txt".format(file_name)
iri_file = "C:/Users/86156/Desktop/project/CHAR/{}/filtered_IRI_result.csv".format(file_name)
sr_files = [
    "C:/Users/86156/Desktop/project/CHAR/{}/con1_filtered.csv".format(file_name), 
    "C:/Users/86156/Desktop/project/CHAR/{}/con2_filtered.csv".format(file_name)
]
output_csv = "C:/Users/86156/Desktop/project/CHAR/{}/final_correlation.csv".format(file_name)
output_plot = "C:/Users/86156/Desktop/project/CHAR/{}/final_correlation_plot.png".format(file_name)

# ===== 1. 读取筛选后的 intron 坐标 =====
filtered_introns = pd.read_csv(
    filtered_intron_file,
    sep="\t",
    header=None,
    names=["Transcript_ID", "Chrom", "Start", "End", "Strand", "Value", "strand"] + [f"Sample{i}_CPM" for i in range(1,3)]
)
filtered_introns["Chrom"] = "chr" + filtered_introns["Chrom"].astype(str).str.replace("^chr", "", regex=True)
for col in ["Start", "End"]:
    filtered_introns[col] = pd.to_numeric(filtered_introns[col], errors="coerce")
    filtered_introns = filtered_introns.dropna(subset=[col])
    filtered_introns[col] = filtered_introns[col].astype("int64")
target_coords = filtered_introns[["Chrom", "Start", "End"]].drop_duplicates()

# ===== 2. IRI 数据 =====
iri_df = pd.read_csv(iri_file)
iri_df = iri_df.rename(columns={"Chromosome": "Chrom", "Intron_Start": "Start", "Intron_End": "End"})
iri_df["Chrom"] = "chr" + iri_df["Chrom"].astype(str).str.replace("^chr", "", regex=True)
for col in ["Start", "End"]:
    iri_df[col] = pd.to_numeric(iri_df[col], errors="coerce")
    iri_df = iri_df.dropna(subset=[col])
    iri_df[col] = iri_df[col].astype("int64")
iri_filtered = pd.merge(iri_df, target_coords, on=["Chrom", "Start", "End"], how="inner")

# ===== 3. 剪接速率数据 =====
sr_dfs = []
for f in sr_files:
    df = pd.read_csv(f)
    df = df.rename(columns={"Chromosome": "Chrom", "Intron_Start": "Start", "Intron_End": "End"})
    df["Chrom"] = "chr" + df["Chrom"].astype(str).str.replace("^chr", "", regex=True)
    for col in ["Start", "End"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
        df = df.dropna(subset=[col])
        df[col] = df[col].astype("int64")
    sr_dfs.append(df)
merged_sr = pd.merge(sr_dfs[0], sr_dfs[1], on=["Transcript_ID", "Chrom", "Start", "End"], suffixes=('_con1', '_con2'))
merged_sr["Mean_Splicing_Rate"] = merged_sr[["Splicing_Rate_con1", "Splicing_Rate_con2"]].mean(axis=1)
sr_filtered = pd.merge(merged_sr, target_coords, on=["Chrom", "Start", "End"], how="inner")

# ===== 4. 合并 IRI 和 SR =====
final_df = pd.merge(
    iri_filtered,
    sr_filtered[["Transcript_ID", "Chrom", "Start", "End", "Mean_Splicing_Rate"]],
    on=["Transcript_ID", "Chrom", "Start", "End"],
    how="inner"
)
final_df["IRI"] = 1 - final_df["IRI_result"]

# IQR 过滤异常值
for col in ["IRI", "Mean_Splicing_Rate"]:
    q1, q3 = final_df[col].quantile([0.25, 0.75])
    iqr = q3 - q1
    final_df = final_df.query(f"{col} >= @q1 - 1.5*@iqr & {col} <= @q3 + 1.5*@iqr")

# 归一化函数
def safe_normalize(series):
    min_val, max_val = series.min(), series.max()
    if max_val == min_val:
        return pd.Series([0.5] * len(series), index=series.index)
    return (series - min_val) / (max_val - min_val)

final_df["IRI_norm"] = safe_normalize(final_df["IRI"])
final_df["SR_norm"] = safe_normalize(final_df["Mean_Splicing_Rate"])

# ===== 5. 保留多转录本共享 intron =====
shared_coords = (
    final_df.groupby(["Chrom", "Start", "End"])
    .size().reset_index(name="count")
    .query("count > 1")[["Chrom", "Start", "End"]]
)
final_df_shared = pd.merge(final_df, shared_coords, on=["Chrom", "Start", "End"], how="inner")
final_df_shared = final_df_shared.dropna(subset=["IRI_norm", "SR_norm"])

# ===== 6. Pearson 相关性分析 =====
corr, p_value = stats.pearsonr(final_df_shared["IRI_norm"], final_df_shared["SR_norm"])

# ===== 7. 保存 CSV 结果 =====
result_df = final_df_shared[[
    "Chrom", "Strand","Start", "End", "Transcript_ID",
    "IRI", "Mean_Splicing_Rate", "IRI_norm", "SR_norm"
]].assign(Pearson_r=corr, P_value=p_value)
result_df.to_csv(output_csv, index=False)

# ===== 8. 绘图 =====
plt.figure(figsize=(10, 6))
sns.regplot(
    x="IRI_norm", 
    y="SR_norm",
    data=final_df_shared,
    scatter_kws={"alpha":0.5, "s":30, "color":"#1f77b4"},
    line_kws={"color":"#d62728", "lw":2}
)
plt.title(f"IRI vs Splicing Rate (N = {len(final_df_shared)})\nr = {corr:.3f}, p = {p_value:.2e}")
plt.xlabel("Normalized Intron Retention Index")
plt.ylabel("Normalized Splicing Rate")
plt.tight_layout()
plt.savefig(output_plot, dpi=300)
plt.close()

print(f"[Done] Pearson r = {corr:.3f}, p = {p_value:.2e}, N = {len(final_df_shared)} shared intron records")

