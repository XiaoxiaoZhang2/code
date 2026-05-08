#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
生成每个 exon 对应的结构域信息表
输入：
  - exon_fa: 包含 AA_Pos 的 exon fasta
  - interpro_tsv: InterProScan 输出文件
输出：
  - exon_domain_map.tsv
"""

import csv
import re
import math
import sys

# ============ 1. 解析 exon fasta，提取AA坐标 ============
def parse_exon_fa(fa_path):
    exons = {}
    with open(fa_path) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            header = line.strip()
            m_exon = re.search(r"exon(\d+)", header)
            m_aa = re.search(r"AA_Pos\s*:\s*(\d+)\s*-\s*(\d+)", header)
            if m_exon and m_aa:
                exon_id = int(m_exon.group(1))
                aa_start = int(m_aa.group(1))
                aa_end = int(m_aa.group(2))
                exons[exon_id] = {"AA_start": aa_start, "AA_end": aa_end}
    return exons


# ============ 2. 解析 InterProScan TSV ============
def try_parse_evalue(s):
    if not s or s in ["-", "NA", ".", "null"]:
        return math.inf
    try:
        return float(s)
    except Exception:
        try:
            return float(s.replace("D", "E"))
        except Exception:
            return math.inf

def parse_interpro_tsv(path):
    domains = []
    with open(path) as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if len(row) < 8:
                continue
            db = row[3].strip()
            db_id = row[4].strip()
            name = row[5].strip()
            try:
                start = int(row[6])
                end = int(row[7])
            except:
                continue
            evalue_raw = row[8].strip() if len(row) > 8 else ""
            evalue = try_parse_evalue(evalue_raw)
            interpro = row[11].strip() if len(row) > 11 else ""
            desc = row[12].strip() if len(row) > 12 else ""
            domains.append({
                "DB": db,
                "DB_ID": db_id,
                "Name": name,
                "Start": start,
                "End": end,
                "Len": end - start + 1,
                "Raw_Evalue": evalue_raw,
                "Evalue": evalue,
                "InterPro_ID": interpro,
                "Description": desc
            })
    return domains


# ============ 3. 计算 exon 与 domain 重叠 ============
def interval_overlap(a1, a2, b1, b2):
    return max(0, min(a2, b2) - max(a1, b1) + 1)


def map_exon_domains(exons, domains, output_file):
    with open(output_file, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([
            "Exon_ID", "AA_start", "AA_end",
            "Domain_DB", "Domain_ID", "Domain_Name",
            "Domain_start", "Domain_end", "Overlap_AA",
            "Overlap_ratio_exon", "Overlap_ratio_domain",
            "Raw_Evalue", "Parsed_Evalue", "InterPro_ID", "Description"
        ])

        for exon_id, ex_info in exons.items():
            for d in domains:
                overlap = interval_overlap(ex_info["AA_start"], ex_info["AA_end"], d["Start"], d["End"])
                if overlap <= 0:
                    continue
                exon_len = ex_info["AA_end"] - ex_info["AA_start"] + 1
                overlap_ratio_exon = overlap / exon_len
                overlap_ratio_domain = overlap / d["Len"]
                writer.writerow([
                    exon_id, ex_info["AA_start"], ex_info["AA_end"],
                    d["DB"], d["DB_ID"], d["Name"],
                    d["Start"], d["End"], overlap,
                    f"{overlap_ratio_exon:.3f}", f"{overlap_ratio_domain:.3f}",
                    d["Raw_Evalue"], f"{d['Evalue']:.2e}" if d["Evalue"] != math.inf else "",
                    d["InterPro_ID"], d["Description"]
                ])
    print(f"✅ 输出完成: {output_file}")


# ============ 4. 主函数 ============
def main():
    exon_fa = sys.argv[1]
    interpro_tsv = sys.argv[2]
    output_file = "DMD_exon_domain_map.tsv"

    exons = parse_exon_fa(exon_fa)
    domains = parse_interpro_tsv(interpro_tsv)
    print(f"读取到 {len(exons)} 个 exon, {len(domains)} 个结构域记录")

    map_exon_domains(exons, domains, output_file)


if __name__ == "__main__":
    main()

