#!/usr/bin/env python3
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, Any, List, Optional

import pandas as pd
from Bio import SeqIO
from tqdm import tqdm
import random

# ========= 全局（子进程可读） =========
_GLOBAL_NI: Dict[str, Dict[str, float]] = {}
_GLOBAL_FASTA: Dict[str, Any] = {}

# ========= 读写工具 =========
def sniff_delimiter(first_line: str) -> str:
    """简单判断分隔符：优先 \t，其次 ,。"""
    if "\t" in first_line:
        return "\t"
    return ","

def load_table_as_dicts(path: str, default_delim: Optional[str] = None) -> List[Dict[str, str]]:
    """稳妥读取任意 TSV/CSV 为字典列表（全部按字符串处理）。"""
    rows: List[Dict[str, str]] = []
    with open(path, "r", encoding="utf-8") as f:
        header_line = f.readline()
        if not header_line:
            return rows
        delim = default_delim or sniff_delimiter(header_line)
        headers = [h.strip() for h in header_line.rstrip("\n\r").split(delim)]
        for line in f:
            line = line.rstrip("\n\r")
            parts = line.split(delim)
            if len(parts) < len(headers):
                parts += [""] * (len(headers) - len(parts))
            elif len(parts) > len(headers):
                parts = parts[:len(headers)]
            row = {h: (parts[i] if i < len(parts) else "") for i, h in enumerate(headers)}
            row = {k: ("" if v is None else str(v)) for k, v in row.items()}
            rows.append(row)
    return rows

# ========= NI / FASTA =========
def load_ni_table(ni_file: str) -> Dict[str, Dict[str, float]]:
    ni_dict: Dict[str, Dict[str, float]] = {}
    with open(ni_file, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split("\t")
            if len(parts) != 3:
                continue
            hexamer, score, trusted = parts
            try:
                ni_dict[hexamer] = {"Score": float(score), "Trusted": float(trusted)}
            except ValueError:
                continue
    return ni_dict

def load_fasta_as_dict(fa: str) -> Dict[str, Any]:
    return SeqIO.to_dict(SeqIO.parse(fa, "fasta"))

# ========= 序列/坐标相关 =========
def get_exon_seq(fasta_dict: Dict[str, Any], chrom: str, start_1b: int, end_1b: int, strand: str) -> Optional[str]:
    if chrom not in fasta_dict:
        return None
    if end_1b < start_1b:
        return None
    rec = fasta_dict[chrom]
    s_idx = max(0, start_1b - 1)
    e_idx = min(len(rec.seq), end_1b)
    seq = rec.seq[s_idx:e_idx]
    if strand == "-":
        seq = seq.reverse_complement()
    return str(seq)

def extract_hexamers(seq: str, pos0: int, alt: Optional[str] = None) -> List[str]:
    if pos0 < 0 or pos0 >= len(seq):
        return []
    seq_list = list(seq)
    if alt:
        seq_list[pos0] = alt
    mut_seq = "".join(seq_list)
    start = max(0, pos0 - 5)
    end = min(len(mut_seq), pos0 + 6)
    window = mut_seq[start:end]
    return [window[i:i+6] for i in range(len(window) - 5)]

def avg_score_from_hexamers(hexamers: List[str], key: str) -> float:
    vals = [_GLOBAL_NI[h][key] for h in hexamers if h in _GLOBAL_NI]
    return (sum(vals) / len(vals)) if vals else 0.0

# ========= 子进程初始化 & 计算 =========
def _init_worker(ni_dict: Dict[str, Dict[str, float]], fasta_dict: Dict[str, Any]):
    global _GLOBAL_NI, _GLOBAL_FASTA
    _GLOBAL_NI = ni_dict
    _GLOBAL_FASTA = fasta_dict

def safe_int(x: str, default: Optional[int] = None) -> Optional[int]:
    try:
        return int(float(x))
    except Exception:
        return default

def compute_one(record: Dict[str, str], clin_sig_map: Dict[str, str]) -> Optional[Dict[str, Any]]:
    try:
        allele_id = record.get("AlleleID", "").strip()
        if not allele_id:
            return None
        chrom = record.get("Chrom") or record.get("Chromosome") or ""
        if not chrom:
            return None
        strand = record.get("Strand", "+").strip() or "+"
        start_1b = safe_int(record.get("ExonStart", ""), None)
        end_1b   = safe_int(record.get("ExonEnd", ""), None)
        pos_1b   = safe_int(record.get("Position", ""), None)
        if start_1b is None or end_1b is None or pos_1b is None:
            return None

        exon_seq = get_exon_seq(_GLOBAL_FASTA, chrom, start_1b, end_1b, strand)
        if not exon_seq:
            return None
        if strand == "+":
            exon_pos0 = pos_1b - start_1b
        else:
            exon_pos0 = end_1b - pos_1b
        if exon_pos0 < 0 or exon_pos0 >= len(exon_seq):
            return None

        alt = record.get("AlternateAlleleVCF", "").upper().strip()
        if alt not in {"A", "C", "G", "T"}:
            alt = None

        hex_ref = extract_hexamers(exon_seq, exon_pos0, alt=None)
        hex_alt = extract_hexamers(exon_seq, exon_pos0, alt=alt) if alt else []

        before = avg_score_from_hexamers(hex_ref, "Score")
        trusted_before = avg_score_from_hexamers(hex_ref, "Trusted")
        if hex_alt:
            after = avg_score_from_hexamers(hex_alt, "Score")
            trusted_after = avg_score_from_hexamers(hex_alt, "Trusted")
        else:
            after = before
            trusted_after = trusted_before

        clin_sig = clin_sig_map.get(allele_id, "")
        clin_sig_l = clin_sig.lower()
        if any(x in clin_sig_l for x in ["pathogenic/likely pathogenic", "likely pathogenic", "pathogenic"]):
            cls = "Pathogenic"
        elif any(x in clin_sig_l for x in ["benign/likely benign", "likely benign", "benign"]):
            cls = "Benign"
        else:
            cls = "Other"

        return {
            "AlleleID": allele_id,
            "GeneSymbol": record.get("GeneSymbol", ""),
            "Chrom": chrom,
            "Position": pos_1b,
            "ExonID": record.get("ExonID", ""),
            "ClinicalSignificance": clin_sig,
            "Class": cls,
            "BeforeScore": before,
            "AfterScore": after,
            "TrustedBefore": trusted_before,
            "TrustedAfter": trusted_after,
        }
    except Exception:
        return None

# ========= 主流程 =========
def analyze_snvs(snv_file: str, clinvar_file: str, fasta_file: str, ni_file: str, output_prefix: str, threads: int = 8):
    print("📥 加载数据...")

    ni_dict = load_ni_table(ni_file)
    fasta_dict = load_fasta_as_dict(fasta_file)

    with open(snv_file, "r", encoding="utf-8") as f:
        first_line = f.readline()
    snv_delim = sniff_delimiter(first_line)
    snv_rows = load_table_as_dicts(snv_file, default_delim=snv_delim)

    # === 新增：随机抽样 1% SNV ===
    sample_frac = 0.01
    if 0 < sample_frac < 1.0 and len(snv_rows) > 0:
        random.seed(42)  # 固定随机种子
        k = max(1, int(len(snv_rows) * sample_frac))
        snv_rows = random.sample(snv_rows, k)
        print(f"⚡ 抽样: 使用 {sample_frac*100:.2f}% 的数据 ({k} / {len(snv_rows)}) 行进行计算")

    clinvar_rows = load_table_as_dicts(clinvar_file, default_delim="\t")
    clin_sig_map: Dict[str, str] = {}
    for r in clinvar_rows:
        aid = r.get("AlleleID") or r.get("#AlleleID") or ""
        if aid:
            clin_sig_map[aid] = r.get("ClinicalSignificance", "")

    print(f"⚡ 使用 {threads} 个线程处理 {len(snv_rows)} 个 SNV...")

    results: List[Dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=threads, initializer=_init_worker, initargs=(ni_dict, fasta_dict)) as ex:
        tasks = (ex.submit(compute_one, rec, clin_sig_map) for rec in snv_rows)
        for fut in tqdm(as_completed(list(tasks)), total=len(snv_rows), desc="计算中"):
            res = fut.result()
            if res:
                results.append(res)

    df = pd.DataFrame(results)
    df.to_csv(f"{output_prefix}_results.csv", index=False, float_format="%.4f")
    print(f"✅ 结果已保存到 {output_prefix}_results.csv")

# ========= CLI =========
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="NI score analysis with multiprocessing (robust I/O)")
    parser.add_argument("--snv", required=True, help="SNV 文件")
    parser.add_argument("--clinvar", required=True, help="ClinVar TXT（TSV）文件")
    parser.add_argument("--fasta", required=True, help="参考基因组 FASTA")
    parser.add_argument("--ni", required=True, help="NI 打分表")
    parser.add_argument("--out", required=True, help="输出前缀")
    parser.add_argument("--threads", type=int, default=8, help="并行进程数")
    args = parser.parse_args()

    analyze_snvs(args.snv, args.clinvar, args.fasta, args.ni, args.out, args.threads)
