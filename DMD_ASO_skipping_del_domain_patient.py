#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
dmd_exon_skipping_with_experimental_notes.py
DMD外显子跳跃治疗分析工具 - 包含实验记录说明

"""

import re, sys, csv, subprocess, html, base64, io
from pathlib import Path
from collections import namedtuple
from datetime import datetime
from Bio.Seq import Seq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# optional requests
try:
    import requests
    HAS_REQUESTS = True
except:
    HAS_REQUESTS = False

EXON_FA = "DMD_AA_positions.fa"
PROT_FASTA = "DMD_NM_004006_pro.fa"
INTERPRO_CMD = "./interproscan.sh"
INTERPRO_OUT_DIR = "interpro_out"
INTERPRO_DB_WHITELIST = {"Pfam","SMART"}
INTERPRO_EVALUE_CUTOFF = 1e-5
UNIPROT_ID = "P11532"
PDBe_MAPPING_API = "https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{}"
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/{}.json"

AUTO_RUN_INTERPRO = True

DESTROY_FRAC = 0.5
FLAG_FRAC = 0.2
ENDPOINT_WINDOW_PCT = 0.05
ENDPOINT_WINDOW_MIN = 3
ENDPOINT_WINDOW_MAX = 15
IMPORTANCE_PDB_FULL = 2.0
IMPORTANCE_PDB_PART = 1.5
IMPORTANCE_NO_PDB = 1.0
CRITICAL_RES_WEIGHT = 0.5
ENDPOINT_PENALTY = 0.35
SCORE_CAP_MULTIPLIER = 1.5

OUT_SUMMARY = "candidate_summary.tsv"
OUT_DOMAIN = "domain_damage.tsv"
OUT_TEXT = "candidate_report.txt"
OUT_HTML = "candidate_report.html"
OUT_TECH_HTML = "candidate_report_technical.html"

# 关键结构域定义
CRITICAL_DOMAINS = {
    "CH": {"name": "CH结构域", "exons": set(range(2, 9))},
    "CR": {"name": "CR结构域", "exons": set(range(64, 71))},
    "CT": {"name": "CT结构域", "exons": set(range(71, 80))}
}

# 已知有成功跳跃实验记录的外显子
EXPERIMENTAL_SKIPPING_RECORDS = {
    6, 7, 8, 11, 12, 17, 18, 19, 20, 21, 22,  43, 44, 45, 46, 
    50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 61, 62
}

Domain = namedtuple("Domain", ["db","id","name","start","end","evalue"])

def read_exon_fa_with_aa_positions(path):
    """读取外显子FASTA文件，返回外显子序列和氨基酸位置映射"""
    lines = []
    with open(path, 'r', encoding='utf-8') as f:
        for l in f:
            s = l.rstrip('\n')
            if s:
                lines.append(s)
    exons_nt={}
    exons_aa_pos={}
    for i in range(0,len(lines),2):
        hdr = lines[i]
        if i+1 >= len(lines):
            seq = ""
        else:
            seq = lines[i+1]
        
        m = re.search(r"exon(\d+)", hdr)
        if not m:
            raise ValueError("无法解析 exon 编号: "+hdr)
        eid = int(m.group(1))
        
        # 移除所有空白字符（包括换行符、空格等）
        seq_clean = re.sub(r'\s+', '', seq)
        exons_nt[eid] = seq_clean
        
        m2 = re.search(r"AA_Pos:\s*([0-9]+)\s*-\s*([0-9]+)", hdr)
        if not m2:
            raise ValueError("无法解析 AA_Pos: "+hdr)
        aa_s = int(m2.group(1))
        aa_e = int(m2.group(2))
        exons_aa_pos[eid] = (aa_s, aa_e)
    
    return exons_nt, exons_aa_pos

def get_mod3(seq): 
    return len(seq) % 3

def translate_has_ptc(nt_seq): 
    return '*' in str(Seq(nt_seq).translate(to_stop=False))[:-1]

def overlap_len(a1,a2,b1,b2):
    s=max(a1,b1); e=min(a2,b2); return max(0, e-s+1)

def exon_list_to_aa_range(exon_list, exons_aa_pos):
    if not exon_list: return (None,None)
    starts=[exons_aa_pos[e][0] for e in exon_list]; ends=[exons_aa_pos[e][1] for e in exon_list]
    return (min(starts), max(ends))

def check_critical_domains_integrity(retained_exons, affected_exons):
    """检查关键结构域完整性"""
    destroyed_domains = []
    retained_set = set(retained_exons)
    
    for domain_id, domain_info in CRITICAL_DOMAINS.items():
        domain_exons = domain_info["exons"]
        if not domain_exons.issubset(retained_set):
            destroyed_domains.append(domain_info["name"])
    
    is_intact = len(destroyed_domains) == 0
    return is_intact, destroyed_domains

def run_interproscan(fasta_path, out_dir=INTERPRO_OUT_DIR, cmd_base=INTERPRO_CMD):
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    fasta = Path(fasta_path); out_tsv = out_dir/(fasta.name + ".tsv")
    if out_tsv.exists() and not AUTO_RUN_INTERPRO:
        return str(out_tsv)
    cmd = [cmd_base, "-i", str(fasta), "-f", "tsv", "-o", str(out_tsv)]
    print("Running InterProScan:", " ".join(cmd))
    subprocess.run(cmd, check=True)
    if not out_tsv.exists(): 
        raise RuntimeError("InterProScan did not produce TSV")
    return str(out_tsv)

def parse_interpro_tsv(tsv_path, db_whitelist=INTERPRO_DB_WHITELIST, evalue_cut=INTERPRO_EVALUE_CUTOFF):
    domains=[]
    with open(tsv_path, encoding='utf-8') as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row or len(row)<9: continue
            db=row[3]
            if db not in db_whitelist: continue
            try:
                s=int(row[6]); e=int(row[7])
            except:
                continue
            try: ev=float(row[8])
            except: ev=float("inf")
            if ev>evalue_cut: continue
            domains.append(Domain(db=db,id=row[4],name=row[5],start=s,end=e,evalue=ev))
    domains.sort(key=lambda d:(d.start,d.end))
    return domains

def fetch_uniprot_features(uniprot_id):
    res=[]
    if not HAS_REQUESTS:
        print("requests not available; skip UniProt features")
        return res
    url = UNIPROT_API.format(uniprot_id)
    try:
        r = requests.get(url, timeout=15); r.raise_for_status()
        obj = r.json()
        include_types = {"active site","binding site","metal binding","site","modified residue","mutagenesis","variant","natural variant"}
        for feat in obj.get("features", []):
            typ = feat.get("type",""); typ_low = typ.lower()
            if typ_low in include_types or "binding" in typ_low or "active" in typ_low or "metal" in typ_low or typ_low in ("mutagenesis","variant"):
                loc = feat.get("location",{})
                pos = None
                if isinstance(loc.get("position"), dict): pos = loc["position"].get("value")
                elif isinstance(loc.get("start"), dict): pos = loc["start"].get("value")
                elif isinstance(loc.get("start"), int): pos = loc.get("start")
                if pos is None: continue
                desc = feat.get("description") or feat.get("note") or ""
                res.append({"pos":int(pos),"type":typ,"desc":desc,"source":"UniProt"})
        uniq={}
        for r in res:
            k=(r["pos"],r["type"],r["desc"]); uniq[k]=r
        return list(uniq.values())
    except Exception as e:
        print("Warning: UniProt fetch failed:", e)
        return []

def fetch_pdbe_mappings(uniprot_id):
    if not HAS_REQUESTS:
        return []
    url = PDBe_MAPPING_API.format(uniprot_id)
    try:
        r = requests.get(url, timeout=12)
        if r.status_code == 404:
            return []
        r.raise_for_status()
        obj = r.json()
        if uniprot_id in obj:
            block = obj[uniprot_id]
        else:
            keys=list(obj.keys())
            block = obj[keys[0]] if keys else {}
        mappings=[]
        for pdbid, md in block.items():
            for m in md.get("mappings", []):
                mappings.append({"pdb_id":pdbid,"unp_start":m.get("unp_start"),"unp_end":m.get("unp_end"),"chain":m.get("chain_id") or m.get("struct_asym_id")})
        return mappings
    except Exception as e:
        print("Warning: PDBe mapping fetch failed:", e)
        return []

def annotate_pdb_cov(positions, mappings):
    cov={}
    for p in positions:
        cov[p]=False
        for m in mappings:
            if m.get("unp_start") and m.get("unp_end"):
                if m["unp_start"]<=p<=m["unp_end"]:
                    cov[p]=True; break
    return cov

def compute_domain_score(domain, ov_len, contains_endpoint, n_crit_lost, n_crit_in_domain, pdb_cov):
    dom_len = domain.end - domain.start + 1
    frac = ov_len / dom_len if dom_len>0 else 0.0
    if pdb_cov >= 1.0:
        importance = IMPORTANCE_PDB_FULL
    elif pdb_cov >= 0.2:
        importance = IMPORTANCE_PDB_PART
    else:
        importance = IMPORTANCE_NO_PDB
    if frac >= DESTROY_FRAC:
        base = importance * 1.0
    elif frac >= FLAG_FRAC:
        base = importance * 0.7
    else:
        base = importance * 0.4 if contains_endpoint else importance * frac
    crit_pen = n_crit_lost * (CRITICAL_RES_WEIGHT * 2.0)
    endpoint_pen = ENDPOINT_PENALTY * importance if contains_endpoint else 0.0
    score = base + crit_pen + endpoint_pen
    cap = importance * SCORE_CAP_MULTIPLIER
    if score > cap: score = cap
    reason = f"frac={frac:.3f}, pdb_cov={pdb_cov:.2f}, ncrit_in={n_crit_in_domain}, ncrit_lost={n_crit_lost}, endpoint={contains_endpoint}"
    return round(score,4), reason

def find_skip_candidates_strict(exons_nt):
    """严格寻找跳跃候选，优先单个外显子"""
    all_exons = sorted(exons_nt.keys())
    print("请选择突变类型：\n1) 单个exon缺失\n2) 多个连续exon缺失")
    t = int(input("请输入数字 (1-2): ").strip())
    if t==1:
        s = input("请输入被缺失的 exon 编号 (e.g. 45 or exon45): ").strip()
        m=re.search(r"(\d+)", s); dstart=dend=int(m.group(1))
    else:
        s = input("请输入被缺失的连续 exon 范围 (e.g. 51-53): ").strip()
        m=re.findall(r"(\d+)", s); dstart,dend=int(m[0]),int(m[1])

    deleted_nt = "".join(exons_nt[i] for i in range(dstart, dend+1) if i in exons_nt)
    deleted_mod = get_mod3(deleted_nt)
    print(f"Deleted exons {dstart}-{dend}, deleted_nt_len={len(deleted_nt)}, mod3={deleted_mod}")
    
    if deleted_mod==0:
        print("Deleted region in-frame (mod3==0). Exiting (this pipeline focuses on frameshift)."); sys.exit(0)
    complement_mod = (3 - deleted_mod) % 3
    print(f"需要互补的相位: {complement_mod}")

    candidates=[]
    # 先检查下游单外显子
    if dend+1 in exons_nt:
        down=dend+1
        down_len = len(exons_nt[down])
        down_mod = get_mod3(exons_nt[down])
        print(f"检查下游外显子 {down}: 长度={down_len}, mod3={down_mod}")
        if down_mod==complement_mod:
            seq = exons_nt[dend] + exons_nt[down]
            if not translate_has_ptc(seq): 
                candidates.append(("down", down))
                print(f"找到下游单外显子候选: exon{down}")
    
    # 检查上游单外显子
    if dstart-1 in exons_nt:
        up=dstart-1
        up_len = len(exons_nt[up])
        up_mod = get_mod3(exons_nt[up])
        print(f"检查上游外显子 {up}: 长度={up_len}, mod3={up_mod}")
        if up_mod==complement_mod:
            seq = exons_nt[up] + exons_nt[dstart]
            if not translate_has_ptc(seq): 
                candidates.append(("up", up))
                print(f"找到上游单外显子候选: exon{up}")
    
    # 检查下游外显子对 - 只在没有单外显子候选时检查
    if dend+2 in exons_nt and not any(c[0]=="down" for c in candidates):
        a,b=dend+1, dend+2
        a_len = len(exons_nt[a])
        b_len = len(exons_nt[b])
        pair_len = a_len + b_len
        pair_mod = pair_len % 3
        print(f"检查下游外显子对 {a},{b}: 长度={a_len}+{b_len}={pair_len}, mod3={pair_mod}")
        if pair_mod==complement_mod:
            seq = exons_nt[dend]+exons_nt[a]+exons_nt[b]
            if not translate_has_ptc(seq): 
                candidates.append(("down",(a,b)))
                print(f"找到下游外显子对候选: exon{a}, exon{b}")
    
    # 检查上游外显子对 - 只在没有单外显子候选时检查
    if dstart-2 in exons_nt and not any(c[0]=="up" for c in candidates):
        a,b=dstart-2, dstart-1
        a_len = len(exons_nt[a])
        b_len = len(exons_nt[b])
        pair_len = a_len + b_len
        pair_mod = pair_len % 3
        print(f"检查上游外显子对 {a},{b}: 长度={a_len}+{b_len}={pair_len}, mod3={pair_mod}")
        if pair_mod==complement_mod:
            seq = exons_nt[a]+exons_nt[b]+exons_nt[dstart]
            if not translate_has_ptc(seq): 
                candidates.append(("up",(a,b)))
                print(f"找到上游外显子对候选: exon{a}, exon{b}")
    
    # 扩展搜索：下游单外显子
    if not any(c[0]=="down" and isinstance(c[1],int) for c in candidates):
        cand_range=[i for i in all_exons if i>dend][:5]
        for i in cand_range:
            i_len = len(exons_nt[i])
            i_mod = get_mod3(exons_nt[i])
            if i_mod==complement_mod:
                seq=exons_nt[dend]+exons_nt[i]
                if not translate_has_ptc(seq): 
                    candidates.append(("down",i))
                    print(f"扩展找到下游单外显子候选: exon{i}")
                    break
    
    # 扩展搜索：上游单外显子
    if not any(c[0]=="up" and isinstance(c[1],int) for c in candidates):
        cand_range=[i for i in all_exons if i<dstart][-5:]
        for i in cand_range:
            i_len = len(exons_nt[i])
            i_mod = get_mod3(exons_nt[i])
            if i_mod==complement_mod:
                seq=exons_nt[i]+exons_nt[dstart]
                if not translate_has_ptc(seq): 
                    candidates.append(("up",i))
                    print(f"扩展找到上游单外显子候选: exon{i}")
                    break
    
    # 扩展搜索：下游外显子对
    if not any(c[0]=="down" and isinstance(c[1],tuple) for c in candidates):
        down_range=[i for i in all_exons if i>dend][:6]
        for a,b in zip(down_range, down_range[1:]):
            a_len = len(exons_nt[a])
            b_len = len(exons_nt[b])
            pair_len = a_len + b_len
            pair_mod = pair_len % 3
            if pair_mod==complement_mod:
                seq=exons_nt[dend]+exons_nt[a]+exons_nt[b]
                if not translate_has_ptc(seq): 
                    candidates.append(("down",(a,b)))
                    print(f"扩展找到下游外显子对候选: exon{a}, exon{b}")
                    break
    
    # 扩展搜索：上游外显子对
    if not any(c[0]=="up" and isinstance(c[1],tuple) for c in candidates):
        up_range=[i for i in all_exons if i<dstart][-6:]
        for a,b in zip(up_range, up_range[1:]):
            a_len = len(exons_nt[a])
            b_len = len(exons_nt[b])
            pair_len = a_len + b_len
            pair_mod = pair_len % 3
            if pair_mod==complement_mod:
                seq=exons_nt[a]+exons_nt[b]+exons_nt[dstart]
                if not translate_has_ptc(seq): 
                    candidates.append(("up",(a,b)))
                    print(f"扩展找到上游外显子对候选: exon{a}, exon{b}")
                    break
    
    # 修复1: 优先选择单外显子候选，移除包含单外显子的外显子对
    single_exons = {ex for side, ex in candidates if isinstance(ex, int)}
    final=[]
    for side, ex in candidates:
        if isinstance(ex, tuple):
            # 如果外显子对中的外显子是单外显子候选，则跳过
            if ex[0] in single_exons or ex[1] in single_exons:
                continue
        final.append((side, ex))
    # 添加单外显子候选
    for side, ex in candidates:
        if isinstance(ex, int):
            final.append((side, ex))
    # 去重
    seen = set()
    unique_final = []
    for item in final:
        if item not in seen:
            seen.add(item)
            unique_final.append(item)
    final = unique_final
    
    print(f"最终候选列表: {final}")
    return dstart, dend, final

def fig_to_base64(fig):
    buf=io.BytesIO(); fig.savefig(buf, format='png', bbox_inches='tight'); plt.close(fig); buf.seek(0)
    return base64.b64encode(buf.read()).decode('ascii')

def plot_length_bars(normal_full, after_del_func, after_rescue):
    fig, ax = plt.subplots(figsize=(6,1.4))
    labels = ['normal', 'deletion', 'skipping']
    vals = [normal_full, after_del_func, after_rescue]
    ax.barh(labels, vals)
    for i,v in enumerate(vals):
        ax.text(v+max(vals)*0.01, i, str(v))
    ax.set_xlabel("length (aa)")
    return fig_to_base64(fig)

def plot_critical_pie(total, lost):
    kept = max(0, total-lost)
    fig, ax = plt.subplots(figsize=(3,3))
    ax.pie([kept,lost], labels=[f"kept ({kept})", f"lost ({lost})"], autopct='%1.1f%%')
    return fig_to_base64(fig)


def plot_domain_distribution(exons_aa_pos, critical_domains, dstart=None, dend=None, skip_exon=None):
    """
    绘制DMD基因结构域分布图
    
    参数:
    - exons_aa_pos: 外显子氨基酸位置映射
    - critical_domains: 关键结构域定义
    - dstart, dend: 缺失的外显子范围（可选）
    - skip_exon: 跳跃的外显子（可选）
    """
    fig, ax = plt.subplots(figsize=(12, 3))
    
    # 获取所有外显子编号
    all_exons = sorted(exons_aa_pos.keys())
    total_exons = len(all_exons)
    
    # 定义颜色方案
    domain_colors = {
        "CH": "#4CAF50",  # 绿色
        "CR": "#2196F3",  # 蓝色
        "CT": "#9C27B0",  # 紫色
        "other": "#E0E0E0"  # 灰色
    }
    
    # 定义英文域名
    domain_names_eng = {
        "CH": "CH Domain",
        "CR": "CR Domain", 
        "CT": "CT Domain"
    }
    
    # 定义英文功能描述
    domain_functions_eng = {
        "CH": "Actin binding",
        "CR": "Structural rod",
        "CT": "Membrane binding"
    }
    
    # 创建结构域映射
    domain_map = {}
    for domain_id, domain_info in critical_domains.items():
        for exon in domain_info["exons"]:
            if exon in all_exons:
                domain_map[exon] = domain_id
    
    # 绘制每个外显子
    for i, exon in enumerate(all_exons):
        if exon in domain_map:
            domain_id = domain_map[exon]
            color = domain_colors.get(domain_id, domain_colors["other"])
        else:
            color = domain_colors["other"]
        
        # 绘制外显子矩形
        rect = plt.Rectangle((i, 0.3), 1, 0.4, 
                           facecolor=color, 
                           edgecolor='black', 
                           linewidth=0.5,
                           alpha=0.8)
        ax.add_patch(rect)
        
        # 添加外显子编号（每5个外显子或首尾外显子）
        if exon % 5 == 0 or exon == 1 or exon == all_exons[-1]:
            ax.text(i + 0.5, 0.1, str(exon), 
                    ha='center', va='bottom', 
                    fontsize=8, rotation=90)
    
    # 标注结构域范围 - 使用相同高度
    domain_line_y = 0.95
    domain_name_y = 1.05
    domain_range_y = 0.85
    
    for domain_id, domain_info in critical_domains.items():
        domain_exons = domain_info["exons"]
        if domain_exons:
            # 找到在all_exons中存在的外显子
            existing_exons = [e for e in domain_exons if e in all_exons]
            if existing_exons:
                start_exon = min(existing_exons)
                end_exon = max(existing_exons)
                
                # 计算在x轴上的位置
                start_idx = all_exons.index(start_exon)
                end_idx = all_exons.index(end_exon)
                
                # 绘制结构域标注
                center_x = (start_idx + end_idx + 1) / 2
                color = domain_colors.get(domain_id, domain_colors["other"])
                
                # 绘制结构域范围线 - 所有结构域在相同高度
                ax.plot([start_idx, end_idx + 1], [domain_line_y, domain_line_y], 
                       color=color, linewidth=2, solid_capstyle='butt')
                
                # 添加结构域名称（英文） - 所有结构域在相同高度
                ax.text(center_x, domain_name_y, domain_names_eng.get(domain_id, domain_id), 
                       ha='center', va='bottom', 
                       fontsize=9, fontweight='bold', color=color)
                
                # 添加外显子范围标签 - 所有结构域在相同高度
                ax.text(center_x, domain_range_y, f"exon{start_exon}-{end_exon}", 
                       ha='center', va='top', 
                       fontsize=8, color=color, style='italic')
    
    # 标注患者缺失位置（如果提供）
    if dstart and dend:
        if dstart in all_exons and dend in all_exons:
            start_idx = all_exons.index(dstart)
            end_idx = all_exons.index(dend)
            
            # 绘制缺失区域
            rect = plt.Rectangle((start_idx, 0), end_idx - start_idx + 1, 1,
                               facecolor='#FF5252', alpha=0.3,
                               edgecolor='#FF5252', linewidth=2)
            ax.add_patch(rect)
            
            # 添加缺失标注（英文）
            center_x = (start_idx + end_idx + 1) / 2
            ax.text(center_x, -0.1, f"Deletion: exon{dstart}-{dend}", 
                   ha='center', va='top', 
                   fontsize=9, fontweight='bold', color='#FF5252',
                   bbox=dict(boxstyle="round,pad=0.3", 
                            facecolor='#FFEBEE', 
                            edgecolor='#FF5252'))
    
    # 标注跳跃外显子（如果提供）
    if skip_exon:
        if isinstance(skip_exon, int) and skip_exon in all_exons:
            skip_idx = all_exons.index(skip_exon)
            # 标记跳跃位置
            ax.plot([skip_idx + 0.5, skip_idx + 0.5], [-0.2, 0], 
                   color='#2196F3', linewidth=2, linestyle='--')
            ax.text(skip_idx + 0.5, -0.25, f"Skipping: exon{skip_exon}", 
                   ha='center', va='top', 
                   fontsize=9, fontweight='bold', color='#2196F3',
                   bbox=dict(boxstyle="round,pad=0.3", 
                            facecolor='#E3F2FD', 
                            edgecolor='#2196F3'))
        elif isinstance(skip_exon, tuple):
            ex1, ex2 = skip_exon
            if ex1 in all_exons and ex2 in all_exons:
                start_idx = all_exons.index(ex1)
                end_idx = all_exons.index(ex2)
                center_x = (start_idx + end_idx + 1) / 2
                ax.text(center_x, -0.25, f"Skipping: exon{ex1}-{ex2}", 
                       ha='center', va='top', 
                       fontsize=9, fontweight='bold', color='#2196F3',
                       bbox=dict(boxstyle="round,pad=0.3", 
                                facecolor='#E3F2FD', 
                                edgecolor='#2196F3'))
    
    # 设置坐标轴
    ax.set_xlim(0, total_exons)
    ax.set_ylim(-0.4, 1.2)
    ax.set_aspect('auto')
    
    # 隐藏y轴
    ax.set_yticks([])
    ax.set_yticklabels([])
    
    # 设置x轴标签（英文）
    ax.set_xlabel("Exon Number", fontsize=10)
    ax.set_xticks([i for i, exon in enumerate(all_exons) if exon % 5 == 0 or exon == 1 or exon == all_exons[-1]])
    ax.set_xticklabels([str(exon) for exon in all_exons if exon % 5 == 0 or exon == 1 or exon == all_exons[-1]])
    
    # 添加网格
    ax.grid(True, axis='x', alpha=0.3, linestyle='--')
    
    # 标题改为英文
    plt.title("DMD Gene Critical Domain Distribution", fontsize=12, fontweight='bold', pad=20)
    plt.tight_layout()
    
    return fig_to_base64(fig)


def plot_exon_status_diagram(dstart, dend, best_candidate_info, all_exons, exons_aa_pos):
    """
    绘制exon状态图，显示正常、缺失和跳跃治疗后的exon状态
    """
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(12, 6))
    
    # 设置颜色
    colors = {
        'normal': '#4CAF50',  # 绿色
        'deleted': '#FF5722',  # 红色
        'frameshift': '#FFC107',  # 黄色
        'skipped': '#2196F3',  # 蓝色
        'restored': '#4CAF50'  # 绿色
    }
    
    # 获取所有外显子编号
    exons = sorted(all_exons)
    total_exons = len(exons)
    
    # 获取跳跃外显子信息
    if best_candidate_info["is_single"]:
        skip_exon = best_candidate_info['ex']
        skip_exons = [skip_exon]
    else:
        ex1, ex2 = best_candidate_info['ex']
        skip_exon = ex1 if best_candidate_info['side'] == 'up' else ex2
        skip_exons = [ex1, ex2]
    
    side = best_candidate_info['side']
    
    # 图1: 正常状态
    ax1.barh(0, total_exons, color=colors['normal'], height=0.4)
    ax1.set_xlim(0, total_exons + 1)
    ax1.set_ylim(-0.5, 0.5)
    ax1.set_yticks([0])
    ax1.set_yticklabels(['Normal Protein'], fontsize=10)
    ax1.set_xlabel('Exon Number', fontsize=9)  # 外显子编号 -> Exon Number
    ax1.tick_params(axis='x', labelsize=8)
    
    # 在外显子编号上添加标签
    for i, exon in enumerate(exons):
        if exon % 5 == 0 or exon == 1 or exon == exons[-1]:
            ax1.text(i + 0.5, 0.2, str(exon), ha='center', va='bottom', fontsize=6, rotation=90)
    
    ax1.set_title('Normal Protein Exon Structure', fontsize=11, fontweight='bold')
    
    # 图2: 缺失状态
    # 计算缺失外显子的位置
    deleted_exons = list(range(dstart, dend + 1))
    deleted_indices = [exons.index(e) for e in deleted_exons if e in exons]
    first_deleted_idx = exons.index(dstart)
    last_deleted_idx = exons.index(dend)
    
    # 正常部分
    normal_indices = list(range(0, first_deleted_idx))
    ax2.barh([0]*len(normal_indices), [1]*len(normal_indices), 
             left=normal_indices, color=colors['normal'], height=0.4)
    
    # 缺失部分
    deleted_width = last_deleted_idx - first_deleted_idx + 1
    ax2.barh(0, deleted_width, left=first_deleted_idx, 
             color=colors['deleted'], height=0.4)
    
    # 移码部分
    if last_deleted_idx < total_exons - 1:
        frameshift_indices = list(range(last_deleted_idx + 1, total_exons))
        ax2.barh([0]*len(frameshift_indices), [1]*len(frameshift_indices), 
                 left=frameshift_indices, color=colors['frameshift'], height=0.4)
    
    ax2.set_xlim(0, total_exons + 1)
    ax2.set_ylim(-0.5, 0.5)
    ax2.set_yticks([0])
    ax2.set_yticklabels(['Deletion Mutation'], fontsize=10)  # 缺失蛋白 -> Deletion Mutation
    ax2.set_xlabel('Exon Number', fontsize=9)  # 外显子编号 -> Exon Number
    ax2.tick_params(axis='x', labelsize=8)
    
    # 在外显子编号上添加标签
    for i, exon in enumerate(exons):
        if exon % 5 == 0 or exon == 1 or exon == exons[-1]:
            ax2.text(i + 0.5, 0, str(exon), ha='center', va='bottom', fontsize=6, rotation=90)
    
    ax2.set_title(f'Protein Structure after Deletion of Exons {dstart}-{dend}', fontsize=11, fontweight='bold')
    
    # 图3: 跳跃治疗后状态
    # 计算跳跃外显子的位置
    if side == 'up':
        skip_exon_idx = exons.index(skip_exon)
        # 跳跃外显子在缺失上游
        if skip_exon_idx + 1 == first_deleted_idx:
            # 跳跃与缺失相邻
            # 正常部分
            normal_indices = list(range(0, skip_exon_idx))
            ax3.barh([0]*len(normal_indices), [1]*len(normal_indices), 
                     left=normal_indices, color=colors['normal'], height=0.4)
            
            # 跳跃部分
            ax3.barh(0, 1, left=skip_exon_idx, color=colors['skipped'], height=0.4)
            
            # 缺失部分
            ax3.barh(0, deleted_width, left=first_deleted_idx, 
                     color=colors['deleted'], height=0.4)
            
            # 恢复部分
            restored_start = last_deleted_idx + 1
            if restored_start < total_exons:
                restored_indices = list(range(restored_start, total_exons))
                ax3.barh([0]*len(restored_indices), [1]*len(restored_indices), 
                         left=restored_indices, color=colors['restored'], height=0.4)
        else:
            # 跳跃与缺失不相邻
            # 正常部分
            normal_indices = list(range(0, skip_exon_idx))
            ax3.barh([0]*len(normal_indices), [1]*len(normal_indices), 
                     left=normal_indices, color=colors['normal'], height=0.4)
            
            # 跳跃部分
            ax3.barh(0, 1, left=skip_exon_idx, color=colors['skipped'], height=0.4)
            
            # 移码部分
            frameshift_start = skip_exon_idx + 1
            frameshift_end = first_deleted_idx
            if frameshift_start < frameshift_end:
                frameshift_indices = list(range(frameshift_start, frameshift_end))
                ax3.barh([0]*len(frameshift_indices), [1]*len(frameshift_indices), 
                         left=frameshift_indices, color=colors['frameshift'], height=0.4)
            
            # 缺失部分
            ax3.barh(0, deleted_width, left=first_deleted_idx, 
                     color=colors['deleted'], height=0.4)
            
            # 恢复部分
            restored_start = last_deleted_idx + 1
            if restored_start < total_exons:
                restored_indices = list(range(restored_start, total_exons))
                ax3.barh([0]*len(restored_indices), [1]*len(restored_indices), 
                         left=restored_indices, color=colors['restored'], height=0.4)
    else:  # side == 'down'
        skip_exon_idx = exons.index(skip_exon)
        # 跳跃外显子在缺失下游
        if last_deleted_idx + 1 == skip_exon_idx:
            # 跳跃与缺失相邻
            # 正常部分
            normal_indices = list(range(0, first_deleted_idx))
            ax3.barh([0]*len(normal_indices), [1]*len(normal_indices), 
                     left=normal_indices, color=colors['normal'], height=0.4)
            
            # 缺失部分
            ax3.barh(0, deleted_width, left=first_deleted_idx, 
                     color=colors['deleted'], height=0.4)
            
            # 跳跃部分
            ax3.barh(0, 1, left=skip_exon_idx, color=colors['skipped'], height=0.4)
            
            # 恢复部分
            restored_start = skip_exon_idx + 1
            if restored_start < total_exons:
                restored_indices = list(range(restored_start, total_exons))
                ax3.barh([0]*len(restored_indices), [1]*len(restored_indices), 
                         left=restored_indices, color=colors['restored'], height=0.4)
        else:
            # 跳跃与缺失不相邻
            # 正常部分
            normal_indices = list(range(0, first_deleted_idx))
            ax3.barh([0]*len(normal_indices), [1]*len(normal_indices), 
                     left=normal_indices, color=colors['normal'], height=0.4)
            
            # 缺失部分
            ax3.barh(0, deleted_width, left=first_deleted_idx, 
                     color=colors['deleted'], height=0.4)
            
            # 移码部分
            frameshift_start = last_deleted_idx + 1
            frameshift_end = skip_exon_idx
            if frameshift_start < frameshift_end:
                frameshift_indices = list(range(frameshift_start, frameshift_end))
                ax3.barh([0]*len(frameshift_indices), [1]*len(frameshift_indices), 
                         left=frameshift_indices, color=colors['frameshift'], height=0.4)
            
            # 跳跃部分
            ax3.barh(0, 1, left=skip_exon_idx, color=colors['skipped'], height=0.4)
            
            # 恢复部分
            restored_start = skip_exon_idx + 1
            if restored_start < total_exons:
                restored_indices = list(range(restored_start, total_exons))
                ax3.barh([0]*len(restored_indices), [1]*len(restored_indices), 
                         left=restored_indices, color=colors['restored'], height=0.4)

    
    ax3.set_xlim(0, total_exons + 1)
    ax3.set_ylim(-0.5, 0.5)
    ax3.set_yticks([0])
    
    if best_candidate_info["is_single"]:
        # 中文改为英文
        label_text = f'After Skipping Exon {best_candidate_info["ex"]}'
    else:
        ex1, ex2 = best_candidate_info['ex']
        # 中文改为英文
        label_text = f'After Skipping Exons {ex1},{ex2}'
    
    ax3.set_yticklabels([label_text], fontsize=10)
    ax3.set_xlabel('Exon Number', fontsize=9)  # 外显子编号 -> Exon Number
    ax3.tick_params(axis='x', labelsize=8)
    
    # 在外显子编号上添加标签
    for i, exon in enumerate(exons):
        if exon % 5 == 0 or exon == 1 or exon == exons[-1]:
            ax3.text(i + 0.5, 0.2, str(exon), ha='center', va='bottom', fontsize=6, rotation=90)
    
    # 中文标题改为英文
    ax3.set_title('Protein Structure after ASO Skipping Therapy', fontsize=11, fontweight='bold')
    
    # 添加图例 - 中文改为英文
    legend_elements = [
        plt.Rectangle((0,0),1,1, facecolor=colors['normal'], label='Normal Exon'),
        plt.Rectangle((0,0),1,1, facecolor=colors['deleted'], label='Deleted Exon'),
        plt.Rectangle((0,0),1,1, facecolor=colors['frameshift'], label='Frameshift Exon'),
        plt.Rectangle((0,0),1,1, facecolor=colors['skipped'], label='Skipped Exon'),
        plt.Rectangle((0,0),1,1, facecolor=colors['restored'], label='Reading Frame Restored')
    ]
    fig.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, 0.05), 
               ncol=5, fontsize=9)
    
    plt.tight_layout(rect=[0, 0.1, 1, 0.95])
    
    return fig


def get_candidate_id(side, ex):
    """获取候选ID，用于匹配summary信息"""
    if isinstance(ex, tuple):
        return f"{side}_{ex[0]}-{ex[1]}"
    else:
        return f"{side}_{ex}"

def get_experimental_note(candidate_info):
    """生成实验记录说明"""
    if candidate_info["is_single"]:
        exon_num = candidate_info['ex']
        if exon_num in EXPERIMENTAL_SKIPPING_RECORDS:
            return f"该exon有成功跳跃的实验记录。"
        else:
            return f"该exon跳跃的成功实验记录较少，需进一步研究。"
    else:
        ex1, ex2 = candidate_info['ex']
        if ex1 in EXPERIMENTAL_SKIPPING_RECORDS and ex2 in EXPERIMENTAL_SKIPPING_RECORDS:
            return f"两条exon均有单独跳跃成功的实验记录，可考虑进行联合跳跃。"
        elif ex1 in EXPERIMENTAL_SKIPPING_RECORDS:
            return f"exon{ex1}有成功跳跃的实验记录，但exon{ex2}的成功实验记录较少，联合跳跃需谨慎评估。"
        elif ex2 in EXPERIMENTAL_SKIPPING_RECORDS:
            return f"exon{ex2}有成功跳跃的实验记录，但exon{ex1}的成功实验记录较少，联合跳跃需谨慎评估。"
        else:
            return f"两条exon的成功实验记录均较少，联合跳跃需进一步研究。"

def main():
    print("读取 exon 与 protein 文件...")
    if not Path(EXON_FA).exists(): print("找不到", EXON_FA); sys.exit(1)
    if not Path(PROT_FASTA).exists(): print("找不到", PROT_FASTA); sys.exit(1)

    exons_nt, exons_aa_pos = read_exon_fa_with_aa_positions(EXON_FA)
    all_exons = sorted(exons_nt.keys())

    dstart, dend, candidates = find_skip_candidates_strict(exons_nt)
    if not candidates:
        print("未找到候选"); sys.exit(0)
    print("候选：", candidates)

    tsv = run_interproscan(PROT_FASTA, out_dir=INTERPRO_OUT_DIR, cmd_base=INTERPRO_CMD)
    domains = parse_interpro_tsv(tsv)
    print("解析到结构域数量:", len(domains))

    uni_feats = fetch_uniprot_features(UNIPROT_ID) if HAS_REQUESTS else []
    pos_annotations = {}
    for f in uni_feats:
        p=f["pos"]; pos_annotations.setdefault(p,[]).append(f)
    pdbe_maps = fetch_pdbe_mappings(UNIPROT_ID) if HAS_REQUESTS else []
    pdbe_pos_cov = annotate_pdb_cov(list(pos_annotations.keys()), pdbe_maps) if pdbe_maps else {p:False for p in pos_annotations.keys()}

    prot_seq=""
    with open(PROT_FASTA,'r') as f:
        for l in f:
            if l.startswith(">"): continue
            prot_seq += l.strip()
    normal_full_len = len(prot_seq)

    domain_rows=[]
    summary_rows=[]
    valid_candidates = []

    all_critical_positions = sorted(pos_annotations.keys())
    total_crit_count = len(all_critical_positions)

    for side, ex in candidates:
        skip_set = set(ex) if isinstance(ex,tuple) else {ex}
        parts=[]
        for eid in sorted(exons_nt.keys()):
            if dstart <= eid <= dend: continue
            if eid in skip_set: continue
            parts.append(exons_nt[eid])
        new_nt = "".join(parts)
        rlen = len(new_nt) - (len(new_nt)%3)
        rescued_prot = str(Seq(new_nt[:rlen]).translate(to_stop=False))
        if '*' in rescued_prot:
            rescued_orf = rescued_prot.split('*',1)[0]
        else:
            rescued_orf = rescued_prot

        if isinstance(ex, tuple):
            candidate_exon = ex[1] if side=="up" else ex[0]
        else:
            candidate_exon = ex
        a = min(candidate_exon, dstart)
        b = max(candidate_exon, dend)
        affected_exons = [i for i in all_exons if a <= i <= b]
        if affected_exons:
            affected_aa_s = exons_aa_pos[affected_exons[0]][0]
            affected_aa_e = exons_aa_pos[affected_exons[-1]][1]
        else:
            affected_aa_s = affected_aa_e = None

        rescued_len = 0
        retained_exons = [eid for eid in all_exons if eid not in affected_exons]
        for eid in retained_exons:
            if eid in exons_aa_pos:
                aa_start, aa_end = exons_aa_pos[eid]
                rescued_len += (aa_end - aa_start + 1)

        if dstart-1 in exons_aa_pos:
            func_len_after_deletion = exons_aa_pos[dstart-1][1]
        else:
            func_len_after_deletion = 0

        critical_domains_intact, destroyed_domains = check_critical_domains_integrity(retained_exons, affected_exons)
        
        if critical_domains_intact:
            valid_candidates.append({
                "side": side,
                "ex": ex,
                "candidate_exon": candidate_exon,
                "is_single": isinstance(ex, int)
            })

        crit_positions_in_affected = [p for p in all_critical_positions if affected_aa_s and affected_aa_s <= p <= affected_aa_e]
        crit_lost = 0
        lost_details=[]
        for p in crit_positions_in_affected:
            orig_aa = prot_seq[p-1] if p <= len(prot_seq) else None
            new_aa = rescued_orf[p-1] if p <= len(rescued_orf) else None
            if orig_aa is None:
                continue
            if new_aa is None or new_aa != orig_aa:
                crit_lost += 1
                annots = pos_annotations.get(p, [])
                pdbcov = pdbe_pos_cov.get(p, False)
                lost_details.append({"pos":p, "orig":orig_aa, "new": new_aa if new_aa else "-", "annots": annots, "pdb": pdbcov})

        total_dds = 0.0
        dom_kept = 0
        for d in domains:
            dom_s, dom_e = d.start, d.end
            ov = 0
            if affected_aa_s is not None:
                ov = overlap_len(dom_s, dom_e, affected_aa_s, affected_aa_e)
            dom_len = dom_e - dom_s + 1
            frac = ov / dom_len if dom_len>0 else 0.0
            win = max(ENDPOINT_WINDOW_MIN, min(ENDPOINT_WINDOW_MAX, int(dom_len * ENDPOINT_WINDOW_PCT)))
            start_win = (dom_s, min(dom_e, dom_s + win - 1))
            end_win = (max(dom_s, dom_e - win + 1), dom_e)
            contains_endpoint = False
            if affected_aa_s is not None:
                if overlap_len(start_win[0], start_win[1], affected_aa_s, affected_aa_e) > 0 or overlap_len(end_win[0], end_win[1], affected_aa_s, affected_aa_e) > 0:
                    contains_endpoint = True
            crit_pos_dom = [p for p in crit_positions_in_affected if dom_s <= p <= dom_e]
            ncrit_in_dom = len(crit_pos_dom)
            ncrit_lost_dom = 0
            for p in crit_pos_dom:
                orig_aa = prot_seq[p-1] if p <= len(prot_seq) else None
                new_aa = rescued_orf[p-1] if p <= len(rescued_orf) else None
                if orig_aa is None: continue
                if new_aa is None or new_aa != orig_aa:
                    ncrit_lost_dom += 1
            pdb_cov_dom = 0.0
            if pdbe_maps:
                covered = 0
                for m in pdbe_maps:
                    covered += overlap_len(dom_s, dom_e, m.get("unp_start",0), m.get("unp_end",0))
                pdb_cov_dom = min(1.0, covered/(dom_len if dom_len>0 else 1))
            score, reason = compute_domain_score(d, ov, contains_endpoint, ncrit_lost_dom, ncrit_in_dom, pdb_cov_dom)
            total_dds += score
            if frac < 0.2 and ncrit_lost_dom==0:
                dom_kept += 1
            domain_rows.append({
                "candidate": f"{side}_{ex[0]}-{ex[1]}" if isinstance(ex,tuple) else f"{side}_{ex}",
                "frameshift_exons": ";".join(map(str, [i for i in all_exons if i>candidate_exon and i<dstart])) if candidate_exon<dstart else ";".join(map(str, [i for i in all_exons if i>dend and i<candidate_exon])),
                "fs_aa_start": affected_aa_s or "",
                "fs_aa_end": affected_aa_e or "",
                "db": d.db, "domain_id": d.id, "domain_name": d.name, "domain_start":dom_s, "domain_end":dom_e,
                "overlap_len": ov, "frac": round(frac,4), "contains_endpoint": contains_endpoint,
                "critical_positions": ";".join(map(str, crit_pos_dom)) if crit_pos_dom else "",
                "n_critical_in_domain": ncrit_in_dom, "n_critical_lost": ncrit_lost_dom,
                "lost_positions": ";".join(map(str, [p for p in crit_pos_dom if any(p==x['pos'] for x in lost_details)])) if crit_pos_dom else "",
                "pdb_cov": round(pdb_cov_dom,3), "category": ("near_complete" if frac>=0.9 else ("medium_with_endpoint" if frac>=DESTROY_FRAC and contains_endpoint else ("medium_no_endpoint" if frac>=DESTROY_FRAC else ("small_with_endpoint" if contains_endpoint else "small_no_endpoint")))),
                "score": score, "reason": reason,
                "critical_domains_intact": critical_domains_intact,
                "destroyed_domains": ";".join(destroyed_domains) if destroyed_domains else ""
            })

        lost_items=[]
        for r in lost_details:
            a = "|".join([f"{it['source']}:{it['type']}" for it in r['annots']]) if r['annots'] else ""
            lost_items.append(f"{r['pos']}:{r['orig']}->{r['new']}[{a};pdb={r['pdb']}]")
        lost_str = ";".join(lost_items)

        recovery_pct_of_full = round((rescued_len/normal_full_len*100),2) if normal_full_len>0 else 0.0
        recovery_pct_vs_pre_del = round(((rescued_len - func_len_after_deletion) / (normal_full_len - func_len_after_deletion) * 100),2) if (normal_full_len - func_len_after_deletion)>0 else 0.0

        candidate_id = f"{side}_{ex[0]}-{ex[1]}" if isinstance(ex,tuple) else f"{side}_{ex}"
        summary_rows.append({
            "candidate": candidate_id,
            "frameshift_exons": ";".join(map(str, [i for i in all_exons if i>candidate_exon and i<dstart])) if candidate_exon<dstart else ";".join(map(str, [i for i in all_exons if i>dend and i<candidate_exon])),
            "affected_aa_start": affected_aa_s or "",
            "affected_aa_end": affected_aa_e or "",
            "DDS": round(total_dds,4),
            "critical_lost": crit_lost,
            "lost_residues_detail": lost_str,
            "normal_full_len": normal_full_len,
            "func_len_after_deletion": func_len_after_deletion,
            "rescued_len": rescued_len,
            "recovery_pct_of_full": recovery_pct_of_full,
            "recovery_pct_vs_pre_del": recovery_pct_vs_pre_del,
            "dom_total": len(domains),
            "dom_kept": dom_kept,
            "critical_domains_intact": critical_domains_intact,
            "destroyed_domains": ";".join(destroyed_domains) if destroyed_domains else ""
        })

    # 写入TSV文件
    if domain_rows:
        with open(OUT_DOMAIN, "w", newline="", encoding="utf-8") as out:
            keys=list(domain_rows[0].keys()); w=csv.DictWriter(out, fieldnames=keys, delimiter="\t"); w.writeheader()
            for r in domain_rows: w.writerow(r)
    if summary_rows:
        with open(OUT_SUMMARY, "w", newline="", encoding="utf-8") as out:
            keys=["candidate","frameshift_exons","affected_aa_start","affected_aa_end","DDS","critical_lost","lost_residues_detail","normal_full_len","func_len_after_deletion","rescued_len","recovery_pct_of_full","recovery_pct_vs_pre_del","dom_total","dom_kept","critical_domains_intact","destroyed_domains"]
            w=csv.DictWriter(out, fieldnames=keys, delimiter="\t"); w.writeheader()
            for s in summary_rows: w.writerow(s)

    # 修复2: 改进best_candidate_summary的查找逻辑
    best_candidate_info = None
    best_candidate_summary = None
    
    if valid_candidates:
        # 首先筛选单exon候选
        single_exon_candidates = [c for c in valid_candidates if c["is_single"]]
        
        # 调试信息
        print(f"有效候选数量: {len(valid_candidates)}")
        print(f"单外显子候选数量: {len(single_exon_candidates)}")
        
        candidate_summaries = []
        for candidate in valid_candidates:
            candidate_id = get_candidate_id(candidate['side'], candidate['ex'])
            candidate_summary = next((s for s in summary_rows if s["candidate"] == candidate_id), None)
            if candidate_summary:
                candidate_summaries.append((candidate, candidate_summary))
                print(f"找到候选 {candidate_id} 的summary信息")
            else:
                print(f"警告：未找到候选 {candidate_id} 的summary信息")
        
        if candidate_summaries:
            # 优先选择单外显子候选
            single_candidate_summaries = [(c, s) for c, s in candidate_summaries if c["is_single"]]
            if single_candidate_summaries:
                # 按rescued_len选择最长的
                best_pair = max(single_candidate_summaries, key=lambda x: x[1].get("rescued_len", 0))
                best_candidate_info, best_candidate_summary = best_pair
            else:
                # 如果没有单外显子候选，从所有候选中选择rescued_len最长的
                best_pair = max(candidate_summaries, key=lambda x: x[1].get("rescued_len", 0))
                best_candidate_info, best_candidate_summary = best_pair
        
        if best_candidate_summary is None:
            print("警告：未找到任何候选的summary信息，但summary_rows中有以下候选:")
            for s in summary_rows:
                print(f"  {s['candidate']}")
    else:
        print("没有找到关键结构域完整的候选")


    img_domain = plot_domain_distribution(
    exons_aa_pos, 
    CRITICAL_DOMAINS,
    dstart, 
    dend,
    best_candidate_info['ex'] if best_candidate_info else None
    )

    img_len = ""
    img_pie = ""
    img_exon_status = ""

    if best_candidate_summary is not None:
        # 生成长度对比图
        img_len = plot_length_bars(best_candidate_summary.get("normal_full_len", 0), 
                                best_candidate_summary.get("func_len_after_deletion", 0), 
                                best_candidate_summary.get("rescued_len", 0))
        
        #生成exon状态图
        img_exon_status = fig_to_base64(plot_exon_status_diagram(
            dstart, dend, best_candidate_info, all_exons, exons_aa_pos
        ))
        
        # 生成关键残基饼图
        affected_aa_start = best_candidate_summary.get("affected_aa_start")
        affected_aa_end = best_candidate_summary.get("affected_aa_end")
        affected_crit_positions = []
        if affected_aa_start and affected_aa_end:
            affected_crit_positions = [p for p in all_critical_positions 
                                    if affected_aa_start <= p <= affected_aa_end]
        total_in_affected = len(affected_crit_positions)
        img_pie = plot_critical_pie(total_in_affected, best_candidate_summary.get("critical_lost", 0))

    net_note = ""
    if not HAS_REQUESTS:
        net_note = "（提示：运行环境无网络或 requests 不可用，UniProt/PDBe 注释被跳过，关键位点统计可能不完整。）"
    else:
        if not pdbe_maps:
            net_note = "（提示：已获取 UniProt 注释；PDBe 映射在该蛋白上覆盖很少或不存在。）"

    # 修复HTML生成部分，避免访问None对象
    if not valid_candidates:
        all_destroyed = set()
        for s in summary_rows:
            if s["destroyed_domains"]:
                domains = s["destroyed_domains"].split(";")
                all_destroyed.update(domains)
        
        destroyed_domains_html = ""
        for domain in all_destroyed:
            destroyed_domains_html += f"<li>{domain}</li>"
        
        friendly_html = f"""<html><head><meta charset="utf-8"><title>DMD 跳跃位点评估报告</title></head><body>
<h1>DMD（NM_004006）跳跃位点评估报告</h1>
<p>生成时间：{datetime.now().isoformat()}</p>
<p>{net_note}</p>

<h2>分析结果</h2>
<div style="background-color: #ffe6e6; padding: 20px; border-radius: 10px; border: 2px solid #ff9999;">
    <h3 style="color: #cc0000;">⚠️ 不适合使用ASO跳跃疗法</h3>
    <p><strong>检测到缺失外显子：{dstart}-{dend}</strong></p>
    <p>虽然找到了相位互补且不产生提前终止密码子的候选外显子，但所有候选方案都会破坏DMD蛋白的关键功能结构域。</p>
    
    <h4>破坏的关键结构域：</h4>
    <ul>{destroyed_domains_html}</ul>
    
    <h4>临床建议：</h4>
    <p>由于缺失区域涉及关键功能结构域，跳跃疗法无法恢复其完整功能。建议考虑其他治疗手段，如：</p>
    <ul>
        <li>基因治疗（如AAV介导的微型抗肌萎缩蛋白基因递送）</li>
        <li>其他新兴治疗技术（如CRISPR基因编辑）</li>
    </ul>
    
    <p><em>注：以上建议仅供参考，具体治疗方案请咨询专业医生。</em></p>
</div>

<h2>技术附录（供临床/研究人员）</h2>
<p>技术详细表见：<a href="{OUT_TECH_HTML}">技术详细报告</a>，或查看 {OUT_SUMMARY}, {OUT_DOMAIN}。</p>
</body></html>"""
    elif best_candidate_summary is None:
        # 有有效候选但找不到summary信息
        friendly_html = f"""<html><head><meta charset="utf-8"><title>DMD 跳跃位点评估报告 - 错误</title></head><body>
<h1>DMD（NM_004006）跳跃位点评估报告</h1>
<p>生成时间：{datetime.now().isoformat()}</p>
<p>{net_note}</p>

<h2>错误</h2>
<div style="background-color: #ffe6e6; padding: 20px; border-radius: 10px; border: 2px solid #ff9999;">
    <p>找到了有效的候选，但无法获取其详细信息。</p>
    <p>请检查输出文件 {OUT_SUMMARY} 和 {OUT_DOMAIN} 以获取更多信息。</p>
</div>
</body></html>"""
    else:
        # 有有效候选且找到了summary信息
        if best_candidate_info["is_single"]:
            jump_suggestion = f"跳跃外显子 {best_candidate_info['ex']}"
        else:
            ex1, ex2 = best_candidate_info['ex']
            jump_suggestion = f"跳跃外显子 {ex1} 和 {ex2}"
        
        if best_candidate_info['side'] == 'up':
            direction = "上游"
        else:
            direction = "下游"
        
        # 安全地获取值
        normal_full_len = best_candidate_summary.get('normal_full_len', 'N/A')
        func_len_after_deletion = best_candidate_summary.get('func_len_after_deletion', 'N/A')
        rescued_len = best_candidate_summary.get('rescued_len', 'N/A')
        recovery_pct_of_full = best_candidate_summary.get('recovery_pct_of_full', 'N/A')
        
        # 获取实验记录说明
        experimental_note = get_experimental_note(best_candidate_info)
        
        friendly_html = f"""<html><head><meta charset="utf-8"><title>DMD 跳跃位点评估报告</title></head><body>
<h1>DMD（NM_004006）跳跃位点评估报告</h1>
<p>生成时间：{datetime.now().isoformat()}</p>
<p>{net_note}</p>

<h2>分析结果</h2>
<div style="background-color: #e6ffe6; padding: 20px; border-radius: 10px; border: 2px solid #99cc99;">
    <h3 style="color: #006600;">✅ 适合使用ASO跳跃疗法</h3>
    <p><strong>检测到缺失外显子：{dstart}-{dend}</strong></p>
    
    <h4>推荐治疗方案：</h4>
    <p><strong>{jump_suggestion}</strong>（位于缺失区域的{direction}）</p>
    
    <h4>治疗效果预测：</h4>
    <ul>
        <li>正常蛋白长度：{normal_full_len} 个氨基酸</li>
        <li>缺失后功能性蛋白长度：{func_len_after_deletion} 个氨基酸（仅到缺失前）</li>
        <li>跳跃治疗后恢复长度：{rescued_len} 个氨基酸</li>
        <li>恢复比例：{recovery_pct_of_full}% （占正常全长）</li>
        <li>实验记录：{experimental_note}</li>
    </ul>
    
    <h4>关键结构域状态：</h4>
    <p>✅ 所有关键功能结构域（CH、CR、CT）均保持完整</p>
    
    <h4>临床建议：</h4>
    <p>跳跃疗法理论可行，可以尝试使用针对{best_candidate_info['ex'] if best_candidate_info['is_single'] else f'{ex1}和{ex2}'}的ASO（反义寡核苷酸）进行治疗。</p>
    <p><em>注：以上建议仅供参考，具体治疗方案请咨询专业医生。</em></p>
</div>

<h2>图示（直观对比）</h2>

<h3>DMD基因关键结构域分布</h3>
<img src="data:image/png;base64,{img_domain}" alt="DMD基因结构域分布" style="max-width: 100%; height: auto;">
<p style="margin: 5px 0; font-size: 0.9em; color: #666;">
<strong>图注：</strong>此图显示DMD基因的三个关键功能结构域：
<ul style="margin: 5px 0; font-size: 0.9em; color: #666;">
    <li><span style="color:#4CAF50; font-weight:bold;">CH结构域</span> (exon2-8): N端钙调蛋白同源结构域，负责与肌动蛋白结合</li>
    <li><span style="color:#2196F3; font-weight:bold;">CR结构域</span> (exon64-70): 中央棒状结构域，提供结构支撑与弹性</li>
    <li><span style="color:#9C27B0; font-weight:bold;">CT结构域</span> (exon71-79): C端结构域，与肌营养不良蛋白复合物结合</li>
</ul>
<p style="margin: 5px 0; font-size: 0.9em; color: #666;">
<strong>临床意义：</strong>任何关键结构域的完整性破坏都会严重影响蛋白质功能。本分析已检查所有候选方案是否保持这些结构域完整。
</p>

<h3>外显子结构变化示意图</h3>
<img src="data:image/png;base64,{img_exon_status}" alt="exon status diagram" style="max-width: 100%; height: auto;">
<p style="margin: 5px 0; font-size: 0.9em; color: #666;">
<strong>图注：</strong>绿色-正常外显子 | 红色-缺失外显子 | 黄色-移码外显子 | 蓝色-跳跃外显子 | 绿色-恢复读码框
</p>
<p style="margin: 5px 0; font-size: 0.9em; color: #666;">
<strong>外显子移码后会导致该部分的序列在翻译过程中生成错误蛋白</strong>
</p>

<h3>蛋白长度对比</h3>
<p style="margin: 5px 0;">normal: 正常蛋白长度</p>
<p style="margin: 5px 0;">deletion: 缺失后功能性蛋白长度</p>
<p style="margin: 5px 0;">skipping: 跳跃治疗后功能性蛋白长度</p>
<img src="data:image/png;base64,{img_len}" alt="length comparison">

<h2>技术附录（供临床/研究人员）</h2>
<p>技术详细表见：<a href="{OUT_TECH_HTML}">技术详细报告</a>，或查看 {OUT_SUMMARY}, {OUT_DOMAIN}。</p>
<p>详细的结构域破坏评分、关键残基丢失等信息可在技术报告中查看。</p>
</body></html>"""
    
    with open(OUT_HTML, "w", encoding="utf-8") as f: 
        f.write(friendly_html)

    # 生成技术报告HTML
    tech_rows=[]
    for s in summary_rows:
        tech_rows.append(f"<tr><td>{html.escape(s['candidate'])}</td><td>{s['frameshift_exons']}</td><td>{s['affected_aa_start']}</td><td>{s['affected_aa_end']}</td><td>{s['DDS']}</td><td>{s['critical_lost']}</td><td>{html.escape(s['lost_residues_detail'])}</td><td>{s['normal_full_len']}</td><td>{s['func_len_after_deletion']}</td><td>{s['rescued_len']}</td><td>{'是' if s['critical_domains_intact'] else '否'}</td><td>{html.escape(s['destroyed_domains'])}</td></tr>")
    domain_table_rows=[]
    for r in domain_rows:
        domain_table_rows.append("<tr>" + "".join(f"<td>{html.escape(str(r[k]))}</td>" for k in ["candidate","db","domain_id","domain_name","domain_start","domain_end","frac","n_critical_in_domain","n_critical_lost","pdb_cov","category","score","critical_domains_intact","destroyed_domains"]) + "</tr>")

    tech_html = f"""<html><head><meta charset="utf-8"><title>技术详细报告</title></head><body>
<h2>技术详细报告</h2>
<p>Generated: {datetime.now().isoformat()}</p>
<h3>候选摘要</h3>
<table border=1>
<tr>
    <th>candidate</th><th>frameshift_exons</th><th>affected_aa_start</th><th>affected_aa_end</th>
    <th>DDS</th><th>critical_lost</th><th>lost_residues_detail</th>
    <th>normal_full_len</th><th>func_len_after_deletion</th><th>rescued_len</th>
    <th>关键结构域完整</th><th>被破坏的结构域</th>
</tr>
{''.join(tech_rows)}
</table>

<h3>关键结构域定义</h3>
<ul>
    <li><strong>CH结构域</strong>: exon2-8 (N端钙调蛋白同源结构域)</li>
    <li><strong>CR结构域</strong>: exon64-70 (中央棒状结构域)</li>
    <li><strong>CT结构域</strong>: exon71-79 (C端结构域)</li>
</ul>
<p>注：任何关键结构域不完整，该候选即不适合ASO跳跃疗法。</p>

<h3>Per-domain details</h3>
<table border=1>
<tr>
    <th>candidate</th><th>db</th><th>id</th><th>name</th><th>start</th><th>end</th>
    <th>frac</th><th>n_crit</th><th>n_crit_lost</th><th>pdb_cov</th>
    <th>category</th><th>score</th><th>关键结构域完整</th><th>被破坏的结构域</th>
</tr>
{''.join(domain_table_rows)}
</table>
<p>TSVs: {OUT_SUMMARY}, {OUT_DOMAIN}</p>
</body></html>"""
    with open(OUT_TECH_HTML, "w", encoding="utf-8") as f: 
        f.write(tech_html)

    with open(OUT_TEXT, "w", encoding="utf-8") as f:
        f.write(f"DMD exon skipping final report\nGenerated: {datetime.now().isoformat()}\n\n")
        f.write(f"Deleted exons: {dstart}-{dend}\n\n")
        
        if valid_candidates:
            f.write("=== 适合跳跃疗法的候选 ===\n")
            for vc in valid_candidates:
                candidate_id = get_candidate_id(vc['side'], vc['ex'])
                candidate_summary = next((s for s in summary_rows if s["candidate"] == candidate_id), None)
                if candidate_summary:
                    f.write(f"{candidate_id}\trescued_len={candidate_summary['rescued_len']}\trecovery_pct={candidate_summary['recovery_pct_of_full']}%\n")
        
        if best_candidate_info:
            f.write(f"\n最佳候选: {get_candidate_id(best_candidate_info['side'], best_candidate_info['ex'])}\n")
            if best_candidate_info['is_single']:
                f.write(f"建议: 跳跃 exon {best_candidate_info['ex']}\n")
            else:
                ex1, ex2 = best_candidate_info['ex']
                f.write(f"建议: 跳跃 exon{ex1}和exon{ex2}\n")
            # 添加实验记录说明到文本报告
            experimental_note = get_experimental_note(best_candidate_info)
            f.write(f"实验记录: {experimental_note}\n")
        else:
            f.write("=== 不适合跳跃疗法 ===\n")
            f.write("所有候选都会破坏关键功能结构域\n")
        
        f.write(f"\nPatient HTML: {OUT_HTML}\nTechnical HTML: {OUT_TECH_HTML}\n")
        f.write(f"Summary TSV: {OUT_SUMMARY}\nDomain TSV: {OUT_DOMAIN}\n")

    print("完成。See outputs:", OUT_SUMMARY, OUT_DOMAIN, OUT_HTML, OUT_TECH_HTML, OUT_TEXT)
    
    print("\n" + "="*60)
    if valid_candidates:
        print(f"✅ 找到 {len(valid_candidates)} 个适合ASO跳跃疗法的候选")
        if best_candidate_info:
            print(f"   最佳候选: {get_candidate_id(best_candidate_info['side'], best_candidate_info['ex'])}")
            if best_candidate_info['is_single']:
                print(f"   建议: 跳跃 exon {best_candidate_info['ex']}")
            else:
                ex1, ex2 = best_candidate_info['ex']
                print(f"   建议: 跳跃 exon {ex1} 和 exon {ex2}")
            if best_candidate_summary:
                print(f"   恢复长度: {best_candidate_summary.get('rescued_len', 'N/A')} aa ({best_candidate_summary.get('recovery_pct_of_full', 'N/A')}% of normal)")
            # 在控制台输出中也添加实验记录说明
            experimental_note = get_experimental_note(best_candidate_info)
            print(f"   实验记录: {experimental_note}")
    else:
        print("❌ 没有找到适合ASO跳跃疗法的候选")
        print("   所有候选都会破坏关键功能结构域")
    print("="*60)

if __name__ == "__main__":
    main()