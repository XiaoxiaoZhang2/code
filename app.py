#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DMD外显子跳跃治疗分析工具 - 后端API服务器
"""

import os
import sys
import json
import base64
import io
from flask import Flask, request, jsonify, render_template, send_file
from flask_cors import CORS

# 添加当前目录到Python路径
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

# 导入现有的分析脚本
import DMD_ASO_skipping_del_domain_patient as dmd_analyzer

app = Flask(__name__)
CORS(app)  # 启用CORS，允许前端跨域请求

# 全局变量存储分析结果
analysis_results = {}

@app.route('/')
def index():
    """返回前端页面"""
    return send_file('index.html')

@app.route('/api/analyze', methods=['POST'])
def analyze():
    """分析外显子缺失情况"""
    try:
        # 获取请求数据
        data = request.json
        mutation_type = data.get('type')
        
        # 构建命令行参数
        if mutation_type == 'single':
            exon = data.get('exon')
            if not exon:
                return jsonify({'error': '缺少外显子编号'}), 400
            # 模拟用户输入
            input_data = f"1\n{exon}\n"
        elif mutation_type == 'multiple':
            start = data.get('start')
            end = data.get('end')
            if not start or not end:
                return jsonify({'error': '缺少起始或结束外显子'}), 400
            # 模拟用户输入
            input_data = f"2\n{start}-{end}\n"
        else:
            return jsonify({'error': '无效的突变类型'}), 400
        
        # 重定向标准输入
        original_stdin = sys.stdin
        sys.stdin = io.StringIO(input_data)
        
        # 捕获标准输出
        original_stdout = sys.stdout
        sys.stdout = io.StringIO()
        
        try:
            # 运行分析
            # 注意：这里需要修改原始脚本，使其支持程序化调用
            # 由于原始脚本是交互式的，我们需要重新组织其功能
            # 以下是简化的实现，实际项目中需要重构原始脚本
            
            # 读取外显子信息
            exons_nt, exons_aa_pos = dmd_analyzer.read_exon_fa_with_aa_positions(dmd_analyzer.EXON_FA)
            
            # 解析用户输入
            if mutation_type == 'single':
                dstart = dend = int(exon)
            else:
                dstart = int(start)
                dend = int(end)
            
            # 寻找跳跃候选
            _, _, candidates = dmd_analyzer.find_skip_candidates_strict(exons_nt)
            
            # 运行InterProScan
            tsv = dmd_analyzer.run_interproscan(dmd_analyzer.PROT_FASTA)
            domains = dmd_analyzer.parse_interpro_tsv(tsv)
            
            # 获取UniProt和PDBe信息
            uni_feats = dmd_analyzer.fetch_uniprot_features(dmd_analyzer.UNIPROT_ID) if dmd_analyzer.HAS_REQUESTS else []
            pos_annotations = {}
            for f in uni_feats:
                p = f["pos"]
                pos_annotations.setdefault(p, []).append(f)
            pdbe_maps = dmd_analyzer.fetch_pdbe_mappings(dmd_analyzer.UNIPROT_ID) if dmd_analyzer.HAS_REQUESTS else []
            pdbe_pos_cov = dmd_analyzer.annotate_pdb_cov(list(pos_annotations.keys()), pdbe_maps) if pdbe_maps else {p: False for p in pos_annotations.keys()}
            
            # 读取蛋白质序列
            prot_seq = ""
            with open(dmd_analyzer.PROT_FASTA, 'r') as f:
                for l in f:
                    if l.startswith(">" ):
                        continue
                    prot_seq += l.strip()
            normal_full_len = len(prot_seq)
            
            # 分析候选
            domain_rows = []
            summary_rows = []
            valid_candidates = []
            
            all_critical_positions = sorted(pos_annotations.keys())
            total_crit_count = len(all_critical_positions)
            
            for side, ex in candidates:
                skip_set = set(ex) if isinstance(ex, tuple) else {ex}
                parts = []
                for eid in sorted(exons_nt.keys()):
                    if dstart <= eid <= dend:
                        continue
                    if eid in skip_set:
                        continue
                    parts.append(exons_nt[eid])
                new_nt = "".join(parts)
                rlen = len(new_nt) - (len(new_nt) % 3)
                rescued_prot = str(dmd_analyzer.Seq(new_nt[:rlen]).translate(to_stop=False))
                if '*' in rescued_prot:
                    rescued_orf = rescued_prot.split('*', 1)[0]
                else:
                    rescued_orf = rescued_prot
                
                if isinstance(ex, tuple):
                    candidate_exon = ex[1] if side == "up" else ex[0]
                else:
                    candidate_exon = ex
                a = min(candidate_exon, dstart)
                b = max(candidate_exon, dend)
                affected_exons = [i for i in sorted(exons_nt.keys()) if a <= i <= b]
                if affected_exons:
                    affected_aa_s = exons_aa_pos[affected_exons[0]][0]
                    affected_aa_e = exons_aa_pos[affected_exons[-1]][1]
                else:
                    affected_aa_s = affected_aa_e = None
                
                rescued_len = 0
                retained_exons = [eid for eid in sorted(exons_nt.keys()) if eid not in affected_exons]
                for eid in retained_exons:
                    if eid in exons_aa_pos:
                        aa_start, aa_end = exons_aa_pos[eid]
                        rescued_len += (aa_end - aa_start + 1)
                
                if dstart - 1 in exons_aa_pos:
                    func_len_after_deletion = exons_aa_pos[dstart - 1][1]
                else:
                    func_len_after_deletion = 0
                
                critical_domains_intact, destroyed_domains = dmd_analyzer.check_critical_domains_integrity(retained_exons, affected_exons)
                
                if critical_domains_intact:
                    valid_candidates.append({
                        "side": side,
                        "ex": ex,
                        "candidate_exon": candidate_exon,
                        "is_single": isinstance(ex, int)
                    })
                
                # 计算关键残基丢失
                crit_positions_in_affected = [p for p in all_critical_positions if affected_aa_s and affected_aa_s <= p <= affected_aa_e]
                crit_lost = 0
                lost_details = []
                for p in crit_positions_in_affected:
                    orig_aa = prot_seq[p - 1] if p <= len(prot_seq) else None
                    new_aa = rescued_orf[p - 1] if p <= len(rescued_orf) else None
                    if orig_aa is None:
                        continue
                    if new_aa is None or new_aa != orig_aa:
                        crit_lost += 1
                        annots = pos_annotations.get(p, [])
                        pdbcov = pdbe_pos_cov.get(p, False)
                        lost_details.append({"pos": p, "orig": orig_aa, "new": new_aa if new_aa else "-", "annots": annots, "pdb": pdbcov})
                
                # 计算结构域破坏分数
                total_dds = 0.0
                dom_kept = 0
                for d in domains:
                    dom_s, dom_e = d.start, d.end
                    ov = 0
                    if affected_aa_s is not None:
                        ov = dmd_analyzer.overlap_len(dom_s, dom_e, affected_aa_s, affected_aa_e)
                    dom_len = dom_e - dom_s + 1
                    frac = ov / dom_len if dom_len > 0 else 0.0
                    win = max(dmd_analyzer.ENDPOINT_WINDOW_MIN, min(dmd_analyzer.ENDPOINT_WINDOW_MAX, int(dom_len * dmd_analyzer.ENDPOINT_WINDOW_PCT)))
                    start_win = (dom_s, min(dom_e, dom_s + win - 1))
                    end_win = (max(dom_s, dom_e - win + 1), dom_e)
                    contains_endpoint = False
                    if affected_aa_s is not None:
                        if dmd_analyzer.overlap_len(start_win[0], start_win[1], affected_aa_s, affected_aa_e) > 0 or dmd_analyzer.overlap_len(end_win[0], end_win[1], affected_aa_s, affected_aa_e) > 0:
                            contains_endpoint = True
                    crit_pos_dom = [p for p in crit_positions_in_affected if dom_s <= p <= dom_e]
                    ncrit_in_dom = len(crit_pos_dom)
                    ncrit_lost_dom = 0
                    for p in crit_pos_dom:
                        orig_aa = prot_seq[p - 1] if p <= len(prot_seq) else None
                        new_aa = rescued_orf[p - 1] if p <= len(rescued_orf) else None
                        if orig_aa is None:
                            continue
                        if new_aa is None or new_aa != orig_aa:
                            ncrit_lost_dom += 1
                    pdb_cov_dom = 0.0
                    if pdbe_maps:
                        covered = 0
                        for m in pdbe_maps:
                            covered += dmd_analyzer.overlap_len(dom_s, dom_e, m.get("unp_start", 0), m.get("unp_end", 0))
                        pdb_cov_dom = min(1.0, covered / (dom_len if dom_len > 0 else 1))
                    score, reason = dmd_analyzer.compute_domain_score(d, ov, contains_endpoint, ncrit_lost_dom, ncrit_in_dom, pdb_cov_dom)
                    total_dds += score
                    if frac < 0.2 and ncrit_lost_dom == 0:
                        dom_kept += 1
                
                # 计算恢复比例
                recovery_pct_of_full = round((rescued_len / normal_full_len * 100), 2) if normal_full_len > 0 else 0.0
                recovery_pct_vs_pre_del = round(((rescued_len - func_len_after_deletion) / (normal_full_len - func_len_after_deletion) * 100), 2) if (normal_full_len - func_len_after_deletion) > 0 else 0.0
                
                # 构建候选信息
                candidate_info = {
                    "side": side,
                    "ex": ex,
                    "candidate_exon": candidate_exon,
                    "is_single": isinstance(ex, int)
                }
                
                # 获取实验记录说明
                experimental_note = dmd_analyzer.get_experimental_note(candidate_info)
                
                # 构建结果
                result = {
                    "deletion_range": f"{dstart}-{dend}",
                    "jump_suggestion": f"跳跃外显子 {ex}（位于缺失区域的{side}）" if isinstance(ex, int) else f"跳跃外显子 {ex[0]} 和 {ex[1]}（位于缺失区域的{side}）",
                    "normal_length": normal_full_len,
                    "deleted_length": func_len_after_deletion,
                    "rescued_length": rescued_len,
                    "recovery_pct": recovery_pct_of_full,
                    "experimental_note": experimental_note,
                    "critical_domains_intact": critical_domains_intact,
                    "destroyed_domains": destroyed_domains,
                    "valid": critical_domains_intact
                }
                
                # 生成图表
                img_domain = dmd_analyzer.plot_domain_distribution(exons_aa_pos, dmd_analyzer.CRITICAL_DOMAINS, dstart, dend, ex if critical_domains_intact else None)
                
                if critical_domains_intact:
                    # 生成长度对比图
                    img_len = dmd_analyzer.plot_length_bars(normal_full_len, func_len_after_deletion, rescued_len)
                    
                    # 生成外显子状态图
                    fig_exon_status = dmd_analyzer.plot_exon_status_diagram(dstart, dend, candidate_info, sorted(exons_nt.keys()), exons_aa_pos)
                    img_exon_status = dmd_analyzer.fig_to_base64(fig_exon_status)
                    
                    # 生成关键残基饼图
                    affected_crit_positions = []
                    if affected_aa_s and affected_aa_e:
                        affected_crit_positions = [p for p in all_critical_positions if affected_aa_s <= p <= affected_aa_e]
                    total_in_affected = len(affected_crit_positions)
                    img_pie = dmd_analyzer.plot_critical_pie(total_in_affected, crit_lost)
                    
                    result.update({
                        "images": {
                            "domain": img_domain,
                            "length": img_len,
                            "exon_status": img_exon_status,
                            "pie": img_pie
                        }
                    })
                
                # 存储结果
                analysis_results['last'] = result
                
                return jsonify(result)
                
        finally:
            # 恢复标准输入和输出
            sys.stdin = original_stdin
            sys.stdout = original_stdout
            
    except Exception as e:
        return jsonify({'error': str(e)}), 500

@app.route('/api/results', methods=['GET'])
def get_results():
    """获取分析结果"""
    if 'last' in analysis_results:
        return jsonify(analysis_results['last'])
    else:
        return jsonify({'error': '暂无分析结果'}), 404

if __name__ == '__main__':
    app.run(host='0.0.0.0', port=5000, debug=True)
