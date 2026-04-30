# -*- coding: utf-8 -*-
"""
AptaADMET 核心評分模組 (升級版)
支持化學修飾模擬：2'-F, 2'-OMe, PS, PEGylation
"""

def calculate_mw(seq, modifications=None):
    """
    計算分子量 (Da)
    考慮修飾對分子量的增加 (簡化模型)
    """
    base_mw = len(seq) * 330
    if modifications:
        if "PEGylation" in modifications:
            base_mw += 20000  # 假設使用常見的 20kDa PEG
    return base_mw

def count_cpg(seq):
    return sum(1 for i in range(len(seq)-1) if seq[i:i+2] == "CG")

def absorption_score(seq, modifications=None):
    """
    吸收分數
    修飾通常不會大幅改善細胞穿透，但 2'-OMe 有時能增加穩定性間接幫助。
    """
    length = len(seq)
    gc = (seq.count('G') + seq.count('C')) / length
    length_score = 1.0 if 20 <= length <= 60 else 0.5
    gc_score = 1 - abs(gc - 0.5)
    
    # 若有 2' 修飾，結構更穩定，略微加分
    mod_bonus = 0.1 if modifications and ("2'-fluoro" in modifications or "2'-O-methyl" in modifications) else 0
    return min(1.0, 0.5 * length_score + 0.5 * gc_score + mod_bonus)

def distribution_score(seq, modifications=None):
    """
    分布分數
    PEGylation 是影響分佈的核心因素。
    """
    mw = calculate_mw(seq, modifications)
    # PEG 化的適體分子量大，血中循環時間長
    if "PEGylation" in (modifications or []):
        return 0.95 
    
    if 10000 <= mw <= 30000:
        return 1.0
    elif mw < 10000:
        return 0.3
    else:
        return 0.6

def metabolism_score(seq, modifications=None):
    """
    代謝分數 (抗核苷酸酶能力)
    核心受 2'-F, 2'-OMe, PS 修飾影響。
    """
    length = len(seq)
    gc = (seq.count('G') + seq.count('C')) / length
    at_penalty = (seq.count('A') + seq.count('T')) / length
    base_score = 0.7 * gc + 0.3 * (1 - at_penalty)
    
    # 修飾加成
    mod_boost = 0
    if modifications:
        if "2'-fluoro" in modifications: mod_boost += 0.3
        if "2'-O-methyl" in modifications: mod_boost += 0.4
        if "phosphorothioate" in modifications: mod_boost += 0.2
    
    return min(1.0, base_score + mod_boost)

def excretion_score(seq, modifications=None):
    """
    排泄分數
    PEGylation 能有效防止腎過濾。
    """
    if modifications and "PEGylation" in modifications:
        return 0.9  # 大幅降低排泄速率
        
    mw = calculate_mw(seq, modifications)
    if mw < 10000:
        return 0.2
    elif mw < 30000:
        return 0.7
    else:
        return 0.9

def toxicity_score(seq, modifications=None):
    """
    毒性分數 (免疫原性)
    2'-OMe 修飾已知可以降低 TLR9 的辨識。
    """
    cpg_count = count_cpg(seq)
    base_score = 1.0 if cpg_count == 0 else (0.7 if cpg_count < 3 else 0.3)
    
    # 修飾減毒效果
    if modifications and "2'-O-methyl" in modifications:
        base_score = min(1.0, base_score + 0.2)
        
    return base_score

def get_admet_report(seq, aptamer_id="apt_001", modifications=None):
    """計算包含修飾影響的報告"""
    scores = {
        "absorption": round(absorption_score(seq, modifications), 3),
        "distribution": round(distribution_score(seq, modifications), 3),
        "metabolism": round(metabolism_score(seq, modifications), 3),
        "excretion": round(excretion_score(seq, modifications), 3),
        "toxicity": round(toxicity_score(seq, modifications), 3)
    }
    
    # 權重計算
    total = (
        0.2 * scores["absorption"] +
        0.2 * scores["distribution"] +
        0.25 * scores["metabolism"] +
        0.15 * scores["excretion"] +
        0.2 * scores["toxicity"]
    )
    
    flags = []
    if count_cpg(seq) >= 3 and not (modifications and "2'-O-methyl" in modifications):
        flags.append("high_CpG_risk")
    
    mw = calculate_mw(seq, modifications)
    if mw < 10000: flags.append("rapid_renal_clearance")
    
    return {
        "aptamer_id": aptamer_id,
        "length": len(seq),
        "modifications": modifications or ["None"],
        "scores": scores,
        "total_score": round(total, 3),
        "flags": flags
    }
