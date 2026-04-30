# -*- coding: utf-8 -*-
"""
AptaADMET 執行管線 (修飾對比版)
展示同一序列在不同修飾方案下的 ADMET 表現。
"""

import json
from core import get_admet_report

def main():
    print("--- AptaADMET 實驗室修飾影響評估 ---")
    
    # 挑選一條原本表現平庸的序列 (短且有 CpG)
    test_seq = "ACGTCGTAGCTAGCTACGTAGC" # 22mer, 有 CpG
    seq_id = "LAB_TEST_01"
    
    # 定義不同的修飾方案
    scenarios = [
        {"name": "無修飾 (Raw DNA)", "mods": None},
        {"name": "全修飾 (臨床級: 2'-F + PEG)", "mods": ["2'-fluoro", "PEGylation"]},
        {"name": "高抗性 (2'-OMe + PS)", "mods": ["2'-O-methyl", "phosphorothioate"]},
        {"name": "全方位防護 (PEG + 2'-OMe + PS)", "mods": ["PEGylation", "2'-O-methyl", "phosphorothioate"]}
    ]
    
    print(f"測試序列: {test_seq} ({len(test_seq)} nt)")
    print("-" * 60)
    
    results = []
    for s in scenarios:
        report = get_admet_report(test_seq, seq_id, s["mods"])
        print(f"方案: {s['name']:<25}")
        print(f"  > 總分: {report['total_score']:<6} | 代謝: {report['scores']['metabolism']:<5} | 排泄: {report['scores']['excretion']:<5}")
        if report['flags']:
            print(f"  > 警告: {', '.join(report['flags'])}")
        else:
            print(f"  > 警告: 無")
        print("-" * 60)
        results.append(report)

    # 保存結果
    with open("scripts/apta_admet/modification_comparison.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=4, ensure_ascii=False)

if __name__ == "__main__":
    main()
