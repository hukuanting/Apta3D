# -*- coding: utf-8 -*-
"""
AptaADMET 執行管線 (Workflow)
執行 Mock 資料生成、評分並輸出前 10 名。
"""

import json
from core import get_admet_report
from generator import generate_mock_aptamers

def main():
    print("--- AptaADMET 實驗室後期篩選系統 ---")
    print("1. 生成 100 條隨機 DNA 序列 (15-125mer)...")
    mock_dataset = generate_mock_aptamers(100)
    
    results = []
    print("2. 執行 ADMET 評分運算...")
    for item in mock_dataset:
        report = get_admet_report(item["sequence"], item["id"])
        results.append(report)
    
    # 根據總分排序
    results.sort(key=lambda x: x["total_score"], reverse=True)
    
    # 輸出前 10 名
    print("\n--- 篩選結果 (前 10 名候選者) ---")
    print(f"{'ID':<10} | {'長度':<5} | {'總分':<6} | {'警告 (Flags)'}")
    print("-" * 50)
    for r in results[:10]:
        flags_str = ", ".join(r["flags"]) if r["flags"] else "None"
        print(f"{r['aptamer_id']:<10} | {r['length']:<5} | {r['total_score']:<6} | {flags_str}")
    
    # 保存完整結果
    output_file = "scripts/apta_admet/mock_screening_results.json"
    with open(output_file, 'w', encoding='utf-8') as f:
        json.dump(results, f, indent=4, ensure_ascii=False)
    
    print(f"\n[完成] 完整篩選報告已存至: {output_file}")

if __name__ == "__main__":
    main()
