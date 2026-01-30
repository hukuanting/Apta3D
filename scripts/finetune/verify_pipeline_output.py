"""
verify_pipeline_output.py

驗證 Finetune 資料處理流程的完整性。
檢查每個步驟的輸出檔案數量、格式和關鍵內容。
"""

import os
import torch
import pandas as pd
from pathlib import Path
import random

def check_step(name, path, pattern, expected_count=None):
    files = list(path.glob(pattern))
    count = len(files)
    status = "✅" if count > 0 else "❌" 
    
    if expected_count and abs(count - expected_count) > expected_count * 0.1:
        status = "⚠️" # Warning if count deviates significantly (>10%)
        
    print(f"{status} [{name}]: Found {count} files in {path}")
    return files

def verify_final_graph(pt_file):
    try:
        data = torch.load(pt_file)
        keys = set(data.keys())
        required = {'x', 'pos', 's_p', 'dna_backbone_pos'}
        
        missing = required - keys
        if missing:
            return False, f"Missing keys: {missing}"
            
        # Check shapes
        if data['x'].shape[1] != 671:
            return False, f"Feature dim mismatch: {data['x'].shape[1]} != 671"
            
        if 'dna_backbone_pos' in data:
            dna_pos = data['dna_backbone_pos']
            if dna_pos.shape[-1] != 3:
                return False, f"DNA pos dim mismatch: {dna_pos.shape}"
            
            # Check content
            non_zeros = (dna_pos != 0).sum()
            if non_zeros == 0:
                return False, "⚠️ DNA backbone coordinates are ALL ZEROS!"
            
            # Check reasonable range (not too huge, not too small)
            mean_pos = dna_pos.abs().mean().item()
            if mean_pos < 0.1:
                return False, f"⚠️ DNA coords seem suspiciously small (mean abs: {mean_pos:.4f})"
                
        return True, "OK"
    except Exception as e:
        return False, f"Load error: {e}"

def main():
    root = Path("data/finetune/processed")
    # ... (skipping re-printing file counts logic for brevity) ...
    
    # 7. Final Graphs
    final_graphs = list((root / "final_graphs").glob("*.pt"))
    print(f"Found {len(final_graphs)} final graphs.")

    print("\n=== Deep Inspection (Random 5 Samples) ===")
    if final_graphs:
        samples = random.sample(final_graphs, min(5, len(final_graphs)))
        for i, sample in enumerate(samples):
            print(f"\n[{i+1}] Checking: {sample.name}")
            valid, msg = verify_final_graph(sample)
            
            if valid:
                data = torch.load(sample)
                dna_pos = data['dna_backbone_pos']
                print(f"   ✅ Integrity: OK")
                print(f"   - Atoms: {data['x'].shape[0]}")
                print(f"   - DNA Shape: {dna_pos.shape}")
                
                # Detailed stats
                first_non_zero = dna_pos[0] if dna_pos[0].abs().sum() > 0 else "Padding/SOS?"
                # Find first actual coordinate
                real_coords = dna_pos[dna_pos.abs().sum(dim=1) > 0]
                if len(real_coords) > 0:
                    print(f"   - First Coord: {real_coords[0].tolist()}")
                    print(f"   - Coord Range: Min={real_coords.min():.2f}, Max={real_coords.max():.2f}")
                else:
                    print(f"   - Content: All zeros (even though passed non-zero check?)")
            else:
                print(f"   ❌ Failed: {msg}")
    else:
        print("No final graphs to inspect.")

if __name__ == "__main__":
    main()
