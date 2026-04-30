import torch
import numpy as np
import pandas as pd
from pathlib import Path

def audit():
    print("="*50)
    print("  AptaGen-3D Rigorous Data Audit (v7)")
    print("="*50)

    # 1. Dimension & Content Consistency
    paths = {
        "Positive": "data/finetune/processed/final_graphs",
        "Hard Neg": "data/finetune/negatives/hard_negatives_v3/final_graphs",
        "Easy Neg": "data/finetune/negatives/processed/final_graphs"
    }

    results = {}
    for label, folder in paths.items():
        files = list(Path(folder).glob("*.pt"))
        if not files:
            print(f"[ERROR] No files found in {label} ({folder})")
            continue
        
        # Test first file
        d = torch.load(files[0], map_location='cpu')
        x = d['x']
        esm_zero_ratio = (x[:, 31:] == 0).float().mean().item()
        
        results[label] = {
            "count": len(files),
            "shape": tuple(x.shape),
            "esm_zero": esm_zero_ratio,
            "sample_file": files[0].name
        }
        print(f"[{label}] Count: {len(files)}, Shape: {tuple(x.shape)}, ESM-Zero: {esm_zero_ratio:.2%}")

    # 2. Cross-Category Check
    print("\n[VERDICT: Consistency]")
    dims = [r['shape'][1] for r in results.values()]
    if len(set(dims)) == 1:
        print(f"  OK: All categories share dimension {dims[0]}")
    else:
        print(f"  FAIL: Dimension mismatch! {results}")

    # 3. Coverage Audit
    pos_files = list(Path(paths["Positive"]).glob("*.pt"))
    hard_files = list(Path(paths["Hard Neg"]).glob("*.pt"))
    
    pos_ids = set([f.stem.replace("_interface", "") for f in pos_files])
    hard_mapping = {}
    for f in hard_files:
        s_id = f.stem.split("_neg_")[0]
        if s_id not in hard_mapping: hard_mapping[s_id] = []
        hard_mapping[s_id].append(f)
    
    intersect = pos_ids.intersection(set(hard_mapping.keys()))
    coverage = len(intersect) / len(pos_ids) if pos_ids else 0
    print("\n[VERDICT: Coverage]")
    print(f"  Positive Samples: {len(pos_ids)}")
    print(f"  Samples with Hard Negs: {len(intersect)} ({coverage:.1%})")
    if coverage > 0.8:
        print("  OK: High coverage of intra-protein decoys.")
    else:
        print("  WARNING: Low coverage. Many samples rely on easy negatives.")

    # 4. Spatial Rigor Check
    print("\n[VERDICT: Spatial Rigor]")
    if intersect:
        s_id = sorted(list(intersect))[0]
        pos_data = torch.load(Path(paths["Positive"]) / f"{s_id}_interface.pt", map_location='cpu')
        neg_data = torch.load(hard_mapping[s_id][0], map_location='cpu')
        
        p_center = pos_data['pos'].mean(dim=0).numpy()
        n_center = neg_data['pos'].mean(dim=0).numpy()
        dist = np.linalg.norm(p_center - n_center)
        print(f"  Example {s_id}: Interface-to-Pocket distance = {dist:.2f} A")
        if dist > 15.0:
            print("  OK: Negative is spatially distinct (>15A).")
        else:
            print("  FAIL: Negative is too close to positive site!")
    
    print("\n" + "="*50)

if __name__ == "__main__":
    audit()