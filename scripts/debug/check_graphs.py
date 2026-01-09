import torch
import glob
import os
from tqdm import tqdm

def check_files():
    files = glob.glob(r'data/finetune/processed/final_graphs/*.pt')
    print(f"Checking {len(files)} files...")
    
    corrupt = []
    
    for f in tqdm(files):
        try:
            # Try load
            data = torch.load(f, weights_only=False)
            # Check basic keys
            if 'x' not in data:
                print(f"Missing keys in {f}")
                corrupt.append(f)
        except Exception as e:
            print(f"FAILED: {f}")
            print(f"Reason: {e}")
            corrupt.append(f)
            
    print("-" * 30)
    print(f"Found {len(corrupt)} corrupt files.")
    if corrupt:
        print("Corrupt list:")
        for c in corrupt:
            print(c)
            
if __name__ == "__main__":
    check_files()
