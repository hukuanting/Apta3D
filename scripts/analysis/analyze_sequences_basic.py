"""
analyze_sequences_basic.py

Performs basic biophysical analysis on aptamer candidates.
Metrics:
1. GC Content: DNA stability indicator (Target: 40-70%).
2. Homopolymers: Detects runs of >4 identical bases (e.g. GGGGG).
3. Complexity: Simple measure of sequence diversity.

Input: CSV with 'sequence' column.
Output: Updated CSV with new metric columns.
"""

import pandas as pd
import argparse
from pathlib import Path

def calculate_gc(seq):
    if not seq: return 0.0
    return (seq.count('G') + seq.count('C')) / len(seq)

def find_homopolymers(seq, threshold=5):
    """Finds runs of identical bases longer than threshold."""
    runs = []
    if not seq: return "None"
    
    current_char = seq[0]
    current_len = 1
    
    for char in seq[1:]:
        if char == current_char:
            current_len += 1
        else:
            if current_len >= threshold:
                runs.append(f"{current_char}{current_len}")
            current_char = char
            current_len = 1
            
    if current_len >= threshold:
        runs.append(f"{current_char}{current_len}")
        
    return ";".join(runs) if runs else "None"

def analyze_complexity(seq):
    """Simple Linguistic Complexity (Unique substrings / Total substrings)."""
    if not seq: return 0.0
    # Simplified: Ratio of unique k-mers (k=3)
    k = 3
    if len(seq) < k: return 1.0
    kmers = set([seq[i:i+k] for i in range(len(seq)-k+1)])
    return len(kmers) / (len(seq)-k+1)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_csv', required=True)
    parser.add_argument('--output_csv', default=None)
    args = parser.parse_args()
    
    input_path = Path(args.input_csv)
    if not input_path.exists():
        print(f"Error: {input_path} not found.")
        return

    df = pd.read_csv(input_path)
    print(f"Loaded {len(df)} sequences.")
    
    # Calculate Metrics
    print("Analyzing biophysical properties...")
    df['gc_content'] = df['sequence'].apply(calculate_gc)
    df['homopolymers'] = df['sequence'].apply(find_homopolymers)
    df['complexity_score'] = df['sequence'].apply(analyze_complexity)
    
    # Define 'Pass' Criteria
    # GC: 0.3 - 0.75
    # Homopolymers: None or specific allowed ones
    df['pass_basic_filters'] = (
        (df['gc_content'] >= 0.3) & 
        (df['gc_content'] <= 0.75) & 
        (df['homopolymers'] == "None")
    )
    
    # Save
    out_path = args.output_csv if args.output_csv else input_path.with_name(f"{input_path.stem}_analyzed.csv")
    df.to_csv(out_path, index=False)
    
    print(f"Analysis complete. Saved to: {out_path}")
    print("\nTop 5 Candidates (Passing Filters):")
    print(df[df['pass_basic_filters']].head(5)[['sequence', 'gc_content', 'homopolymers']])

if __name__ == "__main__":
    main()
