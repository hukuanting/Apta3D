import re
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import argparse
from pathlib import Path

def parse_and_stitch_log(log_file):
    runs = []
    current_run = {'epochs': [], 'train_loss': [], 'val_loss': [], 
                   'train_rec': [], 'val_rec': []}
    
    # Regex for parsing
    pattern = re.compile(
        r"Epoch (\d+): Train Loss=([\d\.]+), Val Loss=([\d\.]+), Train Rec=([\d\.]+)%, Val Rec=([\d\.]+)%"
    )
    
    with open(log_file, 'r', encoding='utf-8', errors='ignore') as f:
        last_epoch = -1
        for line in f:
            match = pattern.search(line)
            if match:
                epoch = int(match.group(1))
                t_loss = float(match.group(2))
                v_loss = float(match.group(3))
                t_rec = float(match.group(4))
                v_rec = float(match.group(5))
                
                # Detect new run (epoch reset)
                if epoch < last_epoch and len(current_run['epochs']) > 0:
                    runs.append(pd.DataFrame(current_run))
                    current_run = {'epochs': [], 'train_loss': [], 'val_loss': [], 
                                   'train_rec': [], 'val_rec': []}
                
                current_run['epochs'].append(epoch)
                current_run['train_loss'].append(t_loss)
                current_run['val_loss'].append(v_loss)
                current_run['train_rec'].append(t_rec)
                current_run['val_rec'].append(v_rec)
                
                last_epoch = epoch
                
    if current_run['epochs']:
        runs.append(pd.DataFrame(current_run))
        
    # Smart Stitching Logic
    if not runs:
        return pd.DataFrame()
        
    # Start with the first significant run (e.g. > 10 epochs)
    # Or just start with Run 0.
    current_chain = [runs[0]]
    last_end_loss = runs[0]['val_loss'].iloc[-1]
    
    for i in range(1, len(runs)):
        run = runs[i]
        if len(run) == 0: continue
        
        start_loss = run['val_loss'].iloc[0]
        
        # Continuity Check
        # We only stitch if the new run starts "close" to where we left off.
        # "Close" means: start_loss <= last_end_loss + 0.5 (allow small spike)
        # If start_loss is way higher, it's a failed restart from scratch. Skip it.
        # EXCEPTION: If is the LAST run, we always include it because it's the final result?
        # User case: "Fast training". Maybe only the LAST run matters?
        
        # Let's be permissive but filter obvious garbage (e.g. loss jumping from 1.2 to 2.0).
        if start_loss <= (last_end_loss + 0.5):
            current_chain.append(run)
            last_end_loss = run['val_loss'].iloc[-1]
        else:
            # Bad restart. Ignore.
            pass
            
    # Now stitch `current_chain`
    stitched_data = {
        'cum_epoch': [], 'train_loss': [], 'val_loss': [], 'train_rec': [], 'val_rec': []
    }
    
    epoch_offset = 0
    
    for run in current_chain:
        local_epochs = run['epochs'].values
        
        # Consistent X-axis stitching:
        # Start this run at max(current_cum) + 1
        start_global = 1
        if len(stitched_data['cum_epoch']) > 0:
            start_global = stitched_data['cum_epoch'][-1] + 1
            
        shift = start_global - local_epochs[0]
        shifted_epochs = local_epochs + shift
        
        stitched_data['cum_epoch'].extend(shifted_epochs)
        stitched_data['train_loss'].extend(run['train_loss'])
        stitched_data['val_loss'].extend(run['val_loss'])
        stitched_data['train_rec'].extend(run['train_rec'])
        stitched_data['val_rec'].extend(run['val_rec'])
        
    return pd.DataFrame(stitched_data)

def smooth(data, window_size=5):
    return data.rolling(window=window_size, min_periods=1).mean()

def plot_stitched_log(df, output_file):
    if df.empty:
        print("No valid data to plot.")
        return

    plt.style.use('bmh') # Clean aesthetic
    fig, ax1 = plt.subplots(figsize=(12, 8))
    
    # Standardize X axis
    epochs = df['cum_epoch']
    
    # Plot 1: Loss (Left Axis)
    color_loss = '#1f77b4' # Blue
    color_val = '#ff7f0e'  # Orange
    
    ax1.set_xlabel('Cumulative Epochs', fontsize=12, fontweight='bold')
    ax1.set_ylabel('Loss (Cross Entropy)', fontsize=12, fontweight='bold', color=color_loss)
    
    # Smoothed Lines
    smooth_train = smooth(df['train_loss'])
    smooth_val = smooth(df['val_loss'])
    
    l1, = ax1.plot(epochs, smooth_train, color=color_loss, linestyle='-', linewidth=2, label='Train Loss')
    l2, = ax1.plot(epochs, smooth_val, color=color_val, linestyle='-', linewidth=2, label='Val Loss')
    
    # Raw Faint Lines
    ax1.plot(epochs, df['train_loss'], color=color_loss, alpha=0.15, linewidth=1)
    ax1.plot(epochs, df['val_loss'], color=color_val, alpha=0.15, linewidth=1)

    ax1.tick_params(axis='y', labelcolor=color_loss)
    ax1.grid(True, linestyle='--', alpha=0.5)

    # Plot 2: Recovery (Right Axis)
    ax2 = ax1.twinx()
    color_rec = '#2ca02c' # Green
    
    ax2.set_ylabel('Recovery Rate (%)', fontsize=12, fontweight='bold', color=color_rec)
    
    smooth_rec = smooth(df['val_rec'])
    l3, = ax2.plot(epochs, smooth_rec, color=color_rec, linestyle='--', linewidth=2, label='Val Recovery')
    
    ax2.tick_params(axis='y', labelcolor=color_rec)
    ax2.grid(False) # Turn off grid for 2nd axis to avoid clutter

    # Combined Legend
    lines = [l1, l2, l3]
    labels = [l.get_label() for l in lines]
    ax1.legend(lines, labels, loc='center right', frameon=True, fontsize=10, 
               bbox_to_anchor=(0.95, 0.5), # Anchor inside
               fancybox=True, shadow=True)

    # Annotate Best Loss
    min_val = df['val_loss'].min()
    min_idx = df['val_loss'].idxmin()
    min_epoch = df['cum_epoch'].iloc[min_idx]
    
    ax1.annotate(f"Best: {min_val:.4f}", (min_epoch, min_val), 
                 xytext=(0, -40), textcoords="offset points", 
                 arrowprops=dict(arrowstyle="->", color='black', lw=1.5),
                 ha='center',
                 fontweight='bold', fontsize=10, 
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=color_val, alpha=0.9))

    plt.title("AptaGen-3D Finetuning Trajectory (Clean & Stitched)", fontsize=16, fontweight='bold', pad=20)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    print(f"Plot saved to {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('log_file', help="Path to finetune.log")
    parser.add_argument('--output', default='finetune_history_smooth.png', help="Output image file")
    args = parser.parse_args()
    
    df = parse_and_stitch_log(args.log_file)
    print(f"Stitched {len(df)} total epochs.")
    plot_stitched_log(df, args.output)
