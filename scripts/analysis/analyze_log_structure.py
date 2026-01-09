import re
import pandas as pd

def analyze_log(log_file):
    runs = []
    current_run = {'start_epoch': None, 'end_epoch': None, 
                   'start_loss': None, 'end_loss': None, 'count': 0}
    
    pattern = re.compile(
        r"Epoch (\d+): Train Loss=([\d\.]+), Val Loss=([\d\.]+)"
    )
    
    last_epoch = -1
    
    print(f"{'Run':<5} | {'Epochs':<10} | {'Train Loss':<20} | {'Val Loss':<20}")
    print("-" * 65)
    
    run_idx = 1
    
    with open(log_file, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            match = pattern.search(line)
            if match:
                epoch = int(match.group(1))
                t_loss = float(match.group(2))
                v_loss = float(match.group(3))
                
                # Detect new run
                if epoch < last_epoch and last_epoch != -1:
                    # Print previous run
                    print(f"{run_idx:<5} | {current_run['start_epoch']}-{current_run['end_epoch']:<5} | "
                          f"{current_run['start_loss']:.4f} -> {current_run['end_loss']:.4f}      | "
                          f"{current_run['start_vloss']:.4f} -> {current_run['end_vloss']:.4f}")
                    
                    runs.append(current_run)
                    current_run = {'start_epoch': None, 'end_epoch': None, 
                                   'start_loss': None, 'end_loss': None, 'count': 0}
                    run_idx += 1
                
                if current_run['start_epoch'] is None:
                    current_run['start_epoch'] = epoch
                    current_run['start_loss'] = t_loss
                    current_run['start_vloss'] = v_loss
                
                current_run['end_epoch'] = epoch
                current_run['end_loss'] = t_loss
                current_run['end_vloss'] = v_loss
                current_run['count'] += 1
                
                last_epoch = epoch
                
    # Print last run
    if current_run['start_epoch'] is not None:
        print(f"{run_idx:<5} | {current_run['start_epoch']}-{current_run['end_epoch']:<5} | "
              f"{current_run['start_loss']:.4f} -> {current_run['end_loss']:.4f}      | "
              f"{current_run['start_vloss']:.4f} -> {current_run['end_vloss']:.4f}")

if __name__ == "__main__":
    analyze_log("finetune.log")
