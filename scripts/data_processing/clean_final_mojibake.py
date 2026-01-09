import pandas as pd
import re

def clean_mojibake(text):
    if not isinstance(text, str):
        return text
    
    # Aggressively remove known mojibake and orientation labels
    # Orientation labels: 5', 3', etc.
    # Mojibake variants: Â€², Â€³, Â, etc.
    
    # 1. Remove specific 5/3 patterns
    text = re.sub(r"5['’′\s-]*|3['’′\s-]*|5[-]?Prime|3[-]?Prime", "", text, flags=re.IGNORECASE)
    
    # 2. Remove all non-ASCII characters
    # These are almost always garbage in this specific protein/aptamer dataset
    # (e.g. alpha/beta symbols like α/β should ideally be ASCII if possible, 
    # but the user reported Â€² which is high-bit garbage)
    
    # Safe list: ASCII printable chars (32-126)
    text = "".join(c for c in text if 31 < ord(c) < 127)
    
    return text.strip()

def main():
    f_path = 'data/finetune/unified_aptamers_with_uniprot.csv'
    
    print(f"Aggressively cleaning {f_path}...")
    
    try:
        # Load with latin1 to ensure we read EVERYTHING as single bytes if utf8 fails
        # but since we saved as utf-8-sig, let's try that first
        df = pd.read_csv(f_path, encoding='utf-8-sig', encoding_errors='replace')
    except:
        df = pd.read_csv(f_path, encoding='latin1', encoding_errors='replace')

    # Apply to all object columns
    for col in df.columns:
        if df[col].dtype == object:
            df[col] = df[col].apply(clean_mojibake)
            
    # Save back with BOM for Excel
    df.to_csv(f_path, index=False, encoding='utf-8-sig')
    print("Cleanup complete.")

if __name__ == "__main__":
    main()
