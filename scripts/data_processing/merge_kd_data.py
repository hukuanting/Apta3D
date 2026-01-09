import pandas as pd
import os

def merge_kd_data():
    base_file = r'c:\Users\User\Desktop\mLab\code\project\data\finetune\raw\aptagen_with_uniprot_and_pdb.csv'
    kd_file = r'c:\Users\User\Desktop\mLab\code\project\data\finetune\raw\aptagen_with_kd_v2.csv'

    print(f"Loading files:\nBase: {base_file}\nSource: {kd_file}")

    if not os.path.exists(base_file):
        print(f"Error: Base file not found: {base_file}")
        return
    if not os.path.exists(kd_file):
        print(f"Error: Source file not found: {kd_file}")
        return

    df_base = pd.read_csv(base_file)
    df_kd = pd.read_csv(kd_file)

    print(f"Base columns: {df_base.columns.tolist()}")
    print(f"Source columns: {df_kd.columns.tolist()}")

    # Verify columns
    if 'Title' not in df_base.columns:
        print("Error: 'Title' column not found in base file.")
        return
    
    needed_kd_cols = ['name', 'kd_value', 'kd_unit']
    for col in needed_kd_cols:
        if col not in df_kd.columns:
            print(f"Error: '{col}' column not found in source file.")
            return

    # Create mapping dictionary for faster lookup
    kd_map = {}
    for _, row in df_kd.iterrows():
        name = row['name']
        val = row['kd_value']
        unit = row['kd_unit']
        
        # simple cleaning
        if pd.isna(name): continue
        if pd.isna(val): continue # If no value, skip or empty? I'll treat as missing if val is missing.
        
        unit_str = unit if not pd.isna(unit) else ""
        kd_map[name] = f"{val} {unit_str}".strip()

    # Update base dataframe
    # Use map to efficiency, but apply is safer for missing keys handling if we want logic
    # Series.map can take a dict. 
    # df_base['Kd'] = df_base['Title'].map(kd_map) 
    # But files might have titles not in kd_map, and map would put NaN.
    
    df_base['Kd'] = df_base['Title'].map(kd_map).fillna('')

    # Save
    df_base.to_csv(base_file, index=False)
    print(f"Successfully updated {base_file} with Kd column.")
    print("Preview of updated columns:")
    print(df_base[['Title', 'Kd']].head())
    
    # Check count
    matched_count = (df_base['Kd'] != '').sum()
    print(f"Total rows: {len(df_base)}")
    print(f"Rows with Kd data populated: {matched_count}")

if __name__ == "__main__":
    merge_kd_data()
