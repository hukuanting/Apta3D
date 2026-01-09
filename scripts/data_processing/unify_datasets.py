import pandas as pd
import glob
import os
import re

def clean_sequence(seq):
    if pd.isna(seq):
        return None
    seq = str(seq).upper().strip()
    # Aggressively remove 5', 3', and mojibake orientation markers (Â€², etc.)
    # and then keep ONLY valid nucleotide characters (A, T, C, G, U, N)
    seq = re.sub(r"5['’′\s-]*|3['’′\s-]*|5-PRIME|3-PRIME", "", seq)
    # Remove all non-ASCII to catch Â€² type garbage
    seq = "".join(c for c in seq if 31 < ord(c) < 127)
    # Filter for nucleotides
    seq = re.sub(r"[^ATCGUN]", "", seq)
    return seq if len(seq) > 0 else None

def parse_kd(value, unit_col=None):
    if pd.isna(value):
        return None
    
    # If value is string like "84 nM"
    if isinstance(value, str):
        value = value.lower().strip()
        # Extract number
        match = re.search(r"([\d\.]+)\s*(nm|um|mm|pm|m)", value)
        if match:
            num = float(match.group(1))
            unit = match.group(2)
            if unit == 'nm': return num
            if unit == 'um': return num * 1000
            if unit == 'mm': return num * 1000000
            if unit == 'pm': return num * 0.001
            if unit == 'm': return num * 1e9
        
        # Try raw number
        try:
            return float(value)
        except:
            return None # Fail to parse
    
    # If value is number
    if isinstance(value, (int, float)):
        # Check unit_col if provided
        if unit_col and isinstance(unit_col, str):
            u = unit_col.lower().strip()
            if 'nm' in u: return value
            if 'um' in u or 'microm' in u: return value * 1000
            if 'mm' in u: return value * 1000000
        return value # Assume nM if no unit? Or maybe we shouldn't assume.
        # UTexas says "Kd (nM)", so raw number is nM.
    
    return None

def main():
    unified_rows = []
    
    # helper to add row
    sequence_to_data = {} # Key: CleanSeq, Value: {target, kd, uniprot, source}

    def add_to_master(seq, target, kd, uniprot, source, priority=1):
        if not seq or pd.isna(seq): return
        c_seq = clean_sequence(seq)
        if not c_seq: return
        
        # Clean target_name for mojibake as well
        c_target = str(target).strip() if not pd.isna(target) else None
        if c_target:
            # Aggressively remove orientation markers and non-ASCII
            c_target = re.sub(r"5['’′\s-]*|3['’′\s-]*|5-PRIME|3-PRIME", "", c_target, flags=re.IGNORECASE)
            c_target = "".join(c for c in c_target if 31 < ord(c) < 127).strip()
        
        # Priority logic: higher number = higher priority
        if c_seq not in sequence_to_data:
            sequence_to_data[c_seq] = {
                'sequence': c_seq,
                'target_name': c_target,
                'kd_nm': kd,
                'uniprot_id': uniprot if not pd.isna(uniprot) else None,
                'source': source,
                'priority': priority
            }
        else:
            item = sequence_to_data[c_seq]
            if (pd.isna(item['uniprot_id']) or item['uniprot_id'] == '') and not pd.isna(uniprot):
                item['uniprot_id'] = uniprot
            
            if priority >= item['priority']:
                item['source'] = source
                item['priority'] = priority
                if c_target: item['target_name'] = c_target
                if kd is not None: item['kd_nm'] = kd
                if not pd.isna(uniprot): item['uniprot_id'] = uniprot

    # 1. Process UTexas CSV (Main Kd source)
    f_utexas = 'data/finetune/raw/utexas_aptamers.csv'
    if os.path.exists(f_utexas):
        print("Processing UTexas CSV...")
        try:
            df = pd.read_csv(f_utexas, encoding='latin1')
            for _, row in df.iterrows():
                if 'dna' in str(row.get('Type of Nucleic Acid', '')).lower():
                    add_to_master(row['Aptamer Sequence'], row['Target '], parse_kd(row['Kd (nM)']), None, 'UTexas_CSV', priority=1)
        except Exception as e:
            print(f"Error UTexas CSV: {e}")

    # 2. Process UTexas Updated XLSX (Main UniProt source)
    f_utexas_xlsx = 'data/finetune/raw/UTexas_aptamer_database_with_uniprot_final_updated.xlsx'
    if os.path.exists(f_utexas_xlsx):
        print("Processing UTexas XLSX...")
        try:
            df = pd.read_excel(f_utexas_xlsx)
            for _, row in df.iterrows():
                add_to_master(row['Aptamer Sequence'], row['Target '], None, row.get('Uniport_id'), 'UTexas_XLSX', priority=2)
        except Exception as e:
            print(f"Error UTexas XLSX: {e}")

    # 3. Process Aptagen
    f_aptagen_up = 'data/finetune/raw/aptagen_with_uniprot_and_pdb.csv'
    if os.path.exists(f_aptagen_up):
        print("Processing Aptagen UniProt...")
        try:
            df = pd.read_csv(f_aptagen_up)
            for _, row in df.iterrows():
                add_to_master(row['Sequence'], row['Target'], parse_kd(row.get('Kd')), row.get('UniProt_ID'), 'Aptagen_UP', priority=3)
        except Exception as e:
            print(f"Error Aptagen: {e}")

    # 4. Process AptamerBase
    f_ab_apt = 'data/finetune/raw/aptamerbase_aptamers.csv'; f_ab_exp = 'data/finetune/raw/aptamerbase_experiments.csv'; f_ab_int = 'data/finetune/raw/aptamerbase_interactions.csv'
    if all(os.path.exists(f) for f in [f_ab_apt, f_ab_exp, f_ab_int]):
        print("Processing AptamerBase...")
        try:
            df_apt = pd.read_csv(f_ab_apt, low_memory=False); df_exp = pd.read_csv(f_ab_exp, low_memory=False); df_int = pd.read_csv(f_ab_int, low_memory=False)
            m1 = pd.merge(df_int, df_exp, left_on='is_outcome_of', right_on='exp')
            merged = pd.merge(m1, df_apt, left_on='outcome', right_on='id')
            for _, row in merged.iterrows():
                 if 'U' not in str(row.get('sequence')):
                     add_to_master(row['sequence'], row['participant_label'], float(row['dissociation_constant_value'])*1e9 if not pd.isna(row['dissociation_constant_value']) else None, None, 'AptamerBase', priority=2)
        except Exception as e:
            print(f"Error AptamerBase: {e}")

    # 5. Process AptaDB (Expert Priority)
    f_adb_int = 'data/finetune/raw/aptadb_interaction.csv'
    if os.path.exists(f_adb_int):
        print("Processing AptaDB (Expert)...")
        try:
            df = pd.read_csv(f_adb_int, encoding='latin1')
            for _, row in df.iterrows():
                # Force update UniProt if sequence matches
                add_to_master(row['Sequence'], None, None, row.get('TargetID'), 'AptaDB_Expert', priority=10)
        except Exception as e:
            print(f"Error AptaDB: {e}")

    # Final Save
    unified_df = pd.DataFrame(list(sequence_to_data.values()))
    # Filter: Must at least have Kd AND Sequence AND TargetName
    final_df = unified_df.dropna(subset=['sequence', 'target_name', 'kd_nm'])
    
    final_df.to_csv('data/finetune/unified_aptamers.csv', index=False, encoding='utf-8-sig')
    print(f"Final dataset: {len(final_df)} rows.")
    print(final_df['source'].value_counts())

if __name__ == "__main__":
    main()
