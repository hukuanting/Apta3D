def main():
    f_path = 'data/finetune/unified_aptamers_with_uniprot.csv'
    
    with open(f_path, 'rb') as f:
        data = f.read()
    
    # Filter for ASCII printable (32-126) and common separators (\n, \r, \t, comma)
    # We'll allow everything between 32-126, plus 10 (\n), 13 (\r), 9 (\t)
    clean_data = bytes([b for b in data if 31 < b < 127 or b in [10, 13, 9]])
    
    with open(f_path, 'wb') as f:
        f.write(clean_data)
        
    print("Enforced ASCII-only bytes.")

if __name__ == "__main__":
    main()
