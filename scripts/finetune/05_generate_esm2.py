"""
03_generate_esm2.py - ESM-2 Feature Extraction (Memory Optimized + Sliding Window)

Adapted from scripts/feature_extraction/generate_esm_embeddings.py for Finetune dataset.
- Handles long sequences (>1022 AA) using sliding window.
- Optimized memory usage.
- Finetune-specific filename parsing.
- Supports Input: data/finetune/processed/minimized_proteins
- Output: data/finetune/processed/esm2/{uniprot_id}_esm2.pt
"""

import os
import argparse
import logging
import torch
import numpy as np
import time
import psutil
import gc
import warnings
from pathlib import Path
from tqdm import tqdm
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Suppress warnings
warnings.filterwarnings('ignore')

STANDARD_AA = set('ACDEFGHIKLMNPQRSTVWY')

def get_memory_usage():
    process = psutil.Process()
    mem_info = process.memory_info()
    return mem_info.rss / (1024 ** 3)

def clear_memory():
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.synchronize()

def extract_protein_sequence(structure_file):
    try:
        file_path = Path(structure_file)
        if file_path.suffix == '.cif':
            parser = MMCIFParser(QUIET=True)
        else:
            parser = PDBParser(QUIET=True)
        
        structure = parser.get_structure('protein', str(file_path))
        
        sequences = []
        for model in structure:
            for chain in model:
                chain_seq = []
                for residue in chain:
                    if residue.id[0] != ' ': continue
                    resname = residue.get_resname().strip()
                    try:
                        aa = seq1(resname)
                        if aa in STANDARD_AA:
                            chain_seq.append(aa)
                    except: pass
                if chain_seq:
                    sequences.append(''.join(chain_seq))
        
        return ''.join(sequences) if sequences else None
        
    except Exception as e:
        logger.error(f"Failed to extract sequence from {structure_file}: {e}")
        return None

def load_esm2_model(model_name='esm2_t30_150M_UR50D', device='cuda'):
    try:
        import esm
        clear_memory()
        logger.info(f"Loading {model_name}...")
        model, alphabet = esm.pretrained.load_model_and_alphabet(model_name)
        model = model.to(device)
        model.eval()
        for param in model.parameters():
            param.requires_grad = False
        batch_converter = alphabet.get_batch_converter()
        logger.info(f"Model loaded on {device}. Mem: {get_memory_usage():.2f} GB")
        return model, alphabet, batch_converter
    except ImportError:
        logger.error("pip install fair-esm required")
        raise
    except Exception as e:
        logger.error(f"Failed to load model: {e}")
        raise

def generate_embedding(model, batch_converter, sequence, device='cuda', repr_layer=33, 
                      max_seq_len=1022, overlap=256):
    """
    Generate ESM-2 embedding using sliding window for long sequences.
    """
    try:
        seq_len = len(sequence)
        
        # Short sequence
        if seq_len <= max_seq_len:
            data = [("protein", sequence)]
            _, _, batch_tokens = batch_converter(data)
            batch_tokens = batch_tokens.to(device)
            with torch.no_grad():
                results = model(batch_tokens, repr_layers=[repr_layer], return_contacts=False)
            return results["representations"][repr_layer][0, 1:-1, :].cpu()
            
        # Long sequence
        logger.info(f"Processing long sequence ({seq_len} AA) with sliding window")
        
        # Determine dim
        test_res = model(batch_converter([("p", sequence[:10])])[2].to(device), repr_layers=[repr_layer])
        embedding_dim = test_res["representations"][repr_layer].shape[-1]
        del test_res; clear_memory()
        
        embeddings = torch.zeros(seq_len, embedding_dim)
        weights = torch.zeros(seq_len)
        stride = max_seq_len - overlap
        
        # Position weights (cosine taper)
        pos_weights = torch.ones(max_seq_len)
        if overlap > 0:
            for i in range(overlap // 2):
                w = 0.5 * (1 - np.cos(np.pi * i / (overlap // 2)))
                pos_weights[i] = w
                pos_weights[-(i+1)] = w
                
        start = 0
        while start < seq_len:
            end = min(start + max_seq_len, seq_len)
            window_seq = sequence[start:end]
            _, _, tokens = batch_converter([("p", window_seq)])
            tokens = tokens.to(device)
            
            with torch.no_grad():
                res = model(tokens, repr_layers=[repr_layer])
                
            win_emb = res["representations"][repr_layer][0, 1:-1, :].cpu()
            win_weights = pos_weights[:len(window_seq)].clone()
            
            embeddings[start:end] += win_emb * win_weights.unsqueeze(1)
            weights[start:end] += win_weights
            
            del res, tokens, win_emb; clear_memory()
            
            if end >= seq_len: break
            start += stride
            
        weights = torch.clamp(weights, min=1e-8)
        embeddings = embeddings / weights.unsqueeze(1)
        
        if torch.isnan(embeddings).any():
            logger.error("NaN in embeddings")
            return None
            
        return embeddings
        
    except Exception as e:
        logger.error(f"Embedding generation failed: {e}")
        clear_memory()
        return None

def get_clean_id(stem):
    """Finetune specific ID cleaning"""
    if '-F1-' in stem:
        stem = stem.split('-F1-')[0]
    if stem.endswith('_minimized'):
        stem = stem[:-10]
    for prefix in ['AF-', 'SMR-']:
        if stem.startswith(prefix):
            stem = stem[len(prefix):]
            break
    return stem

def process_single_file(structure_file, output_dir, model, batch_converter, device, repr_layer, overlap, target_id=None):
    try:
        file_path = Path(structure_file)
        pdb_id = target_id if target_id else get_clean_id(file_path.stem)
        output_file = output_dir / f"{pdb_id}_esm2.pt"
        
        if output_file.exists():
            return {'status': 'skipped', 'pdb_id': pdb_id}
            
        sequence = extract_protein_sequence(structure_file)
        if not sequence or len(sequence) < 10:
            return {'status': 'error', 'pdb_id': pdb_id, 'error': f'Invalid sequence in {file_path.name}'}
            
        embedding = generate_embedding(model, batch_converter, sequence, device, repr_layer, overlap=overlap)
        
        if embedding is None:
            return {'status': 'error', 'pdb_id': pdb_id, 'error': 'Generation failed'}
            
        # Save
        torch.save({
            'embedding': embedding,
            'sequence': sequence,
            'pdb_id': pdb_id,
            'source_file': file_path.name,
            'full_coverage': True
        }, output_file)
        
        del embedding
        if (device=='cuda'): clear_memory()
        
        return {'status': 'success', 'pdb_id': pdb_id, 'seq_len': len(sequence)}
        
    except Exception as e:
        return {'status': 'error', 'pdb_id': (target_id if target_id else file_path.stem), 'error': str(e)}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mapping_csv', default='data/finetune/processed/finetune_metadata_mapping.csv')
    parser.add_argument('--minimized_dir', default='data/finetune/processed/minimized_proteins')
    parser.add_argument('--complex_dir', default='data/finetune/finetune_dataset_pass')
    parser.add_argument('--output_dir', default='data/finetune/processed/esm2')
    parser.add_argument('--device', default='cuda' if torch.cuda.is_available() else 'cpu')
    parser.add_argument('--model', default='esm2_t30_150M_UR50D') # Use 150M (640 dims) to match pretrain
    parser.add_argument('--batch_interval', type=int, default=10)
    args = parser.parse_args()
    
    import pandas as pd
    df = pd.read_csv(args.mapping_csv)
    
    # Get unique UniProt IDs and their mapped structures
    unique_uniprots = df.drop_duplicates('uniprot_id')
    logger.info(f"Targeting {len(unique_uniprots)} unique UniProt IDs")
    
    # Layer map
    layer_map = {'esm2_t12_35M_UR50D': 12, 'esm2_t30_150M_UR50D': 30, 'esm2_t33_650M_UR50D': 33}
    repr_layer = layer_map.get(args.model, 33)
    
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    minimized_dir = Path(args.minimized_dir)
    complex_dir = Path(args.complex_dir)
    
    model, alphabet, batch_converter = load_esm2_model(args.model, args.device)
    
    success, skip, error = 0, 0, 0
    pbar = tqdm(unique_uniprots.iterrows(), total=len(unique_uniprots), desc="ESM-2")
    
    for idx, (_, row) in enumerate(pbar):
        uniprot_id = str(row['uniprot_id'])
        output_file = output_dir / f"{uniprot_id}_esm2.pt"
        
        if output_file.exists():
            skip += 1
            continue
            
        # Determine source structure
        source_path = None
        if row['protein_exists']:
            # Try minimized first
            orig_path = Path(str(row['protein_pdb_path']))
            min_file = minimized_dir / f"{orig_path.stem}_minimized.pdb"
            if min_file.exists():
                source_path = min_file
            elif orig_path.exists():
                source_path = orig_path
        
        # Fallback to AF3 complex
        if source_path is None:
            cif_path = complex_dir / str(row['cif_filename'])
            if cif_path.exists():
                source_path = cif_path
        
        if source_path is None:
            logger.warning(f"No structural source for {uniprot_id}")
            error += 1
            continue
            
        # Process
        res = process_single_file(source_path, output_dir, model, batch_converter, 
                                args.device, repr_layer, overlap=256, target_id=uniprot_id)
        
        if res['status'] == 'success':
            success += 1
        elif res['status'] == 'skipped':
            skip += 1
        else:
            error += 1
            logger.warning(f"Error {uniprot_id}: {res.get('error')}")
            
        pbar.set_postfix(s=success, k=skip, e=error)
        
        if (idx + 1) % args.batch_interval == 0:
            clear_memory()
            
    logger.info(f"Done. S:{success} K:{skip} E:{error}")

if __name__ == '__main__':
    main()
