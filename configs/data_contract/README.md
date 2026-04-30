# Data Contract (Pretrain v1/v2, Finetune v2)

This folder defines versioned dataset contracts for the AptaGen-3D refactor.

## Files

1. `pretrain_v1_schema.json`
2. `pretrain_v2_schema.json`
3. `finetune_v2_schema.json`

Each schema declares:

1. Required dataset artifacts:
- `metadata.parquet`
- `contacts.parquet`
- `graphs/`
- `splits/train.txt`
- `splits/val.txt`
- `splits/test.txt`
- `manifest.json`
2. Required columns in `metadata.parquet`
3. Required columns in `contacts.parquet`
4. `sample_id` regex policy

## Usage

Generate manifest:

```bash
python scripts/data_contract/generate_manifest.py --dataset_root data/pretrain_v2 --dataset_version pretrain_v2 --source "RCSB CIF"
```

Validate dataset contract:

```bash
python scripts/data_contract/validate_dataset_contract.py --dataset_root data/pretrain_v2 --schema configs/data_contract/pretrain_v2_schema.json
```

