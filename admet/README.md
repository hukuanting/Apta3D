# Late Screening Pipeline

This folder contains an executable three-stage late-screening pipeline for DNA aptamers:

1. Sequence-only fast screening
2. Structure-informed screening from AF3/docking/MD outputs
3. Clinical-context ADMET ranking

## Required Input

- CSV with `sequence`
- Optional `aptamer_id`

## Optional Stage-2 Input

Pass `--structure_csv` with a CSV joined by `aptamer_id` or `sequence`.

Supported columns:

- `complex_path`
- `md_pdb_path`
- `af3_confidence`
- `docking_score`
- `mmgbsa_kcal`
- `blast_match_score`

If `complex_path` is present, the pipeline estimates close contacts, H-bonds, burial proxy, and non-specific interaction score.

If `md_pdb_path` is present, the pipeline estimates geometric drift, interface-contact stability, conformational penalty, MD stability, and molecular compactness from multi-model PDB frames.

## Example

```bash
python -m admet.run_late_screening ^
  --input_csv sandbox/_toy_sequences.csv ^
  --output_dir admet/results_demo ^
  --profile_preset iv_systemic ^
  --top_k_stage1 10 ^
  --top_k_stage2 5 ^
  --top_k_final 3
```
