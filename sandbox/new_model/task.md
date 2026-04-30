# Generator Upgrade Task List

## Files
- `[x]` `generator_config.py`
- `[x]` `generator_model.py`
- `[x]` `protein_tower.py`
- `[x]` `generator_data.py`
- `[x]` `generator_trainer.py`
- `[x]` `generator_inference.py`
- `[x]` `generator_losses.py`

## Landed Features
- `[x]` W1 multi-token site conditioning
- `[/]` W2 cache-aware generation API surface landed; true per-layer KV cache still pending
- `[x]` W3 RoPE with sinusoidal fallback
- `[x]` W4 iterative DPO preference rebuild
- `[x]` W5 length conditioning
- `[x]` W6 stronger finetune label smoothing default
- `[x]` W7 batch-capable beam search
- `[x]` W8 repetition penalty

## Hardening
- `[x]` DPO `frozen_init` uses a real frozen reference model loaded from `init_ckpt`
- `[x]` LM crop lower bound respects `min_seq_len`
- `[x]` Generator decode upper bound aligned to `max_seq_len=120`
- `[x]` Conditional validation generation uses multi-token site conditioning when enabled
- `[x]` Generator finetune presets default to `generation_mode="de_novo"`

## Verification
- `[x]` Unit and integration test coverage for generator data/model/trainer paths
- `[ ]` End-to-end CLI smoke runs
  - `python -m sandbox.train_generator_pretrain --preset smoke_e3`
  - `python -m sandbox.train_generator_finetune --preset smoke_e3`
  - `python -m sandbox.train_generator_dpo --preset smoke_e3`
- `[ ]` True KV-cache equivalence/performance verification once W2 is fully implemented
