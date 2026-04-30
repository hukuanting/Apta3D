# Generator Upgrade: Implementation Plan

## Scope

All changes are **isolated to the generator pathway only**. The scorer/discriminator pathway (`dual_tower.py`, `protein_tower.py`, `dna_tower.py`, `heads.py`, pretrain/finetune trainer) is NOT touched. Backward compatibility with existing scorer checkpoints is fully preserved.

---

## Proposed Changes

### W1 — Multi-Token Site Conditioning

#### [MODIFY] `protein_tower.py`
Add `encode_dense()` method that returns `(dense_node_emb [B, N_max, H], mask [B, N_max])` **without mean-pooling**. The existing `encode()` (mean-pool version) is unchanged — scorer still uses it.

#### [MODIFY] `generator_config.py`
- Add `site_max_nodes: int = 128` to `GeneratorConfig` — max site nodes for padding in cross-attention (used to truncate or pad per-node embeddings)
- Add `use_multi_token_site: bool = True` flag — backward compat switch

#### [MODIFY] `generator_model.py`
- `SiteConditionedGeneratorModel.forward()`: accept `site_emb` as either `[B, 256]` (legacy) or `[B, N, 256]` (multi-token). If legacy, unsqueeze to `[B, 1, 256]`; if multi-token, use as-is with key_padding_mask from site_mask.
- `GeneratorDecoderLayer.forward()`: pass `site_mask` kwarg to cross-attention for proper masking of padded site nodes.
- `generate()` and `beam_search()`: accept `site_mask` kwarg and propagate.

#### [MODIFY] `generator_trainer.py` — `_FrozenSiteEncoder`
Replace `encode()` which calls `model.encode_protein()` (mean-pool) with `encode_dense()` that calls the new protein_tower method and returns `(dense_emb, mask)`. Update `ConditionalGeneratorTrainer.training_step()` and validation to pass `(site_emb, site_mask)` pair.

#### [MODIFY] `generator_data.py` — `DPOPreferenceDataset`
DPO stores `site_emb` as a flat list of floats. With multi-token, we store the dense matrix flattened + shape metadata. Add `site_emb_shape` column to preference DataFrame.

#### [MODIFY] `generator_inference.py`
Update `AptamerGenerator.generate()` and `generate_diverse()` to call `encode_dense()` instead of `encode_protein()`.

---

### W2 — KV-Cache for Incremental Decoding

#### [MODIFY] `generator_model.py`
- `GeneratorDecoderLayer`: add `use_cache` parameter; when enabled, return and accept `past_key_values`.
- `SiteConditionedGeneratorModel.generate()`: implement KV-cache loop — full forward only at step 0, then incremental. Cache is a list of `(k, v)` tuples per layer.
- `beam_search()`: similarly cache-enabled.

---

### W3 — RoPE Positional Encoding

#### [MODIFY] `generator_model.py`
- Replace `SinusoidalPositionalEncoding` with `RotaryPositionalEncoding` (RoPE).
- RoPE is applied inside self-attention by rotating Q and K before dot-product, not added to embeddings.
- Remove `self.pos_encoding` and `self.in_proj → pos_enc` pipeline; instead pass position indices into each layer's self-attention.
- Keep `SinusoidalPositionalEncoding` as legacy fallback; controlled by `GeneratorConfig.pos_encoding: Literal["sinusoidal", "rope"] = "rope"`.

---

### W4 — Iterative DPO Preference Refresh

#### [MODIFY] `generator_trainer.py` — `DPOTrainer.run()`
Add `rebuild_every_n_epochs: int` config. Every N epochs, call `build_dpo_preference_dataframe()` with the current policy and rebuild the DataLoader.

#### [MODIFY] `generator_config.py` — `DPOConfig`
Add `rebuild_preferences_every_n_epochs: int = 5` field.

---

### W5 — Length Conditioning Token

#### [MODIFY] `generator_config.py` — `GeneratorConfig`
Add:
- `use_length_conditioning: bool = True`
- `length_token_bins: int = 14`  (bins: [15,20), [20,25), ..., [75,80], one per 5nt)

#### [MODIFY] `generator_model.py`
- Add `length_embed: nn.Embedding(length_token_bins+1, hidden_dim)` (optional, only built if `use_length_conditioning`).
- In `forward()`: if length token provided, add length embedding to the first hidden state position (prepend-style conditioning).
- In `generate()`: accept `target_length: Optional[int]` → compute bin → add embedding.

#### [MODIFY] `generator_data.py`
- In `ConditionalGeneratorDataset.__getitem__()`: compute length bin from sequence length and return `length_bin` field.
- In `collate_generator_conditional()`: add `length_bin` tensor.

#### [MODIFY] `generator_trainer.py`
- Pass `length_bin` from batch to `model.forward()` in Phase 2 SFT.

---

### W6 — Label Smoothing Tuning

#### [MODIFY] `generator_config.py`
- `GeneratorFinetuneConfig.label_smoothing`: change default from `0.02` → `0.05`
- No structural change, just default value update.

---

### W7 — Batch Beam Search

#### [MODIFY] `generator_model.py`
- Refactor `beam_search()` to support `batch > 1` by looping per-item in the batch.
- Remove the `raise ValueError` guard.

---

### W8 — Repetition Penalty

#### [MODIFY] `generator_model.py` — `generate()`
Add `repetition_penalty: float = 1.0` parameter.
When > 1.0, divide logits of already-generated tokens by the penalty factor before sampling.

#### [MODIFY] `generator_config.py` — `GeneratorConfig`
Add `default_repetition_penalty: float = 1.1`.

---

## Verification Plan

### Automated
- Smoke test: run `python -m sandbox.train_generator_pretrain --preset smoke_e3` — must complete without error
- Smoke test: run `python -m sandbox.train_generator_finetune --preset smoke_e3` — must complete
- Smoke test: run `python -m sandbox.train_generator_dpo --preset smoke_e3 --skip_build` — must complete

### Manual
- Confirm `site_emb` shape in `ConditionalGeneratorTrainer.training_step()` is `[B, N, 256]` not `[B, 256]`
- Confirm KV-cache generation produces identical output to non-cache generation (unit test)
- Confirm scorer pathway (pretrain/finetune runners) is UNTOUCHED by checking `protein_tower.encode()` still returns `[B, 256]`
