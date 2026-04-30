# Generator Official Training Protocol

## Scope

This protocol covers the **generator pathway only**.

- Stage 1: unconditional sequence prior warmup
- Stage 2: site-conditioned sequence generation
- Stage 3: scorer-guided DPO refinement

The scorer/discriminator path remains:

- `sandbox/new_model/artifacts/checkpoints/pretrain_official_v2_continue`
- `sandbox/new_model/artifacts/checkpoints/finetune_stage1_official_v6`
- `sandbox/new_model/artifacts/checkpoints/finetune_all_official_v6`

The generator uses `finetune_all_official_v6/best.pt` as:

- frozen site encoder source
- scorer / reward model source

---

## Biological Interpretation

The generator problem is not generic DNA synthesis. It is:

- learn an **aptamer-like sequence prior**
- then learn **site -> sequence** conditional mapping
- then refine the policy toward sequences that the trained scorer prefers

The three stages serve different biological roles:

1. Stage 1 teaches the model what an aptamer-like DNA sequence distribution looks like.
2. Stage 2 teaches the model which sequences correspond to which protein binding site representation.
3. Stage 3 teaches the model to shift probability mass toward sequences that score better under the frozen scorer.

---

## Data Mapping

### Stage 1: LM Pretrain

**Input**
- sequence only

**Output**
- next-token distribution over DNA tokens

**Current data**
- `sandbox/full_pretrain_dataset_work/metadata.parquet`
  - column: `dna_sequence`
- `sandbox/new_model/artifacts/generated/finetune_feature_dataset_per_site/metadata.parquet`
  - column: `aptamer_sequence_model`

**Current effective contract**
- sequence filtered to `15-80 nt`
- deduplicated sequence pool
- output is unconditional sequence modeling

**Current scale**
- `pretrain 15-80 nt rows`: `81040`
- `pretrain unique 15-80 nt`: `4839`
- `finetune rows`: `958`
- `finetune unique sequences`: `420`

This means Stage 1 is sequence-prior warmup on roughly `4.8k` unique aptamer-like sequences.

### Stage 2: Conditional Finetune

**Input**
- protein site graph
- target aptamer sequence

**Output**
- conditional next-token distribution

**Current data**
- `sandbox/full_pretrain_dataset_work`
  - metadata from `metadata.parquet`
  - graph from `graphs/{sample_id}.pt`
  - target sequence from `dna_sequence`
- `sandbox/new_model/artifacts/generated/finetune_feature_dataset_per_site`
  - metadata from `metadata.parquet`
  - graph from `graph_path`
  - target sequence from `aptamer_sequence_model`

**Current effective contract**
- chain-aware
- site-aware
- blind hotspots excluded
- mixed-source training
- frozen site encoder from `finetune_all_official_v6/best.pt`
- generator learns `site -> sequence`

### Stage 3: DPO

**Input**
- site embedding
- winner sequence
- loser sequence

**Output**
- updated policy that prefers winner over loser relative to frozen initial reference

**Current data source**
- built online from:
  - generator checkpoint
  - scorer checkpoint
  - finetune feature dataset

**Preference construction**
- generator proposes candidates
- scorer ranks them
- top fraction becomes winner pool
- bottom fraction becomes loser pool

---

## Official Presets

### Active Recommendation

Use:

- `official_v3` for Stage 1
- `official_v3` for Stage 2
- `official_v3` for Stage 3

This is the first generator preset family aligned with:

- multi-token site conditioning
- chain-aware positive/negative semantics
- explicit hard-negative-pair preference building
- specificity-aware Stage 2 regularization
- specificity-aware DPO reward construction

### Stage 1

Preset:
- `official_v3`

Output:
- `sandbox/new_model/artifacts/checkpoints/generator_lm_official_v3`

Key values:
- `epochs = 120`
- `batch_size = 48`
- `grad_accum_steps = 2`
- `lr = 2e-4`
- `weight_decay = 0.02`
- `warmup_ratio = 0.08`
- `min_lr_ratio = 0.02`
- `min_seq_len = 15`
- `max_seq_len = 80`
- `generator.max_seq_len = 120`
- `label_smoothing = 0.02`
- `augment_reverse_complement_prob = 0.05`
- `augment_substitution_prob = 0.02`
- `random_crop_prob = 0.08`
- `early_stop_patience = 16`
- `early_stop_start = 20`

Rationale:
- Keep Stage 1 strong enough to learn sequence prior, but avoid making augmentation dominate the biology.
- RC and crop are deliberately reduced because the target is aptamer prior, not arbitrary DNA corruption.
- `generator.max_seq_len = 120` leaves exploration room at decode time without forcing training support beyond the dominant `15-80 nt` regime.

### Stage 2

Preset:
- `official_v3`

Output:
- `sandbox/new_model/artifacts/checkpoints/generator_conditional_official_v3`

Init checkpoint:
- `sandbox/new_model/artifacts/checkpoints/generator_lm_official_v3/best.pt`

Site encoder checkpoint:
- `sandbox/new_model/artifacts/checkpoints/finetune_all_official_v6/best.pt`

Scorer checkpoint:
- `sandbox/new_model/artifacts/checkpoints/finetune_all_official_v6/best.pt`

Conditional data sources:
- `sandbox/full_pretrain_dataset_work`
- `sandbox/new_model/artifacts/generated/finetune_feature_dataset_per_site`

Key values:
- `epochs = 72`
- `batch_size = 16`
- `grad_accum_steps = 2`
- `lr = 2.5e-5`
- `weight_decay = 0.01`
- `warmup_ratio = 0.08`
- `label_smoothing = 0.05`
- `lambda_struct_reg = 0.02`
- `lambda_rdrop = 0.05`
- `lambda_specificity_reg = 0.35`
- `specificity_reg_max_offtargets = 4`
- `augment = False`
- `include_pretrain_graphs = True`
- `exclude_blind_hotspots = True`
- `pretrain_source_weight = 0.20`
- `pretrain_source_weight_final = 0.05`
- `finetune_source_weight = 1.0`
- `finetune_only_last_epochs = 20`
- `validation_max_sites = 64`
- `generation_mode = de_novo`
- `selection_metric = composite`
- `selection_weight_specificity = 0.20`
- `early_stop_patience = 10`
- `early_stop_start = 8`

Rationale:
- Stage 2 is the first place where the target sequence has site-specific meaning.
- Sequence corruption augmentations are turned off because they act like label noise here.
- Pretrain site graphs are included to broaden structural coverage.
- Finetune samples are kept at higher effective weight because they are the cleaner aptamer-specific supervision set.
- Regularization is kept, but moderate:
  - small R-Drop
  - small structural regularization
- The main stability tool is:
  - LM initialization
  - frozen site encoder
  - lower LR
  - stronger label smoothing than Stage 1

### Stage 3

Preset:
- `official_v3`

Output:
- `sandbox/new_model/artifacts/checkpoints/generator_dpo_official_v3`

Init / generator checkpoint:
- `sandbox/new_model/artifacts/checkpoints/generator_conditional_official_v3/best.pt`

Scorer checkpoint:
- `sandbox/new_model/artifacts/checkpoints/finetune_all_official_v6/best.pt`

Key values:
- `epochs = 10`
- `batch_size = 12`
- `lr = 5e-6`
- `beta = 0.12`
- `num_candidates = 64`
- `top_fraction = 0.125`
- `bottom_fraction = 0.125`
- `max_sites_per_build = 320`
- `reward_mode = scorer_specificity_validity`
- `specificity_max_offtargets = 6`
- `rebuild_preferences_every_n_epochs = 3`
- `reference_mode = frozen_init`
- `min_candidate_length = 15`
- `max_candidate_length = 120`
- `early_stop_patience = 4`
- `early_stop_start = 3`

Rationale:
- DPO is the most unstable stage. This stage should be shorter and more conservative than Stage 2.
- `beta = 0.15` is a moderate preference strength.
- Candidate count and site cap are limited to keep preference building computationally tractable.
- Preference refresh every 4 epochs gives iterative alignment without rebuilding every epoch.
- `frozen_init` is now a true frozen reference model, not a detached current policy.

---

## Execution Order

### 1. Generator LM

```powershell
python -m sandbox.train_generator_pretrain --preset official_v3
```

### 2. Conditional Generator

```powershell
python -m sandbox.train_generator_finetune --preset official_v3
```

### 3. Generator DPO

```powershell
python -m sandbox.train_generator_dpo --preset official_v3
```

---

## Expected Outputs

### Stage 1
- `best.pt`
- `latest.pt`
- `best_metrics.json`
- `history.json`
- `history.csv`
- hparam bundle

### Stage 2
- same as above
- validation sequence metrics
- scorer summary metrics

### Stage 3
- same as above
- preference parquet
- preference summary json

---

## Risk and Bias Analysis

1. Stage 1 learns a sequence prior, not site-conditioned binding logic.
   - This is intentional, but it should not be mistaken for binding pretraining.

2. Stage 2 uses a frozen scorer-derived site encoder.
   - This stabilizes training, but also imports scorer bias.

3. DPO preferences are scorer-defined.
   - The generator will only improve toward what the scorer currently rewards.

4. `generator.max_seq_len = 120`
   - gives exploration headroom
   - does not imply data support is equally strong above `80 nt`

---

## Minimal Acceptance Criteria

### Stage 1
- train/val loss decreases early
- generated sequences are valid DNA
- no collapse to ultra-short or repetitive garbage

### Stage 2
- conditional val loss improves from initialization
- sequence validity stays high
- scorer compatibility summary is non-degrading

### Stage 3
- DPO loss is finite and stable
- generated sequence validity remains acceptable
- scorer compatibility does not collapse

---

## Why This Is Logically Sound

This schedule separates three distinct learning burdens:

1. syntax / prior
2. conditional mapping
3. reward alignment

That avoids forcing one stage to solve all three simultaneously.

The generator is therefore trained as:

- prior model first
- conditional generator second
- aligned policy third

while the scorer remains fixed and reusable throughout.
