# Diffusion Generator Sandbox

This sandbox is a first executable version of the proposed site-conditioned
discrete diffusion generator. It does not replace the production
autoregressive generator yet.

## What It Tests

- Reads existing finetune site graph metadata.
- Loads graph tensors produced by the main data pipeline.
- Encodes DNA sequences as base tokens without BOS/EOS.
- Applies masked categorical corruption at a random diffusion step.
- Trains a bidirectional denoiser conditioned on protein site node features.
- Samples sequences by iterative denoising.

## Why This Scope

The current project already has a strong data contract for protein site graphs
and DNA supervision. A sequence-level discrete diffusion model is the lowest
risk upgrade path because it can reuse existing graph data and the scorer-based
reranking system.

The sandbox conditioner is intentionally lightweight. The next production step
is to replace `SiteFeatureConditioner` with dense embeddings from the frozen
scorer protein tower, matching the existing conditional generator.

## Smoke Command

```powershell
python -m sandbox.diffusion_generator.train_smoke --max_rows 32 --batch_size 2 --steps 2 --site_max_nodes 64 --hidden_dim 128 --site_dim 128 --num_layers 2 --num_heads 4 --num_diffusion_steps 12 --device cpu
```

Expected output is a JSON object with dataset size, parameter count, training
loss history, and a few sampled DNA sequences.

## Production Follow-Up

1. Add a frozen scorer dense-site encoder adapter.
2. Add validation metrics aligned with the existing generator: validity,
   uniqueness, k-mer diversity, scorer compatibility, off-target specificity,
   and all-site score.
3. Add DPO-like preference tuning for denoising samples after the scorer audit.
4. Only after sequence diffusion improves, add coarse DNA contact or coordinate
   diffusion.

