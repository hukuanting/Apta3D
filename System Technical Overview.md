# System Technical Overview

  Project root: C:\Users\User\Desktop\mLab\code\project
  Main system path: sandbox/new_model

  This system addresses aptamer design as a structure-conditioned protein-DNA modeling problem. Biologically, the target
  is not only to learn DNA sequence patterns, but to learn how protein surface geometry, electrostatics, residue
  chemistry, and local binding-site topology constrain aptamer binding. Engineering-wise, the project converts protein-
  DNA structures into graph datasets, trains a discriminative protein-DNA compatibility model, then uses a conditional
  generator to produce aptamer sequences for a target protein site.

  ## 1. Data Processing Pipeline

  Raw Data Sources

  Main raw and intermediate data sources:

  - Literature / AF3-derived aptamer complexes: sandbox/finetune_dataset_pass
  - Large pretraining protein-DNA complex dataset: sandbox/full_pretrain_dataset_work
  - Protein-only structures: sandbox/protein_structures
  - RCSB apo structures: sandbox/rcsb_apo_structures
  - RCSB protein-DNA complexes: sandbox/rcsb_complexes
  - Curated aptamer table: sandbox/unified_aptamers_with_uniprot_verified_updated.csv
  - Raw aptamer sequence CSVs: data/finetune/raw/*.csv

  Important generated artifacts:

  - Master finetune metadata: sandbox/new_model/artifacts/generated/finetune_master_metadata.parquet
  - Site mapping table: sandbox/new_model/artifacts/generated/finetune_site_mapping.parquet
  - Per-site graph dataset: sandbox/new_model/artifacts/generated/finetune_feature_dataset_per_site
  - Pretrain metadata: sandbox/full_pretrain_dataset_work/metadata.parquet
  - Pretrain graphs: sandbox/full_pretrain_dataset_work/graphs

  Preprocessing Scripts

  Core build scripts:

  - sandbox/build_finetune_master_metadata.py: merges literature AF3 and RCSB real complexes into one finetune metadata
    table.
  - sandbox/build_finetune_site_mapping.py: maps complex contact residues back to pure protein structures.
  - sandbox/build_finetune_feature_dataset.py: builds per-site protein graphs and supervision tensors.
  - sandbox/build_finetune_hard_negatives.py: creates hard negative pairs, including adsorption-surface negatives and
    same-complex other-DNA-site negatives.
  - sandbox/build_lock_feature_dataset.py: shared protein graph and LOCK feature generation utilities.

  Feature Construction

  Each protein site becomes a graph:

  - Nodes: protein residues in a local binding patch.
  - Edges: local geometric and residue-pair relationships.
  - Node features:
      - x_lock: handcrafted / physics-aware residue features.
      - x_esm: ESM-derived sequence representation.
      - pos: 3D residue coordinates.
  - Edge features:
      - edge_index: graph connectivity.
      - edge_attr: geometric / residue-pair features.
  - Optional DNA supervision:
      - DNA backbone coordinates.
      - DNA base centroids.
      - DNA base normals.
      - DNA contact masks.
      - DNA base one-hot labels.

  Example graph tensor schema from one finetune graph:

  x:                  [67, 33]
  x_lock:             [67, 33]
  x_esm:              [67, 64]
  pos:                [67, 3]
  edge_index:         [2, 966]
  edge_attr:          [966, 45]
  local_frames:       [67, 3, 3]
  dna_backbone_pos:   [80, 3]
  dna_base_onehot:    [80, 5]
  node_contact_mask:  [67]
  dna_contact_mask:   [80]

  Overall Data Flow

  Raw aptamer/protein-DNA data
  -> master metadata
  -> complex-to-pure protein residue mapping
  -> per-site contact residue extraction
  -> protein site graph construction
  -> DNA supervision / KD / contrastive pair generation
  -> pretrain, finetune, generator datasets
  -> checkpoints
  -> inference outputs

  ## 2. Engineering Rationale

  Biological Interpretation

  Aptamer binding is controlled by both sequence and structure. A sequence-only model can learn G-rich or motif-level
  priors, but it cannot know whether a given protein surface patch is geometrically or chemically compatible with that
  aptamer. The system therefore treats protein structure as the conditioning context.

  Problem Reformulation

  The biological problem:

  Given a target protein or protein site, design a DNA aptamer likely to bind.

  is reformulated into four engineering tasks:

  - Representation learning: encode protein surface sites and DNA sequences into compatible latent spaces.
  - Ranking / discrimination: predict whether a DNA sequence is compatible with a protein site.
  - Conditional generation: generate aptamer sequences conditioned on a protein site graph.
  - Multi-site inference: generate sequences that score well across all detected binding sites.

  Why This Processing Is Needed

  - Pure protein structures and protein-DNA complexes use different chain IDs, residue numbering, and sometimes
    different coordinate frames. Mapping is required before training on site-level supervision.
  - A single complex may contain multiple DNA chains or multiple binding sites. Per-site graph construction prevents
    collapsing multiple biological binding events into one mislabeled sample.
  - Hard negatives are necessary because random negatives are too easy. The model needs to distinguish true binding
    sites from plausible but incorrect surfaces.
  - Site-level graphs reduce computation and focus the model on the protein surface region that matters biologically.

  Design Tradeoffs

  - Per-site graph instead of whole protein graph: improves signal density and memory efficiency, but depends on site
    extraction quality.
  - Frozen scorer as generator conditioner: improves stability and reuses learned structural biology, but generator
    inherits scorer bias.
  - DPO-style refinement: aligns generation toward scorer-preferred sequences, but risks mode collapse if scorer reward
    is narrow.

  ## 3. Generated Dataset Description

  Master Metadata

  Current finetune master metadata:

  path: sandbox/new_model/artifacts/generated/finetune_master_metadata.parquet
  rows: 543
  columns: 33

  Important columns:

  record_id
  branch
  uniprot_id
  target_name
  complex_id
  complex_structure_path
  pure_protein_path
  aptamer_sequence_model
  dna_length
  kd_nm
  has_kd_supervision
  has_site_supervision
  has_strong_structure_supervision
  structure_confidence
  mapping_status
  dna_chain_id

  Site Mapping Dataset

  Current mapping table:

  path: sandbox/new_model/artifacts/generated/finetune_site_mapping.parquet
  rows: 543
  columns: 18

  Important columns:

  record_id
  complex_id
  complex_structure_path
  pure_protein_path
  complex_contact_residue_count
  mapped_contact_residue_count
  mapped_ratio
  mapping_identity_mean
  chain_pairing
  complex_contact_residues
  pure_contact_residues
  mapping_status

  Per-Site Finetune Dataset

  Current per-site dataset:

  path: sandbox/new_model/artifacts/generated/finetune_feature_dataset_per_site/metadata.parquet
  rows: 958
  columns: 60

  Important columns:

  sample_id
  parent_record_id
  site_id
  site_cluster_index
  dna_chain_id
  graph_path
  aptamer_sequence_model
  dna_length
  kd_nm
  pure_contact_residues
  complex_contact_residues
  interface_residue_count
  patch_node_count
  lock_feature_dim
  esm_feature_dim
  edge_feature_dim
  site_origin
  is_blind_hotspot

  Pretrain Dataset

  Current pretrain metadata:

  path: sandbox/full_pretrain_dataset_work/metadata.parquet
  rows: 173577
  columns: 67

  Important columns:

  sample_id
  pdb_id
  protein_chain
  dna_chain
  site_id
  dna_sequence
  num_contacts
  interface_residue_count
  dna_length
  gc_content
  site_origin
  is_blind_hotspot
  site_class
  graph_path equivalent via graphs/{sample_id}.pt

  Train / Validation / Test Splitting

  - Pretrain uses group-aware splitting where enabled by config to reduce leakage across related structures.
  - Finetune uses site/sample-level metadata and maintains validation splits for positive examples and hard-negative
    pairs.
  - Generator LM uses random train/validation split over sequence dataset.
  - Conditional generator validation is finetune-only, excluding pretrain graphs to keep validation biologically closer
    to aptamer design.
  - Current code emphasizes train/validation workflows; a strict held-out test set should be formalized before
    publication-level claims.

  ## 4. Model Design

  Discriminative Compatibility Model

  Main implementation:

  - sandbox/new_model/models/dual_tower.py
  - Config: sandbox/new_model/config/model_config.py

  Roles:

  - Protein tower: encodes protein site graph using geometry, LOCK features, ESM features, and graph connectivity.
  - DNA tower: encodes DNA sequence plus folding-related features.
  - Compatibility head: predicts whether protein site and DNA sequence are compatible.
  - KD head: predicts binding-strength proxy when KD supervision exists.
  - Structure head: supports structure-aware auxiliary supervision.
  - Sequence-map projections: support protein-site to DNA-position alignment style objectives.

  Why this design:

  - A dual-tower architecture allows efficient scoring of many candidate sequences against one protein site.
  - Protein and DNA have different data modalities, so separate encoders are cleaner than forcing a single shared
    encoder.
  - Multi-task heads stabilize learning by using compatibility, KD, and structural supervision together.

  Conditional Generator

  Main implementation:

  - sandbox/new_model/models/generator_model.py
  - Inference wrapper: sandbox/new_model/inference/generator_inference.py
  - Config: sandbox/new_model/config/generator_config.py

  Roles:

  - Causal DNA decoder generates sequence token by token.
  - Cross-attention conditions generation on protein site embeddings.
  - Multi-token site conditioning allows the generator to attend to multiple protein-site residues instead of one pooled
    vector.
  - Length conditioning exists but inference currently uses broad sampling to encourage diversity.

  Why this design:

  - Autoregressive generation is natural for DNA sequence generation.
  - Cross-attention lets the model condition on protein surface context.
  - The generator can create new sequences rather than only retrieving known aptamers.

  Scorer + Generator System

  The system uses a two-model design:

  Generator proposes sequences.
  Scorer ranks sequences by protein-site compatibility.

  This is pragmatic because pure sequence generation can be creative but chemically unconstrained, while the scorer adds
  learned structural selection pressure.

  ## 5. Training Strategy

  Training Entrypoints

  Discriminative model:

  - sandbox/train_pretrain.py
  - sandbox/train_finetune.py

  Generator model:

  - sandbox/train_generator_pretrain.py
  - sandbox/train_generator_finetune.py
  - sandbox/train_generator_dpo.py

  Presets:

  - sandbox/experiment_settings.py

  Discriminative Training

  Stages:

  - Pretrain official v2: learns general protein-DNA binding representation from large RCSB-style protein-DNA data.
  - Pretrain official v2 continue: continues representation learning from previous checkpoint.
  - Finetune stage1 v6: adapts to real aptamer supervision, KD, sequence, and structural objectives.
  - Finetune all v6: adds hard-negative contrastive learning and pair discrimination.

  Main losses / objectives:

  - Protein-DNA compatibility loss.
  - KD regression loss.
  - Structural auxiliary loss.
  - Sequence-map / nucleotide supervision where available.
  - Pairwise hard-negative loss.
  - In-batch contrastive term.

  Regularization:

  - AMP mixed precision.
  - Gradient clipping.
  - Graph augmentation.
  - LOCK noise.
  - ESM dropout.
  - Edge dropout.
  - R-Drop in selected finetune stages.
  - Early stopping and best-checkpoint tracking.

  Current discriminative checkpoints:

  sandbox/new_model/artifacts/checkpoints/pretrain_official_v2
  sandbox/new_model/artifacts/checkpoints/pretrain_official_v2_continue
  sandbox/new_model/artifacts/checkpoints/finetune_stage1_official_v6
  sandbox/new_model/artifacts/checkpoints/finetune_all_official_v6

  Generator Training

  Three phases:

  - Phase 1: generator LM pretrain.
      - Learns aptamer-like DNA sequence prior from pretrain metadata, finetune metadata, and raw aptamer CSVs.
  - Phase 2: conditional generator finetune.
      - Conditions generation on protein site graphs using frozen site encoder from the discriminative model.
      - Uses finetune graphs and selected pretrain graphs.
  - Phase 3: DPO refinement.
      - Builds preference pairs using generator candidates scored by the trained discriminator.
      - Optimizes generator toward scorer-preferred sequences while keeping a frozen reference model.

  Current generator checkpoints:

  sandbox/new_model/artifacts/checkpoints/generator_lm_official_v2
  sandbox/new_model/artifacts/checkpoints/generator_conditional_official_v2
  sandbox/new_model/artifacts/checkpoints/generator_dpo_official_v2

  Why this solves the biomedical problem:

  - Pretrain learns general DNA/protein interface patterns.
  - Finetune adapts to known aptamer biology.
  - DPO shifts the generator toward sequences predicted to bind actual protein sites.
  - Scorer-guided inference keeps generation grounded in protein structure.

  ## 6. Results & Evaluation

  Evaluation Methods

  Discriminative model metrics:

  - Validation loss.
  - Reference loss.
  - Pair accuracy.
  - Site accuracy.
  - Hotspot accuracy.
  - KD Pearson correlation.
  - KD MAE.
  - Negative-type accuracy, including adsorption-surface and same-PDB other-DNA-site negatives.

  Generator metrics:

  - Autoregressive loss.
  - Perplexity.
  - Sequence validity.
  - Unique fraction.
  - Distinct-1 / distinct-2.
  - Scorer compatibility mean.
  - KD proxy mean.
  - DPO preference loss.
  - Inference-level all-site score.

  Inference metrics:

  - Per-site compatibility score.
  - Per-site KD proxy.
  - min_compatibility_score across sites.
  - mean_compatibility_score across sites.
  - all_site_score = 0.7 * min_compatibility_score + 0.3 * mean_compatibility_score.

  Indicator Rationale

  - Pair accuracy tests whether the model can distinguish correct and plausible incorrect binding situations.
  - KD correlation checks whether binding strength supervision is useful.
  - Minimum all-site compatibility is important for multi-site aptamer design because one poor site score means the
    sequence may fail the pan-site objective.
  - Sequence validity and diversity prevent the generator from producing invalid or collapsed sequences.

  Current Effects

  The system can:

  - Build site graphs from protein-DNA complexes.
  - Map binding sites back to pure protein structures.
  - Train discriminative compatibility models.
  - Train conditional generators.
  - Run all-site inference for HD1 / thrombin-style cases.
  - Output ranked candidate aptamer sequences with site-wise scores.

  Observed limitation:

  - Generator outputs for thrombin currently show strong G/T-rich bias and high motif similarity.
  - This may be biologically plausible for thrombin / HD1-like G-rich aptamers, but it also indicates residual mode
    collapse.
  - Current inference has been adjusted toward higher sampling diversity and learned-score-first ranking, but true
    diversity may require additional generator training changes.

  ## 7. Inference System Design

  Inference Entrypoint

  Main script:

  - sandbox/new_model/inference/design_pipeline.py

  Example command:

  python -m sandbox.new_model.inference.design_pipeline `
    --checkpoint_path sandbox\new_model\artifacts\checkpoints\finetune_all_official_v6\best.pt `
    --generator_ckpt sandbox\new_model\artifacts\checkpoints\generator_dpo_official_v2\best.pt `
    --complex_path sandbox\new_model\inference\hd1_ans.cif `
    --pure_path sandbox\new_model\inference\thrombin.cif `
    --output_dir sandbox\new_model\artifacts\inference\hd1_thrombin_all_sites_creative_v1 `
    --candidate_mode generator_only `
    --site_scope all `
    --target_min_len 15 `
    --target_max_len 80 `
    --num_generated_candidates 256 `
    --candidate_batch_size 128 `
    --top_k 25 `
    --device auto

  Input

  - complex_path: protein-DNA complex used to infer binding sites.
  - pure_path: protein-only structure used for deployable site graph construction.
  - checkpoint_path: trained discriminator / scorer checkpoint.
  - generator_ckpt: trained conditional generator checkpoint.
  - site_scope: single or all.

  Prediction Flow

  complex structure
  -> extract DNA chains
  -> identify protein-DNA contact residues
  -> map contact residues to pure protein
  -> build one graph per site
  -> encode each site with scorer protein tower
  -> generator samples candidate DNA sequences
  -> scorer evaluates candidates against every site
  -> rank candidates by learned compatibility
  -> output CSV and JSON summaries

  All-Site Mode

  When --site_scope all is used:

  - The system detects all binding sites.
  - Each site independently seeds generator candidate creation.
  - All candidates are merged and deduplicated.
  - Every candidate is scored against every site.
  - Ranking favors sequences with strong worst-site performance and strong average performance.

  Core ranking:

  all_site_score = 0.7 * min_compatibility_score
                 + 0.3 * mean_compatibility_score

  This supports the HD1-like goal: one aptamer candidate should remain plausible across all detected binding sites, not
  just optimize one site.

  Output

  For all-site inference:

  sandbox/new_model/artifacts/inference/<run_name>/design_summary.json
  sandbox/new_model/artifacts/inference/<run_name>/ALL_SITES/all_site_summary.json
  sandbox/new_model/artifacts/inference/<run_name>/ALL_SITES/ranked_candidates_all_sites.csv
  sandbox/new_model/artifacts/inference/<run_name>/ALL_SITES/top_candidates_all_sites.csv

  Important columns in ranked_candidates_all_sites.csv:

  sequence
  A_S1__compatibility_score
  A_S2__compatibility_score
  A_S1__kd_proxy
  A_S2__kd_proxy
  candidate_length
  gc_fraction
  min_compatibility_score
  mean_compatibility_score
  mean_kd_proxy
  all_site_score

  Why This Supports Practical Use

  The inference system matches a realistic use case:

  - User has a known protein-DNA complex or structural hypothesis.
  - System extracts the binding surface from the complex.
  - System maps the site back to the pure protein for actual design.
  - Generator proposes sequences.
  - Scorer ranks sequences with structure-aware learned compatibility.
  - Output is an auditable table, not a black-box single answer.

  ## Risk And Bias Analysis

  - AF3-derived complexes may contain structural artifacts; confidence and structure-loss weights partially address
    this.
  - RCSB complexes are not all aptamers; pretraining captures general protein-DNA contact biology, not necessarily
    aptamer specificity.
  - The scorer can bias the generator toward known motifs, especially G-rich thrombin-like patterns.
  - KD supervision is incomplete and heterogeneous across literature sources.
  - All-site scoring predicts compatibility across sites but does not prove simultaneous 3D binding geometry.
  - Downstream docking, folding, or experimental validation is still required.

  ## Testing Strategy

  Current tests live under:

  - sandbox/new_model/tests

  Covered areas include:

  - Generator data encoding.
  - Sequence cleaning.
  - Generator model shape contracts.
  - Conditional generator integration.
  - DPO preference dataset handling.
  - AMP gradient-scaler failure recovery.
  - Multi-token site validation paths.

  Recommended next tests:

  - Strict all-site inference regression test.
  - Sequence diversity metrics test for generator inference.
  - Held-out protein-family test split.
  - Known aptamer recovery benchmark.
  - Negative-control proteins with no expected aptamer binding.

  ## Alternative Design Comparison

  Alternative approaches and why this system does not rely on them alone:

  - Sequence-only language model: easier to train, but ignores protein surface structure.
  - Docking-only design: physically interpretable, but too slow and brittle for large candidate generation.
  - Retrieval-only aptamer search: stable but not de novo.
  - Single-site generator only: useful for local binders, but weaker for HD1-like multi-site objectives.
  - End-to-end structure generator: scientifically attractive, but requires more supervision and stronger validation
    than currently available.

  Current design is a practical hybrid:

  structure-aware scorer
  + site-conditioned generator
  + all-site learned reranking
  + auditable graph and metadata pipeline

  This gives an implementable path from biomedical structure data to candidate aptamer sequences while keeping enough
  traceability to debug failures.