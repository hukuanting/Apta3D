# Aptamer-ADMET Computational Screening Pipeline
Version: v1.0  
Owner: Aptamer AI Drug Discovery Project

---

# Overview

本文件定義 AI 生成 DNA aptamer 後之 **多層級 ADMET computational filtering pipeline**。

目標：

- 將 AI 生成序列 → Drug-like Aptamer candidates
- 降低後期實驗失敗率
- 建立可重現、可自動化篩選流程

Pipeline 分為：

1. Fast Screening (Sequence Level)
2. Structural Screening (3D + MD Level)
3. ADMET-Oriented Screening (Drug-likeness Layer)

---

# Stage 1 — FAST SCREENING

## Goal
High-throughput filtering (10⁴–10⁵ sequences → 10²–10³)

---

## 1. Sequence Complexity Filter

### Purpose
避免低資訊量或重複序列。

### Metrics
- Shannon entropy
- k-mer diversity (k=3 or 4)

### Implementation
- sliding window entropy
- threshold filtering

### Reject if
- entropy < threshold
- excessive repeat motifs

---

## 2. Secondary Structure Ensemble Stability

### Tool
- NUPACK
- ViennaRNA

### Compute
- ensemble defect
- base pairing probability matrix
- ensemble diversity

### Purpose
避免多構象 aptamer。

---

## 3. Self-Dimer / Aggregation Risk

### Tool
NUPACK complex analysis

### Evaluate
- self-dimer formation
- intermolecular hybridization energy

### Reject if
- strong self-binding predicted

---

## 4. Human Genome BLAST Screening

### Purpose
避免 genomic hybridization / antisense effects.

### Tool
BLASTn against:
- human genome hg38

### Criteria
Reject sequence if:
- continuous match ≥ 12–15 nt

Output:
- genome_match_score

---

## 5. Existing Filters (Already Implemented)

- Sequence length
- CpG quantity
- GC content
- Maximum Nussinov pairs
- Folding ratio
- End protection score

---

# Stage 2 — STRUCTURAL SCREENING

## Goal
Hundreds → tens of candidates

Input:
- Docked protein–aptamer complexes
- MD trajectories

---

## 6. Interface Contact Stability

### Tool
MDAnalysis / MDTraj

### Metrics
- contact persistence %
- interaction occupancy

Definition:
contact maintained > X% simulation time

---

## 7. Solvent Accessible Surface Area (SASA)

### Purpose
區分真正 binding vs 表面吸附。

### Metrics
- ΔSASA upon binding

Reject if:
- minimal burial detected

---

## 8. Conformational Change Penalty

### Motivation
大型 folding transition → poor drugability.

### Metrics
- RMSD change
- RMSF difference
- PCA motion variance

Generate:
conformational_penalty_score

---

## Existing Structural Filters

- Geometric Drift
- Close Contacts & H-Bonds
- MM/GBSA Binding Energy

---

# Stage 3 — ADMET-ORIENTED SCREENING

## Goal
Introduce drug-development criteria.

---

## 9. Simplified PK Model

### Model
Minimal two-compartment PK simulation.

### Inputs
- molecular weight
- predicted nuclease resistance
- structural compactness
- stability score

### Simulate
- plasma half-life ranking
- exposure proxy (AUC proxy)

Implementation:
Python ODE solver (scipy.integrate)

Output:
pk_score

---

## 10. Renal Clearance Risk Score

### Biological Basis
Aptamers cleared via renal filtration.

### Predictors
- molecular size
- radius of gyration
- flexibility index

Output:
renal_clearance_risk

---

## 11. Immunogenicity Prediction

### Rule-based scoring

Evaluate:
- CpG motif density
- CpG spacing
- immune activation risk

Output:
immunogenicity_score

---

## 12. Off-Target Binding Risk

### Approximation Methods

Option A (preferred):
- electrostatic surface similarity

Option B:
- reverse docking (optional)

Goal:
estimate nonspecific protein binding.

Output:
off_target_risk

---

# Stage 4 — Candidate Selection

Final ranking integrates:

FinalScore =
    BindingScore
  + StructuralStability
  + PKScore
  - ImmunogenicityPenalty
  - ClearancePenalty
  - OffTargetPenalty

Select:
Top 5–20 aptamers for experimental validation.

---

# Output Format

Each candidate must output:

- sequence
- structure file
- all screening scores
- pass/fail flags
- final ranking score

Recommended format:
JSON + PyTorch tensor bundle.

---

# Suggested Software Stack

Python libraries:
- NUPACK
- ViennaRNA
- Biopython
- BLAST+
- MDAnalysis
- MDTraj
- scipy
- numpy
- pandas

---

# Key Design Principle

This pipeline is NOT designed to find:
> strongest binder

It is designed to find:
> **drug-like DNA aptamers capable of surviving ADMET constraints.**
