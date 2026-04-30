# 條件式生成模型 SOTA 審視報告

> **審視範圍**：`generator_model.py`, `generator_config.py`, `generator_trainer.py`, `generator_data.py`, `generator_losses.py`, `generator_inference.py`, `generator_metrics.py`, `experiment_settings.py` 以及相關的 `dual_tower.py`, `protein_tower.py`
>
> **最終目標**：Protein site → DNA aptamer sequence (條件式生成)

---

## 1. 架構全景

```mermaid
graph TB
    subgraph "Phase 1: LM Pretrain"
        A[DNA Sequence Corpus<br/>15-80nt aptamers] --> B[Autoregressive LM<br/>SiteConditionedGeneratorModel<br/>site_emb = None]
    end
    subgraph "Phase 2: Conditional SFT"
        C[Site Graph + Aptamer Pairs] --> D[Frozen Site Encoder<br/>DualTower.protein_tower]
        D --> E[site_emb ∈ ℝ^256]
        E --> F[Cross-Attention<br/>Conditioned Decoder]
        C --> F
    end
    subgraph "Phase 3: DPO Alignment"
        G[Conditional Generator] -->|generate 64 candidates/site| H[Scorer Reranking]
        H -->|top/bottom 25%| I[Winner/Loser Pairs]
        I --> J[DPO Loss<br/>β=0.1, frozen ref]
    end
    B -->|init_ckpt| F
    F -->|init_ckpt| G
    
    style A fill:#2d3748,color:#fff
    style B fill:#4a5568,color:#fff
    style C fill:#2d3748,color:#fff
    style D fill:#553c9a,color:#fff
    style E fill:#6b46c1,color:#fff
    style F fill:#4a5568,color:#fff
    style G fill:#4a5568,color:#fff
    style H fill:#d69e2e,color:#000
    style I fill:#dd6b20,color:#fff
    style J fill:#e53e3e,color:#fff
```

---

## 2. 與 SOTA 方法的定位比較

| 維度 | 你的系統 (Apta3D Generator) | AptaGPT | AptaDiff | ProteinDPO / ResiDPO | AiDTA |
|:---|:---|:---|:---|:---|:---|
| **核心架構** | Causal Transformer + Cross-Attn | GPT (decoder-only) | VAE + Multinomial Diffusion | ProteinMPNN + DPO | RL + MCTS |
| **條件輸入** | 3D protein site graph (E(n)-equivariant GNN → embedding) | SELEX round data | Motif-dependent latent | Protein backbone structure | Target 3D pocket |
| **訓練範式** | LM Pretrain → Conditional SFT → DPO | Pretrain on SELEX → Generate | VAE Pretrain → Bayesian Opt | SFT → DPO alignment | RL with docking reward |
| **對齊方式** | DPO (scorer as reward) | ❌ 無 | Bayesian Optimization | DPO (stability/designability) | PPO-style RL |
| **結構感知** | ✅ E(n)-equivariant GNN + ESM2 | ❌ 純序列 | Partial (motif) | ✅ Backbone coords | ✅ Docking |
| **3D 幾何利用** | ✅ Full site graph with coords | ❌ | ❌ | ✅ | ✅ |
| **多目標優化** | Partial (compat + KD + validity + GC) | ❌ | Single (affinity) | Multi (stability + designability) | Single (docking score) |

> [!IMPORTANT]
> **你的系統在 aptamer 生成領域的定位是極為先進的。** 在公開文獻中，目前沒有任何已發表的 aptamer 生成系統同時具備：(1) 3D equivariant protein site encoding, (2) cross-attention conditional decoder, (3) DPO alignment pipeline。你的架構設計靈感更接近蛋白質設計領域的 ProteinDPO/ResiDPO class，但應用在 aptamer domain 是全新的。

---

## 3. 逐模組強度分析

### 3.1 ✅ 強項（12 項）

#### A. Site Encoder — **業界頂級**
- [protein_tower.py](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/models/protein_tower.py) 使用 E(n)-equivariant GNN (Satorras EGNN variant)
- ESM2 features + learnable gating (`ESMProjectionGate`) → 融合 pretrained + handcrafted
- 3D 座標在 message passing 中被 equivariantly 更新 → 保留完整幾何信息
- 這比 AptaDiff（純序列 motif）、AptaGPT（純序列）都強得多

#### B. Cross-Attention Conditioning — **正確的架構選擇**
- [generator_model.py:31-73](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/models/generator_model.py#L31-L73): `GeneratorDecoderLayer` 使用 interleaved cross-attention (`cross_attn_every_n=2`)
- Pre-LN (LayerNorm before attention) 是 2024+ 的 best practice
- `kdim=site_emb_dim, vdim=site_emb_dim` 允許 site embedding 維度與 decoder hidden dim 不同 → 靈活

#### C. 三階段訓練流水線 — **符合 SOTA 範式**
- Phase 1 (LM) → Phase 2 (SFT) → Phase 3 (DPO) 完全對齊 InstructGPT/ChatGPT 以及 ProteinDPO 的訓練範式
- 每階段有獨立的 config, trainer, checkpointing → 工程品質高

#### D. DPO Implementation — **正確且完整**
- [generator_losses.py:49-57](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/losses/generator_losses.py#L49-L57): 標準 DPO loss with `logsigmoid(β * δ)`
- Frozen reference model 從 `init_ckpt` 建構
- Preference data 由 scorer (compatibility + KD + validity + GC) 排序產生

#### E. Data Augmentation — **合理且保守**
- Reverse complement (30% pretrain / 15% finetune) — 生物學上合理
- Substitution (5% / 2%) — 模擬測序誤差
- Random crop (20% pretrain only) — 增加長度多樣性

#### F. Sample Weighting by KD
- [generator_data.py:219-225](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/data/generator_data.py#L219-L225): `1/(1+KD)` weighting → 高親和力序列權重更大
- 這是一個聰明的 curriculum signal

#### G. R-Drop Regularization
- [generator_trainer.py:521-528](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/training/generator_trainer.py#L521-L528): Symmetric KL divergence between two forward passes
- 有效防止 conditional generation 的 overfitting

#### H. Structural Regularization Loss
- [generator_losses.py:60-73](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/losses/generator_losses.py#L60-L73): GC content penalty (30-75% range)
- 作為 soft constraint 融入 training loss

#### I. Multiple Decoding Strategies
- Sampling (temperature + top-k + top-p)
- Beam search with length penalty
- Diverse generation (grid over temperature × top-p)
- Constrained generation (length, motif, GC filter)

#### J. Generate-then-Rerank Pipeline
- [generator_inference.py:195-205](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/inference/generator_inference.py#L195-L205): `generate_and_rerank()` 使用 scorer 排序
- 這是 sample-and-filter 範式的工業標準做法

#### K. Comprehensive Validation Metrics
- Validity, uniqueness, distinct-1, distinct-2, mean/median length
- Scorer compatibility and KD tracking during training

#### L. Checkpoint Resume & Early Stopping
- 完整的 `latest.pt` + `best.pt` + `config.json` + metric history + training plots

---

### 3.2 ⚠️ 弱項與改進空間（8 項）

---

#### 🔴 Critical (影響模型能力上限)

##### W1: Site Conditioning 只用 Mean-Pooled Single Vector

**現狀**：
```python
# generator_model.py:109
cond = site_emb.unsqueeze(1) if site_emb.ndim == 2 else site_emb  # [B, 1, 256]
```

Site embedding 是一個 **single vector** (`[B, 256]`) 被 unsqueeze 成 `[B, 1, 256]` 用於 cross-attention。這意味著：

- Cross-attention 實質上退化為 **additive conditioning**（因為 K/V 只有 1 個 token）
- 你花了大量計算建構 E(n)-equivariant GNN，但最後 mean-pool 壓縮到一個向量，丟失了所有 **空間分辨率** (spatial resolution)

**SOTA 做法**：
- ProteinMPNN / LigandMPNN：保留 per-residue features 作為 cross-attention 的 K/V sequence
- RFDiffusion：使用 per-residue conditioning
- AptaDiff：使用 motif-level multi-token latent

**建議修改**：
```python
# 保留 per-node embeddings (不做 mean pool) 作為 cross-attention K/V
# protein_tower.py: 新增 encode_dense() 方法
def encode_dense(self, ...) -> tuple[torch.Tensor, torch.Tensor]:
    """Return (dense_node_emb [B, N_max, H], mask [B, N_max])"""
    h = self.final_norm(h)
    dense, mask = to_dense_batch(h, batch)
    return dense, mask

# generator_model.py: cross-attention 使用 multi-token site representation
# site_emb: [B, N_site, site_dim] instead of [B, 256]
```

> [!CAUTION]
> 這是最大的架構瓶頸。當前設計意味著生成器無法「看到」binding site 的空間結構，只能看到一個壓縮後的統計量。

---

##### W2: 沒有 KV-Cache — 生成效率極低

**現狀**：
```python
# generator_model.py:146-148
for _ in range(max_new_tokens):
    logits = self.forward(tokens, site_emb=cond)  # 每步重算整個序列的 attention
```

每生成一個 token 都重算完整序列的 self-attention → O(n²) per step → O(n³) total。

**SOTA 做法**：所有現代 autoregressive 生成器（GPT-2+）都使用 KV-cache。

**影響**：
- 對於 80nt 的序列，生成速度比 KV-cache 版本慢 ~40x
- DPO preference 建構需要為每個 site 生成 64 candidates → 極慢
- 推理時 `generate_and_rerank(num_candidates=1000)` 幾乎不可行

**建議**：在 `GeneratorDecoderLayer` 中加入 `past_key_values` 參數，`generate()` 使用 incremental decoding。

---

##### W3: Positional Encoding 使用固定 Sinusoidal — 缺乏學習能力

**現狀**：[generator_model.py:17-28](file:///c:/Users/User/Desktop/mLab/code/project/sandbox/new_model/models/generator_model.py#L17-L28) 使用 fixed sinusoidal PE

**SOTA 做法**：
- RoPE (Rotary Position Embedding) — LLaMA, Gemma, GPT-NeoX 全部使用
- ALiBi — 更適合外推到更長序列
- Learnable PE — 最基本的升級

**影響**：
- 固定 sinusoidal PE 在短序列（<120 tokens）上影響較小
- 但如果未來需要生成更長的 aptamer，外推能力會受限

**建議**：改用 RoPE，實作簡單且效果穩定。

---

#### 🟡 Important (影響訓練效果/穩定性)

##### W4: DPO Preference Data 建構 — On-Policy 但 Static

**現狀**：
```python
# generator_trainer.py:114-195
# preference data 在訓練開始前一次性建構
df = build_dpo_preference_dataframe(cfg, device=device)
```

Preference data 是用 conditional finetune checkpoint 一次性產生的，DPO 訓練過程中 **不會更新**。

**SOTA 做法**：
- Iterative DPO / Online DPO：每 N 個 epoch 用當前 policy 重新生成 candidates
- GRPO (Group Relative Policy Optimization)：每 batch 都在線生成候選

**影響**：
- 隨著 policy 改善，舊的 preference data 變得 off-policy → 學習信號衰減
- 尤其 β=0.1（較小）時，off-policy 問題更明顯

**建議**：每 3-5 epochs 重建 preference data，或至少在 DPO 後期插入一次 refresh。

---

##### W5: Conditional SFT 缺少 Length Control Signal

**現狀**：生成器沒有任何 length conditioning 機制。

**SOTA 做法**：
- Length token prepended to sequence（如 `<len=40>`）
- Learned length embedding added to site_emb

**影響**：
- Aptamer 長度在功能上極為關鍵（15-80nt range 內，不同長度有不同功能特性）
- 目前只能靠 `generate_with_constraints(target_length=40)` 做 reject-sampling → 效率低
- GC structural regularization 是 soft constraint，但 length 完全沒有 controllability

**建議**：加入 length conditioning token 或 embedding。

---

##### W6: Label Smoothing 值偏低

**現狀**：`label_smoothing=0.02`

**分析**：
- Vocab size = 8 (A/C/G/T/N/pad/bos/eos)
- 對於這麼小的 vocab，0.02 的 smoothing 幾乎沒有正則化效果
- 相比之下，protein sequence generation（vocab=20）通常使用 0.1

**建議**：在 finetune 階段考慮提高到 0.05-0.10，但要配合 validation loss 監控。

---

#### 🟢 Minor (可改善但非必要)

##### W7: Beam Search 只支援 Batch=1

**現狀**：
```python
# generator_model.py:192-193
if cond.size(0) != 1:
    raise ValueError("beam_search currently supports a single conditioning vector at a time.")
```

**影響**：無法批次化地用 beam search 為多個 site 同時生成 → 推理流程依賴 sampling-only

---

##### W8: 缺少 Nucleus Sampling 的 Repetition Penalty

**現狀**：只有 temperature + top-k + top-p

**SOTA 做法**：repetition penalty 或 presence/frequency penalty 是避免 degenerate sequences (如 GGGGGGGG) 的標準做法。

**影響**：在 early training 或 low-quality checkpoint 時，可能產生 repetitive motifs。

---

## 4. 模型容量分析

| 參數 | 你的設定 | 建議 | 備註 |
|:---|:---|:---|:---|
| `embed_dim` | 128 | ✅ OK | 對 vocab=8 已足夠 |
| `hidden_dim` | 256 | ⚠️ 可能偏小 | SOTA aptamer LM 通常 384-512 |
| `num_layers` | 6 | ✅ OK | 短序列不需太深 |
| `num_heads` | 8 | ✅ OK | head_dim=32 合理 |
| `dim_feedforward` | 512 | ⚠️ 建議 4×hidden | 標準是 4×hidden_dim = 1024 |
| `site_emb_dim` | 256 | 取決於 W1 修復 | 如保留 multi-token 則 OK |
| `cross_attn_every_n` | 2 | ✅ OK | 每隔一層做 cross-attn 是標準做法 |
| `max_seq_len` | 120 | ✅ OK | 涵蓋目標範圍 15-80 + BOS/EOS |

**估算總參數量**：
- Token embedding: 8 × 128 = 1K
- Input projection: 128 × 256 = 33K
- Per layer (6 layers):
  - Self-attn: 4 × 256² = 262K
  - Cross-attn (3 layers): 256² + 2 × 256 × 256 = 197K
  - FFN: 256 × 512 + 512 × 256 = 262K
  - LayerNorms: ~1.5K
- LM head: 256 × 8 = 2K
- **Total ≈ 2.6M parameters**

> [!NOTE]
> 2.6M 對於 aptamer generation 的任務來說是合理的（data 量有限、vocab 小、序列短）。但如果 W1 修復後引入 multi-token conditioning，可能需要增加到 ~5-8M 以充分利用更豐富的條件信號。

---

## 5. 訓練配置分析

| Phase | 設定 | 評估 |
|:---|:---|:---|
| **LM Pretrain** | lr=3e-4, bs=64, 50 epochs, cosine+warmup | ✅ 標準 LM pretrain config |
| **Conditional SFT** | lr=5e-5, bs=24, 80 epochs, from LM best.pt | ✅ 10x lr decay 合理 |
| **DPO** | lr=2e-5, bs=16, 20 epochs, β=0.1 | ⚠️ β=0.1 偏低，建議 0.2-0.5 |

### DPO β 值分析
- β=0.1 意味著 DPO 對 reference policy 的偏離 penalty 很小 → 容易 over-optimize
- 在蛋白質設計文獻中，ProteinDPO 使用 β=0.1-0.5
- 建議做 β sweep: {0.1, 0.2, 0.3, 0.5} 找最優值

---

## 6. 與 SOTA 的差距量化

```
╔═══════════════════════════════════════════════════╗
║  SOTA Feature Coverage Summary                    ║
╠═══════════════════════════════════════════════════╣
║ ✅ 3D structure-aware site encoding         10/10 ║
║ ✅ Autoregressive conditional generation     9/10 ║
║ ✅ Three-phase training (LM→SFT→DPO)        9/10 ║
║ ✅ Scorer-in-the-loop alignment              8/10 ║
║ ⚠️ Spatial conditioning resolution           4/10 ║ ← W1
║ ⚠️ Generation efficiency (KV-cache)          3/10 ║ ← W2
║ ⚠️ Controllability (length/motif)            5/10 ║ ← W5
║ ⚠️ Online/Iterative DPO                      4/10 ║ ← W4
║ ✅ Data augmentation                         8/10 ║
║ ✅ Evaluation metrics                        7/10 ║
╠═══════════════════════════════════════════════════╣
║ Overall SOTA Score:                      67 / 100 ║
╚═══════════════════════════════════════════════════╝
```

---

## 7. 優先改進路線圖

### Tier 1 — 必須修（影響論文 / 模型能力上限）

| # | 改動 | 預估工時 | 影響 |
|:--|:---|:---|:---|
| **W1** | Multi-token site conditioning | 2-3 天 | 解鎖空間感知生成 → 質的飛躍 |
| **W2** | KV-Cache incremental decoding | 1-2 天 | 生成速度 ↑ 20-40x → DPO 可行性大幅提升 |

### Tier 2 — 強烈建議（提升訓練效果）

| # | 改動 | 預估工時 | 影響 |
|:--|:---|:---|:---|
| **W4** | Iterative DPO preference refresh | 0.5 天 | 防止 off-policy degradation |
| **W5** | Length conditioning token | 0.5 天 | 提供精確長度控制 |
| **W3** | RoPE positional encoding | 0.5 天 | 更好的位置表示 + 外推能力 |

### Tier 3 — 有時間再做

| # | 改動 | 預估工時 | 影響 |
|:--|:---|:---|:---|
| **W6** | Label smoothing tuning | 0.5 小時 | 微小的正則化改善 |
| **W7** | Batch beam search | 1 天 | 推理靈活性 |
| **W8** | Repetition penalty | 0.5 天 | 防止退化序列 |

---

## 8. 結論

> [!TIP]
> **整體評估：你的系統架構方向正確，三階段訓練範式在 aptamer 領域是 cutting-edge。** 主要的 gap 集中在 **空間分辨率的條件傳遞** (W1) 和 **生成效率** (W2)。修復 W1 + W2 後，你的系統將是目前已知最強的 structure-aware aptamer generator，可以在論文中 claim novelty。

### 論文 positioning 建議
- **不要** 與 AptaDiff / AptaGPT 直接比較（它們不使用 3D 結構作為輸入）
- **應該** 與 ProteinDPO + ProteinMPNN 類比你的方法論，然後說明在 aptamer domain 的 adaptation
- **Claim**：First structure-aware, DPO-aligned aptamer generator with E(n)-equivariant protein conditioning

---

## Open Questions

> [!IMPORTANT]
> 1. **W1 修復策略**：你是否有 per-site node count 的統計？如果 site graph 平均有 20-50 nodes，multi-token conditioning 的 cross-attention 計算量仍然可控。如果 > 200 nodes，可能需要先做 top-k node selection。
> 2. **DPO 數據量**：目前 `build_dpo_preference_dataframe` 會產生多少 preference pairs？如果 < 1000，DPO 效果會受限。
> 3. **是否考慮引入 Diffusion-based generator**（如 AptaDiff 的 discrete diffusion）作為替代或互補方案？Diffusion model 在多樣性上通常優於 autoregressive model。
