# AptaGen-3D: 基於結構導向的核酸適體 (Aptamer) 生成設計框架

> **注意**：本專案為長期迭代的生醫資訊研究工程 (Research Engineering Project)，旨在探索「非 SELEX」的計算輔助適體設計路徑。本文件旨在闡述系統設計背後的科學動機、演算法選擇邏輯以及實驗方法論，可作為碩士論文或技術報告的基礎架構。

## 1. 專案目的與背景 (Project Background & Motivation)

### 1.1 從「演化篩選」到「理性設計」的典範轉移
核酸適體 (Aptamers) 是具備特定三維結構的單鏈寡核苷酸 (ssDNA/RNA)，因其高親和力與高特異性被稱為「化學抗體」。長期以來，適體的開發主要依賴 **SELEX (Systematic Evolution of Ligands by Exponential Enrichment)** 技術。然而，SELEX 本質上是一種「試誤法 (Trial-and-Error)」的演化過程，存在以下科學與工程上的根本侷限：

1.  **黑盒子性質 (Black Box Nature)**：SELEX 僅能告訴我們「哪條序列會結合」，卻無法解釋「為什麼結合」。缺乏對分子結合機制 (Binding Mechanism) 的理解，使得後續的序列優化 (Optimization) 如同大海撈針。
2.  **隨機性與低效率**：依賴初始文庫的隨機多樣性，且 PCR 擴增過程中存在偏好性 (Bias)，容易遺失結構不穩定但親和力強的序列。濕實驗週期長（數週至數月）、成本高昂。
3.  **缺乏結構洞察**：傳統流程通常在篩選結束後才進行二級/三級結構預測，這與現代藥物設計「結構決定功能 (Structure Determines Function)」的核心原則背道而馳。

### 1.2 本專案目標
**AptaGen-3D** 旨在建立一個 **Structure-Guided (結構導向)** 的生成式深度學習框架。我們提出一項核心假設：**「若能精確編碼標靶蛋白表面的物理化學特徵 (Physicochemical Fingerprints)，應能透過幾何深度學習 (Geometric Deep Learning) 直接逆向生成與之互補的適體 3D 結構與序列。」**

這標誌著適體開發從「實驗發現 (Discovery)」向「計算設計 (Computational Design)」的轉型，類似於蛋白質設計領域中 AlphaFold 或 RFdiffusion 所帶來的變革。

## 2. 核心工程與科學挑戰 (Engineering & Scientific Challenges)

在開發過程中，我們識別出三個阻礙計算適體設計的關鍵科學難題，這也是本專案程式碼架構 (Architecture) 演進的主要驅動力：

### 2.1 序列與結構的語義鴻溝 (The Sequence-Structure Gap)
*   **問題**：DNA 不僅僅是 A/T/C/G 的一維字串，而是一個帶有高度電荷的彈性聚合物。適體與蛋白的結合涉及複雜的「誘導契合 (Induced Fit)」與「形狀互補 (Shape Complementarity)」。
*   **挑戰**：僅使用一維序列模型 (如傳統 Transformer) 難以捕捉三維空間中的遠距離交互作用 (Long-range interactions) 與構象變化。

### 2.2 靜電特徵的主導性 (Dominance of Electrostatics)
*   **問題**：DNA 骨架帶有高密度的負電荷 (Polyanionic nature)。這使得適體與蛋白的結合主要受靜電交互作用 (Electrostatic Interactions) 驅動，而非僅僅是范德瓦爾力或氫鍵。
*   **挑戰**：現有的蛋白質對接模型 (Protein-Ligand Docking) 多針對不帶電的小分子藥物設計，直接套用會忽略 DNA 特有的強靜電場效應，導致預測出的結合位點不準確。

### 2.3 專一性與偽陽性 (Specificity & The Decoy Problem)
*   **問題**：蛋白質家族成員往往具有高度相似的結構域 (Domains)。一個針對 Thrombin 設計的適體，極易誤結合到其他絲氨酸蛋白酶 (Serine Proteases) 上。
*   **挑戰**：單純的最佳化「結合親和力 (Affinity)」會導致模型傾向於生成能夠「黏」在任何帶正電表面的非專一性序列 (Sticky binders)，這在臨床上會導致嚴重的脫靶效應 (Off-target effects)。

## 3. 文獻回顧與技術選擇邏輯 (Methodology & Rationale)

針對上述挑戰，我們採取了以下技術路線，每一步決策均有文獻與理論支持：

### 3.1 為何超越一維序列模型？ (Beyond 1D Sequence Models)
*   *文獻支持*：結構生物學中的「鎖與鑰匙 (Lock and Key)」模型指出，結合親和力源自於介面原子間的精確排列。
*   *本專案決策*：我們不將 DNA 視為文本 (Text)，而是視為**圖 (Graph)** 或 **點雲 (Point Cloud)**。在訓練階段，我們明確引入 **DNA 的 3D 結構座標**作為監督訊號，迫使模型學習空間對接規則，而非統計語言規律。

### 3.2 物理感知的人工智慧 (Physics-Informed AI)
*   *文獻支持*：純數據驅動的深度學習模型容易發生「過度擬合 (Overfitting)」，即產生物理上不合理的原子碰撞或接觸。引入物理約束作為「歸納偏差 (Inductive Bias)」可顯著提升泛化能力 (Bronstein et al., 2021)。
*   *本專案決策*：我們整合了傳統計算化學工具 **APBS (Adaptive Poisson-Boltzmann Solver)**。
    *   **作用**：求解泊松-波爾茲曼方程，精確計算蛋白表面的靜電勢能分佈。
    *   **整合方式**：將靜電勢能、SASA (溶劑可及表面積)、氫鍵供受體等物理參數，映射為 Graph Neural Network (GNN) 的節點特徵 (Node Features)。這確保模型「看懂」的不只是幾何形狀，還有看不見的力場。

### 3.3 對比學習解決專一性問題 (Contrastive Learning for Specificity)
*   *文獻支持*：在電腦視覺與藥物發現中，Contrastive Learning (如 SimCLR, MoCo) 已證明能有效學習具備區辨力的特徵表示 (Latent Representation)。透過 "Hard Negative Mining"，模型能學會區分細微差異。
*   *本專案決策*：我們設計了雙階段訓練策略：
    *   **Pre-training**: 使用 PDB 大規模複合物數據，學習通用的分子間交互作用語法。
    *   **Fine-tuning (Contrastive)**: 建構「正樣本 (Target Protein)」與「困難負樣本 (Hard Negatives, 如同源蛋白或血清蛋白)」。訓練目標是最大化適體與 Target 的特徵相似度，同時最小化與 Decoys 的相似度。這模擬了真實生理環境中的競爭性結合。

## 4. 系統整體架構總覽 (System Architecture)

本系統採用多模態圖神經網路 (Multimodal Graph Neural Network) 架構：

```mermaid
graph TD
    subgraph "Input Processing"
    A[Target Protein PDB] --> B1(Geometric Cleaning & Energy Minimization)
    A --> B2(Surface Pocket Extraction - fpocket)
    end

    subgraph "Feature Engineering (Physics + Semantics)"
    B1 --> C1[Electrostatics Field - APBS]
    B1 --> C2[Hydrophobicity & H-Bonds]
    B1 --> C3[Evolutionary Embeddings - ESM-2]
    end
    
    subgraph "Graph Construction"
    C1 & C2 & C3 --> D[Surface Interaction Graph]
    D --"Nodes: Residues / Edges: Spatial Neighbors"--> E[GNN Encoder]
    end
    
    subgraph "Generative Model (Dual-Stage)"
    E --> F{Training Strategy}
    F -->|Stage 1: Pre-training| G1[Global Interaction Learning]
    F -->|Stage 2: Fine-tuning| G2[Contrastive Specificity Optimization]
    end
    
    G2 --> H[Output: Aptamer Sequence & 3D Pose]
```

## 5. 詳細實驗 / 運算流程 (Computational Protocol)

本專案將計算流程標準化為類似濕實驗的 SOP (Standard Operating Procedure)：

### Step 0: 自動化數據策展 (Automated Data Curation)
*   **目的**：構建高品質、標準化的適體訓練數據集。
*   **方法**：開發基於 Selenium 的自動化爬蟲 (`scripts/scraping/aptagen_scraper.py`)，從 **Apta-Index** 等公共數據庫中提取數據。
*   **流程**：自動篩選 "Target Type: Protein" 與 "Chemistry: DNA" -> 提取序列與標靶資訊 -> 映射 UniProt ID -> 清洗與去重。

### Step 1: 結構修復與能量最小化 (Structural Refinement)
*   **目的**：消除 PDB 晶體結構中的偽影 (Artifacts) 與不合理的原子碰撞，還原蛋白質在溶液中的真實構象。
*   **方法**：使用 `PDBFixer` 補全缺失原子，並利用 `OpenMM` 進行 Amber 力場下的能量最小化。
*   *Script*: `scripts/feature_extraction/01_clean.py`, `02_minimized.py`

### Step 2: 結合口袋定位 (Pocket Detection)
*   **目的**：縮小搜索空間，聚焦於具備藥物結合潛力 (Druggable) 的表面區域。
*   **方法**：採用基於幾何探針的 `fpocket` 演算法偵測凹槽 (Cavities)。
*   *Script*: `scripts/feature_extraction/03_interface.py`

### Step 3: 多模態特徵張量生成 (Multimodal Feature Extraction)
*   **物理層**：呼叫 `APBS` 計算連續靜電勢能，捕捉 DNA 結合的關鍵驅動力。
*   **語義層**：利用 Meta `ESM-2` (Protein Language Model) 提取殘基的演化保守性特徵，隱含了蛋白質的功能區塊訊息。
*   *Script*: `scripts/feature_extraction/04_features.py`

### Step 4: 結構監督學習 (Structure-Supervised Learning)
*   **目的**：訓練模型預測 DNA 的空間座標與序列。
*   **方法**：將上述特徵整合為 PyTorch Geometric 圖數據。在訓練時，引入 DNA 3D 座標計算 RMSD Loss，同時對序列進行 Cross-Entropy Loss 優化。
*   *Script*: `scripts/modeling/pretrain/pretrain.py`

### Step 5: 困難負樣本微調 (Hard Negative Fine-tuning)
*   **目的**：提升適體的標靶專一性。
*   **方法**：引入 `run_hard_negative_pipeline.bat`，在 Loss Function 中加入 Contrastive Loss 項，懲罰模型對非標靶蛋白的高分預測。

### Step 6: 電腦模擬驗證與藥代動力學評估 (In Silico Validation & PK Profiling)
*   **目的**：在進入濕實驗前，篩除物理上不穩定或成藥性差的序列。
*   **方法**：使用 AptaGen-3D UI (`app.py`) 進行互動式分析。
    *   **二級結構分析 (PyFolding)**：預測 DNA 折疊，標記高穩定性 (High Folding Ratio) 區域與 G-Quadruplex 結構。
    *   **Fast Guided Docking (隱式溶劑)**：利用 OpenMM + GBSA 隱式溶劑模型，進行 100ps+ 的快速對接與穩定性測試。
    *   **高精度結合能計算 (Single Trajectory MM/GBSA)**：
        *   **方法學**：採用標準單軌跡法 (Single Trajectory Method)，確保複合物 (Complex)、受體 (Receptor) 與配體 (Ligand) 在計算能量時使用**完全一致的空間座標**與**原子索引**。這保證了內部鍵能、角能與二面角能的物理抵消，精確提取分子間交互作用能。
        *   **穩健性**：子系統能量計算強制於 CPU 執行，避免與主模擬產生 CUDA 顯存衝突，確保大規模批次計算的 100% 成功率。
    *   **智慧推薦與排名系統 (Smart Recommendation)**：
        *   **分級制度**：根據物理化學指標分為 ⭐⭐⭐ (強力推薦)、⭐⭐ (推薦)、⭐ (可測試)。
        *   **判定基準**：結合自由能 (MM/GBSA ≤ -25 kcal/mol)、結構穩定性 (Drift < 1.5nm) 與 MD 狀態 (STABLE_BINDER) 的綜合判定。
    *   **SPR 模擬 (Tethering)**：支援模擬表面電漿共振 (SPR) 實驗中的晶片固定效應，支援 5' 或 3' 端點固定，評估空間障礙對結合的影響。
    *   **藥代動力學 (PK)**：自動計算分子量、迴轉半徑，評估腎臟清除率並建議 PEGylation 策略。

## 6. Codebase 結構說明 (Code Structure)

```text
C:\Users\User\Desktop\mLab\code\project\
├── APBS-3.0.0_Windows\       # [Physics Engine] 靜電勢能計算核心
├── bat\                      # [Pipeline] 自動化批次處理腳本
├── data\                     # [Dataset] 訓練數據
├── scripts\                  # [Core Logic]
│   ├── scraping\             # [Data Curation]
│   ├── feature_extraction\   # [Feature Eng.]
│   ├── modeling\             # [AI Model]
│   ├── docking\              # [Simulation] Docking & SPR Simulation
│   │   ├── parameterized_docking.py  # 核心對接引擎 (OpenMM)
│   └── analysis\             # [Validation] 結構分析與驗證
│       ├── analyze_structure_simple.py # Nussinov 演算法
│       └── comprehensive_validator.py  # 綜合驗證腳本
├── app.py                    # [UI] AptaGen-3D Streamlit 互動介面
├── run_ui.bat                # [UI] 啟動腳本
└── checkpoints\              # [Model Artifacts] 訓練權重
```

## 7. 使用方式 (Usage)

### 7.1 啟動圖形化介面 (Graphical User Interface)
本專案提供基於 Streamlit 的全功能圖形介面，適合實驗室人員使用：

```cmd
:: 啟動 AptaGen-3D UI
run_ui.bat
```

**功能模組:**
1.  **Tab 1 (Design)**: 入蛋白質 PDB，設定生成參數 (溫度、Top-P)，即時生成候選適體。
2.  **Tab 2 (Validation)**:
    *   **結構分析**: 自動計算折疊率與穩定性。
    *   **SPR 模擬**: 勾選固定端點 (5'/3')，模擬晶片結合情境。
    *   **Fast Docking**: 使用物理引導力場 (Steering Force) 進行對接，判斷結合穩定性 (Stable/Loose/Washed Away)。

### 7.2 執行完整 Pipeline (Command Line)
若需批次重新訓練或處理數據，可使用批次腳本：

```cmd
bat\run_hard_negative_pipeline.bat
```

## 8. 實驗驗證與系統更新 (Experimental Validation & Updates)

### 2026/02/01 更新：Fast Guided Docking 與 SPR 模擬
我們大幅改進了後端篩選引擎 (`parameterized_docking.py`)，引入了更符合物理現實的模擬步驟：
1.  **Implicit Solvent (GBSA)**: 採用隱式溶劑模型取代顯式水分子，運算速度提升 50 倍，使即時篩選成為可能。
2.  **Simulated Annealing (SA)**: 引入「加熱-冷卻」循環 (400K -> 300K)，確保 DNA 在對接前形成正確的三級結構 (Folding)。
3.  **Guided Docking**: 加入物理牽引力 (Steering Force)，引導適體進入結合口袋，避免了過去隨機擺放導致的假陰性。
4.  **SPR Tethering**: 模擬 SPR 晶片固定效應，強制固定 DNA 5' 或 3' 端，幫助實驗者預判固定方向對親和力的影響。

## 9. 未來方向 (Roadmap)

*   **End-to-End Differentiable Physics**: 嘗試將 APBS 求解器替換為基於神經網路的快速近似 (Neural Physics Approximation)，實現全流程可微分。
*   **Generative Diffusion Models**: 探索將目前的 GNN Decoder 升級為 SE(3)-Equivariant Diffusion Model，以生成更多樣化且符合物理約束的 DNA 骨架結構。

---
*Last Updated: 2026/02/01 - For Academic Research Use Only*
