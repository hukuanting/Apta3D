# AptaGen-3D: 基於結構生物學與幾何深度學習的適體從零設計系統
**(AptaGen-3D: De Novo Aptamer Design via Structural Biology & Geometric Deep Learning)**

---

## 1. 專案背景與科學願景 (Background & Scientific Vision)

### 1.1 傳統困境：盲人摸象的序列篩選
核酸適體 (Aptamer) 是由 20-60 個核苷酸組成的單股 DNA 或 RNA 序列，能摺疊成特定的三維結構 (如 G-quadruplex, Hairpin)，並以極高的親和力 (Kd ~ nM/pM) 與特異性結合靶標分子。

*   **SELEX 的運作原理**：
    指數富集配體系統進化技術 (Systematic Evolution of Ligands by Exponential Enrichment) 通過構建一個龐大的隨機序列庫 ($10^{14}$ 種序列)，反覆進行「結合-洗脫-擴增」的循環。
*   **SELEX 的致命缺陷**：
    1.  **隨機性過高**：對於表面平坦或帶負電的蛋白質區域，隨機庫中可能根本不存在有效的結合序列。
    2.  **缺乏物理導向**：SELEX 過程完全是一個「黑盒子」，我們無法控制適體結合在蛋白質的哪個具體位置 (Epitope)。這對於需要阻斷特定交互作用 (如阻斷 PD-1/PD-L1) 的藥物開發是致命傷。
    3.  **實驗資源消耗**：平均需要 8-15 輪篩選，耗時數月，且極度依賴實驗人員的經驗。

### 1.2 我們的解決方案：結構導向理性設計 (Structure-Guided Rational Design)
**AptaGen-3D** 提出了一種模仿「鎖與鑰匙 (Lock and Key)」模型的生成範式。

*   **核心假設**：
    生物分子的結合並非隨機，而是遵循嚴格的物理化學法則。如果我們能精確描述蛋白質表面的「鎖孔 (Pocket)」特徵（形狀互補、電荷互補、氫鍵供受體分佈），理論上我們就能反向設計出完美的「鑰匙 (Aptamer)」。

*   **生成式 AI 的角色**：
    利用深度學習模型 (Geometric Deep Learning) 作為翻譯器，將蛋白質的 **3D 幾何語言** 翻譯成核酸的 **1D 序列語言**。
    
> *"Structure dictates Function. If we can understand the Lock (Protein Pocket) physically and semantically, we can design the Key (Aptamer) computationally."*

---

## 2. 科學基礎與技術背書 (Scientific Foundation)

本專案站在巨人的肩膀上，整合了當前結構生物學與深度學習領域的最前沿技術，以確保方法的科學性與前瞻性。

### 2.1 參考技術 (State-of-the-Art References)
*   **RoseTTAFold2NA (Baek et al., Nature Methods 2024)** [核心參考]
    *   **啟發**：證明了深度學習可以精確預測蛋白質-核酸複合物的 3D 結構。
    *   **應用**：本專案採用類似的幾何坐標建模與注意力機制來處理蛋白質-DNA 交互作用。
*   **AlphaFold 3 (Google DeepMind, Nature 2024)**
    *   **啟發**：展示了 Diffusion Model 與幾何深度學習在處理廣義生物分子 (包括 DNA/RNA/Ligand) 上的強大潛力。
    *   **應用**：我們借鑒了其對原子級點雲 (Point Cloud) 的處理方式，直接對原子坐標進行特徵提取。
*   **ESM-2 (Meta AI, Science 2023)**
    *   **啟發**：蛋白質語言模型 (PLM) 能捕捉深層的演化語義。
    *   **應用**：我們利用 ESM-2 (650M) 提取蛋白質殘基的演化特徵，讓模型理解哪些區域是功能上保守的關鍵位點。
*   **Geometric Deep Learning (GDL)**
    *   **應用**：利用 Graph Neural Networks (GNN) 處理非歐幾里得空間數據 (蛋白質表面)，比傳統 CNN 更適合處理 3D 分子結構。

---

## 3. 深度學習方法論詳解 (Deep Learning Methodology)

### 3.1 數據工程 (Data Engineering)
深度學習模型的上限取決於數據質量。我們建立了一套嚴格的資料處理流水線：

*   **資料清洗 (Curated Cleaning)**：
    *   原始 PDB 往往包含缺失原子、水分子與結晶偽影。
    *   我們引入 **PDBFixer** 與 **OpenMM** 進行物理能量最小化 (Energy Minimization)，修復缺失側鏈並消除原子碰撞，確保輸入模型的結構在物理上是合理的 (Physically Plausible)。
*   **資料增強 (Data Augmentation)**：
    針對生物數據稀缺的問題，我們實施了激進的增強策略：
    *   **幾何變換**：對原子坐標進行隨機旋轉 (SO3 Rotation) 與微小位移噪聲 (Gaussian Noise, std=0.05)，強迫模型學習旋轉不變性特徵。
    *   **序列增強**：利用 DNA 雙股互補特性，將序列的反向互補鏈 (Reverse Complement) 作為獨立樣本訓練，數據量瞬間翻倍。
    *   **特徵遮罩**：隨機 Mask 掉部分節點特徵，模擬數據缺失情況，提升模型魯棒性。

### 3.2 特徵工程：多模態早期融合 (Multimodal Early Fusion)詳解
深度學習在生物問題上的成功，往往歸功於如何正確地「表徵 (Represent)」生物分子。我們採用 **Early Fusion** 策略，因為它允許模型在最底層就學習「結構」與「語義」的非線性交互。

#### A. 物理幾何圖譜 (Geometric Graph, 31-dim)
我們將蛋白質視為一個幾何圖 $G=(V, E)$，其中節點 $V$ 代表原子，邊 $E$ 代表化學鍵或空間鄰居。
*   **幾何座標 (Coordinates)**: $x_i \in \mathbb{R}^3$。我們不直接輸入絕對座標 (因其不具旋轉不變性)，而是構建 **局部坐標系 (Local Coordinate Frames)** 來描述相對位置。
*   **物理化學場 (Physicochemical Fields)**:
    1.  **靜電勢 (Electrostatics)**: 使用 Poisson-Boltzmann 方程 (透過 APBS 求解) 計算表面電荷。這是 DNA 結合最關鍵的特徵，因為 DNA 骨架帶強負電，傾向於結合正電口袋。
    2.  **疏水性 (Hydrophobicity)**: 使用 Kyte-Doolittle 量表映射。疏水效應是驅動蛋白質摺疊與複合物穩定的主要熵力 (Entropy-driven force)。
    3.  **溶劑可及性 (SASA)**: 計算每個原子被半徑 1.4Å 水探針接觸的面積。這區分了「表面殘基 (可結合)」與「核心殘基 (結構支撐)」。
    4.  **氫鍵能力 (H-bond Capability)**: 明確標記氫鍵供體 (Donor) 與受體 (Acceptor)，這是形成特異性鹼基對識別 (Base-pair recognition) 的基礎。

#### B. 演化語義向量 (Evolutionary Embeddings, 640-dim)
為什麼需要語言模型？因為物理特徵有時具有欺騙性。兩個口袋可能形狀電荷完全一樣，但一個是功能位點，另一個只是隨機形成的凹槽。
*   **ESM-2 模型原理**:
    ESM-2 是一個在大規模蛋白質序列庫 (UniRef) 上訓練的 Transformer 掩碼語言模型 (Masked Language Model)。
    $$ L(\theta) = \sum_{i} \log P(x_i | x_{\setminus i}; \theta) $$
    它學會了氨基酸之間的共演化模式 (Co-evolution)。如果某個殘基在演化上高度保守，或者總是與另一個殘基共同突變，這通常暗示了它們具有重要的功能或結構意義。
*   **特徵映射**:
    我们将 ESM-2 輸出的殘基層級向量 $h_{res} \in \mathbb{R}^{640}$ Project 到該殘基所屬的所有原子上。
    $$ h_{atom} = \text{Broadcast}(h_{res}) $$

**融合結果 (Fusion)**：
最終輸入 GNN 的原子特徵向量 $h_{input}$ 為：
$$ h_{input} = [h_{geo} \parallel h_{esm}] \in \mathbb{R}^{31+640} $$
這保證了模型在處理每一個原子時，既知道它的「物理狀態」，也知道它的「演化地位」。

### 3.3 模型架構：AptaGen-3D (Model Architecture) 深度解析
模型採用 **Conditional Autoregressive Transformer** 架構。我們將問題定義為：給定條件 $C$ (蛋白質結構)，生成序列 $Y = (y_1, ..., y_T)$ 的概率最大化。
$$ P(Y|C) = \prod_{t=1}^{T} P(y_t | y_{<t}, C) $$

#### 1. 聚光燈機制 (Spotlight Mechanism)
*   **數學定義**：
    設蛋白質原子集合為 $P = \{a_1, ..., a_N\}$，靶位中心為 $c \in \mathbb{R}^3$。
    聚光燈函數 $S(P, c)$ 定義為：
    $$ S(P, c) = \{ a_i \in P \mid \| pos(a_i) - c \|_2 < 20\text{Å} \} $$
    這相當於一個三維空間的 Hard Attention，強迫模型忽略遠端的雜訊，只關注結合口袋內的局部環境。

#### 2. 三路編碼器 (Tri-Stream Encoder)
我們並不僅僅是將特徵串接，而是透過三個通道處理異質資訊：

*   **幾何編碼器 (Geometric Encoder)**：
    採用 **TransformerConv (GNN)** 進行消息傳遞 (Message Passing)。對於原子 $i$，其第 $l$ 層的特徵更新公式為：
    $$ h_i^{(l+1)} = \text{Norm}\left( h_i^{(l)} + \sum_{j \in \mathcal{N}(i)} \alpha_{ij} W_{val} h_j^{(l)} \right) $$
    其中 $\alpha_{ij}$ 是注意力係數，由 Query-Key 機制計算：
    $$ \alpha_{ij} = \text{softmax}_j \left( \frac{(W_Q h_i)^T (W_K h_j)}{\sqrt{d}} \right) $$
    **物理意義**：這模擬了原子間的相互作用力場。若兩個原子在空間上鄰近且化學性質互補 (如正負電)，注意力權重 $\alpha_{ij}$ 就會變大，訊息流動增強。

*   **語義適配器 (Semantic Adapter)**：
    一個 MLP 網路由，將 ESM-2 的高維特徵壓縮並對齊到幾何特徵的維度空間。

#### 3. 雙重上下文解碼器 (Dual-Context Decoder)
解碼器負責生成核酸序列。我們修改了標準 Transformer，引入了兩個並行的 Cross-Attention 層：

1.  **Structural Cross-Attn**: $Q=Seq, K=V=GNN_{out}$。模型詢問：「現在生成的這個鹼基，結構上放得進口袋嗎？」
2.  **Semantic Cross-Attn**: $Q=Seq, K=V=ESM_{out}$。模型詢問：「這個位置在演化上通常結合什麼？」

最終輸出經過 Softmax 得到下一個核苷酸的概率分佈。

---

## 4. 訓練策略與優化 (Training Strategy)

### 4.1 課程學習 (Curriculum Learning)
我們設計了三階段漸進式訓練 (Three-Phase Gradual Unfreezing)，模仿人類「由淺入深」的學習過程：
*   **Phase 1 (Frozen Encoder)**：凍結結構編碼器，只訓練解碼器。讓模型先學會「什麼是合法的 DNA 序列」(語法學習)。
*   **Phase 2 (Partial Unfreeze)**：解凍編碼器頂層。讓模型開始學習「如何根據結構特徵調整序列」(條件關聯)。
*   **Phase 3 (End-to-End)**：全面解凍。微調底層特徵提取器，適應適體結合的特殊物理規律 (如強靜電依賴)。

### 4.2 特殊損失函數設計 (Advanced Loss Functions)
由於生物實驗數據極其昂貴 (本專案僅使用 421 筆高品質數據)，我們必須通過精巧的 Loss 設計來榨乾每一個樣本的價值。

#### A. 親和力感知損失 (ipTM-Gated Kd Loss)
傳統模型只學序列生成，忽略了結合強度。我們引入多任務學習，但加入了一個關鍵的 "信心閘門 (Confidence Gate)" —— ipTM 分數 (Interface Predicted Template Modeling Score)。
$$ \mathcal{L}_{total} = \mathcal{L}_{seq} + \lambda_{kd} \cdot \bar{\mathcal{W}}_{iptm} \cdot \mathcal{L}_{mse}(Kd_{pred}, Kd_{true}) $$
其中 $\mathcal{W}_{iptm}$ 為權重係數。
*   **物理直覺**：如果 AlphaFold/RoseTTAFold 預測出的複合物結構很爛 (ipTM 低)，代表我們根本沒搞清楚結合姿勢，此時強行學習 Kd 值只會引入雜訊。因此，我們**只相信高品質結構的 Kd 監督信號**。

#### B. 一致性正則化 (R-Drop Regularization)
為了解決小樣本過擬合 (Overfitting) 問題，我們採用 R-Drop (Regularized Dropout)。
在訓練時，對同一個輸入 $x$ 進行兩次 Forward Pass，每次的 Dropout 隨機遮罩不同，得到兩個預測分佈 $P_1(y|x)$ 和 $P_2(y|x)$。
我們不僅最小化真實標籤的 CrossEntropy，還強迫這兩次預測更加一致：
$$ \mathcal{L}_{R-Drop} = \mathcal{L}_{CE} + \alpha \cdot \frac{1}{2} [D_{KL}(P_1 || P_2) + D_{KL}(P_2 || P_1)] $$
**效果**：這迫使模型學習更加平滑的決策邊界 (Smoother Decision Boundary)，顯著提升了對未見過抗原的泛化能力。

---

## 5. 專案程式碼導覽 (Codebase Guide)

本專案程式碼高度模組化，以下是關鍵腳本的功能說明：

### 5.1 數據前處理 (Data Processing)
*   `scripts/finetune/01_clean_proteins.py`: PDB 檔案標準化與清洗。
*   `scripts/finetune/02_minimize_proteins.py`: **[物理核心]** OpenMM 能量最小化。
*   `scripts/finetune/03_extract_interface.py`: 結合位點定義與提取。
*   `scripts/finetune/04_extract_features.py`: **[特徵核心]** 計算 APBS 靜電、SASA、幾何特徵。
*   `scripts/finetune/05_generate_esm2.py`: **[AI核心]** ESM-2 Embedding 生成。
*   `scripts/finetune/06_integrate_features.py`: 執行多模態 Early Fusion。

### 5.2 模型訓練 (Modeling & Training)
*   `scripts/modeling/core_models.py`: **AptaGen-3D 模型定義** (Encoder, Decoder, AffinityHead)。
*   `scripts/modeling/finetune/dataset.py`: 數據集加載器 (含增強邏輯)。
*   `scripts/modeling/finetune/losses.py`: 定義 ipTM-Gated Loss 與 R-Drop Loss。
*   `scripts/modeling/finetune/finetune.py`: 主訓練腳本 (含三階段排程)。

### 5.3 推理應用 (Inference)
*   `scripts/inference/generate_aptamer.py`: **[End-to-End Application]**
    *   輸入：PDB 檔案 + 靶位殘基 ID。
    *   輸出：AI 設計的適體序列 CSV。
    *   特點：內建所有特徵提取流程，一鍵執行，無需手動分步操作。

---

## 6. 結語 (Conclusion)

AptaGen-3D 不僅僅是一個序列生成器，它是一個嘗試理解「蛋白質-核酸語言」的物理模型。透過融合結構生物學的嚴謹性與幾何深度學習的強大擬合能力，我們期望能將核酸藥物的發現週期從「數月」縮短至「數天」，為精準醫療提供全新的工具。

---
**AptaGen-3D Team**
