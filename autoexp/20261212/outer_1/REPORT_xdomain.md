（子代理原文：外圈 1 跨領域子代理；可上網；主代理未改寫）

我找到兩個能借來用的做法。兩個都只看過論文摘要和檢索結果，沒有讀全文，也還沒跑過。

**做法 1：cfDNA 組織來源解卷積，用讀數層級甲基化做 EM**
- 機制：每條讀數的平均甲基化，看成從它來源組織的分布抽出來的一個樣本。用 EM 交替做兩件事：算「這條讀數屬於哪一型」的後驗機率，再更新各型的比例和甲基化分布。
- 代表方法：CelFiE（Caggiano 2021, Nat Commun, https://doi.org/10.1038/s41467-021-22901-x ）；讀數層級版本是 CelFEER（2023, https://pmc.ncbi.nlm.nih.gov/articles/PMC10236360 ）。
- 搬過來要改的地方：
  - 隱變數從「組織」改成「clone」，單位從讀數改成 SNV。
  - 每個 SNV 的似然 = 二項（alt | depth, purity·CCF_k/2）× Π_alt reads N(m_r − m̄_ref; μ_k, σ)。
  - m̄_ref 是同一位點 ref 讀數的平均甲基化，先減掉它，扣除位點本身的甲基化差異。
- 30 分鐘怎麼試：拿 diplosim 的帶甲基化輸出，對 CCF 相近的兩群跑 numpy 版 EM，跟只用 VAF 的版本比 clone 數和 ARI。

**做法 2：宏基因組 binning，把 coverage 和組成特徵串起來一起分群**
- 機制：單一特徵分不開的 bin，靠另一個獨立特徵拉開。做法是特徵標準化後用 GMM 分群，K 自動選。
- 代表方法：CONCOCT（Alneberg 2014, Nat Methods, https://pubmed.ncbi.nlm.nih.gov/25218180/ ）。
- 搬過來要改的地方：每個 SNV 組一個向量 [logit VAF, Δmeth = alt 讀數平均甲基化 − ref 讀數平均甲基化]，按 alt 讀數數量給權重。
- 30 分鐘怎麼試：用 sklearn 的 BayesianGaussianMixture，比較只用 VAF 和加上 Δmeth 兩種。

**風險**：前提是 clone 之間真的有甲基化差異。如果 diplosim 只在少數 DMR 給差異，Δmeth 大多是雜訊。建議先畫一張「Δmeth 依真值 clone 分組」的箱型圖，再決定要不要做。

**沒採用的方向**：病毒 quasispecies 重建靠讀數共現，haploclone 的 `--pair-pool` 已經在用。單細胞 demultiplexing 需要 barcode，這裡用不上。
