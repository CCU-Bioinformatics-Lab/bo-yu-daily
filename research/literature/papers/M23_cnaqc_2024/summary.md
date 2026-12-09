# M23 CNAqc（Antonello …, Caravagna；Genome Biology 2024；bioRxiv 2021）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（期刊版；2021 bioRxiv 版沒另讀）。Additional file 1（Fig. S1–S27）沒讀；公式轉檔後只剩純文字殘段。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組關注有拷貝數時的 CCF、multiplicity、突變流失（對應問題 2）。

## 一句話

- 不是建樹工具，是**品質檢查**：用「CN＋purity＋multiplicity 應產生哪些 VAF 峰」去驗 CN 呼叫、purity、per-SNV CCF 是否自洽 [L.12、L.18]。真值來源：約 2 萬＋35 萬個合成腫瘤、單細胞 low-pass／10x 混成的 pseudo-bulk [L.36、L.39]；再套到 PCAWG、TCGA、Genomics England 共 > 4000 樣本 [L.6]。輸入：單一 bulk 樣本的 SNV 讀數、allele-specific CN、purity。單樣本：是（多樣本列為未來工作 [L.65]）。程式公開（R，GPL-3.0）。

## 方法〔論文〕

- 簡單 CNA：1:1、1:0、2:0、2:1、2:2（一次事件可達），占 PCAWG 片段約 80%、subclonal 片段約 70% [L.17]。
- 期望 VAF 峰：由 m、CCF c、purity π、nA+nB 決定 [L.19]；2:1 上 m=2 的突變發生在增益之前 [L.20]。
- 偵測到的峰和期望峰差距以「purity 單位」的 ε 判 pass／fail，例：π=0.6、ε=0.025 時接受 27.5–32.5% 的峰 [L.21]；ε 可依深度、purity 由 FPR 曲線自動選 [L.36]。
- **subclonal CNA**：限 2 個 subclone、比例和為 1 [L.102]。期望峰取決於兩 subclone 是線性還是分支關係；以遞迴產生「從 1:1 到兩種終態」的最短路徑，分別算共享與私有突變的 multiplicity 與峰位 [L.103–106]。例：2:1 與 2:0 兩 subclone、π=0.8、比例 0.75／0.25 時，兩種分支模型與線性模型的峰數與位置都不同（5 峰對 4 峰）[L.109–110]。
- **CCF 的 m 判定**：在 m=1／m=2 兩個二項分布上做混合，算每個突變潛變數的熵；熵高的 VAF 區間判為「無法定 m」，CCF 回報 NA [L.25、L.119–125]。另有「rough」法依峰的權重切中點，一律指定 m [L.126]。該片段可定 CCF 的突變比例低於門檻（預設 10%）則 fail [L.119]。

## 結果〔論文〕

- 合成資料：purity 誤差超過 ε 時 fail 率趨近 100% [L.36]。單細胞 pseudo-bulk：建議的 purity 修正與人為誤差 R²=0.88 [L.39]；鏡像 allelic imbalance（AAB vs ABB）能判出分支模型 [L.43]。
- 單細胞驗 m：CNAqc 判 13% 突變「不確定」，與單細胞多數決不一致的只有 3% [L.150]。不確定度能抓出 CCF 算錯造成的假 subclonal 群 [L.44]。
- PCAWG：2589 樣本中 2339（約 90%）在 ε=0.03 下通過 [L.47]；TCGA 約 60% 樣本的共識 purity 需 CNAqc 修正 [L.66]。可接 Sequenza 自動重跑直到通過 [L.61]。

## 限制

- 〔論文〕purity < 20%、深度 < 30×、突變少時偵峰困難 [L.67]；只處理部分 CNA 類型，因為複雜與 subclonal 片段的 m 難從 VAF 判 [L.118]。
- 〔推論〕subclonal 只允許兩個 CN 狀態；本身不分群也不建樹。

## 對本研究的意義〔推論〕

- **問題 2**：多切常是「subclonal CN 片段上 SNV 的 VAF 峰」被當成新 clone。CNAqc 的線性／分支期望峰公式可以預先算出「這些峰由 CN 造成」，把它們排除在新群之外。HP 讓這更準：知道 CN 改變在哪條 HP，每條 HP 的期望 hVAF 峰更少。
- **問題 2（m 不確定）**：熵把 m 不確定的 SNV 標 NA，而非硬塞；haploclone 可讓這些 SNV 不參與群數 LRT。
- **問題 3**：峰位比對可在真實資料（HG008、HCC1395）上先驗 CN／purity；峰寬也可順便看過度離散。
- **問題 5**：同一套峰檢查可用來比 diplosim 與真實資料的 VAF 峰形。

## autoexp 可能方向

1. **（問題 2）CN 造成的峰不開新群。** 做法：每個 subclonal CN 片段依 HP 列出線性／分支兩種模型下的期望 hVAF 峰；分群時這些峰的 SNV 先歸到對應的既有群。第一步：在 40 棵樹中多切的案例，列出多出群的中心，檢查有幾個落在預測峰 ±0.03 內。
2. **（問題 2）高熵 SNV 不參與群數決定。** 做法：對非 CN 1 HP 的 SNV 算 m 的後驗熵，熵高者在 LRT 與 EM 擬合時剔除，最後再分派。第一步：統計現有模擬中多切的群裡高熵 SNV 的占比。
3. **（問題 3）真實資料先過峰檢查。** 做法：在 HG008／HCC1395 對 1:1、2:0、2:1 片段算 hVAF 峰位與峰寬，峰位驗 purity／CN，峰寬估 ρ。第一步：一個樣本、只看 1:1 片段。

## 相關

- [M19](../M19_decifer_2021/summary.md) DeCiFer：同樣處理 subclonal CN 下的 m，但用基因型樹。
- [T25](../T25_caravagna_mobster_2020/summary.md) MOBSTER：同一實驗室（Caravagna），分群前的 neutral 尾巴。
- [M22](../M22_sclust_2018/summary.md) Sclust：CN／purity 品質決定分群成敗。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：下游建樹工具，CN 輸入錯誤會傳下去。

## 第二份讀後筆記（原 M28，2026-12-09 合併）

使用者給的 "Integrated quality control of allele-specific copy numbers, mutations and tumour purity…"（Househam … Caravagna，bioRxiv 2021 v2／v3）就是本篇的預印本，另一個 subagent 以 M28 另存了一份，現合併到 `second_reading_ex_M28/`（summary、source、fulltext 原樣保留）。M28 ID 不再使用。該份多出的方向：
- 〔問題 4〕兩群共享 subclonal CNA 時，比較線性與分支兩種拓樸的期望峰似然，當 `--pair-pool` 以外的邊證據。第一步：在真值上數相容集合 > 1 的樹裡，這條證據能涵蓋幾棵。
- 〔問題 3〕HCC1395 先用 ASCAT CN 和 purity 做峰值 QC，只留通過的分段再估 ρ（R 環境有沒有 CNAqc 未確認）。
