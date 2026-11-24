# CONIPHER 的 truncal 比例 0.5 從哪來、還算不算合理（2026-11-21）

問題（使用者 2026-11-21）：CONIPHER 模擬預設一半 SNV 在 main clone（`prop_truncal_snvs = 0.5`），有什麼根據？diplosim 沿用它（`diplosim/src/params.rs:16`），合不合理？
做法：4 個 subagent（CONIPHER 出處、真實腫瘤文獻、其他模擬器與理論、本 repo 實測）。標〔核對〕的是主 agent 回原文或程式逐字確認過；其餘標〔subagent〕。用到的會議：11-18（固定參數 3 clones／1,000 SNV／深度 60／purity 1.0；會議沒討論過 truncal 比例）。

## 結論

1. **0.5 沒有根據，只是函式預設值。** `tx_simulation()` 的 `prop_truncal_snvs=0.5`（`TRACERx_simulation_tool/src/simulate.py:20`）從第一次上傳（commit `e353a36`，2022-04-26，message「tracerx_sim tool」）就在，之後沒改過；程式、README、論文都沒寫理由。同檔範例函式用 0.6（`simulate.py:132`）。〔核對〕
2. **CONIPHER 自己做 benchmark 不用 0.5。** 批次流程 `src/make_simulation.py` 每份模擬從 `data/TRACERx_data.tsv` 的 `%MutTruncal` 隨機抽一位病人的值，只取 < 0.90（`:11`、`:54`、`:92`）〔核對〕。Frankell 2023 Methods 也寫 truncal 比例照 TRACERx 421 經驗分布、限制 < 90%〔subagent 讀 PMC10115649〕。
3. **TRACERx 表的統計（主 agent 重算）**：383 位病人，中位數 0.69、平均 0.642、IQR 0.49–0.83、範圍 0.05–1.00；< 0.90 的 327 位中位數 0.63；≤ 0.5 的只占 26%。〔核對〕
   - 這張表是真實 TRACERx 資料：2024-01-08 commit「update tracerx data」加入，病人編號 CRUK0001…；舊的隨機表另存 `simulated_TRACERx_data.tsv`（50 位，中位數 0.535）。README:48 說「randomly simulated dataset」是 2022 年寫的，沒更新〔核對〕。GitHub issue #1 維護者 2024-01-08 回覆已換成真實數據〔subagent〕。
4. **真實腫瘤（文獻，都是 short read，只當背景）：主幹比例多在 0.5 以上，但隨癌別差很大。**

| 研究 | 資料 | 主幹／clonal 比例 | 狀態 |
|---|---|---|---|
| Zhang 2014（肺腺癌，11 例） | 多區域 WES | 平均 76% 在所有區域 | 〔核對〕PMC4354858 |
| de Bruin 2014（NSCLC，7 例） | 多區域 | 中位數約 70%（37–96%） | 〔核對〕PMC4636050 |
| Jamal-Hanjani 2017（TRACERx，100 例） | 多區域 WES | 中位數約 70%（30% subclonal） | 〔subagent，二手來源〕 |
| Murugaesu 2015（食道腺癌，8 例） | 多區域 | 中位數約 44%（31–87%） | 〔核對〕PMC4529488 |
| Gerlinger 2014（ccRCC，10 例） | 多區域 | 平均約 33%（8–72%），僅非同義突變 | 〔核對〕PMC4636053 |
| Dentro 2021（PCAWG，1,705 例） | 單一樣本 WGS | 各癌別平均約 39%（pilocytic）到 94%（肺鱗癌） | 〔subagent 讀全文〕 |
| Gerstung 2020（PCAWG） | 單一樣本 WGS | 全部突變合計 83% clonal（高突變腫瘤占比重） | 〔subagent 讀全文〕 |
| Raynaud 2018（TCGA，約 6,000 例） | 單一樣本 WES | 多數癌別平均 30–60% | 〔subagent 讀全文〕 |
| Wang 2014（乳癌，2 例） | 單細胞 | 約 72%（TNBC）、44%（ER+），僅編碼區 | 〔subagent 讀全文〕 |

5. **本 repo 實測**（細胞株）：HG008 8 株參考樹 0.62（7,784／12,580）`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/`；HCC1395 SEQC2 CCF ≥ 0.8 約 0.75；今天 HCC1395 haploclone 重建 0.66–0.81。〔實測〕long read 腫瘤量 truncal 比例的論文：搜尋範圍內沒找到。
6. **其他模擬器沒有共識**〔subagent 讀程式〕：固定比例（CONIPHER、tHapMix）；trunk 只是均分的一群（Pairtree 中位數 10%、PhyloWGS、PhyClone）；SNV 數和枝長或分裂次數成正比（PSiTE、SISTEM、HeteroGenesis、CancerSim、CALDER）。
7. **觀測值不等於真值參數。** 單一樣本高估 clonal（Dentro：多區域前列腺中 26% 的 subclonal 在單一樣本看起來像 clonal）；低 CCF subclone 有 14–21% SNV 測不到；neutral tail（Williams 2016）讓「真正的」subclonal 數隨偵測下限改變。〔subagent 讀全文〕

## 對 diplosim 的意義〔推論〕

- 0.5 落在真實範圍內（像 ccRCC、食道腺癌、chromophobe RCC），但偏向 heterogeneous 那端；多數研究較多的癌別（肺、鱗癌）約 0.7 以上。
- 它直接影響群數找回：trunk 越大，subclone 的 SNV 越少，越難分出來。報告重建結果時要寫明 truncal 比例是固定 0.5。

## 候選方案（依 M1，帶到週會，不實作）

| 方案 | 做法 | 優點 | 風險 |
|---|---|---|---|
| A 維持 0.5 | 不改，報告寫明是 CONIPHER 函式預設、沒有生物根據 | 和既有實驗可比 | 偏 heterogeneous，可能低估重建難度以外的情境 |
| B 照 CONIPHER benchmark 抽 | 每棵樹從 TRACERx `%MutTruncal`（< 0.90）抽 | 和 CONIPHER 論文做法一致；涵蓋 0.05–0.9 | NSCLC、short-read 多區域資料（只當參數來源）；結果變異變大 |
| C 掃描變因 | 固定幾個值（如 0.3／0.5／0.7／0.9）分開報告 | 能回答「truncal 比例怎麼影響群數找回」 | 和 P5「先單純條件」衝突，應排在說清楚基本驗證之後 |
| D 和枝長成正比 | SNV 數依分裂次數產生 | 符合 neutral 理論 | 碰到暫停中的突變速率／timing 主題，不建議現在做 |

## 沒做的

- Dentro 2021 各癌別中位數（Fig S4）、TRACERx 2017 原文的中位數與範圍、Frankell 2023 的世代中位數：沒有從圖或補充資料取出。
- CONIPHER Supplementary Methods 4、Zenodo 10.5281/zenodo.10048164 的實際抽樣值：沒讀。

## 補查（2026-11-22）：`TRACERx_data.tsv` 是不是真實資料

結論：是從 TRACERx421 真實病人整理出的摘要表（每位病人一列統計量），不是模擬病人。證據：
1. 〔論文，主 agent 逐字核對 PMC10115649 網頁全文〕Frankell 2023 Methods「A realistic simulation framework for tumour evolution」：“we set a number of minimum threshold values from which to sample the TRACERx 421 sequencing data. Simulations were created with the following constraints: tumour purity >20%; number of somatic SNVs >150; and proportion of truncal mutations <90%.” 以及 “The number of mutations in the MRCA and all nodes of the phylogenetic tree were sampled from the empirical distributions of the TRACERx 421 cohort (or other datasets).”
2. 〔程式〕`src/make_simulation.py:89-94` 的三個門檻和論文逐一相同：purity `> 0.2`、`NMutations > 150`、`%MutTruncal < 0.90`，讀的檔案是 `data/TRACERx_data.tsv`。
3. 〔程式〕舊檔 `data/simulated_TRACERx_data.tsv`（2022-04）是 50 位 SIM001… 模擬病人，每位的 NSamples 都等於列數、只有 T1 區域。新檔（commit 8e84fb7，2024-01-08）是 383 位 CRUK0001–CRUK0893（不連續，缺 510 號），有 LN1–LN7 淋巴結與 T2、T3 區域，117 位的 NSamples 和列數不一致；中位深度 454×、purity 0.41，接近 TRACERx421 的 413×、0.39。
4. README 第 48 行「randomly simulated dataset … will be replaced」描述的是舊檔；2024-02-09 之後 README 只改過錯字。
5. 〔論文〕主幹定義（Frankell 2023 Methods）：“truncal mutations are defined as clonal mutations in every tumour region”。CONIPHER 論文（Grigoriadis 2024 AAM，UCL Discovery）寫模擬框架 “introduced within the TRACERx421 study”。

沒解決：為什麼是 383 位而不是 421 位（可能排除單一區域或資料不全的病人，未查 Supplementary Note）；NSamples 與列數不一致的原因。
