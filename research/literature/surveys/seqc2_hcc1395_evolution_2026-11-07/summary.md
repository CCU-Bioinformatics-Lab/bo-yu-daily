# SEQC2／HCC1395 腫瘤演化資料調查（2026-11-07）

日期：2026-11-07。用到的會議：2026-11-04（決議 2、未決事項 2–3）。
範圍：唯讀的文獻與資料調查，由 4 個 subagent 分頭搜尋，主 agent 回原文核對關鍵數字。HCC1395 的驗證與調參在 2026-11-04 已暫停（`CLAUDE.md`），本文只盤點，不提擬合參數，也沒有改 diplosim。
標記：〔論文〕〔官方文件〕〔程式〕〔實測〕〔推論〕。全文層是本目錄的 `01`–`04`；腳本在 `scripts/`。

## 結論

1. **HCC1395 給不出真值演化樹。** 公開資料沒有 SNV 對 clone 的歸屬，PhyloWGS 的輸入與輸出也沒有公開。Fig. 4a 只有 7 個 CCF 數字。〔論文〕〔官方文件〕`01` §1.3
2. **會議說的「五個克隆群」，就是 Fang 2021 Extended Data Fig. 9a。** 它是 SuperFreq（WES）的 river plot，有 5 條色帶。主 agent 已看過圖和圖註。〔論文〕PDF p.23。使用者 2026-11-07 確認。SuperFreq 是 exome 流程，先找 SNV 與 CNA，再依 clonality 分群追蹤 clone；原本設計給同一病人的多個樣本，Fang 用的是同一 tumor 的 replicate，所以「早期／晚期」是模型排序，不是時間。〔論文〕DOI 10.1371/journal.pcbi.1007603 摘要
3. **各方法的克隆數不一致，單位也不同。** PhyloWGS 是 7 個加 2 個未畫，SuperFreq 是 5 個，HATCHet 在 21 份 WGS 中是 1／2／3 個（6／14／1 份），subHMM 有 3 個 subclonal 區段。不能合成一個「真實克隆數」。〔論文〕〔實測〕
4. **單細胞只有 CN。** 10x scCNV 有 1,270 顆細胞，每顆約 0.03×，論文沒給 cluster 數。論文說原始資料在 SRP162370，但在 ENA、SRA、FTP 都找不到。沒有單細胞 SNV、PTA、Tapestri，也沒有亞株。〔論文〕〔官方文件〕`02`
5. **公開的 long read 有 6 組，都只是原始 read。** 包括 SEQC2 PacBio／MinION、HKU、CASTLE、NYGC、PacBio Revio。都沒有逐 SNV 的 HP 或 multiplicity 公開表。PRCGAP 不含 HCC1395。〔官方文件〕〔實測〕`03`
6. **單點突變有幾項可查證的本株事實。** 都只到觀測與機制層。〔實測〕〔論文〕`04` §2、§5
   - **突變過程：** 以 SBS3（HR 缺陷）和 APOBEC 為主。
   - **APOBEC 比例隨 CCF 改變：** CCF ≥ 0.8 時是 31%，subclonal 只剩 12–14%。
   - **相鄰 SNV 同 HP 的比例：** < 100 bp 98%、100 bp–1 kb 71%、≥ 5 kb 約 50%，和 HG008、COLO829 的方向一致。
   - **高 CCF 比例：** CCF ≥ 0.8 約占 75%。
7. **病人階段和培養階段的突變分不開。** Fang 2021 自己說兩者都有，沒有人估計過比例。〔論文〕PDF p.2、p.7
8. **三批 HCC1395 都不是同一批細胞。** SEQC2、HKU、CASTLE 各自取材，而且 ATCC 曾通報某一 lot 有輕度交叉污染。所以 SEQC2 的克隆比例不能直接套到本機 ONT。〔論文〕`04` §3.2

## 對照需求表（L4）

| 項目 | 違反或符合 | 處理 |
|---|---|---|
| Fig. 4a PhyloWGS、SuperFreq、HATCHet、subHMM | 輸入是 short read bulk，違反「只用 long read」 | 只當背景，不展開 |
| 10x scCNV | 符合單細胞例外 | 只有 CN；第一階段只做 SNV，用不上 |
| Chen 2021 scRNA | 是單細胞，但 RNA 算不算例外未定 | 沒有克隆結果，不展開 |
| 6 組 long read 原始資料 | 符合 | 只是輸入，不是真值 |
| SEQC2 v1.2.1 SNV call set | 多平台真值，不是 long read 真值 | 只當位點存在的參考（既有用法） |

## 新發現與更正

| 項目 | 內容 | 核對 |
|---|---|---|
| PacBio 深度 | `PACB_T_DP` 是「variant, total」兩個值。總深度平均 47×、中位 44×，和論文 40× 相符。subagent A 原先誤讀為 13.8× | 主 agent〔實測〕 |
| HKU 的 HCC1395 | ClairS Methods：「Genomic DNA … were purchased from the American Type Culture Collection」。`docs/tumor_sample.md:27` 寫「不同實驗室的細胞培養」，HKU 這部分不對 | 主 agent 讀 PMC13441973 全文 |
| CASTLE 的 HCC1395 | DeepSomatic 與 Severus 都說 HCC1395 是例外，沒有和其他株共用同一份 DNA | subagent 讀 preprint 與 Severus；主 agent 未逐字核對 |
| ATCC 污染 | CRL-2324 Lot 62235652 有「low level of cell line cross-contamination」，污染株與比例沒寫 | 主 agent 經 WebFetch 讀回原句；Cell Death Differ correction，DOI 10.1038/s41418-018-0249-6 |
| NYGC 與本機 `ONT_Dorado` | 25 條 read 中 16 條在同位置、同長度，疑為同批 molecule 重新 basecall | subagent C〔實測〕，樣本小 |
| IGH／IGL 的 SNV 簇 | chr14、chr22 兩簇共 70 個 SNV，可能是 BL 的 V(D)J 重排造成的假 somatic | subagent D〔推論〕；IG 座標未對照 GTF |

## 對 diplosim 可能有用的地方（只列，不是方案）

這些是 HCC1395 證據能碰到的機制。要不要做、怎麼做，屬於決策點（M1），要另外列方案再由使用者選。

- **局部 cis：** < 1 kb 的相鄰 SNV 多半在同一條 HP。這和 HG008、COLO829 一致，屬於已記錄的待決項。
- **突變過程隨時間改變：** clonal 與 subclonal 的 APOBEC 比例不同。diplosim 沒有 trinucleotide context。
- **truncal 比例：** 本株 CCF ≥ 0.8 約占 75%，`prop_truncal_snvs` 的預設是 0.5。但這只是一個樣本，又有偵測截斷，依 `simulator-not-overfit` 不該拿來校正。
- **clone 比例：** Fig. 4a 反推的各 clone 專屬比例是 29、25、14、9、8、7、6、2%。這只是一個模型、一個樣本，判斷不了分布。

## 未解

1. ~~「五個克隆群」是否就是 ED Fig. 9a~~：使用者 2026-11-07 確認是。
2. scCNV 原始資料在哪：可再查 NCBI BioSample，或寫信問作者。
3. Wakhan 的 HCC1395 purity、ploidy 和片段：只在 `castle_benchmarks.tar.gz`（6.7 GB）裡，未下載。
4. HKU 和 CASTLE 兩批 HCC1395 的差異：這是新實驗，暫停中，未做（`04` §3.3）。
5. `docs/tumor_sample.md` 的來源描述要不要更正（HKU 用 ATCC gDNA、NYGC 疑同 CASTLE）。

## 給下一個讀者

- HG008 仍是唯一有單細胞 SNV 的來源（`independent_evidence_2026-11-06/summary.md`）。本調查沒有改變這個結論。
- `04` 的 HP 相鄰性、signature 分解是描述統計，用 SEQC2 真值加既有 HP 表算出，不是新的 PPC。
