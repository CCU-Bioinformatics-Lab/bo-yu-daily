# 用 long read 與單細胞資料驗證 truncal 比例範圍（2026-11-27）

**問題（使用者 2026-11-26）：** truncal 比例改成範圍值（例如 0.3–0.9）後，要拿什麼資料驗證它符合真實腫瘤？優先 long read，其次單細胞；short read 只當資訊來源。

**接續：** `truncal_fraction_2026-11-21/`（範圍來源 TRACERx）、`truncal_rate_timing_2026-11-26/`（速率與 timing）。

**用到的會議：** 11-25（Q2、Q4、Q5）。

**標記：** 〔核對〕主 agent 讀原文確認；〔搜尋摘要〕只看到搜尋結果摘要；〔實測〕本 repo；〔再分析〕本檔自己算的比例，不是作者結論；〔推論〕。

## 1. 結論

1. **範圍值要用「一群腫瘤」驗證。** 要檢查兩件事：真實值大多落在範圍內（涵蓋），以及範圍沒有比真實分布寬太多（形狀）〔推論〕。
2. **目前沒找到能組成分布的 long read 或單細胞資料。** 只有 3–4 個單一腫瘤的數字（第 2 節）。這只能說「沒有落在範圍外」，不能檢查形狀。
3. **以單一細胞來看，truncal 比例比 bulk 看到的低。** 已找到的值都約 0.6，低於 bulk 觀察值（例如 HG008 bulk 1+1 主線約 98%）〔核對〕〔實測〕。這支持「真值參數應該比 bulk 觀察值低」。

## 2. 找到的資料

| 優先 | 資料 | 腫瘤數 | 每顆細胞（或每株）的 truncal 比例 | 狀態 |
|---|---|---|---|---|
| long read | 小鼠黑色素瘤 B2905，23 株單細胞衍生細胞株，ONT R10.4 | 1 | 平均 62.23% | 〔核對〕bioRxiv 原句：「Within individual sublines, on average 62.23%, 8.69% and 29.08% SNVs were clonal, sub- clonal and private」；全部 SNV 合計只有 7.89% clonal（private 多） |
| long read | HG008，8 株 | 1 | 全樹 61.9–66.0% | 〔實測〕`lab_report/hg008_tree/2026-11-26_hg008_full_tree_composition/` |
| long read | Long-Read POG，181 位病人 189 個樣本，ONT | 181 | 沒報告 | 〔搜尋摘要〕研究重點是結構變異、單倍型、甲基化 |
| long read | ROCIT，PacBio HiFi 腫瘤 | 6（未確認） | 沒報告 | 〔搜尋摘要〕preprint，用途是分辨腫瘤 read |
| 單細胞衍生 | Roerink 2018 大腸癌 clonal organoid，short read WGS | 3 | P2 約 57% | 〔核對〕PDF：P2 主幹「12,623 assigned to the trunk」；每株平均「22,291 in P2」。57% 是〔再分析〕 |
| 單細胞衍生 | 轉移性大腸癌 tumoroid，58 個 tumoroid、6 位病人（Nat Commun 2026） | 6 | 摘要寫「224 (20%) were truncal events」，分母不明 | 未讀到全文（Nature 要登入） |
| 單細胞 | Wang 2014 乳癌 | 2 | 約 72%（TNBC）、44%（ER+），只算編碼區 | 〔repo〕`truncal_fraction_2026-11-21/` |

**Roerink 2018 的其他原文：** 「Most of the additional mutation loads in cancer cells were acquired in the branches of the cancer phylogenetic tree rather than the trunk」〔核對〕。也就是說，癌細胞比正常細胞多出來的突變，大多在主幹之後才發生。

## 3. 限制

- 黑色素瘤是小鼠模型、細胞株；HG008 是細胞株；細胞株培養可能增加 private 突變。黑色素瘤論文只把 SBS17 當成培養氧化壓力的可能解釋，沒直接分析培養突變〔核對〕。
- Roerink P2 有 WGD，SNV 數受 copy number 影響；P1 是 MMR 缺失（每株平均 72,398 個），不能和 P2、P3 直接比。P1、P3 的主幹數字在補充資料，還沒取得。
- 「每株的比例」和「bulk 的比例」定義不同，不能混用。驗證時要寫清楚比的是哪一種。

## 4. 待辦

1. 取得轉移性大腸癌 tumoroid 全文（需要學校網路），讀 6 位病人的比例。
2. 查 Long-Read POG 的資料能不能取得，能不能自己算比例（第 5 節）。
3. Roerink P1、P3 的主幹 SNV 數（補充資料）。

## 5. Long-Read POG 查詢結果

**結論：Long-Read POG 目前不能直接當 long read 驗證資料。** 公開的 SNV 檔是 short read；long read 原始資料要向 EGA 申請。

- **資料：** 189 個腫瘤樣本、181 位病人、26 種癌別，ONT PromethION。腫瘤中位覆蓋 26×（haploid），normal 17.5×；腫瘤含量 21%–100%（中位 67%）〔核對，PMC11605692 Results〕。
- **樣本性質：** 76% 是轉移處 biopsy；病人在定序前接受過 0–9 線全身治療〔核對〕。是否單一區域，原文讀到的部分沒寫。
- **研究重點：** 結構變異、單倍型、甲基化。在讀到的部分沒找到 clonality、CCF 或 subclonal 重建〔核對，Methods 未逐字讀〕。
- **公開檔（2026-11-27 查 `https://www.bcgsc.ca/downloads/nanopore_pog/`）〔核對〕：**
  - `short_read/LongReadPOG_short_read_small_mutations.tar.gz`（1.0 GB）、`LongReadPOG_short_read_copy_number.tar.gz`（16 GB）：**short read** 的 somatic 小突變與拷貝數。
  - `phasing/`：基因區塊的分相統計，沒有逐個 somatic SNV 的 HP。
  - `supplementary_tables/`：樣本、治療、存活表。
  - long read 原始資料：EGA `EGAS00001001159`（〔subagent 摘要〕，是否受控存取未逐字核對）。
- **能做什麼〔推論〕：**
  - 用公開的 short read 突變＋拷貝數＋purity 算每個樣本的 clonal 比例：可以做，但違反「只用 long read」需求表，只能當範圍的資訊來源，不能當驗證參考。
  - 用 long read 自己 call 並算比例：要先申請 EGA，而且 26× 加中位 purity 67% 偵測力低，算出的是 bulk 觀察值，會高估真值。
  - 這是 bulk 觀察值，不是單細胞那種接近真值的比例；拿來驗證時，要先把模擬資料套同樣的偵測條件。
- **沒下載任何檔案。** 16 GB 的拷貝數檔下載前，先查 `docs/index.md` 和實驗室成員有沒有副本。

## 6. long read 補充搜尋（2026-11-27，subagent，結果見 `longread_search_2026-11-27.md`）

- WebSearch 14 組關鍵字（standard＋extended）：沒找到逐腫瘤報 truncal／clonal SNV 比例的人類多病人 long read 研究〔subagent 搜尋〕。
- B2905 小鼠黑色素瘤已正式發表（Nat Commun 2026, doi:10.1038/s41467-026-75172-9）；全部 SNV 合計 7.89% clonal，逐株平均 62.23%，兩個分母不同。
- ROCIT：6 個人類腫瘤（2 prostate、4 ovarian），PacBio，只寫 clonal 門檻（CCF 0.9–1.1），逐腫瘤比例可能在補充表，未讀。
- Sakamoto 2022（20 位肺癌，ONT 只用來 phasing，clonality 由 short read 推）、直腸癌 1 例 preprint、LongPhase-TO（細胞株）都沒有 truncal 比例。
- 未查：PubMed 直接檢索、各篇補充表、SMaHT、St. Jude、Severus 全文。

## 來源

- 黑色素瘤：https://www.biorxiv.org/content/10.1101/2025.08.28.672865v1.full ；正式版 https://www.nature.com/articles/s41467-026-75172-9（未讀）
- Long-Read POG：https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11605692/
- Roerink 2018：https://www.hubrecht.eu/app/uploads/2017/11/s41586-018-0024-3.pdf（doi:10.1038/s41586-018-0024-3）
- 轉移性大腸癌 tumoroid：https://www.nature.com/articles/s41467-026-74384-3
- ROCIT：https://www.biorxiv.org/content/10.64898/2026.03.03.709085v1.full
