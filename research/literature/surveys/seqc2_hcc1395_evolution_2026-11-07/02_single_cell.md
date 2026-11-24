# HCC1395／SEQC2 調查 B：單細胞與克隆結構證據

調查日期：2026-11-07。唯讀調查：沒有下載定序資料，沒有改 repo。PubMed 結果以 DOI 標示來源。
標記：〔論文〕〔官方文件〕〔推論〕。〔本機 PDF〕指 `research/hcc1395_golden_tree_research/hcc1395_golden_tree.pdf`（Fang 2021）。

## 結論

1. **HCC1395 沒有可驗證 SNV clone tree 的單細胞 DNA 資料。** 在本次來源內，單細胞 DNA 只找到 Fang 2021 的 10x scCNV。它每顆細胞約 0.03×，只能看 CN。〔論文〕〔推論〕
2. **scCNV 原始資料的位置沒有找到。** 論文說所有 raw FASTQ 在 SRP162370，但三份 run 清單都沒有這組 library。這是論文與資料庫之間的落差，還沒解開。〔論文〕〔官方文件〕
3. **Fig. 4c 沒有官方 cluster 數和比例。** 論文只寫「階層分群」和「substantial subclonal CNAs」。我從圖上讀到約 6 個區塊，這不是論文數字。〔論文〕〔推論〕
4. **其他單細胞資料只有 scRNA（Chen 2021，SRP199641）。** 它的 inferCNV 分析比較 cell type 與平台，沒有報告 HCC1395 內部的克隆結構。〔論文〕
5. **找不到單細胞衍生亞株、多代追蹤，也找不到第二棵 HCC1395 clone tree。** Fang 2021 的 PhyloWGS 樹目前沒有可比較的獨立樹。〔查詢結果見 §7〕
6. **ONT 與單細胞資料無法證明是同一批細胞，現有證據反而指向不同批。** 所有來源都追到 ATCC，但都沒寫代數。DeepSomatic 論文明寫 HCC1395 是例外，沒有用同一份培養的 DNA（這句的細節見 §5）。〔論文〕
7. **任務前提需要修正：`SRR25005626` 不是 CASTLE。** 它是香港大學的 PRJNA986292。CASTLE 的 HCC1395 tumor ONT 是 `SRR28305167`（PRJNA1086849）。`docs/tumor_sample.md` 寫的是對的。〔官方文件〕

對 N3 三層的總判斷〔推論〕：

| 層 | HCC1395 能支持到哪裡 |
|---|---|
| 觀測特徵 | scCNV 的 ploidy 與 CN 型態可用，但原始資料未定位 |
| 克隆結構 | 只有 CN 區塊的定性證據，沒有官方分群，也沒有 SNV 對應 |
| 演化路徑 | 沒有獨立證據；唯一的樹由 bulk 推論 |

目前的研究方向也暫停 HCC1395 新實驗（CLAUDE.md）。以上只當盤點，不提議新實驗或參數。

---

## 1. 10x scCNV（Fang 2021 Fig. 4b、4c）

提到 benchmark 的慣例：真值來源：無演化真值，是細胞株量測；讀長：Illumina 2×150 bp；輸入：單細胞 gDNA；生成程式：用 10x Cell Ranger DNA 1.1，分群用 Loupe scDNA browser，Fig. 4 的資料表見下。

### 數字

| 項目 | HCC1395 | HCC1395BL | 來源 |
|---|---|---|---|
| Sample 名 | `TGEN_T1` | `TGEN_N1` | 〔論文〕Zhao 2021 Online-Only Table 10，DOI 10.1038/s41597-021-01077-5 |
| Cell Ranger 細胞數 | 1,465 | 983 | 同上；Fang 2021 研究設計圖表〔本機 PDF 前 4 頁文字〕 |
| 去 noisy／S-phase 後 | 1,270 | 638 | 〔論文〕Fang 2021 Fig. 4b、4c，DOI 10.1038/s41587-021-00993-6（p. 1157） |
| total reads | 1,260,880,054 | 1,308,946,506 | 〔論文〕Zhao 2021 表 10 |
| 每細胞 mapped dedup reads（平均） | 594,492 | 831,193 | 同上 |
| CNV 解析度（中位） | 約 1.47 Mb | 未抄錄（表格文字截斷） | 同上 |
| mean ploidy（p50） | 2.75 | 1.90 | 同上 |

- 每細胞深度：594,492 × 150 bp ÷ 3.1 Gb ≈ 0.03×。逐細胞 SNV 不可行。〔推論〕
- 全部細胞合併約 871 M reads，約 42×。〔推論〕理論上可做 cluster pseudo-bulk，但在本次來源內沒找到有人做過。
- 建庫：HiSeq 4000，2×150 bp。〔論文〕Fang 2021 Methods

### 原始資料在哪

- 論文的說法：「All raw data (FASTQ files)」在 SRA `SRP162370`。〔論文〕Fang 2021、Zhao 2021 Data availability
- 實際查到的結果：
  - ENA `PRJNA489865` 共 241 runs，library name 沒有 `TGEN`，也沒有 single-cell 字樣。〔官方文件〕ENA filereport
  - SEQC2 FTP `data/reads/SRA_run_accession_list` 共 237 runs，搜尋 `tgen`、`sc`、`single`、`cnv` 都是 0 筆。〔官方文件〕
  - NCBI SRA 查 `SRP162370 AND (scCNV OR "single cell" OR CNV)` 是 0 筆。〔官方文件〕
  - NCBI SRA 查 `HCC1395 AND "genomic single cell"[Source]` 是 0 筆；ENA 同條件也是 0 筆。〔官方文件〕
  - FTP `data/` 下沒有 scCNV 目錄（目錄有 AmpliSeq_bams、DeepLearning_bams、FFG、FFX、LBP、SPP、WES、WGS、reads）。`analysis/CNVs/` 與 `orthogonal_technologies/` 也沒有。〔官方文件〕
- **容易混淆：** SRP162370 裡標題為「10X Genomics Chromium」的 22 runs（`CHR_*`，每筆 160–414 Gb）是 bulk。依庫名與數量判斷是 linked-read WGS，不是 scCNV。〔推論〕這一點沒有用 base count 驗證。
- 大小：只有 reads 數，沒有檔案。估計 tumor 約 189 Gb、normal 約 196 Gb（讀長 150 bp 計）。〔推論〕
- 是否 BAM：本次來源內沒找到 scCNV 的 BAM。
- 可能還有資料的地方（未查）：FTP `tools/dataTable_forFigurePlots.zip`（440 K）可能含畫圖資料。遵守不下載規則，沒有打開。〔官方文件〕只確認檔案存在。

### Fig. 4c 的 cluster

- **論文沒有給 cluster 數和比例。** 圖說只寫 complete linkage hierarchical clustering、每列一顆細胞、相似細胞聚在一起。〔論文〕Fang 2021 Fig. 4 圖說（p. 1157）
- Zhao 2021 只寫 1,270 顆細胞的 gain／loss「consistently in sub-populations of cells」，圖在 Suppl. Fig. 5c，也沒有數字。〔論文〕
- **我從圖上讀的估計（不是論文數字）：** 用本機 PDF p. 7 裁切 Fig. 4c，算相鄰列的像素差，得到約 6 個區塊。〔推論〕

| 區塊（上到下） | 列的比例 | 約略細胞數（× 1,270） |
|---|---:|---:|
| 1 | 7% | 90 |
| 2 | 30% | 381 |
| 3 | 9% | 112 |
| 4 | 17% | 220 |
| 5 | 25% | 316 |
| 6 | 12% | 151 |

- 估計的限制：圖是低解析 JPEG，門檻是我選的，細小 cluster 看不到，區塊也不等於遺傳 clone。不能和 Fig. 4a 的 S1–S10 對應，論文也沒有做這個對應。〔推論〕
- Ploidy 峰約 2.8。〔論文〕Zhao 2021 Suppl. Fig. 5b（只讀到文字描述）

### 重新分析

查詢 `"HCC1395" AND <工具名>`，Europe PMC（含開放全文）：

| 工具 | 筆數 | 判讀 |
|---|---:|---|
| CHISEL、SCICoNE、Numbat、Alleloscope | 0 | 沒找到 |
| CopyKAT | 1 | pbaf011，用 scRNA，不是 scCNV |
| inferCNV | 7 | scRNA（Chen 2021、pbaf011）；其餘非 HCC1395 克隆分析（只看標題） |
| MEDICC2 | 3 | Genome Biol 2025 只引用方法；另兩筆是 EACR 摘要集 |
| CopyKit | 1 | EACR 摘要集 |
| SIGNALS | 195 | 一般英文字，這條查詢無法判讀 |

- **結論：** 在 Europe PMC、PubMed 與 web 的這些關鍵字內，沒找到重新分析 HCC1395 10x scCNV 的論文。
- Adv Sci 2025（DOI 10.1002/advs.202507839）用 HCC1395 的 bulk WGS。它的 scDNA 測試資料是 ACT 等其他資料集，不是 HCC1395。〔論文〕

**逐條對需求表：** 單細胞例外：符合（非 long read 可當驗證參考，使用者 2026-11-06）。真值樹：不提供。單一 bulk sample：不相關。
**N3 層：** 克隆結構（只有 total CN，定性）。觀測特徵（ploidy、CN 型態）。不支持演化路徑。

---

## 2. 其他單細胞資料

| 類型 | 找到的內容 | 細胞數 | SNV？ | CN？ |
|---|---|---|---|---|
| scWGS、PTA、DLP+ | 沒找到 | — | — | — |
| scDNA panel（Tapestri） | 沒找到（Europe PMC 0 筆） | — | — | — |
| scATAC | 沒找到；GSE268608、GSE252382 等是 bulk ATAC（只看標題與 Cell Rep Methods 文字） | — | — | — |
| scRNA（Chen 2021） | SRP199641／PRJNA504037 | 兩株共 30,693 | 未驗證 | 只有推論的 CNV |
| 單細胞衍生亞株 | 沒找到 | — | — | — |

- PTA 的 3 筆、DLP+ 的 1 筆，看標題都不是單細胞定序（Illumina artifact、脂肪細胞、CT 掃描與摘要集）。〔推論〕縮寫 PTA／DLP 有別的意思。
- **Mereu 2020 的確認：** 它的摘要沒提到 HCC1395。Europe PMC 的 HCC1395 查詢也沒列到它（DOI 10.1038/s41587-020-0469-4）。它沒有 PMC 全文，所以這只是未查到，不是排除。把它和 HCC1395 連在一起的前提，本次沒有找到支持。

### Chen 2021 scRNA

benchmark 第一句：真值來源：無克隆真值，比較對象是兩株細胞的差異；讀長：short read（Illumina）；輸入：單細胞 RNA；生成程式：公開 count matrix（Figshare）。

- 平台：10x、Fluidigm C1、C1 HT、ICELL8；4 個中心；20 組資料；另有 HCC1395 以 5%／10% spike 到 BL 的樣本。〔論文〕DOI 10.1038/s41587-020-00748-9；DOI 10.1038/s41597-021-00809-x
- SRP199641 共 348 runs，約 1.04 Tb；另有 bulk RNA-seq。〔官方文件〕ENA。10x runs 例如 `SRR9134611`、`SRR10051134`。
- 全部 FASTQ，沒有 BAM 欄位資料。例：`SRR9134774` 兩個 FASTQ 共約 26.6 GB。〔官方文件〕ENA
- 克隆結構：inferCNV 的結論是「clear separation by cell type」，比較的是資料間的一致性。〔論文〕Chen Sci Data 2021。在這篇文字內沒看到 HCC1395 內部 subclone 的結果；Chen 2021 全文搜尋 `subclon`、`SNV` 都是 0 筆。〔論文〕
- SNV：在本次來源內沒看到有人用這批資料叫 SNV 或做 SNV 克隆分群。〔查詢見 §7〕

### Precision Clin Med 2025（pbaf011）

benchmark 第一句：真值來源：HCC1395 用 bulk WGS 的 subHMM CNV 當真陽性（不是單細胞真值）；讀長：short read；輸入：Chen 2021 的 scRNA；生成程式：論文有公開 benchmark 程式連結（未逐檔確認）。

- 用 HCC1395 測 CNV 的 sensitivity 和 specificity。〔論文〕DOI 10.1093/pcmedi/pbaf011
- **subclone 辨識用的是五株肺腺癌混合，不是 HCC1395。** 所以它不是 HCC1395 克隆結構的證據。〔論文〕

**逐條對需求表：** 單細胞例外：scRNA 是單細胞，形式上符合；但需求表的例外是否涵蓋 RNA 要請使用者確認。〔推論〕真值樹：不提供。
**N3 層：** 觀測特徵（表現量與推論 CN），不支持 SNV 克隆結構或演化路徑。

---

## 3. 單細胞衍生亞株、長期培養、多代追蹤

- **結果：** 在下列來源與關鍵字內沒找到。
  - Europe PMC `"HCC1395" AND ("single-cell-derived" OR ...)`：12 筆。看標題都是藥物或機制研究，與基因組亞株無關，只有 EACR 摘要集無法從標題判斷。
  - Europe PMC `"HCC1395" AND ("long-term culture" OR "genetic drift" OR "genomic drift")`：13 筆。Fang 2021 提到 genetic drift 是在 Discussion 談 reference sample 的設計，不是追蹤實驗（〔本機 PDF〕p. 7；該段下一頁未讀）。其餘看標題不是 HCC1395 追蹤。
  - Cellosaurus `CVCL_1249`：沒有 child line，只列同一個體的 HCC1395 BL（`CVCL_1250`）。〔官方文件〕
  - 兩次 web 搜尋：只得到廠商頁面，以及小鼠黑色素瘤 B2905 的 23 株亞株（DOI 10.1101/2025.08.28.672865，不是 HCC1395）。
- 限制：Europe PMC 全文只涵蓋開放取用部分；補充檔與未索引的預印本查不到。

---

## 4. HCC1395 的 clone tree 重建

- **唯一的樹：Fang 2021 Fig. 4a（PhyloWGS）。** bulk 推論，S1 是 MRCA，S2 與 S8 是兩個主分枝，S3、S6 低於 10% 沒畫。作者也寫這個分枝可能發生在 in vivo 或培養中。〔論文〕p. 1157
- 在下列工具名與 `HCC1395` 的 Europe PMC 全文查詢內，沒找到第二棵樹：PhyClone、Pairtree、Battenberg、DeCiFer、PhyloWGS、CONIPHER、SciClone（都是 0 筆）；Canopy 1 筆（植物萃取，字面巧合）；PyClone 2 筆（EACR 摘要集）。
- 注意：PhyloWGS 是 0 筆，但 Fang 2021 確實用了它。所以這條查詢會漏，也許因為全文索引方式。〔推論〕「0 筆」不能當「沒有人做過」。

相關但不是獨立樹的分析：

| 分析 | 產出 | 和 Fang 樹是否一致 | 來源 |
|---|---|---|---|
| superFreq（WES） | clonal tracking／river plot | Fang 說「further confirmed」，同一團隊同一批資料；沒有逐邊比較 | 〔論文〕Fang 2021、Zhao 2021；Extended Data Fig. 9a 未看圖 |
| subHMM（WGS） | clonal 與 subclonal CN 區域 | 模型把不同比例的區域視為不同 subclone，不輸出樹 | 〔論文〕Fang 2021 Methods |
| HATCHet（SEQC2 官方檔） | 2 個 tumor clone | 既有文件已讀；不是樹，replicate 間不穩定 | 〔repo〕`03_SEQC2_COLO829_celllines.md` §5；〔論文〕DOI 10.1186/s13059-024-03294-8 |
| HATCHet + RCK | cancer karyotype | 不是 clone tree | 〔論文〕DOI 10.1186/s13059-022-02816-6 |
| Wakhan | 標記 subclonal segment | 不建模 clone mixture | 〔repo〕同上 §7（既有文件） |

- Fang 說「consistent with previous reports」指的文獻（ref. 49–52）本次沒查，不確定是否和 HCC1395 有關。

**逐條對需求表：** Fang 樹：輸入是 short read bulk，不符合 long read；也不是單細胞。〔推論〕
**N3 層：** 它本身是推論，不是獨立的克隆結構或演化路徑證據。

---

## 5. 單細胞資料和使用者 ONT 是否同一批細胞

**前提修正。** 任務寫「CASTLE Release 1、SRR25005626」，這兩個是不同資料：

| 本機目錄 | 來源 | Accession | ENA 細節 |
|---|---|---|---|
| `HCC1395/ONT/` | 香港大學（ClairS 團隊） | `SRR25005626`（PRJNA986292、SAMN35823510） | PromethION，237 Gb，2023-07-14 公開 |
| `HCC1395/ONT_Dorado/`（CASTLE） | CASTLE／DeepSomatic | `SRR28305167`（PRJNA1086849、SAMN40414234） | PromethION，248 Gb，2024-03-23 公開 |

〔官方文件〕ENA、BioSample、CASTLE README；本機對照見 `docs/tumor_sample.md`。

**批次與代數：**

| 資料 | 細胞來源 | 代數 | 批次資訊 | 來源 |
|---|---|---|---|---|
| SEQC2 gDNA | ATCC CRL-2324 expansion；ATCC 自 master bank 製備 gDNA | 未寫 | gDNA「in single batches」；另有 ATCC 目錄號 SCCRL2324_D（array 用） | 〔論文〕Fang 2021 Results 首段、Methods；Talsania 2022 Methods |
| 10x scCNV | 「cultured as described above」，sample 名 TGEN | 未寫 | 沒寫是否和 gDNA 同一批 | 〔論文〕Fang 2021、Zhao 2021 |
| Chen 2021 scRNA | ATCC，分送各中心後各自培養 | 未寫（全文 `passage` 0 筆） | 跨中心多批 | 〔論文〕Chen Sci Data 2021 |
| HKU ONT `SRR25005626` | BioSample 寫 ATCC | 未寫 | 主文沒有培養描述；Supplementary Notes 沒讀 | 〔官方文件〕BioSample；〔論文〕ClairS，DOI 10.1038/s41592-026-03152-4 |
| CASTLE ONT `SRR28305167` | ATCC 購入，依 ATCC 指引培養 | 未描述（WebFetch 只讀前 100,000 字元） | 其他株共用一份培養，HCC1395 是例外 | 〔論文〕DeepSomatic，PMC11370364（WebFetch 摘錄，要回原文核對） |

**判斷：**
- 沒有任何來源能證明單細胞資料和兩份 ONT 是同一批細胞。〔推論〕
- 各份都追到 ATCC 同一細胞株，但定序時間和實驗室不同。CASTLE 那句例外沒說明 HCC1395 的 DNA 從哪裡來，HKU 主文也沒寫培養。〔推論〕
- 所以 Fig. 4c 的 CN 比例和 Fig. 4a 的 CCF，都不能直接套用到使用者的 ONT。〔推論〕同一個結論已見於 `03_SEQC2_COLO829_celllines.md` §5。

---

## 6. 每筆資料對需求表與 N3

| 資料 | Accession／DOI | 單細胞例外 | long read | N3 支持層 |
|---|---|---|---|---|
| 10x scCNV | 宣稱 SRP162370，未定位；Fang DOI 10.1038/s41587-021-00993-6 | 符合 | 否（靠例外） | 克隆結構（只有 CN、定性）；觀測特徵 |
| Chen scRNA | SRP199641；10.1038/s41587-020-00748-9 | 形式符合，RNA 是否算要確認 | 否 | 觀測特徵 |
| pbaf011 | 10.1093/pcmedi/pbaf011 | 形式符合；用同一批 scRNA | 否 | 方法評估，不是 HCC1395 克隆證據 |
| Fig. 4a PhyloWGS 樹 | Fang 同上 | 不符合（bulk） | 否 | 不是獨立證據 |
| superFreq | Fang、10.1038/s41597-021-01077-5 | 不符合（bulk WES） | 否 | 不是獨立證據 |
| HATCHet 官方檔 | SEQC2 FTP `analysis/CNVs/` | 不符合（bulk WGS） | 否 | 不是獨立證據 |
| 使用者 ONT | SRR25005626、SRR28305167 | 不適用 | 符合 | 輸入資料，不是驗證參考 |

---

## 7. 搜尋紀錄（2026-11-07）

**PubMed**

| 查詢 | 筆數 | 備註 |
|---|---:|---|
| `HCC1395`（All Fields） | 41 | 全部標題已看 |
| `"HCC 1395"` | 9 | 多是藥物研究 |
| `HCC1395 single-cell` | 0 | |
| `HCC1395 clone` | 0 | |
| `"HCC1395"[Title/Abstract] AND (clone OR clones OR subclone OR subclones OR subclonal OR clonal)` | 1 | 42721444，變異分級 |
| `"HCC1395"[Title/Abstract] AND (phylogeny OR phylogenetic OR tree OR evolution)` | 2 | colorSV、缺氧研究，都不是 clone tree |
| `"HCC1395"[All Fields] AND (scDNA OR "single-cell DNA" OR scRNA-seq OR "single-cell RNA")` | 0 | Chen 2021 摘要不寫 HCC1395，所以沒中 |
| `SEQC2 single-cell` | 1 | 34749795，編輯短文 |
| `"SEQC2" AND (clonal OR subclonal OR "copy number" OR "tumor evolution")` | 6 | 未發現 clone tree 研究（看標題） |
| Chen 2021 標題 | 2 | 33349700（Chen）；32518403（Mereu） |

未加括號的 `HCC1395 subclone OR subclonal`（17,543）、`HCC1395 phylogeny OR ...`（1,014,055）、`HCC1395 scDNA OR ...`（568）、`HCC1395 scRNA OR ...`（55,779）被 OR 拆開，不算有效結果，已改用上表。

**Europe PMC（含開放全文）**：見 §1、§3、§4，另有：

| 查詢（都加 `"HCC1395" AND`） | 筆數 |
|---|---:|
| `"single-cell"` | 126（全部標題已看） |
| scCNV 類 | 4 |
| scDNA 類 | 7 |
| subclone 類 | 25 |
| phylogeny 類 | 11 |
| Tapestri | 0 |
| scATAC 類 | 4 |
| `clonal evolution` | 8 |
| `passage` | 56（未逐筆看） |
| SComatic／Monopogen／cellsnp 等 SNV 工具 | 12（標題都是 bulk caller 類，例如 ClairS） |
| `scRNA-seq` + 變異呼叫 | 7 |
| `"SRP199641"` | 1 |
| `"PRJNA504037"` | 5 |

EACR 摘要集（2024–2026）常常命中多個查詢，推測是因體量大，我沒有逐篇翻閱。

**NCBI／ENA**

- SRA `HCC1395`：428 筆，依 study 分組看過。SRP199641（181）是最大一組單細胞來源。
- SRA `HCC1395 AND "single cell"`：142 筆，排除 SRP199641 後 1 筆（exosome ncRNA）。
- GEO `HCC1395`：460 筆，GSE 標題已看；`HCC1395 + "single cell"` 13 筆、`+ scRNA` 2 筆，主要是藥物、表現量或 T 細胞研究，沒有 HCC1395 的 scDNA。
- SEQC2 FTP：`data/`、`analysis/`、`tools/`、`technical/` 與 run 清單。

**Web（WebSearch）**：單細胞 reanalysis、clone tree benchmark、scRNA CNV、Tapestri／PTA／DLP+、single-cell-derived、工具名、long read phylogeny 共 7 次。無新資料；最接近的是 pbaf011。

**沒查到的範圍：** 期刊補充檔內文、未索引的預印本、GitHub 程式碼、Fang 的 Extended Data 圖與 `dataTable_forFigurePlots.zip`、ClairS Supplementary Notes。Nature 網頁被導向登入，沒有直接取得。

## 8. 來源

- Fang 2021：https://doi.org/10.1038/s41587-021-00993-6（PMC8532138）
- Zhao 2021：https://doi.org/10.1038/s41597-021-01077-5（PMC8578599）
- Chen 2021：https://doi.org/10.1038/s41587-020-00748-9（PMC11245320）
- Chen Sci Data 2021：https://doi.org/10.1038/s41597-021-00809-x（PMC7854649）
- pbaf011：https://doi.org/10.1093/pcmedi/pbaf011（PMC12204187）
- Talsania 2022：https://doi.org/10.1186/s13059-022-02816-6
- CNV benchmark 2024：https://doi.org/10.1186/s13059-024-03294-8
- ClairS：https://doi.org/10.1038/s41592-026-03152-4
- DeepSomatic：https://doi.org/10.1038/s41587-025-02839-x（PMC11370364）
- Adv Sci 2025：https://doi.org/10.1002/advs.202507839
- Mereu 2020：https://doi.org/10.1038/s41587-020-0469-4
- SEQC2 FTP：https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/
- Cellosaurus：https://www.cellosaurus.org/CVCL_1249
- CASTLE：https://github.com/CASTLE-Panel/castle

論文 metadata 與部分全文來自 PubMed／PMC 及 Europe PMC。
