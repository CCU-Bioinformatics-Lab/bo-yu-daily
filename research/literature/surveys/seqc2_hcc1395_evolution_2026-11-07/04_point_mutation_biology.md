# D. HCC1395 單點突變的生物與演化（唯讀調查，2026-11-07）

範圍：只限 HCC1395／SEQC2。通用文獻見 `research/literature/surveys/tumor_evolution_history_2026-11-05/summary.md`，這裡不重列。沒有改 repo，沒有提方案或參數。用到的會議：2026-11-04（N1–N5）。

標記：〔論文〕〔官方文件〕〔程式〕〔實測〕〔推論〕。〔實測〕的腳本都在本 scratchpad 的 `scripts/`，輸出路徑見附錄 A。
short read 來源的細胞株事實都只當背景，不作驗證參考。本檔除了「§3.3、§4.3 的 ONT 與 HP 數字」之外，SEQC2 VCF 和文獻幾乎都來自 short read 主導的資料。

## 結論

1. **HCC1395 的 SNV 混合了病人階段和培養階段，兩者的比例沒有人估計過。** Fang 2021 明寫 call set 含「in vivo and later in cell cultures」的突變，兩大分支發生於「either in vivo or in cell culture」。在 Europe PMC 全文和 PubMed 的 HCC1395 關鍵字內（見 §6），沒找到任何把單一 SNV 或枝分到病人／培養階段的估計。
2. **突變過程在本株有數字。** Petljak 2019 Table S3 的 exome 分解：SBS3 371、SBS13 206、SBS2 106、SBS30 90（共 773）。我用 v1.2.1 全基因組重新分解，得到 SBS3 約 40%、SBS2＋13 約 30%。HR 缺陷和 APOBEC 是兩個主要過程。〔論文〕〔實測〕
3. **本株的突變過程隨 CCF 改變。** APOBEC 特徵（TCW 位置的 C>T／C>G）在 CCF ≥ 0.8 占 30.9%，在 CCF 0.15–0.55 只占 12–14%；VAF ≥ 0.9 達 35%。SBS3 比例幾乎不變（37–47%）。diplosim 沒有 trinucleotide context，也沒有過程隨時間改變。〔實測〕〔程式〕
4. **培養速率只有同類株的數字，沒有 HCC1395 的數字。** Petljak 2019 的同類 SBS3 乳癌株（HCC38、MDA-MB-436、AU565）在單一譜系上是每天 10–21 個 SNV（我由 Table S2、S3 相除）。HCC1395 不在這 28 株的 clone 實驗內。沒有每次分裂的數字可列。〔論文〕〔推論〕
5. **低 VAF 峰對應的是 CCF 約 0.25 和 0.45 的離散群。** Fang 2021 的 VAF 0.08、0.15 乘上約 3 的 ploidy 後，對上 `seqc2_hcc1395_clonality.py` 的 CCF 峰（0.2–0.3、0.4–0.5）。CCF ≥ 0.8 占 74.6%。在 Europe PMC 全文的 HCC1395＋neutral evolution／selective sweep 關鍵字內（0 筆），沒找到把本株當 neutral 或 sweep 討論的文獻。〔論文〕〔實測〕〔推論〕
6. **三批 HCC1395 都來自 ATCC，但不是同一批細胞。** SEQC2 是 ATCC 擴增的 gDNA，HKU（ClairS）是向 ATCC 買的 gDNA，CASTLE 是買細胞後培養。**`docs/tumor_sample.md` 寫「兩者是不同實驗室的細胞培養」，對 HKU 這批和 ClairS Methods 不一致**，要請使用者核對。在搜尋範圍內沒找到已發表的基因體比較。§3.3 是本次補算。〔論文〕〔實測〕
7. **ATCC 曾通知另一篇論文的作者：CRL-2324 Lot 62235652 有「low level of cell line cross-contamination」。** 這是這次調查最值得注意的新事實。那篇 correction 沒有寫出污染的細胞株，也沒有寫 lot 和 SEQC2、HKU、CASTLE 的關係。〔論文〕
8. **和 diplosim 的對照：** 50% HP 在本株的整體比數上相符（50.7%），但標籤有任意性，不算檢驗。**相鄰 SNV 在拷貝數平衡區：< 100 bp 同 HP 98%，100 bp–1 kb 71%，1–5 kb 59%，≥ 5 kb 約 50%。** 這和 2026-11-07 的 COLO829／HG008 結果方向一致。`prop_truncal_snvs` 預設 0.5 不符本株的約 0.75。§5 有逐條表。〔實測〕〔程式〕

## 1. 來源與培養史

### 1.1 病人和建株

| 事實 | 內容 | 來源與讀取層級 |
|---|---|---|
| 病人 | 43 歲白人女性；有癌症家族史 | 〔官方文件〕ATCC CRL-2324 https://www.atcc.org/products/crl-2324 ；Cellosaurus https://www.cellosaurus.org/CVCL_1249 |
| 腫瘤 | 乳腺導管癌，TNM stage I、grade 3；0/34 淋巴結轉移；ER−、PR− | 〔官方文件〕ATCC |
| 建株 | 1994-12-14 起始，花 14 個月才建立 | 〔官方文件〕ATCC。**ATCC 頁面由 WebFetch 的小模型讀回，不是我逐字讀原頁，主 agent 要再核對** |
| 配對 normal | HCC1395BL（CRL-2325），EBV 轉化的 B lymphoblast | 〔論文〕Fang 2021 Methods，PDF p.11，DOI 10.1038/s41587-021-00993-6 |
| TP53 | p.Arg175His，homozygous；SEQC2 在 chr17:7675088 C>T，TVAF 0.993，NVAF 0.002 | 〔官方文件〕Cellosaurus；〔實測〕`scripts/brca.sh` |
| BRCA1 | p.R1751X：BL 內 heterozygous（germline），腫瘤 hemizygous | 〔論文〕Bogdanova 2014 Results，DOI 10.1186/1471-2407-14-434 |
| NBN | p.R215W：BL 內 heterozygous（germline），腫瘤 LOH；NBN 蛋白為 wildtype 的 30–40% | 〔論文〕同上 |
| BRCA2 | c.4777G>T，p.E1593*，VAF 46.2%；Fang 2021 說 BRCA1／BRCA2 分別有 germline、somatic nonsense | 〔論文〕Cancers 2024 Table，DOI 10.3390/cancers16040741；Fang 2021 p.7（PDF） |
| BRCA2 在 SEQC2 | chr13:32339132 G>T，TVAF 0.375，CN 5+1，推得 multiplicity 2、CCF 0.94。我由位置和鹼基改變推定它就是 c.4777G>T，沒有用註解工具確認 | 〔實測〕`scripts/brca.sh`、`clon/snv_ccf.tsv`；〔推論〕 |
| HR 功能 | RAD51 foci 為 HR intermediate（HRI），不是完全 HRD；原文對 HCC1395 的不一致欄寫「In-frame TP53BP1 deletion?」 | 〔論文〕Cancers 2024 Table，DOI 10.3390/cancers16040741 |

**Gazdar 1998 只讀到摘要**（DOI 10.1002/(sici)1097-0215(19981209)78:6<766::aid-ijc15>3.0.co;2-l，PMID 9833771）。Wiley 回 403，PMC 沒有全文。摘要只有整批數字（189 個腫瘤建立 21 株），沒有 HCC1395 的個別資料。**所以病人是否接受過化療、建株培養基、早期 passage 數，我都沒讀到。**

### 1.2 SEQC2 細胞的擴增

- HCC1395 由 ATCC CRL-2324 擴增，RPMI-1640＋10% FBS，37 °C、5% CO2，每 2–3 天繼代。〔論文〕Fang 2021 Methods，PDF p.11
- gDNA 由 ATCC 用 master bank 的擴增細胞製備，再分送各中心。單一批。〔論文〕Fang 2021 p.2（PDF）、Data availability
- 作者另提出用 master cell 的同批 aliquot 補 gDNA，並可用 bridging study 量 genetic drift。〔論文〕Fang 2021 PDF p.7
- **passage 數和累積 population doubling：** 在 Fang 2021 PDF、ATCC 頁面內沒找到。

### 1.3 病人演化還是培養演化

**原文只說兩者都有。** 〔論文〕Fang 2021：

- PDF p.2：call set 含「mutations that occur naturally in vivo and later in cell cultures」。
- PDF p.7：兩大分支（S2、S8）發生於「either in vivo or in cell culture」。
- PDF p.23（Extended Data Fig. 9）：SuperFreq 的 river plot 分 early、late，但這是相對順序，沒有對應病人或培養。

**沒有估計。** 見 §6 的搜尋範圍。

以下是證據能支持到哪裡，都是〔推論〕：

| SNV 類別 | 階段 | 理由 | 把握 |
|---|---|---|---|
| Germline：BRCA1 R1751X、NBN R215W | 生殖系 | BL 也有 | 高（〔論文〕） |
| BRCA1、NBN 的 LOH | 極可能病人階段 | 驅動事件的常見順序；但沒有病人腫瘤可比對 | 中 |
| TP53 R175H（VAF 0.993）、PTEN、GATA3、NF1、MAP3K1（圖上在 MRCA） | 極可能病人階段 | 乳癌常見 driver。**但 MRCA 只表示「在最後一次全族群共同祖先之前」** | 中 |
| CCF ≥ 0.8 的約 2.5 萬個 SNV | **無法分開** | Petljak 2019 Fig. 2 說明：stock 的 clonal 突變涵蓋受精卵到 stock 的 MRCA，而這個 MRCA 可能在培養中才出現 | 低 |
| CCF < 0.8 的約 8,450 個 SNV | **無法分開** | 可能是病人腫瘤內已有的 subclone，也可能是培養中才分化 | 低 |

有一個弱線索偏向「subclone 不全是培養造成」，但不足以下結論：

- Petljak 2019 說 SBS18「appears to be a common feature of in vitro culture」。〔論文〕
- 同類 SBS3 株的 daughter clone，SBS18 占 7–38%（HCC38 9%、9%；MDA-MB-436 11%、7%；AU565 38%、35%；由 Table S3 計算）。〔論文〕〔推論〕
- HCC1395 CCF 0.15–0.55 的 SNV，SBS18 點估計 0.4–0.5%，95% 上界約 3%。〔實測〕
- 反面：我的 NNLS 用 10 個固定 signature，SBS3、SBS5、SBS8 都偏平，會互相吸收；Petljak 用的是 SigProfiler；少數 daughter（例如 BT-474 B1a）也沒有 SBS18。而且 Petljak 的 clone 經過單細胞瓶頸，和 bulk 的 subclone 取樣不同。

速率的量級比較，也不能分開兩者（〔推論〕，用的是別株的數字）：

- 同類株約每天 10–21 個 SNV。
- 14 個月建株期約 425 天，單一譜系量級 4,000–9,000 個。
- 約 8,450 個非 clonal SNV 分在多條枝上，也只需要這個時間尺度的量級。
- 所以「培養足以產生這麼多」和「病人階段已有」都沒有被排除。而且 bulk 要偵測到（VAF 約 > 5%），該突變還必須隨 clone 擴張，每天的突變數不等於 bulk 看到的數。

## 2. 突變過程

### 2.1 本株的 signature

| 來源 | 資料 | 結果 | 註 |
|---|---|---|---|
| Petljak 2019 Table S3（`COSMIC CellLines Signatures`），DOI 10.1016/j.cell.2019.02.012 | COSMIC v83 exome，沒有 matched normal | **SBS3 371、SBS13 206、SBS2 106、SBS30 90**；accuracy 0.975；合計 773 | 〔論文〕補充表直接讀。short read，只當背景 |
| 同上，催化比例 | | SBS3 48%、SBS2＋13 40%、SBS30 12% | 〔推論〕相除 |
| Hum Genomics 2018，DOI 10.1186/s40246-018-0150-x | WES，GDSC | HCC1395 和 MDA-MB-436 的 T(C>D)D 型 kataegis cluster 總長度大 | 〔論文〕只讀該段，圖沒讀。short read，只當背景 |
| Cancers 2024，DOI 10.3390/cancers16040741 | RAD51 foci | HRD／HRI 株的 SBS3 比例明顯較高；SBS3 數字引自他人 | 〔論文〕 |
| PLoS One 2015，DOI 10.1371/journal.pone.0144528 | 1,237 基因 panel，6 株 | HCC1395 非 silent 146 個，6 株最多（其餘 37–58） | 〔論文〕只當背景 |
| Fang 2021 | | 只說 BRCAness，並比較 560 例乳癌的突變數（Extended Data Fig. 10）。全文沒有 SBS 或 APOBEC 分解 | 在該 PDF 以 signature、APOBEC、kataegis 搜尋，都沒找到 |

**COSMIC Cell Lines、CCLE 的原始頁面沒有讀**：COSMIC 要登入。上表的 COSMIC 數字是 Petljak 從 v83 取得再分解的。

### 2.2 v1.2.1 全基因組重新分解（本次補算）

指令：

```bash
python3 tools/seqc2_hcc1395_clonality.py $S/clon     # 既有工具，輸出放 scratchpad
python3 -I $S/scripts/spectrum.py $S/scripts $S/clon/snv_ccf.tsv $S/supp/petljak/x/mmc1.xlsx
```

方法：39,447 個 SNV（`high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz`），context 取自 `/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta`；signature 矩陣取自 Petljak Table S1 的 PCAWG 版；NNLS 只用 SBS1、2、3、5、8、13、17a、17b、18、30；200 次 multinomial bootstrap。這是描述統計。**固定 10 個 signature 是我選的，不是全體重抽。SEQC2 排除 6p、16q、chrX，也偵測不到低 VAF 的尾巴。short read 主導，只當背景。**

| 群 | n | TCW C>T／C>G | SBS3（95% CI） | SBS2＋13 | SBS5 | SBS8 | SBS18 上界 | cosine |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| 全部 | 39,447 | 26.0% | 40.4%（38.4–42.6） | 29.5% | 13.8% | 7.8% | < 2% | 0.986 |
| TVAF ≥ 0.9 | 5,532 | 35.0% | 42.7%（37.6–48.1） | 44.6% | 5.6% | 3.3% | < 2% | 0.994 |
| CCF ≥ 0.8 | 24,777 | 30.9% | 37.4%（34.9–39.9） | 36.6% | 10.2% | 6.5% | < 2% | 0.990 |
| CCF 0.55–0.8 | 1,808 | 25.0% | 36.7%（27.9–45.0） | 27.0% | 13.9% | 9.7% | 3.4% | 0.969 |
| CCF 0.35–0.55 | 3,315 | 11.9% | 45.7%（38.4–53.3） | 8.6% | 25.6% | 12.5% | 2.7% | 0.940 |
| CCF 0.15–0.35 | 3,157 | 13.9% | 46.6%（38.3–54.3） | 12.3% | 23.5% | 12.2% | 3.1% | 0.963 |
| CCF < 0.15 | 170 | 14.7% | 44.2%（16.5–72.1） | 11.9% | 23.5% | 19.8% | 6.5% | 0.867 |

我的解讀（〔推論〕）：

- **APOBEC 主要落在早期或 clonal 的 SNV，subclonal 明顯較少。** 這和「病人階段 APOBEC 活躍，之後減少」相容，也和 Petljak 的 episodic burst 相容，分不開。
- **SBS3 比例在各群接近。** 這和 HR 缺陷持續存在相容。
- TVAF ≥ 0.9 多半是 LOH 前發生的突變，可當「較早」的一群，但也混入其他情況。
- CCF 依賴 ASCAT CN 和 multiplicity 推定（`tools/seqc2_hcc1395_clonality.py:46`），CN 錯時分群也會錯；33,227 個 HighConf SNV 才有 CN，全部 39,447 個沒有。

### 2.3 Kataegis 和局部聚集（本次補算）

定義沿用 ≥ 6 個連續 SNV、平均間距 ≤ 1 kb（通用定義，見 Petljak 引用的 Nik-Zainal 2012a 脈絡；我沒有另讀原文）。

| 項目 | 值 |
|---|---|
| 相鄰間距 < 1 kb 的配對 | 1,491（3.78%）；在 HC 區域內隨機放置是 1.56%（5 次模擬 1.51–1.60%） |
| < 100 bp／< 10 bp | 633／458（< 10 bp 很可能多為 doublet，TVAF 差中位 0.002）〔推論〕 |
| 符合定義的 foci | 14 個，233 個 SNV，占 0.59% |
| foci 內 SNV 的 TCW 比例 | 42.5%（全體 26.0%） |

最大的幾個 foci：

| 位置 | n | TCW | TVAF 中位 | ref 鹼基 | HP（≥ 90% alt 一致） | 判讀（〔推論〕） |
|---|---:|---:|---:|---|---|---|
| chr17:79.97–80.03 Mb | 63 | 0.52 | 0.197 | G 60、C 2、A 1 | HP1 42、未指派 21；CN 4+0 | **subclonal、strand 一致，像真 kataegis**；但 LOH 區只有一條 HP，HP 全同沒有資訊 |
| chr14:106.26–106.30 Mb | 42 | 0.05 | 0.995 | 混合 | 全部未指派 | **落在 IGH 區** |
| chr22:22.82–22.84 Mb | 28 | 0.07 | 0.50 | 混合 | HP1 28 | **落在 IGL 區** |
| chr2:68.58–68.59 Mb | 19 | 0.53 | 0.221 | G 15、C 4 | 未指派；CN 2+0 | 像 kataegis |
| chr2:44.94–44.95 Mb | 11 | 0.64 | 0.329 | G 11 | HP1 11 | 同向、同 HP |
| chr2:45.01 Mb | 10 | 0.40 | 0.33 | G 10 | HP1 10 | 同向、同 HP |
| chr3:78.94 Mb | 10 | 0.70 | 0.441 | G 10 | HP1 10 | 同向、同 HP |

**chr14、chr22 這兩個 foci 可能不是腫瘤演化。** 它們的 TCW 低、ref 鹼基混合、沒有 strand 一致，而且位在 IGH、IGL 附近。HCC1395BL 是 EBV 轉化的 B 細胞，V(D)J 重排會刪掉一段基因體；那段上的 germline 變異在 BL 內缺失，會被當成 somatic。〔推論，沒有直接驗證〕 IG 座標只由搜尋摘要得到，未對照 GTF（本機 `/big8_disk/ref` 內沒找到 GTF），**主 agent 要回 UCSC 或 NCBI 核對**。這兩個 foci 合計 70 個 SNV，占全部不到 0.2%。

**全部 foci 的 HP 都是 HP1 或未指派，沒有 HP2。** 這可能是 LOH 區的標籤習慣，我沒有查 `somatic_haplotag` 的程式，所以不把它當生物訊號。

## 3. 細胞株漂移

### 3.1 通用背景（Ben-David 2018，DOI 10.1038/s41586-018-0409-3，全文已讀關鍵段）

- 106 株 Broad 對 Sanger：somatic AF 相關的中位 r = 0.86；中位 19% 的 non-silent 突變只在一邊（10–90%）；26% 的 CNA 基因不一致。〔論文〕
- 916 株 CCLE：中位 22% 基因體受 subclonal 事件影響。〔論文〕
- MCF7 的 27 個 strain：95 個非同義 SNV／indel 只有 35% 在全部 strain；29% 只在一個；43% SNV 的 cellular prevalence 差 > 50%。barcode 實驗顯示克隆動態受 selection 驅動，而且對培養條件敏感。〔論文〕
- **HCC1395 的逐株值在 Supplementary Table 1，我沒有讀到。** Europe PMC 的補充檔 zip 內容是 0 byte，Springer 回 403，Cell STRAINER 連不上。全文文字內沒有 HCC1395。**所以不能說 HCC1395 的漂移程度是多少。**

### 3.2 三批 HCC1395 的來源

| 批次 | 來源 | 文獻 |
|---|---|---|
| SEQC2 | ATCC 用 master bank 擴增並製備 gDNA | 〔論文〕Fang 2021 Methods（PDF p.11）與 Data availability |
| HKU（ClairS，本機 `ONT/`，SRR25005626） | **「Genomic DNA … were purchased from the American Type Culture Collection」**，在 HKU、Novogene 定序 | 〔論文〕ClairS 2026 Methods，DOI 10.1038/s41592-026-03152-4 |
| CASTLE（本機 `ONT_Dorado/`） | 向 ATCC 購買細胞，依 ATCC 指引培養。作者特別註明「with exception of the HCC1395 sample」，其他 4 株才用同一批培養的 DNA | 〔論文〕DeepSomatic 2024 preprint，DOI 10.1101/2024.08.16.608331（只讀 preprint，未讀 2025 正式版） |

- **和 repo 文件的差異：** `docs/tumor_sample.md:27` 寫「兩者是不同實驗室的細胞培養」。依 ClairS Methods，HKU 那批是買 ATCC 的 gDNA，不是 HKU 自己培養。這條需要使用者更新或核對（我沒有改檔）。
- **ATCC 交叉污染：** Di Gennaro 等 correction，DOI 10.1038/s41418-018-0249-6：ATCC 通知「CRL-2324 Lot 62235652」有「low level of cell line cross-contamination」；作者改用 ATCC 的「clean」批次重做。**沒有寫污染株和比例。** SEQC2、HKU、CASTLE 用哪個 lot，在這些論文內沒找到。
- **在搜尋範圍內沒找到 SEQC2、CASTLE、HKU 之間的已發表基因體比較。** ClairS 和 DeepSomatic 都直接拿 SEQC2 當真值。Talsania 2022 用的是 SEQC2 同源材料（DOI 10.1186/s13059-022-02816-6）。這只表示精度數字混了 caller 和漂移，不能當漂移估計。

### 3.3 本次補算：HKU 對 CASTLE

**未做。** subagent 因額度中斷，HKU 的 pileup 是空檔。主 agent 決定不補做：比較兩批 HCC1395 的 VAF 是新的 HCC1395 實驗，屬於 2026-11-04 暫停的範圍，也超出本次「搜尋」的任務。要做，請使用者先決定。

## 4. 克隆動態

### 4.1 文獻說了什麼

- VAF 峰 0.15、0.08，作者判讀為 subclone。〔論文〕Fang 2021 PDF p.6，Extended Data Fig. 8（PDF p.22）
- PhyloWGS 樹：S1 = MRCA，S2 60%、S4 51%、S5 14%、S7 29%、S8 34%、S9 27%、S10 25%；S3、S6 < 10% 未畫。〔論文〕Fig. 4a，PDF p.7
- driver 的位置（已看圖）：TP53、PTEN、GATA3、NF1、MAP3K1 在 Normal→S1；PIK3CA 在 S1→S2；KRAS 在 S2→S4；CASP8、SF3B1 在 S4→S7。〔論文〕Fig. 4a，PDF p.7
- 正文只說 PIK3CA 是「early driver」，17q NLOH 和 TP53 clonal。〔論文〕PDF p.7
- 作者沒有用 neutral、selective sweep 或 selection 解釋這些峰。〔論文〕在該 PDF 以 neutral、sweep 搜尋，只出現 copy-neutral、分類器的 Neutral 標籤和 Springer 的版權句。

### 4.2 峰和 CCF 的對應（〔實測〕＋〔推論〕）

既有工具 `tools/seqc2_hcc1395_clonality.py` 的結果（33,227 個 HighConf＋CN 的 SNV，purity 0.99）。這是把既有腳本重跑到 scratchpad，輸出 `clon/result.json`。

| CCF 區間 | 全部 CN | 只看 1+1（n = 1,094） |
|---|---:|---:|
| 0.0–0.1 | 59 | 11 |
| 0.1–0.2 | 603 | 42 |
| 0.2–0.3 | **2,273** | **95** |
| 0.3–0.4 | 1,341 | 35 |
| 0.4–0.5 | **1,959** | 36 |
| 0.5–0.6 | 766 | 17 |
| 0.6–0.7 | 485 | 8 |
| 0.7–0.8 | 966 | 28 |
| 0.8–0.9 | 2,812 | 175 |
| 0.9–1.0 | 9,225 | 263 |
| 1.0–1.1 | 10,115 | 278 |
| > 1.1 | 2,623 | 106 |

- CCF ≥ 0.8：全部 CN 74.6%；1+1 為 75.1%。
- VAF 0.08、0.15 乘上 ploidy 約 2.85–3 後是 0.23–0.45，對上 0.2–0.3、0.4–0.5 兩個駝峰。〔推論〕
- 這也接近 Fig. 4a 的 S7／S9／S10（25–29%）和 S4（51%）。**只是 CCF 接近，論文沒有公開逐 SNV 的 clone label，不能當對應證明。**
- 由 Fig. 4a 可算每個 node 專屬的細胞比例：S1 6、S2 9、S4 8、S5 14、S7 29、S8 7、S9 2、S10 25，合計 100。〔推論〕但 S3、S6 未畫，PhyloWGS 也沒有給不確定度。

### 4.3 neutral 或 sweep

- **在 Europe PMC 全文，關鍵字 `"HCC1395" AND ("neutral evolution" OR "neutrally evolving" OR "selective sweep" OR "clonal sweep")`：0 筆。** PubMed 的 HCC1395 ＋ subclone／clonal／evolution／drift：4 筆，都不討論這個問題。
- 描述觀察（〔推論〕）：CCF 0.2–0.8 不是往低頻單調上升，而是兩個離散駝峰加谷底（0.3–0.4、0.5–0.7）。純 1/f 尾巴應該往低頻持續上升。但這個分布有截斷（SEQC2 大多 VAF > 5%，CCF < 0.15 只剩 170 個），而且通用文獻已指出 1/f 不能單獨判斷中性（summary.md E1-01、E1-02）。
- **有離散群和一個大的 clonal 峰，和「克隆擴張或族群瓶頸」相容**，但細胞株培養會有繼代瓶頸和漂變，沒有選擇也可能形成離散群。所以不能由此判斷 sweep 或 selection。Ben-David 2018 在 MCF7 看到 selection，但不是本株。

## 5. HCC1395 單點突變可參考的生物事實，對照 diplosim

範圍欄：**病人**＝建株前；**培養**＝建株後；**本株**＝只限 HCC1395 或本批；**未分**＝文獻沒分開。對照只陳述，不提方案。

diplosim 現況的依據：

- `src/hp.rs:27-31`：每個位置獨立以 `prop_snv_on_b`（預設 0.5，`src/params.rs:82`）決定 allele。
- `src/params.rs:64`：`prop_truncal_snvs` 預設 0.5；`src/evolution.rs:273-284`：這個比例的 SNV 放在 root 下的枝。
- `src/evolution.rs:255-269`：其餘 SNV 用隨機切點分到各枝，和 clone 比例、時間無關。
- `src/sequencing.rs:58-69`：clone 比例 ~ Dirichlet(1)，purity ~ U(0.7, 0.9)（`src/params.rs:80-81`）。
- `src/topology.rs:57-109`：隨機二分樹再剪葉。
- `diplosim/DECISIONS.md` 2026-11-07：第一階段只模擬單點突變；獨立 50% 是暫定假設。
- SNV 沒有基因組座標或 context（既有結論，`summary.md` 第 9 行；此處未重新逐行確認其他檔案）。

| # | 事實 | 來源 | 範圍 | diplosim 假設 | 對照 |
|---|---|---|---|---|---|
| 1 | 整體 HP 比數 14,443：14,120（2026-10-25）；本次由 `real_per_snv.tsv` 得 14,747：14,341（50.7%） | 〔實測〕`lab_report/hp_snv_ratio/2026-10-25_hcc1395_hp_split/`；`scripts/hpcis.py` | 本株，未分 | 獨立 50% | **相符，但不是檢驗**：HP1／HP2 在 phase block 之間是任意標籤，也沒有分離親源 |
| 2 | 平衡 CN 相鄰 SNV 同 HP：< 100 bp 98.2%（54/55）；100 bp–1 kb 70.5%（55/78）；1–5 kb 58.8%（151/257）；5–20 kb 50.1%（358/714）；20–100 kb 49.8%（966/1,939） | 〔實測〕`scripts/hpcis.py`，表 `lab_report/hcc1395/2026-10-31_hcc1395_ppc_tuning/2026-10-31_diplosim_ppc_hcc1395_mult_t0.8/tables/real_per_snv.tsv` | 本株，未分 | 相鄰獨立 | **< 1 kb 不符；≥ 5 kb 相符；1–5 kb 未定**（未校正、未排除 foci、沒限制同一 PS block，和 11-07 的方法不同） |
| 3 | 間距 < 1 kb 的配對 3.78%，隨機 1.56%；foci 占 0.59% | 〔實測〕§2.3 | 本株 HC 區域 | SNV 沒有座標 | **不符**（真值無此結構），但影響的 SNV 很少 |
| 4 | Kataegis 型 foci 有 strand 一致 | 〔實測〕§2.3 | 未分 | 無 | **不符**；帶 LOH 的 foci HP 同一沒有資訊 |
| 5 | CCF ≥ 0.8 約 75% | 〔實測〕`clon/result.json`；Fig. 4a 和 PhyloWGS 無直接比例 | 本株，未分 | `prop_truncal_snvs` 預設 0.5 | **不符預設**。但 CCF ≥ 0.8 含 S1 以外的高 CCF 枝，且偵測截斷會抬高這個比例。2026-10-31 的 `mult_t0.8` 是舊實驗設定，不是真值 |
| 6 | 非 truncal SNV 數在 CCF 群之間不均：0.15–0.55 約 6,500 個，0.55–0.8 約 1,800 個 | 〔實測〕§4.2 | 本株，未分 | 枝的 SNV 數由隨機切點決定，和 CCF 無關 | **未知**：沒有逐枝真值，論文未公開 SNV 歸屬 |
| 7 | 枝的 mutational process 不同（TCW 由 31% 降到 12–14%） | 〔實測〕§2.2 | 未分 | 所有 SNV 同一過程，沒有 context | **不符**（對 HP 或樹重建是否重要未知） |
| 8 | 同類株的培養速率每天約 10–21 個；APOBEC 在部分株呈 burst（同樣 20 天，BC-1 可差 > 100 倍） | 〔論文〕Petljak 2019 Table S2、S3、Fig. 4 | **培養**，同類株，不是本株 | 沒有時間或速率 | **未知** |
| 9 | 細胞株持續演化，克隆組成隨 strain 改變 | 〔論文〕Ben-David 2018 | **培養**，MCF7 等，不是本株 | 真值是單一時間點 | **未知**；不同批 HCC1395 的 clone 比例要看 §3.3 |
| 10 | Germline BRCA1、NBN；TP53 VAF 0.993 | 〔論文〕〔實測〕 | **病人** | 沒有 driver、沒有選擇 | **相容**：diplosim 只模擬 passenger；driver 本身未建模 |
| 11 | Clonal driver 主要在 MRCA；PIK3CA、KRAS 等在枝上 | 〔論文〕Fig. 4a | 未分 | 沒有 driver | **未知** |
| 12 | HCC1395 ploidy 約 2.85–3.06，CNA 占基因體約 56%，所以第一階段 1+1 的設定和本株不同 | 〔論文〕Fang 2021 PDF p.2；`lab_report/hcc1395/2026-10-30_ascat_hcc1395_5khz` | 本株 | 第一階段 CN 全部 1+1（DECISIONS 2026-11-07） | **不符本株**，但這是第一階段刻意的範圍（N4） |
| 13 | Purity 約 99% | 〔論文〕Fang 2021 PDF p.7 | 本批 | purity ~ U(0.7, 0.9) | **不符本株**；這是取樣條件，不是演化事實 |
| 14 | clone 比例（Fig. 4a 反推）：29、25、14、9、8、7、6、2 | 〔推論〕§4.2 | 本批，單一模型估計 | Dirichlet(1) | **未知**：一個樣本判斷不了分布 |
| 15 | chr14、chr22 的 foci 可能是 BL V(D)J 假象 | 〔推論〕§2.3 | 本批真值 | N/A | N/A，但用 v1.2.1 當真值時要知道 |
| 16 | 第 2、3 條只測到 SEQC2 HC 區域和 CN 平衡子集（balanced 配對 3,043 對） | 〔實測〕 | | | 限制 |

**這些對照支持的層（N3）：** 全部只到觀測特徵和機制層。沒有一條可以證明本株的樹或演化路徑正確。依 2026-11-04 決定，HCC1395 的 PPC 和調參仍暫停；這裡的數字不該當校準目標。

## 6. 搜尋範圍與「沒找到」的定義

- **PubMed connector**，2026-11-07：`HCC1395 AND (mutational signature OR subclone OR clonal OR evolution OR drift)`：4 筆（工具論文、PARP、hypoxia）；`HCC1395 cell line cross-contamination ATCC lot`：1 筆。
- **Europe PMC 全文**（`scripts/epmc.py`）：
  - neutral／sweep：0 筆；title 含 HCC1395 且有 evolution／subclone／clonal：0 筆。
  - kataegis：3 筆；mutational signature：20 筆；genetic drift／cell line evolution：7 筆；mutation rate 且 cell division：6 筆；SBS3／signature 3：6 筆；APOBEC：8 筆；passage number 等：7 筆。
  - **只看標題，再讀其中 5 篇的 HCC1395 段落**，沒有全部讀完。多數看起來是 HCC1395 當其中一株。
- 全文讀取：Petljak 2019、Ben-David 2018、ClairS 2026、DeepSomatic preprint、Talsania 2022、Bogdanova 2014、PLoS One 2015、Cancers 2024、Hum Genomics 2018 都是用關鍵字定位再讀該段，不是通讀。
- **沒讀到：** Gazdar 1998 全文、COSMIC／CCLE 原始頁、Ben-David Table S1、Fang 2021 Supplementary Data File 2、DeepSomatic 2025 正式版。
- 排除的論文（Donmez AACR、HBV HCC、HPV、myeloma、TreeClone、PCDH）都沒有納入。
- **多抓了論文補充資料：** Petljak 2019 的 Europe PMC 補充 zip（7 MB）放在 scratchpad，只讀表格。這是論文的一部分，不是定序資料；沒有放進 repo。

## 附錄 A：實測檔案

路徑都在 `/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/`：

| 檔案 | 內容 |
|---|---|
| `scripts/spectrum.py` | spectrum、signature refit、foci、隨機對照 |
| `scripts/hpcis.py` | 相鄰 SNV 同 HP、foci 的 HP |
| `scripts/petljak.py`、`scripts/petdays.py` | Petljak 補充表 |
| `scripts/epmc.py` | Europe PMC 查詢 |
| `scripts/brca.sh` | BRCA2、TP53 位點 |
| `scripts/xc.py`、`xc/run.sh`、`xc/xc.out` | HKU 對 CASTLE |
| `clon/result.json`、`clon/snv_ccf.tsv` | `tools/seqc2_hcc1395_clonality.py` 輸出 |

## 附錄 B：同類株培養速率（Petljak 2019 Table S2 天數、Table S3 計數，我相除）

單一 daughter clone 相對於 parent 的 SNV；全基因組約 30×。〔論文〕的表，〔推論〕的除法。論文說 clone 內還有少量 subclonal 變異，也可能有 CN 造成的誤差。**沒有分裂次數欄**：Methods 說有估計，但我在補充表內沒找到每次分裂的數字。

| 株 | 特徵 | clone | 天 | SNV | 每天 |
|---|---|---|---:|---:|---:|
| HCC38 | BRCA1 甲基化，SBS3 | A1a | 122 | 1,271 | 10.4 |
| HCC38 | | B1a | 151 | 2,126 | 14.1 |
| MDA-MB-436 | BRCA1 mutant，SBS3 | A1a | 104 | 1,591 | 15.3 |
| MDA-MB-436 | | B1a | 104 | 1,581 | 15.2 |
| AU565 | SBS3（無 BRCA 缺陷） | A1a | 132 | 2,755 | 20.9 |
| AU565 | | A1b | 132 | 1,915 | 14.5 |
| BT-474 | APOBEC | 9 個 clone | 116–161 | 663–6,929 | 5.7–43.0 |
| MDA-MB-453 | APOBEC | 8 個 clone | 95–114 | 291–1,274 | 2.6–13.4 |

Petljak 2019 的原文定性結論：SBS4、SBS7 等停止暴露的 signature 不再產生；修復、複製缺陷類的 signature 約以穩定速率產生；APOBEC 波動大且呈 burst。

Cellosaurus 列 HCC1395 的 doubling time 為 72 小時（PMID 25984343）和 84.07 小時（JWGray panel）。〔官方文件〕WebFetch 的小模型讀回，未核對原文。若把上表套到這個 doubling time，約每次倍增 30–70 個 SNV，**但這是別株的速率乘本株的時間，只當量級，不是估計。**〔推論〕
