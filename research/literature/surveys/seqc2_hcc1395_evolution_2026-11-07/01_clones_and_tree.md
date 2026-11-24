# A. HCC1395／SEQC2 的克隆數、比例與公開程度

調查日期：2026-11-07。用到的會議：2026-11-04（`meeting_record/2026_11_04_meeting_summary.md` §未決事項）。只讀文獻與既有結果，沒有新推論，沒有改 repo。依 PubMed 取得的全文都附 DOI。

標記：〔論文〕〔官方文件〕〔實測〕〔推論〕。頁碼：「PDF p.」指 `research/hcc1395_golden_tree_research/hcc1395_golden_tree.pdf`。Fang 2021 = [10.1038/s41587-021-00993-6](https://doi.org/10.1038/s41587-021-00993-6)。

Benchmark 前提（L7）：真值來源是 bulk 推論，沒有演化真值；SNV 樹的輸入主要是 Illumina short read；細胞為 HCC1395 細胞株；PhyloWGS 輸入與生成程式都沒有公開。

---

## 0. 結論

1. **「五個克隆群」很可能是 Fang 2021 Extended Data Fig. 9a。** 那是 SuperFreq 的 river plot，圖註明列五個 clone：main（藍）、兩個 early subclone（紅、綠）、一個 late subclone（橙）與它的後代（圖註寫 "peak"，圖上是洋紅色）。〔論文〕PDF p.23。需要使用者（會議中提出的人）確認。
2. **Fig. 4a 只有 CCF，沒有 SNV 數。** 7 個 subclone 有 CCF：S2 60、S4 51、S5 14、S7 29、S8 34、S9 27、S10 25。S1 是 MRCA，沒印數字。S3、S6 < 10%，沒畫。〔論文〕PDF p.7。
3. **SNV → clone 的對應，在查過的來源中都沒找到。** PhyloWGS 輸入／輸出、SuperFreq 輸出、subHMM 輸出也都沒找到（搜尋範圍見 §1.3）。所以 Fig. 4a 只能當圖上的數字用，不能重現。
4. **各方法的克隆數差很多：** PhyloWGS 7（＋2 個未畫），SuperFreq 5，HATCHet 1–3（21 個 WGS replicate 中 2 最多），subHMM 3 個 subclonal 區段。它們的單位不同，**不能直接比較**，也不能合成一個「真實克隆數」。
5. **單一方法內也不穩定。** HATCHet 的 clone 比例在同一批 DNA 的 WGS replicate 間，從單一 clone（0.997）變到 0.53／0.46。〔實測〕這符合 Genome Biol 2024 的評估：HATCHet 變異最大。〔論文〕
6. **方法間比較一致的只有粗略結論：** purity 接近 100%；ploidy 約 2.85–3；細胞株不是單一 clone；大部分 driver 在 MRCA。
7. **需求表檢查：** PhyloWGS、SuperFreq、subHMM、HATCHet 的輸入都是 short read，違反「只用 long read」，只能當背景。scCNV 符合單細胞例外，但本次沒找到每顆細胞的資料檔。HCC1395 新實驗目前也暫停（CLAUDE.md）。本文只回答「資料裡有什麼」。
8. **最值得留意的新項目（§4）：** Talsania 2022 跑過 HATCHet + RCK 的 clone- and haplotype-specific karyotype，但輸出沒公開；SEQC2 VCF 內建 `PACB_TVAF`（PacBio VAF，總深度平均約 47×；見 §4.2 更正）；FTP 有 ONT／PacBio 的 tumor SV VCF。

N3 層級：這些都只支持「克隆結構的間接證據」或「觀測特徵」，都不能驗證「演化路徑」。〔推論〕

---

## 1. Fig. 4a 的 PhyloWGS 樹

### 1.1 節點（看過 PDF p.7 的圖；期刊 p.1157）

| 節點 | 圖上 CCF | 親代 | 進入此節點的枝上標的基因 | SNV 數 |
|---|---|---:|---|---|
| Normal cells | 無 | — | — | — |
| S1: MRCA | 未印 | Normal | TP53; PTEN; GATA3; NF1; MAP3K1 | 未寫 |
| S2 | 60% | S1 | PIK3CA | 未寫 |
| S4 | 51% | S2 | KRAS | 未寫 |
| S5 | 14% | S4 | 無 | 未寫 |
| S7 | 29% | S4 | CASP8; SF3B1 | 未寫 |
| S8 | 34% | S1 | 無 | 未寫 |
| S9 | 27% | S8 | 無 | 未寫 |
| S10 | 25% | S9 | 無 | 未寫 |
| S3、S6 | < 10%，未畫 | 未寫 | 未寫 | 未寫 |

全部〔論文〕Fang 2021 Fig. 4a 與圖註，PDF p.7。

- 正文只寫 PhyloWGS 樹「suggests a branching evolution」，兩個主枝從 S2、S8 開始，演化可能發生在 「in vivo or in cell culture」。〔論文〕PDF p.6–7
- 在 PDF 全文（55 頁，含 Supplementary）搜尋：`PhyloWGS` 只有 2 處（正文 p.6、參考文獻 p.9）；`S3`、`S6` 只有 Fig. 4 圖註。〔實測〕`pdftotext` 後 `grep -ic`
- **沒有寫每節點 SNV 數，也沒有寫枝長。** 枝長只是圖上幾何，不能當突變數。〔推論〕

### 1.2 CCF 的意思〔推論〕

論文沒有明說 CCF 是「含後代」還是「只算自己」。「只算自己」不可能，因為 7 個數字加總 240%。若是含後代的累積值，算出來可自洽：

| 節點 | 只算自己的比例 | 算法 |
|---|---:|---|
| S1 剩餘 | 6% | 100−60−34 |
| S2 | 9% | 60−51 |
| S4 | 8% | 51−14−29 |
| S5 | 14% | |
| S7 | 29% | |
| S8 | 7% | 34−27 |
| S9 | 2% | 27−25 |
| S10 | 25% | |

- 合計 100%。S3、S6 的比例也會包含在這些差值內，所以無法把它們分開。
- 這張表是本文推算，論文沒有這張表。圖上的整數也有捨入誤差。

### 1.3 節點與突變的對應有沒有公開

| 來源 | 查的內容 | 結果 |
|---|---|---|
| Data availability，PDF p.13 | 全文 | 列 SRA SRP162370、FTP（call set、VCF、BAM、source codes）、CGC；沒提樹或 clone 檔〔論文〕 |
| Code availability，PDF p.14 | 全文 | 只有 somaticseq `seqc2_v1.2`，產生 call set 用；沒提 PhyloWGS〔論文〕 |
| Supplementary 文字與 Table 1–10（Table 1 圖說 PDF p.50、Table 10 PDF p.55） | 關鍵字 `phylowgs`、`superfreq`、`subhmm` | 正文以外的補充頁沒找到；軟體表（Table 10）也沒列這三個〔實測〕 |
| PMC 補充檔列表 [PMC8532138](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/) | 檔名 | supplementary_materials.pdf、Supplementary_Data_1–3.xlsx；沒有 Fig. 4 或 ED Fig. 9 的 source data〔官方文件〕。xlsx 本身沒下載；論文對它們的描述是：File 1 救回的 call，File 2 臨床註解、驗證細節，File 3 長 deletion 人工檢查〔論文〕File 1：PDF p.4、p.37；File 2：p.7、p.31–32；File 3：p.30 |
| FTP 全部索引 | 2026-11-07 遞迴列 `analysis/ tools/ assembly/ release/ technical/ data/`，共 3,141 個檔；關鍵字 `clonal clone phylo superfreq subhmm subclon sccnv single.?cell cellranger river pyclone rck` | 沒有相關檔。命中的只有 `10X`（深度）、`10x_Genomics`（linked read）、`fileTree`〔實測〕清單：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/ftp_listing.tsv`、`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/ftp_data.tsv` |
| `tools/dataTable_forFigurePlots.zip` 與 `Codes_forFigurePlots.zip` | 解壓後 grep `clone phylo S10 superfreq subhmm` | 沒命中。`Fig4a.txt` 是 FFPE 突變光譜表，不是這棵樹；zip 的圖號和本論文不同（可能屬於另一篇 companion paper）〔實測〕〔推論〕 |
| v1.2.1 VCF header | `grep -ciE 'clone|clonal|CCF|subclon'` | 0 行〔實測〕本機 `SEQC2/release_v1.2.1/` |
| SEQC2 網站 https://sites.google.com/view/seqc2 | clone、PhyloWGS、scCNV | 沒提到；scRNA 只在文獻與 webinar 列表〔官方文件〕 |

**未查：** `data_to_recreate_call_set_v1-2.tar.gz`（3.8G，超過 50 MB，沒有下載）的內容。它的名稱指向 call set 重建，不太可能有樹。〔推論〕另外沒有寫信問作者。

---

## 2. 「SEQC2 五個克隆群」

### 2.1 找到的對應

Extended Data Fig. 9a，PDF p.23（我看過圖）。

- 圖註：main cancer clone（blue）與 two subclones（red、green）出現在早期；subclone（orange）與它的 descendant（peak）出現在晚期。〔論文〕
- 圖上看到正好 5 個彩色帶：藍、紅、綠、橙、洋紅。〔實測〕我把 PDF p.23 以 300 dpi 轉圖後逐欄讀像素。圖註的 "peak" 可能是 "pink" 的筆誤。〔推論〕
- 方法：只用 WES；superFreq 預設參數；一對 tumor／normal，其他 normal replicate 濾背景。〔論文〕PDF p.13
- 會議原文：「柏宇則提到 HCC1395 的 SEQC2 論文曾展示五個克隆群」。〔會議〕`meeting_record/2026_11_04_meeting_record.md:33`。這和圖註吻合，但使用者要確認是不是指這張。

### 2.2 從圖估的寬度（只是讀圖，不是資料）

讀右緣（x≈975／1406）。每色都被下一色包住，所以外框寬度是含內層的累積值。〔實測〕讀圖誤差約 ±0.02〔推論〕。

| 顏色 | 累積（外框上下差） | 扣掉內層 |
|---|---:|---:|
| 藍 main | ~0.97 | ~0.12 |
| 紅 | ~0.85 | ~0.19 |
| 綠 | ~0.66 | ~0.22 |
| 橙 | ~0.44 | ~0.25 |
| 洋紅 | ~0.19 | ~0.19 |

三個解讀上的限制：

- 包住的畫法看起來是一條 chain，圖註只明說橙→洋紅是後代。若真是 chain，就和 Fig. 4a 的分枝不同。論文沒有討論這個差異，只說 clonal expansion 被 SuperFreq「further confirmed」。〔論文〕〔推論〕
- SuperFreq 要求 clone 符合 phylogenetic tree 的「clonal unitarity」：子 clone 的 clonality 總和不能顯著大於親代。〔論文〕[10.1371/journal.pcbi.1007603](https://doi.org/10.1371/journal.pcbi.1007603)。這是模型約束，不是獨立證明。
- SuperFreq 的 river plot 橫軸在原論文是 sample（如 Dx、Rel）。Fang 只有一個 tumor，橫軸沒有標籤，所以「早期／晚期」來自模型排序，不是時間量測。〔推論〕黑色外區的意義，圖註和 SuperFreq README 都沒講。

### 2.3 其他 5 的候選與排除

| 候選 | 內容 | 判斷 |
|---|---|---|
| Fang 2021 文字「five」 | 五個定序資料組、五個 data group score | 不是克隆〔論文〕PDF p.3、p.12 |
| HATCHet 5 clone | SPP 5%（30X、100X、200X）與 10%（30X、50X、100X、200X、300X）共 8 個檔輸出 5 個 tumor clone | 低 purity 的擬合問題，且只在 FTP，不是「論文展示」〔實測〕；既有文件判為擬合失敗 |
| Fig. 4a | 8 個節點／7 個 CCF | 不是 5〔論文〕 |
| Fig. 4c scCNV | 1,270 顆，complete linkage 分群的熱圖 | 圖註和正文都沒寫 cluster 數〔論文〕PDF p.7、p.13 |
| Genome Biol 2024 CNV | 文內只說 HCC1395「highly heterogeneous」「large subclones」，並引用前作。「five」是五個 replicate 分組 | 沒有克隆數〔論文〕[10.1186/s13059-024-03294-8](https://doi.org/10.1186/s13059-024-03294-8) |
| Talsania 2022 | HATCHet + RCK「clone- and haplotype-specific」，Fig. 3e 是 Circos | 沒寫 clone 數〔論文〕[10.1186/s13059-022-02816-6](https://doi.org/10.1186/s13059-022-02816-6) |

**會議的「六個克隆」：** 在 Fang PDF 的 `six`、上述 CNV／SV 論文內沒對上克隆。關鍵字找到的 "six clusters" 在 Chen 2021，指五株細胞混合物的分群，和 HCC1395 克隆無關。〔論文〕[10.1038/s41587-020-00748-9](https://doi.org/10.1038/s41587-020-00748-9)。會議紀錄本身也寫是「舉例」，未必指 SEQC2。

---

## 3. 各方法給的克隆數與比例

**先看單位。** 這些數字不是同一種東西：PhyloWGS 與 SuperFreq 是 SNV 為主的 cluster；HATCHet 是全基因組 CN profile；subHMM 把不同比例的 subclonal 區段各算一個 subclone（Fang Methods 明寫）；FACETS 是每段的 cell fraction。〔論文〕〔推論〕

| 方法 | 資料 | 克隆數 | 比例 | 來源 |
|---|---|---|---|---|
| PhyloWGS | bulk，正文寫 WGS 與 WES；實際輸入未寫 | S1–S10；7 個有 CCF，2 個 < 10% 未畫 | 60／51／14／29／34／27／25%（累積，§1.2） | 〔論文〕Fig. 4a；無公開輸出 |
| SuperFreq | WES | 5 | 只有圖；讀圖累積 ~.97／.85／.66／.44／.19 | 〔論文〕ED Fig. 9a；無公開輸出；數字〔實測〕讀圖 |
| subHMM | Illumina WGS | main + subclone 面板 3 個彩色區段（chr1 兩段、chr4 一段） | 長條無刻度可讀；purity 99% | 〔論文〕ED Fig. 9b，PDF p.23，p.6–7；數區段〔實測〕放大圖；無公開輸出 |
| 10x scCNV | 1,270 顆 HCC1395 | 沒寫數字 | 沒寫 | 〔論文〕Fig. 4c；Loupe 視覺化，無每顆細胞的表 |
| HATCHet v1.0.4 | 21 WGS | 1 clone：6 份；2：14 份；3：1 份 | normal .003–.019；最大 clone .532–.997；常見兩型：~.77–.80／~.19–.21，~.53–.62／~.36–.46 | 〔實測〕`SEQC2/CNV/WGS/hatchet/*.hatchet.txt` 首行 `u_*` |
| HATCHet | 12 WES | 1：4；2：6；3：2 | 例 .732／.151／.113（FD_2） | 〔實測〕`SEQC_CNV_raw_data.zip` |
| HATCHet | FFG（8）、FFX（7）、LBP（7） | FFG 1：4，2：4；FFX 1：2，2：4，3：1；LBP 1：1，2：6 | 未列 | 〔實測〕同上 |
| HATCHet | SPP（42） | 1：14；2：15；3：5；5：8 | 300X 100%：.995 單一；100X 100%：.541／.453（同比例不同深度就不同） | 〔實測〕同上 |
| FACETS 0.6.0 | 21 WGS | 無克隆概念，只有每段 `cf.em` | 主水平 .91–.95，佔基因組 63–93%；其餘分散在多個水平（≥1% 基因組的水平數 1–15） | 〔實測〕`SEQC2/CNV/WGS/facets/*.fit.cncf.txt` |
| DRAGEN 4.0.x | 21 WGS | 無 clone 層；`SUBCLONAL` 記錄 0 筆 | purity 1.00；ploidy 2.95–2.99 | 〔實測〕`SEQC2/CNV/WGS/dragen/*.cnv.vcf` header |
| ascatNgs | 21 WGS | FTP 只放整數 CN，無 clone 欄 | 無 purity／ploidy 檔 | 〔實測〕`*.copynumber.caveman.csv`；FTP 關鍵字 `samplestatistics purity ploidy` 無命中 |
| Control-FREEC | WGS | 無 clone 欄 | 7 欄：位置、CN、狀態、genotype、不確定度 | 〔實測〕FTP `analysis/CNVs/WGS/controlfreec/WGS_EA_T_1...bam_CNVs`（已下載 1 份，122K） |
| CNVkit | WGS | 手動 re-center，無 clone | — | 〔論文〕Genome Biol 2024 Methods |
| HATCHet + RCK | WGS | 未寫 | 未寫 | 〔論文〕Talsania 2022 Fig. 3e；Additional file 與 PMC 頁可見部分沒列輸出 |

### 一致與不一致

**一致**

- purity 高：subHMM 99%〔論文〕，HATCHet WGS normal ≤ .019、DRAGEN 1.00〔實測〕。
- 不是單一 clone（論文主張）。但 HATCHet 有 6／21 份 WGS 輸出單一 clone，這點不是每份都支持。〔實測〕
- 低 purity 的估計方向一致（300X，名義 100／75／50／20／10／5%）：
  - HATCHet tumor 合計：.995／.682／.429／.242／擬合失敗／擬合失敗〔實測，同既有文件〕
  - DRAGEN：1.00／.70／.45／.26／.15／NA〔實測〕`SEQC2/CNV/SPP/dragen/SPP_300x_*.cnv.vcf`

**不一致**

- 克隆數：7（＋2）、5、3 區段、1–3。單位不同，不能說誰錯。〔推論〕
- 結構：Fig. 4a 分枝。SuperFreq 圖面是包住的畫法。論文沒做逐 clone 對應，也沒有資料可以對。〔論文〕〔推論〕
- 最大 clone 比例：HATCHet 同一批 DNA 跨 replicate 從 .53 到 .997。NV 中心 3 份都單一 clone，NS 中心 9 份則出現 1、2、3 clone。〔實測〕Genome Biol 2024 把 HATCHet 列為 replicate 間變異最大的 caller 之一，並歸因於 ploidy 判定不準。〔論文〕
- Ploidy／染色體：Genome Biol 2024 用 2.85〔論文〕；DRAGEN 2.95–2.99〔實測〕；ED Fig. 5 圖註寫 hypertetraploid，64–79 條（PDF p.19）；補充文字又寫 near-triploid，66 條（PDF p.30）。同一篇論文內的描述不同。〔論文〕

**結論：** 本機結果檔不能支持任何單一克隆數。可以講的是「有 subclonal 訊號，存在比例不小的 subclone」。〔推論〕

---

## 4. FTP 與其他來源上，既有文件沒列的項目

既有文件指 `research/simulation_pipeline_research/truth_evidence_2026-10-25/03_SEQC2_COLO829_celllines.md` §10。FTP 前綴：`https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/`。全部〔官方文件〕索引，2026-11-07 讀。

### 4.1 FTP

| 路徑 | 大小 | 內容與關聯 | 符合 long read？ |
|---|---:|---|---|
| `analysis/SVs/VCFs/tumor.ont.sniffles.vcf.gz` | 889K | ONT tumor SV | 是 |
| `analysis/SVs/VCFs/tumor.ont.nanosv.vcf.gz` | 783K | 同上 | 是 |
| `analysis/SVs/VCFs/tumor.pacbio.sniffles.vcf.gz` | 187K | PacBio tumor SV | 是 |
| `analysis/SVs/VCFs/tumor.pacbio.pbsv.vcf.gz` | 167K | 同上 | 是 |
| `analysis/SVs/VCFs/normal.ONT.sniffles.vcf.gz`、`normal.ONT.nanosv.vcf.gz` | 3.4M、54M | matched normal | 是 |
| `analysis/SVs/VCFs/tumor.Bionano.Access.A{1,2,3}.vcf.gz` | 約 105K | optical map | 否，但非 short read |
| `analysis/CNVs/{WGS,WES,SPP,FFG,FFX,LBP}/{cnvkit,controlfreec}/` | 每檔 < 1M | 既有文件只列四個 caller；這兩個 caller 也在 `SEQC_CNV_raw_data.zip` 內 | 否 |
| `analysis/CNVs/{WES,FFG,FFX,LBP}/` | 每檔 < 2M | 不同條件的 allele-specific CN；本機只在 zip 內 | 否 |
| `analysis/CNVs/orthogonal_technologies/illumina_array/FDA_Cyto_wgc_bookmark_hg38.csv` | 134K | array CN | 否 |
| `analysis/CNVs/orthogonal_technologies/long_reads/result_BED/BioNano_Andy/A_Tumor_all_clustered_CNV_summary.bed` | 17K | Bionano 分數 CN | 否 |
| `analysis/SNVs/vcfs/{WGS,WES,SPP,LBP,FFX,FFG}/` | 每檔 < 100M | 每 replicate、每 caller 的 VCF，有 VAF | 否 |
| `analysis/SNVs/cancer_reference_samples_supporting_files/v1.0/bed_files/germline_chromosome_arm_loss.bed` | 73 B | 6p、16q、X 的正常側 arm loss | 背景 |
| `data/reads/SRA_run_accession_list` | 26K | run 對照 | — |
| `tools/dataTable_forFigurePlots.zip`、`Codes_forFigurePlots.zip` | 440K、16K | 圖表資料，和克隆無關（§1.3） | — |

**FTP 上沒找到：** scCNV、allele-specific 的 subclonal 真值、per-SNV CCF、RCK 輸出（搜尋範圍見 §1.3）。

### 4.2 本機已有檔內的欄位

- `SEQC2/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz` 有 `PACB_TVAF`、`PACB_NVAF`、`PACB_T_DP`、`PACB_N_DP`。既有文件只列 `TVAF` 等欄位。這是 call set 內唯一的 long read VAF。
- **主 agent 更正（2026-11-07）：** `PACB_T_DP` 是 `Number=2`，header 寫「variant and total sequencing depth」。原先的 13.8× 是 variant depth 的平均。總深度平均 47.2×、中位 44×（p10 25、p90 74），和 Fang 的 PacBio 約 40× 相符，沒有矛盾。〔實測〕`bcftools query -f '%INFO/PACB_T_DP\n'` 後分欄計算。

### 4.3 FTP 外

- **Talsania 2022 Additional file 4（Table S4）：** 1,788 SV 高信心集。論文 Availability 只指向 SRA，PMC 頁列的 Additional file 沒有 RCK／HATCHet 輸出。〔論文〕〔官方文件〕[PMC9746098](https://pmc.ncbi.nlm.nih.gov/articles/PMC9746098/)。RCK 指令有寫（`rck --scnt ... --acnt ...`），但指的輸入檔沒公開。
- **ENA SRP162370（PRJNA489865）：** 241 runs：WGS 191、WXS 43、AMPLICON 6、Hi-C 1。22 個 10x Chromium run 的 library name 都是 `CHR_*`，Talsania Table S1 說明是 linked-read。在 `library_name`、`experiment_title` 中，以 `single`、`CNV`、`scCNV` 沒找到 scCNV。〔實測〕ENA filereport；Data availability 寫 raw data 在此，但至少以這些欄位認不出 scCNV。
- **ENA 全庫 `*HCC1395*`（標題、sample、library；最多 2000 筆，回傳 501 筆）：** 除了 PRJNA504037 的 scRNA，以 `single`、`cnv`、`10x`、`chromium`、`scDNA` 沒找到 HCC1395 的 DNA 單細胞 run。〔實測〕
- **PRJNA504037（Chen 2021 scRNA）：** HCC1395、HCC1395BL scRNA，ENA 列 348 筆。原文把癌細胞視為比 B 細胞更 heterogeneous，但論文目的是批次比較，沒有給克隆數。〔論文〕[10.1038/s41587-020-00748-9](https://doi.org/10.1038/s41587-020-00748-9)。它量的是表現，不是 DNA。
- **其他 long read：** PRJNA986292（ONT DNA）、PRJNA1216989（ONT R10 panel）、PRJNA1086849（CASTLE）、PRJNA1283158（MinION，含 eccDNA 9 筆）。〔官方文件〕ENA。後者可能和染色體外 DNA 相關，內容未深入。

---

## 5. 未解問題

1. 使用者要確認：「五個克隆群」是否就是 ED Fig. 9a。
2. Fig. 4a 的 PhyloWGS 輸入與 node assignment：只有問作者才可能取得（corresponding authors，PDF p.13 提到 gDNA 聯絡方式；沒有提到樹）。
3. scCNV 每顆細胞的資料在哪：查過的欄位認不出。可再查 SRA 原始 metadata、或 NCBI BioSample。本次未查。
4. Fig. 4a（分枝）和 ED Fig. 9a（包住的畫法）是否矛盾：沒有資料可判斷。
5. ~~PacBio 深度矛盾~~：已解決，是讀錯欄位（見 §4.2 更正）。

---

## 6. 指令與中間檔

- 爬 FTP：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/crawl_a.py`
- CNV 摘要腳本與輸出：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/sum_a.py`、`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/cnv_summary.txt`
- 讀圖腳本：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/river.py`
- 外部下載（都 < 1 MB）：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/agent_a/`

文獻依 PubMed／PMC 取得：[Fang 2021](https://doi.org/10.1038/s41587-021-00993-6)、[Talsania 2022](https://doi.org/10.1186/s13059-022-02816-6)、[Genome Biol 2024](https://doi.org/10.1186/s13059-024-03294-8)、[Chen 2021](https://doi.org/10.1038/s41587-020-00748-9)、[SuperFreq 2020](https://doi.org/10.1371/journal.pcbi.1007603)。
