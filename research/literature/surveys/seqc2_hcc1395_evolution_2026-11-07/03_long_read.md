# C 部分：HCC1395／HCC1395BL 的 long read 與 haplotype 資料調查

調查日期：2026-11-07。範圍：唯讀文獻與資料調查。依 `CLAUDE.md`，HCC1395 的觀察與驗證目前暫停；本文只盤點既有資源，不提新實驗或擬合參數。

## 結論

1. **公開的 HCC1395 long read DNA 有 6 組來源：** SEQC2 PacBio Sequel（CLR）、SEQC2 ONT MinION、HKU ONT R10（SRR25005626／25）、CASTLE ONT R10（SRR28305167／66）、NYGC ONT（SRR32171607／06）、PacBio Revio HiFi（不在 SRA）。全部符合 long read 需求。〔官方文件〕
2. **沒有找到 tumor assembly、Pore-C、Strand-seq 或 T2T。** 只有 normal 的 assembly（Xiao 2022 HCC1395BL_v1.0、Wakhan BL1395）。CASTLE 的 Pore-C 和 Release 3 Hi-C 都不含 HCC1395。〔官方文件〕
3. **新發現：SRR32171607（NYGC）和本機 `ONT_Dorado` 很可能是同批 molecule 重新 basecall。** 25 條 NYGC read 中，16 條在 `ONT_Dorado` 找到同位置、同長度的 read；HKU 是 0／25，本機 5kHz 是 2／25。樣本只有 25 條，且都在 chr1 開頭。〔實測〕這可解釋實驗室把 `t7_n29` 檔稱為 `HCC1395_NYGC`。〔推論〕
4. **本機 `ONT_5khz` 的公開來源仍未確認。** read tag 顯示 flow cell PAM42678、2023-09-12、`dna_r10.4.1_e8.2_400bps_sup@v4.3.0`。它和 SRR32171607 不是同批 read。〔實測〕
5. **Wakhan：本機沒有 HCC1395 的 Wakhan segment 表，也沒有 purity／ploidy 值。** 本機只有逐 het SNP 的 reference coverage、逐染色體 PDF 和腳本。數值應在 `castle_benchmarks.tar.gz`（6.7 GB），未下載。preprint 正文沒有給 HCC1395 的 purity、ploidy、WGD 或 subclonal 比例。〔實測〕〔論文，WebFetch 摘要〕
6. **`timing_scripts` 是通用工具，沒有 HCC1395 的輸入或輸出。** 它用 HP 內 VAF 把每個 phased SNV 指派到 multiplicity（epoch），再分 early／late／subclonal。〔程式〕
7. **PRCGAP 確認不含 HCC1395。** 8 株是 COLO829、H1437、H2009、H209、H2126、HCC1937、HCC1954、HG008。〔實測〕
8. **在查過的來源中，沒找到 HCC1395 逐 SNV 的 HP 或 multiplicity 公開結果。** LongPhase-S 只報 read 層級；Wakhan 只公開方法。本機有實驗室自算表，但不公開、也不是真值。
9. **沒找到 long read 研究重建 HCC1395 的事件順序。** 最接近的只有：Severus 的 chromoplexy（chr2、6、8、17、20）、Talsania 的 Hi-C chromothripsis 圖、HATCHet + RCK 的 clone／haplotype karyotype。kataegis 在 7 篇 HCC1395 全文都是 0 次。
10. **SEQC2 與 CASTLE benchmark 的公開比較：在查過的全文中沒找到。** 本機計數顯示，CASTLE orthogonal-tools 檔案涵蓋 SEQC2 的 90.4%（35,647／39,447）。HC 區外 ClairS PASS 有 99.0%（80,980／81,813）也在這個 benchmark 裡，所以它不能當作 ClairS 的獨立真值。〔實測〕〔推論〕

### 需要主 agent 留意的證據等級

- 標「WebFetch 摘要」的內容由小模型讀出，**我沒有逐字核對**：Wakhan preprint、LongPhase-S、Chen 2026、Qin 2025、PRCGAP preprint。依 L3，引用前要回原文。
- 逐字核對過的全文（用 PMC／Europe PMC 文字檢索）：Talsania 2022、Fang 2021、Severus、ClairS、ClairS-TO、Xiao 2022、Genome Biol 2024 CNV、SAVANA、Sniffles2。
- 讀不到：DeepSomatic 期刊頁（303 轉登入）、Wakhan v2（403）、各論文補充表、ClairS 結果站（回非列表頁）、Feng 2025、colorSV 全文（只有 PubMed 摘要）。

## 問題 1：公開 long read 資料清單

深度是 `bases ÷ 3.1 Gb`，是 nominal 值，不是實測覆蓋度。〔推論〕bases、中心、日期取自 SRA runinfo 與 ENA portal（查詢：`HCC1395[All Fields]`、`HCC1395BL[All Fields]` × ONT／PacBio 平台，2026-11-07）。〔官方文件〕

### 1.1 全基因體 DNA（符合 long read 需求）

| 資料 | Accession | 樣本 | 平台 | Gb（約 ×） | 中心 | SRA 公開 | 細胞來源 | 本機 | N3 層 |
|---|---|---|---|---:|---|---|---|---|---|
| SEQC2 | SRR8955953／PRJNA489865 | HCC1395 | PacBio Sequel（CLR；論文 20 kb library） | 140.6（45×；論文 39X） | SEQC2 | 2019 | ATCC CRL-2324 擴增 | 否 | 觀測特徵 |
| SEQC2 | SRR8955954 | HCC1395BL | 同上 | 160.6（52×；論文 44X） | SEQC2 | 2019 | ATCC CRL-2325 擴增 | 否 | 觀測特徵 |
| SEQC2 | SRR16005301 | **metadata 寫 BL；title／library 寫 HCC1395** | ONT MinION（SRA 未寫 pore；2021 年資料，推測 R9〔推論〕） | 38.4（12×） | Frederick National Lab | 2021 | 同上 | 否 | 觀測特徵 |
| SEQC2 | SRR17096031 | HCC1395BL | ONT MinION | 58.1（19×） | Frederick | 2021 | 同上 | 否 | 觀測特徵 |
| SEQC2 | SRR13377175 | HCC1395BL | ONT MinION | 47.0（15×） | FDA | 2022 | 同上 | 否 | 觀測特徵 |
| HKU | SRR25005626／PRJNA986292 | HCC1395 | ONT PromethION R10 Q20+ 4 kHz | 237.2（77×；論文 75×） | HKU（論文：HKU、Novogene 兩處定序） | 2023 | 公開文字未寫批次；SRA 名稱為 Human Genomic DNA | **是**：`/big8_disk/data/HCC1395/ONT/` | 觀測特徵 |
| HKU | SRR25005625 | HCC1395BL | 同上 | 141.3（46×；論文 45.55×） | 同上 | 2023 | 同上 | **是** | 觀測特徵 |
| CASTLE R1 | SRR28305167／PRJNA1086849 | HCC1395 | ONT PromethION R10（LSK114） | 248.4（80×；README 246 Gb，N50 10 kb） | SRA：NCI；Severus：G.N.、A.H.、N.R. | 2024 | ATCC CRL-2324 購入 | **是**（見 1.3）：`/big8_disk/Google_somatic_data/bams/HCC1395/` | 觀測特徵 |
| CASTLE R1 | SRR28305166 | HCC1395BL | 同上 | 90.9（29×；README 90 Gb，N50 11 kb） | 同上 | 2024 | ATCC CRL-2325 | **是** | 觀測特徵 |
| NYGC | SRR32171607／PRJNA1216989 | HCC1395-T | ONT PromethION | 341.4（110×） | NYGC | 2025 | SRA 未寫 | **可能同 CASTLE molecule，版本不同**（見 1.3） | 觀測特徵 |
| NYGC | SRR32171606 | HCC1395-N | 同上 | 142.4（46×） | NYGC | 2025 | SRA 未寫 | 未核對 | 觀測特徵 |
| PacBio | 不在 SRA；`downloads.pacbcloud.com/public/revio/2023Q2/HCC1395/` | HCC1395 | HiFi Revio（5mC） | 180.9（58×，讀長 14,285 bp） | PacBio | 2023-07 | **ATCC gDNA CRL-2324D** | 否 | 觀測特徵 |
| PacBio | 同上 | HCC1395-BL | HiFi Revio | 128.0（41×，讀長 16,863 bp） | PacBio | 2023-07 | **ATCC gDNA CRL-2325D** | 否 | 觀測特徵 |
| 本機 5kHz | **公開來源未確認** | HCC1395、BL | ONT R10.4.1 400bps，5 kHz，Dorado sup v4.3.0，5mCG／5hmCG | 未量 | 未確認 | — | 未確認 | **是**：`/big8_disk/data/HCC1395/ONT_5khz_simplex_5mCG_5hmCG/` | 觀測特徵 |

補充：
- `SRR16005301` 的 sample 欄寫 HCC1395BL，但 experiment title 是「HCC1395 Nanopore」、library 是 `HCC1395_ONT`。Talsania 2022 寫 tumor 12X、normal 19X，正好對應 38.4 Gb 和 58.1 Gb。它很可能是 tumor，sample 欄有誤。〔推論〕用它前要核對。
- 為什麼全部只標「觀測特徵」：這些都是原始 read，本身不含 clone label 或樹，不支持克隆結構或演化路徑。〔推論〕Revio 用 ATCC 販售的 gDNA；SEQC2 的 gDNA 由 ATCC 從 master bank 擴增後分送各定序中心；論文未給代數。在查過的 SRA 欄位、Talsania、Fang、Severus、ClairS 全文中，都**沒找到 passage number**。
- Severus 明寫：CASTLE 其他細胞株來自同一 DNA extract，**HCC1395 例外**；HCC1395 只新定序 ONT，HiFi 與 Illumina 來自公開資料。〔論文〕DOI 10.1038/s41587-025-02618-8。所以 CASTLE 的 HCC1395 跨平台比較是不同細胞培養或 DNA 製備。〔推論〕

### 1.2 Hi-C、Pore-C、Strand-seq、assembly

| 類型 | 結果 | 來源 | 需求 | N3 層 |
|---|---|---|---|---|
| Hi-C（Dovetail） | Talsania：tumor 37X、BL 34X，每樣本 3 library；總存取 SRP162370。ENA 對 PRJNA489865 只查到一個 Hi-C run：SRR13377174（215 Gb，sample＝BL，library `HCC1395BL_HiC`）。**tumor Hi-C 的 run 在本次查詢中沒找到。** | 〔論文〕〔官方文件〕 | Illumina 2×75；不是 long read，只作 phasing 輔助 | 觀測特徵 |
| CASTLE Hi-C（Release 3）與 Pore-C（Release 2） | README 只列 HCC1954、HCC1937、H1437、H2009、Hs578T（Hi-C）與 HCC1937BL、BL1437、BL2009（Pore-C）。**不含 HCC1395。** | 〔官方文件〕 `github.com/CASTLE-Panel/castle` | — | — |
| Strand-seq | 在 SRA `HCC1395` × Strand-seq、CASTLE README、WebSearch 兩組關鍵字中沒找到。 | 〔官方文件〕 | — | — |
| T2T | CASTLE README：T2T 版本 in progress，未發布。 | 〔官方文件〕，WebFetch 摘要 | — | — |
| HCC1395BL_v1.0 | PacBio、Illumina、10x、Hi-C 等 5 平台；chromosomal scale、haplotype phased；1,645 scaffolds，N50 69.97 Mb；GenBank JAEOAY000000000（repo 既有文件）。**只有 normal。** tumor 只做 evaluation，沒有 tumor assembly。 | 〔論文〕DOI 10.1186/s13059-022-02803-x（PMID 36352452，PMC9648002） | 混合資料 | 觀測特徵 |
| BL1395（Wakhan） | hifiasm（ONT + 公開 Hi-C）；Results 寫 N50 19 Mb，Methods 寫 NG50 21 Mb；8 個 apparent phase switch，其他 normal 平均約 2 個；read N50 11 kb。`castle_normal_assemblies.tar.gz`（8.36 GB，未下載）。 | 〔論文，WebFetch 摘要〕〔官方文件〕Zenodo 21611881 | ONT + Hi-C | 觀測特徵（germline phasing） |
| HCC1395-BL self-assembly | Qin 2025：hifiasm v0.19.6，只當 filter；未說是否 haplotype-resolved。 | 〔論文，WebFetch 摘要〕DOI 10.1101/2025.10.28.685154 | HiFi | 觀測特徵 |

### 1.3 本機資料的來源核對

方法：取 ENA FASTQ 開頭 3 MB（SRR32171607、SRR25005626，存於 `/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/agent_c/dl/`），用 minimap2 比對 GRCh38，再到本機 CRAM 的同位置找 read。SRR32171607 的 FASTQ 是座標排序，read name 已被抹除，所以只能比序列。

| 比對 | exact sequence | 同位置（±40 bp）、同股、同長（±1%） |
|---|---:|---:|
| 陽性對照：SRR25005626 vs 本機 `ONT/` | 8／8 | — |
| SRR32171607 vs 本機 `ONT_Dorado` | 0／20 | **16／25** |
| SRR32171607 vs 本機 `ONT/`（HKU） | 0／20 | 0／25 |
| SRR32171607 vs 本機 `ONT_5khz` | 0／20（另一批 0／15） | 2／25 |

解讀〔推論〕：
- `ONT_Dorado` 和 SRR32171607 序列不同、片段邊界相同。這最符合「同批訊號、不同 basecall」。Severus 的作者貢獻把 HCC1395 ONT 歸給 G.N.、A.H.、N.R.，也不矛盾；但作者縮寫對應到 NYGC 我未查證。
- SRR32171607 多了約 93 Gb。多出的部分可能是更多 run，尚未確認。
- 限制：只測 chr1 開頭 25 條 read。

其他本機事實〔實測〕：
- `ONT/HCC1395.cram` 的 read name 是 `SRR25005626.*`。ClairS 論文說此資料是 Q20+ 4 kHz、Guppy v6.1.5。〔論文〕
- `ONT_Dorado` tumor 來自 3 個 flow cell run：`HCC1395-T__20230317_…PAK70131`、`20230323_…PAO34127`、`20230323_…PAO32353`（`samtools view -H`）。
- `ONT_5khz` 第一批 read 的 tag：`RG:Z:62dd4ce4…_dna_r10.4.1_e8.2_400bps_sup@v4.3.0`、`fn:Z:PAM42678_…`、`st:Z:2023-09-12`。
- `docs/tumor_sample.md` 第 30 行說 basecaller 尚未查證，這兩筆資訊可補上；`ONT_5khz` 的來源文件也沒寫。

### 1.4 排除：不符合「全基因體 DNA long read」

| 資料 | 違反 |
|---|---|
| SRR23456709–11（PRJNA934933，WashU，direct RNA／cDNA）；SRR21678862–63（GEO）；SRR28000130（CCLE Revio RNA）；SRR40571719（CASTLE R4 IsoSeq） | RNA，不是 DNA |
| PRJNA1283158（UAMS，MinION，eccDNA 富集，各約 1–1.6 Gb，共 9 run） | 富集，非全基因體 bulk |
| Illumina／10x linked-read | 不是 long read；依需求表排除 |

## 問題 2：Wakhan 與 HCC1395

### 2.1 本機有什麼

路徑：`/big8_disk/boyu114/benchmark_data/CASTLE/wakhan_zenodo_21611881/`。解壓副本（只讀用）：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/3f963cce-aae7-4315-bc42-16832daef81c/scratchpad/agent_c/w/`。Wakhan 內的樣本名是 `H1395`。

| 檔案 | 欄位／內容 | 來源 |
|---|---|---|
| `benchmarking/profiles_{hifi,ilmn,ont}/H1395.nocen.bed` | **無 header**。`chr, pos, hp1_reads, hp2_reads`。每列一個 het SNP；不是 CN segment。列數：HiFi 2,096,593；Illumina 2,093,487；ONT 2,099,789。 | 〔程式〕`benchmarking/scripts/get_reference_coverage.py:64`；〔實測〕`wc -l`、`head` |
| `cna_profiles_visualization_castle/H1395/cn_chr{1..22}.pdf` | 22 張圖（無 chrX）。軌道：Reference coverage、Wakhan、Savana、Purple、Hatchet、Battenberg。只有圖，沒有表。 | 〔實測〕`pdftotext`、`pdftoppm` |
| `benchmarking/cna_vis/cna_vis.py` | 繪圖。有 `reassign_haplotypes_by_coverage`（:123）。 | 〔程式〕 |
| `benchmarking/scripts/convert_scripts/convert_wakhan.py` | 讀兩個 HP BED：`chr,start,end,coverage,cn`（:22），合併成 `#chrom start end CN1 CN2 cov1 cov2`（:41）。 | 〔程式〕 |
| `benchmarking/scripts/profile_score.py` | 用 het SNP coverage 評分 CN profile（`benchmark`，:319）。 | 〔程式〕 |
| `timing_scripts/` | 見 2.3。 | 〔程式〕 |

**本機沒有的：** Wakhan 對 HCC1395 的 segment BED、purity、ploidy。依 Zenodo 說明，應在 `castle_benchmarks.tar.gz`（6.73 GB）；乳癌面板在 `breast_cell_lines.tar.gz`（2.12 GB）。兩者依規則未下載，內容未驗證。〔官方文件〕Zenodo 21611881 v2.0（2026-07-26）。

Wakhan 目前 README 的輸出格式：`solution_<ploidy>_<purity>_<confidence>/`、`solution_rank_<N>`、`solutions_ranks.tsv`；內含 `integer_profile.{bed,vcf,html}`、`subclonal_profile.*`（需 `--copynumbers-subclonal-enable`）。README 沒提 WGD。〔官方文件，WebFetch 摘要〕`github.com/KolmogorovLab/Wakhan`。注意 `timing_scripts/README.md:76-79` 和 `convert_wakhan.py` 用的是舊的逐 HP BED。

### 2.2 Wakhan 對 HCC1395 的判讀

| 項目 | 結果 | 來源 |
|---|---|---|
| purity | **未在可讀來源找到。** 只有 60%／80% DNA 混合的論述，且用 HCC1954、H1437。 | 〔論文，WebFetch 摘要〕 |
| ploidy | 同上，未找到。 | 同上 |
| subclonal 片段比例 | 未找到。Wakhan 不建模 clone mixture，只標記偏離 coverage model 的 segment。 | 同上 |
| LOH 比例 | 未找到 HCC1395 專屬值。8 株乳癌共 86 個 LOH，約 60% partial-arm、33% whole-arm、7% full-chromosome。 | 同上 |
| WGD | 未找到 call；README 也沒提。 | 同上 |
| 其他 | HCC1395 歸為 highly rearranged；Wakhan 解決 6 個 challenging case；BL1395 有 2 條染色體的大 LOH，作者認為是建株後發生。 | 同上 |

未讀：Supplementary Table 1、2、8；Fig. 2；Wakhan v2（403）。

**chr17 目視（低解析度，只當線索）：** Wakhan 一條 HP 約為 0；另一條約為 3（到約 20 Mb）、2（到約 68 Mb）、5／4／5（遠端）。Purple 相同；Savana 尺度較低（約 2／1／3 系列）；Hatchet、Battenberg 大多是 2。〔實測〕這表示不同工具對同一區段的絕對 CN 不一致；整條 chr17 只剩一條 HP，和 Fang 2021 的 17q NLOH 方向相同，但 17p 這裡也顯示單一 HP。〔推論〕

可對照的非 Wakhan 數值（nominal 與實測要分開）：

| 來源 | purity | ploidy | LOH | 性質 |
|---|---|---|---|---|
| Fang 2021 subHMM | 99% | — | clonal 17q NLOH | 〔論文〕Illumina 模型估計 |
| Genome Biol 2024 | — | 2.85（引用） | 320 LOH，1,490.4 Mb | 〔論文〕repo 既有文件 |
| Chen 2026（LongPhase-TO） | 未給 | — | HCC1395、HCC1937 為 51–56%；HKU、NYGC 差 ≤ 2%（ASCAT 差到 6–7%） | 〔論文，WebFetch 摘要〕preprint；門檻由 SEQC2 HCC1395 區間選出，所以和 CytoScan 的一致不完全獨立 |
| LongPhase-S（`hcc1395_old_tagging_purity.out`） | 0.992 | — | — | 〔實測〕repo `docs/data_input.md:36` |
| 本 repo ASCAT，5 kHz | 0.97 | 3.06 | — | 〔實測〕`lab_report/hcc1395/2026-10-30_ascat_hcc1395_5khz`；2026-08 跑是 0.99／2.90 |

這些都支持「觀測特徵」，最多加上 clonal 片段的層級。

### 2.3 `timing_scripts` 在算什麼

路徑相對於 `timing_scripts/`。`grep -rn 1395` 無結果。README 範例的 `--purity 0.99` 只是範例值，不是 HCC1395 結果。

流程：

1. **SNV 指派 HP。** 取 PASS SNV；對每個位點數 ALT read 上的 HP tag，多數決，平手為 `UNKNOWN`（`phase_somatic_mutations.py:114-119`）。
2. **合併 CN。** 兩條 HP 的 BED 併成 `CN_HP1, CN_HP2`（`harmonize_segments.py`）。
3. **算 HP 內 VAF。** `hp_vaf = HP 上 alt ÷ HP 上總 read`（`plot_epoch_composition.py:243-249`）。
4. **指派 epoch。** 預期 VAF＝`c·p / (k·p + 1−p)`（`:162-168`），取最近的 c（`:171-185`）。`c = k` 最早，`c = 1` 最晚（`README.md:24-25`）。
5. **校正。** 權重 `c/k`（`:285-287`），假設突變率固定（`README.md:244-250`）。
6. **分類**（`timing_coverage.py:126-150`）：
   - `hp_vaf < 0.5 × 每份預期 VAF` → `subclonal`（:132）
   - 1+1 → `diploid`；1+0 → `hemizygous`
   - 另一 HP 為 0、自身 > 1 → `clonal_early` 或 `clonal_late`
   - 自身 1、另一 HP > 1 → `clonal_na`（:147）
7. **和 short read 比。** `classify_sr` 用總 VAF，major、minor 兩種假設一致才算可定時（`:186-197`）。
8. **HP bias。** `(HP1 − HP2)/(HP1 + HP2)` 的逐 bin 密度差（`plot_haplotype_bias.py:413`），逐 arm 取中位數（:475），再和 CN 變化不對稱做相關（`README.md:345-350`）。

程式行為和文字的差異〔程式〕〔推論〕：
- `README.md:59` 列 `MIXED`，但 `assign_hp` 不會輸出它。
- README 列 `add_hp_coverage.py`、`add_ref_alt.py`，tar 內沒有（`tar -tzf`）。
- `plot_epoch_composition.py:887` 的 `vaf_expected` 是 `c/cn`，沒用 purity，和 `:162-168` 不同。
- epoch 圖不排除 subclonal：低 VAF SNV 一律落到最近的 `c=1`（`:171-185`）。只有 `timing_coverage.py` 分出 subclonal。
- 每個 HP 只有單一整數 CN；segment 內的 subclonal CN 沒進模型。

N3 層：若有輸入，它支持**演化路徑的局部時序**（gain 相對於 SNV 的先後），但不給 clone 間的分支，也不算獨立驗證。目前沒有 HCC1395 的輸出。〔推論〕preprint v1 正文未報 timing 結果。〔論文，WebFetch 摘要〕

## 問題 3：逐 SNV 的 haplotype 或 multiplicity 公開結果

**結論：在下表來源內沒找到公開的 HCC1395 逐 SNV HP 或 multiplicity 表。** 補充表多數沒讀，所以不能排除補充表裡有。

| 來源 | HCC1395？ | 逐 SNV HP／multiplicity？ | 依據 |
|---|---|---|---|
| **PRCGAP**（Sakamoto 2026，Zenodo 21271691） | **不含** | 其他 8 株有 `point_mutation/`、`genomic_overview/*point_mutations.txt`（含 `haplotype`） | 〔實測〕`ls extracted/`、`find -iname '*1395*'` 0 筆；`README.md:9-21`。`grep 1395` 的命中只是數值。〔論文，WebFetch 摘要〕DOI 10.64898/2026.05.28.728591 列同樣 8 株 |
| DeepSomatic | 含 | call set（`variant_calls_and_benchmarks.tar.gz`，1.74 GB）未開；Zenodo 16650334 的 v2 只有腳本 | 〔官方文件〕；期刊全文未讀 |
| ClairS | 含；訓練與 benchmark 都用 | VCF 有 `H` flag＝「只在一條 haplotype」，但**沒有寫哪一條**。正文報 phasable 與 unphasable 的表現（VAF 0.1–0.15：43.8%p 比 16.4%p）。 | 〔實測〕`bcftools view -h`；〔論文〕DOI 10.1038/s41592-026-03152-4。結果站 `bio8.cs.hku.hk/clairs/analysis_result` 回非列表頁，無法確認。Zenodo 18974512 只有程式 |
| ClairS-TO | 含 | 全文無 HP 表 | 〔論文〕DOI 10.1038/s41467-025-64547-z |
| LongPhase-S | 含（HKU、NYGC） | **只有 read 層級**：F1 0.99（NYGC）；HP1-1／HP2-1 precision、recall 在 purity 0.6–1.0 > 0.95，0.2 時 recall 0.6。未報 SNV 數，也未說公開 | 〔論文，WebFetch 摘要〕DOI 10.1101/2025.11.20.689492 |
| LongPhase-TO（Chen 2026） | 含 | 圖上有 SEQC2 變異的 HP2-1 範例，但無逐 SNV 表；補充表 1、2、8–10、16 未讀 | 〔論文，WebFetch 摘要〕DOI 10.64898/2026.09.14.751225 |
| Wakhan | 含 | 只有腳本（2.3） | 〔程式〕 |
| Severus | 含 | SV，不是 SNV | 〔論文〕 |
| SAVANA、Sniffles2 | 全文 `HCC1395` 0 次 | 否 | 〔實測〕文字檢索；DOI 10.1038/s41592-025-02708-0、10.1038/s41587-023-02024-y |
| nanomonsv | 搜尋摘要列 COLO829、H2009、HCC1954（PRJDB10898），未見 HCC1395 | 否 | WebSearch 片段；全文未讀（NAR 2023, 51:e74） |
| SMaHT | 在兩組 WebSearch 關鍵字內沒找到 HCC1395 | 否 | 限 WebSearch；未查 data.smaht.org |
| Tian 2024 | 含，methylation haplotype block（26,542、51,189） | 不是 SNV 的 HP | 〔論文〕DOI 10.1101/2024.09.27.614715 |

本機非公開（只當既有參考，不是真值）〔實測〕：
- `lab_report/hp_snv_ratio/2026-10-25_hcc1395_hp_split/tables/per_snv_hp.tsv`：SEQC2 SNV 的 HP 指派；同目錄 README：28,563 個指派到單一 HP，HP1:HP2＝14,443:14,120。HP 標籤只在 phase block 內有意義。
- `/big8_disk/vicky115/hapvaf*/HCC1395_{HKU,NYGC}_*.tsv`：`key, ps, hp1_alt, hp1_ref, hp2_alt, hp2_ref, un_alt, un_ref`。屬另一位成員；只看了欄位。
- 這些屬 N3 的觀測特徵。HP 指派由同一批 read 計算，不能當 SNV→HP 真值。〔推論〕

## 問題 4：SV haplotype、chromothripsis、kataegis、事件順序

**結論：在 PubMed（`HCC1395 AND (long-read OR nanopore OR PacBio OR HiFi OR haplotype OR phasing)` 5 篇；`HCC1395 AND (BRCA1 OR TP53 OR chromothripsis OR kataegis OR evolution OR subclonal OR "copy number")` 11 篇）與 WebSearch 內，沒找到 long read 研究重建 HCC1395 的事件順序。**

| 主題 | 內容 | 平台 | 順序？ | N3 層 | 來源 |
|---|---|---|---|---|---|
| chromoplexy | chr2、6、8、17、20（Fig. 5f） | ONT／HiFi；phased breakpoint graph | 否 | 觀測特徵；連續事件是類型解讀 | 〔論文〕Severus |
| SV 類型 | simple-to-complex ratio 最小；多為 nonreciprocal inversion、templated insertion；主要是 indel | 同上 | 否 | 觀測特徵 | 〔論文〕Severus |
| chromothripsis | Severus 正文未指 HCC1395；Talsania：「observed … in our Hi-C data set」（Fig. S5），圖未讀 | Hi-C（Illumina） | 否 | 觀測特徵 | 〔論文〕DOI 10.1186/s13059-022-02816-6 |
| 17 號 16 Mb dup | breakpoint 與 t(3;17)、t(12;17) 一致；含 TP53 等（Fig. S4）；Bionano 偵測 | Bionano | 否 | 觀測特徵 | 〔論文〕Talsania |
| clone／haplotype karyotype | HATCHet + RCK，輸入 consensus SV，輸出 Fig. 3e。作者說顯示異質性、和前研究一致 | WGS（short read）為主，SV consensus 含 long read | 否 | 克隆結構（推論，未獨立驗證） | 〔論文〕Talsania |
| SV 相位 | Severus 的 phased graph 通用。**在正文沒找到 HCC1395 專屬的 HP 比例。** | — | — | — | 〔論文〕 |
| kataegis | 在 Talsania、Fang、Severus、ClairS、ClairS-TO、Genome Biol 2024、Xiao 全文 0 次 | — | — | — | 〔實測〕文字檢索 |
| 其他 SV benchmark | Feng 2025（51 種策略）、colorSV、Qin 2025：**方法評估**，沒有事件順序 | ONT／HiFi | 否 | 觀測特徵 | 〔論文，摘要〕DOI 10.1093/gpbjnl/qzaf139、10.1093/gpbjnl/qzaf082 |
| PhyloWGS 樹 | clonal TP53、clonal 17q NLOH、early PIK3CA；S2、S8 兩支。**short read 為主** | WGS／WES + 10x scCNV | 是，模型推論 | 克隆結構、演化路徑（推論，topology 未逐邊驗證） | 〔論文〕DOI 10.1038/s41587-021-00993-6 Fig. 4a |

依需求表，PhyloWGS 樹不是 long read 結果。它可因含單細胞佐證而列為參考，但單細胞部分只驗 CNA，不驗樹。〔推論〕

### BRCA1、TP53

| 基因 | 文獻內容 | long read 確認？ |
|---|---|---|
| BRCA1 | Fang 2021：**germline** nonsense（BRCA1）與 **somatic**（BRCA2）。Front Pharmacol 2022：R1751X，DOI 10.3389/fphar.2022.935995。Cancers 2022：BRCA1 c.5251C>T、BRCA2 c.4777G>T，DOI 10.3390/cancers14102405。PLoS One 2015：稱 BRCA1-deficient，DOI 10.1371/journal.pone.0144528。 | **沒找到。** Talsania 只提 BRCA1／BRCA2 和 SV 重疊（Fig. 4），沒講 HP。 |
| TP53 | p.Arg175His，Homozygous（Cellosaurus CVCL_1249，PubMed 9865903）。Fang：clonal driver，加 17q NLOH。Talsania：TP53 在 16 Mb dup 內。 | **沒找到**專門確認。LongPhase-S、Severus 正文未提 HCC1395 TP53。 |

Cellosaurus 本身未列 BRCA1 變異（WebFetch 摘要）；BRCA1 來自上述論文。TP53 突變與 17q NLOH 的先後在查過的論文中沒有直接量測。若 TP53 在 NLOH 前發生，應出現在所有 copy，但這是預測，不是觀察。〔推論〕

## 問題 5：SNV 真值之間的比較

**結論：在 ClairS、ClairS-TO、Severus 全文內沒找到 SEQC2 v1.2.1 與 CASTLE benchmark 的直接比較。DeepSomatic 期刊全文與補充表未讀，所以不能排除。**

公開論文的說法：
- ClairS 把 SEQC2 當 HCC1395 真值，只用 HighConf、MedConf。作者說 CASTLE 其他 4 對的真值由多平台多 caller 產生（**含 ClairS**），「not as reliable as」HCC1395。〔論文〕
- ClairS 公開 F1（SNV）：89.83%（synthetic）、96.19%（augmented，50／25×，HCC1395 4 kHz）；5 kHz 為 97.83%p／94.60%r。augmented 訓練含真實細胞株。〔論文〕
- CASTLE README：orthogonal tools＝short read 用 Strelka2、long read 用 ClairS。〔官方文件〕

本機計數（只是集合交集，不是獨立驗證，也不是擬合）〔實測〕：
- 指令：`bcftools query` 取 `CHROM POS REF ALT`，`comm` 算交集；HC 內外用 `High-Confidence_Regions_v1.2.bed` 判斷。
- SEQC2：`/big8_disk/data/HCC1395/SEQC2/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz`（39,447）。
- CASTLE：`/big8_disk/data/HCC1395/orthogonal-tools-benchmark/HCC1395_orthogonal-tools-benchmark_somatic-only.vcf.gz`（SNV 123,293）。
- ClairS：`/big8_disk/data/HCC1395/ONT_Dorado/ClairS_v0_4_1/`（`ont_r10_dorado_sup_5khz_ssrs`，PASS SNV 112,389）。

| 範圍 | 集合 | 數量 |
|---|---|---:|
| 全部 | SEQC2 | 39,447 |
| HC 內 | CASTLE orthogonal-tools | 35,804 |
| HC 內 | ClairS PASS | 30,576 |
| HC 內 | SEQC2 ∩ CASTLE | 35,647（SEQC2 的 90.4%） |
| HC 內 | SEQC2 ∩ ClairS | 29,987（SEQC2 的 76.0%） |
| HC 內 | CASTLE ∩ ClairS | 30,021 |
| HC 內 | 三者交集 | 29,962 |
| HC 內 | 只在 SEQC2、不在 CASTLE | 3,800 |
| HC 內 | 只在 CASTLE、不在 SEQC2 | 157 |
| HC 外 | CASTLE | 87,489 |
| HC 外 | ClairS PASS | 81,813 |
| HC 外 | CASTLE ∩ ClairS | 80,980（ClairS 的 99.0%） |

既有 benchmark 結果（`benchmark_result/compare_vcf.log`，對 v1.2.1）：
- `ONT_Dorado`：precision 0.9807、recall 0.7602、F1 0.8565。
- `ONT/`（HKU）：0.954、0.757、0.8441。

判讀〔推論〕：
- SEQC2 在 HC 外沒有判定，chrX 也沒有 call；CASTLE 有 chrX（35,283 筆）。兩者的「沒有」意義不同。
- 本機 CASTLE VCF 的 header 是 Strelka 2.9.10，`--normalBam …/WGS_NS_N_1…`，日期 2023-03-18，屬 SEQC2 Illumina。HCC1395 的短讀和 ONT 不是同一 DNA。它和 Zenodo 16650334 哪一版對應，尚未確認。
- 99.0% 的重疊很高。CASTLE 文件和 ClairS 論文都顯示這個 benchmark 和 ClairS 有關，所以拿使用者的 ClairS 結果比它有循環，不能當真值。
- ClairS 的召回落差不等於漏抓：批次不同（SEQC2 約 2017 年的培養）也可能造成差異。本次沒有資料區分這兩者。

## 每筆資料的層級總表（N3）

| 資料 | long read 需求 | 觀測特徵 | 克隆結構 | 演化路徑 |
|---|---|---|---|---|
| ONT、HiFi、CLR 原始 read（1.1） | 符合 | 支持 | 不直接 | 不直接 |
| BL assembly（1.2） | Wakhan、Qin 符合；Xiao 為混合 | germline phasing 支持 | 否 | 否 |
| Wakhan reference coverage、CN 圖 | 符合（有 Illumina profile 當對照，不算） | 支持 | 只有 subclonal 標記的間接線索 | 否 |
| Wakhan timing 腳本 | 符合 | — | 否 | 局部時序的方法；無 HCC1395 結果 |
| LongPhase-S、LongPhase-TO | 符合 | 支持（read 層級） | 否 | 否 |
| Severus chromoplexy | 符合 | 支持 | 否 | 類型解讀，未排序 |
| Talsania RCK、chromothripsis | **部分**：SV consensus 含 long read，CN 和 Hi-C 不是 | 支持 | 推論 | 否 |
| SEQC2 v1.2.1 | 真值來自多平台，含 PacBio 驗證；**不是 long read 真值** | 位點存在 | 否 | 否 |
| CASTLE orthogonal benchmark | 來源見問題 5；與 ClairS 有關 | 位點存在 | 否 | 否 |
| Fang 2021 PhyloWGS 樹與 scCNV | **不符**（short read）；單細胞部分屬例外條款 | — | scCNV 支持 subclonal CNA | 模型推論 |

## 搜尋範圍與限制

- **資料庫：** SRA eutils、ENA portal（2026-11-07）；PubMed 兩組關鍵字；WebSearch 7 組；PMC／Europe PMC 全文 9 篇；Zenodo API；GitHub README。
- **檢索關鍵字：** `HCC1395`、`HCC1395BL`、`1395`；平台 ONT、PacBio；Hi-C、Pore-C、Strand-seq；BRCA1、TP53、chromothripsis、kataegis、haplotype、phasing。
- **ENA 查詢的雜訊：** `*1395*` 配 Hi-C 命中大量 GSM 編號，只有 SRR13377174 是 HCC1395 系。
- **未查：** dbGaP、EGA、CNGB 的受控資料；SRA 中 metadata 沒寫 `HCC1395` 的 run。
- **WebFetch 的頁面截斷：** Wakhan、Chen 2026、PRCGAP、Severus 網頁版只讀到部分；Severus 已用 PMC 文字補全。

## 來源

本次 PubMed 文獻依 PubMed 檢索取得：
- [ClairS](https://doi.org/10.1038/s41592-026-03152-4)
- [ClairS-TO](https://doi.org/10.1038/s41467-025-64547-z)
- [Feng 2025](https://doi.org/10.1093/gpbjnl/qzaf139)
- [colorSV](https://doi.org/10.1093/gpbjnl/qzaf082)
- [Tian 2024](https://doi.org/10.1101/2024.09.27.614715)
- [Genome Biol 2024 CNV](https://doi.org/10.1186/s13059-024-03294-8)
- [Front Pharmacol 2022](https://doi.org/10.3389/fphar.2022.935995)
- [Cancers 2022](https://doi.org/10.3390/cancers14102405)
- [PLoS One 2015](https://doi.org/10.1371/journal.pone.0144528)
- [Talsania 2022](https://doi.org/10.1186/s13059-022-02816-6)
- [Xiao 2022](https://doi.org/10.1186/s13059-022-02803-x)
- [Q40 Genome Biol 2026](https://doi.org/10.1186/s13059-026-04146-3)（PubMed 命中，未讀全文；Q40 主題，未判定平台）

其他：
- [Fang 2021](https://doi.org/10.1038/s41587-021-00993-6)、[Severus](https://doi.org/10.1038/s41587-025-02618-8)、[SAVANA](https://doi.org/10.1038/s41592-025-02708-0)、[Sniffles2](https://doi.org/10.1038/s41587-023-02024-y)
- [Wakhan](https://www.medrxiv.org/content/10.64898/2025.12.11.25342098v1.full)、[LongPhase-S](https://www.biorxiv.org/content/10.1101/2025.11.20.689492v1.full)、[LongPhase-TO](https://www.biorxiv.org/content/10.64898/2026.09.14.751225v1.full)、[Qin 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12636368/)、[PRCGAP](https://www.biorxiv.org/content/10.64898/2026.05.28.728591v1.full)
- [CASTLE](https://github.com/CASTLE-Panel/castle)、[Wakhan GitHub](https://github.com/KolmogorovLab/Wakhan)、[Zenodo 21611881](https://zenodo.org/records/21611881)、[Zenodo 16650334](https://zenodo.org/records/16650334)、[Zenodo 18974512](https://zenodo.org/records/18974512)
- [PacBio Revio HCC1395](https://downloads.pacbcloud.com/public/revio/2023Q2/HCC1395/)、[Cellosaurus CVCL_1249](https://api.cellosaurus.org/cell-line/CVCL_1249?format=txt)
