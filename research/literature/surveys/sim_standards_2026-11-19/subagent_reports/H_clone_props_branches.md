# H：clone 比例、truncal 比例、枝長的文獻證據（2026-11-19）

用到的會議：2026-11-18（P3、P4、P5、P1、P2），沿用 11-06 long-read-only 規則與 11-04 N3。
標記：〔論文〕(URL＋段落)〔程式〕(檔案:行號)〔實測〕〔推論〕。
本檔補 `C_bio_evidence.md` 沒有的原文核對與數字；C 已寫過的（Dirichlet(1) 無文獻支持、lineage tracing 偏斜、HG008 CV 0.38、Noble／Scott 樹形）不重寫。
這份只是證據清單，不是決定。驗證路線由使用者選（P4）。

參考資格（照任務規則）：單細胞（任何技術）、long read 可當驗證參考；short-read bulk cohort 只當「背景，不可當驗證參考」；正常組織只當背景。

## 0. 結論先寫

1. **clone 比例**：在本次讀過的單細胞研究內，沒找到「單一腫瘤內 clone 比例的分布形狀」可直接對 Dirichlet(1)。單細胞研究報的是 clone 數、最大 clone、偵測下限，而且 clone 數受偵測下限決定（Miles：每個 clone 要 ≥10 顆細胞的 CI 下限）。〔論文〕
2. **truncal 比例**：CONIPHER 原始作者自己的批次模擬，truncal 比例不是固定 0.5，而是從 TRACERx 383 名病人的實測值抽（中位 0.69）。diplosim 用的是 `simulate.py` 的預設 0.5。〔程式〕TRACERx 是 short-read multi-region → 背景。單細胞參考只有 DLP+ 的一例（卵巢癌 3 株細胞，28% ancestral）。〔論文〕
3. **枝長**：在 clonal line／單細胞衍生 colony 的樹裡，枝長主要反映「時間 × 突變率」。正常組織的突變量隨年齡線性累積（背景）；但癌細胞株的 APOBEC 突變是陣發性，同一親代的姊妹株可差 >100 倍（Petljak 2019，單細胞選殖，是腫瘤細胞）。所以「末端枝平均」（HG008）和「末端枝差很多」都有前例，取決於突變過程。〔論文〕〔推論〕
4. **neutral tail**：理論上每個 clone 都帶一條 1/f 低 VAF 尾巴；深度 <~100× 時尾巴會被誤判成 subclone。diplosim 沒有尾巴，所以產生的 VAF 只有離散峰。這會讓重建在 diplosim 上看起來比真實資料容易。〔論文〕〔程式〕〔推論〕
5. **其他模擬器**：Pairtree（pearsim）的 clone 比例用 Dirichlet(α=0.1)（刻意尖峰），SNV 分配到 clone 用 Dirichlet(1)，兩者都獨立於樹的位置；作者給的理由是「讓 leaf 被少數 clone 主導」與「可解析」，不是生物資料擬合。〔程式〕

## 1. diplosim 現在怎麼做（只為對照）

| 項目 | 做法 | 來源 |
|---|---|---|
| clone 比例 | 所有非 root 節點 ~ Dirichlet(1,…,1) × purity；沒有 clone 消失 | 〔程式〕`diplosim/src/sequencing.rs:59-66` |
| truncal 比例 | 固定 `prop_truncal_snvs = 0.5` | 〔程式〕`diplosim/src/params.rs:16,67`；`diplosim/src/evolution.rs:275-285` |
| subclonal 枝長 | 隨機排列後抽切點切段，等於均勻 spacing（近 Dirichlet(1)），和樹位置、clone 大小無關 | 〔程式〕`diplosim/src/evolution.rs:255-269` |

〔推論〕Dirichlet(1) 下，K 個 clone 中任一個的比例 ~ Beta(1, K−1)。K=3 時，一個 clone 比例 <0.05 的機率是 1−0.95² ≈ 0.10。也就是 diplosim 大約十次有一次會產生「低於 5%」的 clone，而真實單一 bulk 對這種 clone 幾乎沒有偵測力（見 §2.2）。這是數學推導，不是文獻值。

## 2. 問題 (1)：單一腫瘤內的 clone 大小、偵測下限

### 2.1 單細胞（可當驗證參考）

- **Miles et al. 2020**（Nature，AML／MPN／CH，Tapestri 單細胞 panel，short-read amplicon，屬單細胞）
  - clone 的定義含偵測下限：「Clones with a lower confidence interval >10 cells were retained for analysis」，用 bootstrap 估 95% CI。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7677169/fullTextXML，Methods)
  - 結論是 clone 數與 clone 大小多樣性從 CH、MPN 到 AML 增加；某些基因（IDH2、NPM1、JAK2）幾乎總在 dominant clone，FLT3／RAS 有時只在 minor subclone。〔論文〕(同上，Results 第一節)
  - 對 diplosim 的意義：真實 clone 的大小和「帶哪個 driver」有關，不是和樹無關的隨機抽樣。但這是血液腫瘤、panel 只看少數基因，不能給 SNV 全基因組樹的比例分布。〔推論〕
- **Minussi et al. 2021**（Nature，8 個 TNBC＋4 株細胞株，16,178 顆單細胞 CN）
  - 「breast tumors and cell lines are comprised of a large milieu of subclones (7–22) that are organized into a few (3–5) major superclones」。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8049101/fullTextXML，Abstract)
  - 對 diplosim 的意義：群數取決於分群解析度（subclone 對 superclone 兩層）。用單細胞當參考時，先說清楚比的是哪一層。〔推論〕這是 CN 分群，不是 SNV。
- **Laks et al. 2019**（Cell，DLP+，OV2295 三株細胞，891 顆單細胞）：見 §3.1。這篇本次沒找到 clone 比例的文字數值，只在 Figure S 圖說提到「Number of cells in each clone」。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6912164/fullTextXML，Figure S3 圖說)

### 2.2 偵測下限（short-read bulk，背景，不可當驗證參考）

- **Dentro et al. 2021**（PCAWG ITH）：只納入 nrpcc ≥10 的腫瘤，「we should be sufficiently powered to detect a subclone at a CCF ≥ 30%」；偵測到的 subclone 平均 14% SNV 落在偵測下限以下，CCF <30% 的 subclone 平均漏 21%。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8054914/fullTextXML，Results「Overview and characterization of ITH」、Figure S2)
  - 單一 sample 的 illusion of clonality：5 個 multi-region 攝護腺癌中，單 sample 分析平均漏 44% 變異，26% subclonal 突變看起來像 clonal。〔論文〕(同上，Figure S3 段)
- **Pairtree 2022**：「Three subclones are the most that can typically be resolved at WGS read depths of 50x」，引用 Dentro 2021。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9780082/fullTextXML，Methods「Selecting Comparison Methods and Generating Simulated Data」)
- 對 diplosim 的意義〔推論〕：真實「觀察到的 clone 比例」是被截斷的分布（低 CCF 的 clone 看不到或被併入）。diplosim 輸出真值比例沒錯（真值和觀測分開，N1），但比較「群數找回率」時，要知道 Dirichlet(1) 會產生偵測不到的小 clone，這部分失敗不能歸咎重建方法。這也是 depth 60 的固定設定下要特別說明的點（P6）。

### 2.3 lineage tracing

C 已整理（xenograft 少數 clone 主導），不重寫。本次沒新增。

## 3. 問題 (2)：truncal vs subclonal 比例

### 3.1 單細胞（可當驗證參考）

- **Laks 2019，OV2295（高級別漿液性卵巢癌，原發＋復發衍生的 3 株細胞，DLP+ 合併）**：「A total of 14,068 SNVs passed thresholding of which 84% fit perfectly with the inferred phylogenetic tree, 28% predicted as ancestral, 9% clone specific and the remaining 63% clade specific.」breakpoint 的比例相近（15% ancestral、11% clone specific、73% clade specific）。〔論文〕(PMC6912164 fullTextXML，Results，Figure 3 段)
  - 限制：3 株是同一病人不同時間點的細胞株，ancestral 比例受「取了哪幾株」決定；DLP+ 是低深度 short read 單細胞，要合併成 clone 才叫 SNV。〔推論〕
- **HG008 8 株**：0.62（C 已列）。和 Laks 的 0.28 差很多，說明 truncal 比例依取樣設計（株數、時間點）變動，不是一個生物常數。〔推論〕

### 3.2 短讀 bulk（背景，不可當驗證參考）

- **Dentro 2021**：subclonal SNV 比例（校正漏測後）依癌別差很大：頭頸鱗癌 9.7% ± 11.9%、肺鱗癌 6.1% ± 6.7%、子宮頸 20.6% ± 19.6%；嫌色細胞腎癌 45.2% ± 22.7%、胰臟神經內分泌 46% ± 24.7%、pilocytic astrocytoma 61.3% ± 14.8%（mean ± SD）。〔論文〕(PMC8054914，Results「Overview and characterization of ITH」)
  - 換算 truncal（clonal）比例約 0.39–0.94〔推論〕。pancreatic adenocarcinoma（HG008 的癌別）的數值只在 Figure 3B，本次在文字中沒找到。
  - 同一癌別內也差很多：「the fraction of subclonal variants varies substantially among the tumors of each cancer type」。〔論文〕(同上)
  - 深度影響：Figure S2 圖說寫「The fraction of subclonal mutations per sample does not show significant correlation with mutation burden」，但偵測力用 nrpcc 控制。〔論文〕
- **TRACERx（經 CONIPHER 模擬工具）**：`TRACERx_data.tsv` 383 名病人的 `%MutTruncal`：mean 0.64、中位 0.69、IQR 0.49–0.83、範圍 0.05–1.00。〔實測〕（我用 pandas 讀 `research/simulation_pipeline_research/upstream/TRACERx_simulation_tool/data/TRACERx_data.tsv`，以 Patient 去重）。multi-region short read → 背景。

## 4. 問題 (3)：單細胞／clonal line SNV 樹的枝長

### 4.1 腫瘤細胞（可當驗證參考，屬單細胞選殖）

- **Petljak et al. 2019**（Cell，癌細胞株單細胞選殖、daughter／granddaughter 株 WGS／WES）
  - 「The rates of acquisition of SBS2 and SBS13 during in vitro culture were highly variable between cancer cell lines, between different daughter lineages of the same cancer cell line, and over time in the same daughter lineages」。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6424819/fullTextXML，Results「Activities of APOBEC-Associated Signatures 2 and 13」)
  - BC-1 一個親代株 A3a 衍生的 A4a–A4j，培養 20 天後 APOBEC 突變負荷「varied >100-fold」。〔論文〕(同上)
  - SBS18 在所有 neuroblastoma 株持續產生；SBS1、SBS5 在多數株都有。〔論文〕(同上，Results 前段)
  - 對 HG008 的意義〔推論〕：HG008 末端枝平均（CV 0.38）符合「clock-like 過程主導、選殖前時間相近」的預期；若細胞株有活躍 APOBEC，末端枝會很不平均。所以「末端枝平均」是這株的性質，不能推到所有腫瘤。要知道 HG008 是哪種，可以看 8 株 private 突變的 signature（本次沒做，只是候選檢查）。
- **Roerink et al. 2018**（Nature，3 個大腸癌，單細胞衍生 organoid）：「Most mutations were acquired during the final dominant clonal expansion of the cancer and resulted from mutational processes that are absent from normal colorectal cells.」〔論文〕(https://doi.org/10.1038/s41586-018-0024-3，Abstract；Europe PMC 沒有全文，正文未讀)
  - 〔推論〕這表示單細胞樹的末端／近末端枝很長、主幹相對短。和 HG008「末端枝占比高」方向一致。但原文枝長數字本次沒核對。
- **Laks 2019**：「counts of breakpoints and SNVs along specific branches were」與樹拓樸一致（句子在擷取處截斷，數字在圖中）。〔論文〕(PMC6912164，Results)

### 4.2 正常組織（只當背景）

- **Lee-Six et al. 2018**（正常血液，140 個單細胞衍生 colony）：「In normal blood stem cells, the burden of somatic mutations increases linearly with age, suggesting that they represent an accurate molecular clock.」樹的枝長 = 突變數。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6163040/fullTextXML，Introduction、Figure 1 圖說)
- **Cagan et al. 2022**（16 種哺乳類腸隱窩）：5 個物種「linear regression confirmed a clear accumulation of somatic mutations with age」，截距不顯著。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9021023/fullTextXML，Results)
- **Brunner et al. 2019**（正常與肝硬化肝）：外源 signature 的活性在相鄰硬化結節間「varied by up to tenfold」。〔論文〕(https://pubmed.ncbi.nlm.nih.gov/31645727/ Abstract；PMC6837891)
- Ellis 2021：本次沒找（任務列名但未指定哪篇），不寫。
- **枝長和 clone 大小**：〔推論〕上述研究的枝長對應「兩次分裂瓶頸之間的時間 × 突變率」；在本次讀過的來源內，沒找到「枝長和 clone 大小（細胞比例）正相關」的直接證據。diplosim 讓兩者無關，在這點上沒被文獻否定，但也沒被支持。

### 4.3 HG008 GIAB 預印本

- 10.64898/2026.05.01.722316（前 100k 字元）：重點在 truncal 變異（例：「1,460 truncal somatic small variants」位於 GRCh38 沒有座標的區域；「300 SVs were confirmed as likely true truncal somatic SVs」）；作者寫「focus on truncal mutations to establish a baseline for future work on subclonal analyses」，並提到 passage 21 與 53 的 80 顆細胞中 subclonal SV 只出現在 1–4 顆細胞。〔論文〕(https://www.biorxiv.org/content/10.64898/2026.05.01.722316v1.full，Results、Discussion)
- 在這份預印本前 100k 字元內，沒找到 per-clone private SNV 數、subclone 比例或 clonal line 的樹。後 130k 字元沒讀。

## 5. 問題 (4)：neutral tail 與 VAF 譜

- **Williams et al. 2016**：中性演化下累積 subclonal 突變數 M(f) ∝ 1/f；「the neutral power-law fits with high precision 323 of 904 cancers from 14 types」。擬合只用 VAF 0.12–0.24、purity ≥70%。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4934603/fullTextXML，Abstract、Methods) TCGA short read → 背景。
- **Tarabichi et al. 2018** 反駁：R² 檢定在 branching-process 模擬中「53.5% false positive neutral calls in non-neutral tumors」，ROC AUC 0.42。〔論文〕(https://pmc.ncbi.nlm.nih.gov/articles/PMC6548558/，正文)
- **Williams et al. 2018**：「sequencing depth >100X is required to resolve more than 1 subclone」；subclone 在有偵測到時「consistently emerged early during tumour growth and had a large fitness advantage (>20%)」。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6475346/fullTextXML，Abstract、Results)
- **Caravagna et al. 2020（MOBSTER）**：
  - 「Theory states that we should expect a tail of neutral passenger mutations within a clone」；「lower depth sequencing (e.g. <60x) is insufficient to detect tails reliably」。〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7610388/fullTextXML，Introduction)
  - 「~100x coverage and high purity were required to systematically identify tails」；不考慮尾巴「could lead to a four-fold overestimation of the number of clones」。〔論文〕(同上，Results「Synthetic validation」)
  - PCAWG 298 個二倍體、尾巴占 ≥10% 突變的腫瘤中，只有 9 個（3%）有 selected subclone。〔論文〕(同上，Results「Neutral evolution in 2,566 whole-genomes」) PCAWG short read → 背景。
- **diplosim 少了什麼**〔程式〕〔推論〕：
  1. 每個 SNV 都屬於某個離散 clone（`evolution.rs:273-285`），CCF 只有 K 個值。沒有低 CCF 的連續尾巴。
  2. 所以 diplosim 的 VAF 譜是 K 個 Binomial 峰。真實高深度 bulk 會多一條 1/f 尾巴，低深度時尾巴變成像 subclone 的峰。
  3. 結果：haploclone 在 diplosim 上「群數找回」可能偏樂觀；在真實資料上，群數高估（MOBSTER 說可到 4 倍）的風險 diplosim 測不到。
  4. 這是「模擬資料像不像真實」（P3）的問題，不是 HP 本身的問題。要驗證，可對 HG008 long-read bulk VAF（PRCGAP HiFi、ONT 63×）看低 VAF 尾巴形狀（C 的 K6）。限制：HG008 是細胞株，63× 低於 MOBSTER 說的 ~100×。

## 6. 問題 (5)：其他模擬器的假設與理由

| 模擬器 | clone 比例 | truncal／枝長 | 作者理由 | 來源 |
|---|---|---|---|---|
| CONIPHER `TRACERx_simulation_tool` 預設 | Dirichlet(1)（diplosim 照搬） | `prop_truncal_snvs=0.5` 預設；均勻切段 | 預設值沒寫理由 | 〔程式〕`upstream/TRACERx_simulation_tool/src/simulate.py:20` |
| CONIPHER 批次（論文用） | 同上 | `%MutTruncal` 從 TRACERx 病人實測值抽，只取 <0.90；突變數取 >150 | 用 TRACERx 實測分布 | 〔程式〕`upstream/TRACERx_simulation_tool/src/make_simulation.py:32,92-96` |
| Pairtree／pearsim | eta ~ Dirichlet(α)，576 份用 α=0.1（尖峰） | SNV 到 clone：先每 clone 一個，其餘按 Dirichlet(1) 機率抽；和樹位置無關 | 程式註解：「we want etas on leaves to be more "peaked" -- that is, only a few subclones come to dominate」；論文：「realistic, diverse, and resolvable clone trees」 | 〔程式〕`upstream/pearsim/simulator.py:44-67,82-91`；〔論文〕PMC9780082 Methods |
| SMC-Het DREAM（Salcedo 2020） | 每個模擬腫瘤有一份 tumor design（節點的 SNV、SV 數）＋BAMSurgeon 類 read 插入 | 本次只讀到 Figure 4a 圖說，沒讀到 SNV 數怎麼決定 | 「simulate realistic tumor genomes that harbor all known clonal and subclonal mutation types」 | 〔論文〕(https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6956735/fullTextXML，Abstract、Figure 4) |

〔推論〕在本次讀過的三個模擬器內，沒有一個讓枝長依時間或 clone 大小決定；也沒有一個加 neutral tail（SMC-Het 未讀完，不確定）。diplosim 和同類工具一致，但「一致」不是生物證據。

## 7. 候選檢查（只列，不實作；結果能不能改變決定寫在最後一欄）

| # | 檢查 | 資料 | 能證明 | 不能證明 | 能改變什麼決定 |
|---|---|---|---|---|---|
| H1 | 分開報告「真值群數」和「depth 60 下可偵測群數」（CCF 下限） | diplosim 真值 | 群數找回失敗中，多少是小 clone 偵測不到 | 真實腫瘤的 clone 比例分布 | 報告的指標定義（P6） |
| H2 | HG008 8 株 private 突變的 signature 與枝長 | 8 株 VCF | 末端枝平均是否來自 clock-like 過程 | 病人腫瘤的枝長 | 是否把 HG008 的 CV 0.38 當成枝長模型的反例 |
| H3 | HG008 long-read bulk 低 VAF 尾巴 | PRCGAP HiFi、ONT | diplosim 缺尾巴在真實 long read 是否看得到 | 尾巴是 neutral（深度 63× 不夠） | 是否要在週會提「加 neutral tail」方案 |

## 8. 搜尋紀錄（L5）

- Europe PMC REST（2026-11-19）：用 DOI 查 PMCID，抓 fullTextXML：PMC6424819、PMC7610388、PMC6912164、PMC7677169、PMC8049101、PMC9780082、PMC4934603、PMC6475346、PMC8054914、PMC6163040、PMC9021023、PMC6956735、PMC11594531（後者是空間生長模式，與本題無關，沒用）。
- 沒拿到全文：Roerink 2018（Europe PMC 無 PMCID，只讀摘要）、Tarabichi 2018（XML 空，改讀 PMC 網頁）、Morita 2020（PMC7577981 下載失敗，沒讀）、Lee-Six 2019 colon（只讀摘要，沒用）。
- WebSearch「single-cell derived clones tumor ... private mutations per clone branch length」：結果內沒找到報告腫瘤 clonal line 每枝 SNV 數分布的論文。
- 在上述來源內沒找到：clone 比例分布直接對 Dirichlet 的檢定；枝長與 clone 大小相關的證據；HG008 的 subclonal 樹（預印本前 100k 字元）。
