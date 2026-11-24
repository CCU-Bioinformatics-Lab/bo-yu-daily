# E. 真實 long-read 腫瘤的 HP 觀測量、diplosim 能不能對上、怎麼比才公平

日期：2026-11-18。用途：11-18 週會第 1 項「模擬器怎麼驗證」的候選材料（P3、P4）。
標記：〔論文〕原文（附 URL＋段落）；〔實測〕本 repo 再分析，不是作者結論（O2）；〔程式〕diplosim 原始碼；〔推論〕。
搜尋範圍：WebSearch／WebFetch（2026-11-18）＋本 repo `research/literature/`、`lab_report/`。

## 0. 結論（先讀這段）

1. 真實資料的 HP 觀測量，大多數是「生物 × 觀測過程」的乘積：可定相比例、兩條 HP 都有 alt、PS 長度、跨 SNV 的 read 數，都主要由讀長、深度、germline het 密度、phasing 工具決定，不是由演化決定。〔推論〕
2. diplosim 刻意不模擬觀測過程（無 HP0、無 mistag、無 read error、整條染色體一個 phase）。所以上述觀測量，diplosim 的值是固定的理想值（100% 可定相、0% 雙 HP alt、PS＝整條染色體）。直接拿去和真實比，差距一定存在，且這個差距**不能**說明演化模型對不對。〔程式〕〔推論〕
3. 對「是否更接近真實腫瘤演化」真正有訊息的 HP 觀測量只有少數：(a) 同 HP、同 PS 內 SNV 對的 read pattern（11／10／01／00，尤其「01 幾乎不出現」這種上下關係）；(b) 兩條拷貝數相同的 HP 上 SNV 密度比；(c) SNV 間距分布（聚集）。這些可以在「只用高信心定相位點」的真實子集上比。〔推論〕
4. 文獻中，**沒找到**任何 haplotype-aware 腫瘤模擬器，曾把自己輸出的 HP 觀測量和真實 long-read 腫瘤比對過（見 §4）。最接近的「用真實資料驗證」是：Sakamoto 2022 用 scDNA 驗證少數 long-read SNV 對的先後順序；HATCHet2 用多區 scWGS 驗證 haplotype-specific CN 克隆。

## 1. 真實腫瘤報告過的 HP 觀測量

| # | 觀測量 | 數字 | 資料 | 來源 |
|---|---|---|---|---|
| O1 | 可定相（指派到 HP1／HP2）的 somatic SNV 比例 | 全體 43%（每例平均 38%）；VAF ≥ 0.2 時全體 71%、平均 50%；4 例 < 15%（低 VAF／低 purity） | 20 例肺癌病人，ONT（read N50 約 16.8–20 kb），WhatsHap | 〔論文〕Sakamoto 2022 Nat Commun 13:3464，Results「Characterization of cancerous mutations」、Fig. 3a，https://doi.org/10.1038/s41467-022-31133-6 |
| O1 | 同上 | 已定相／總數 95.6–99.3% | 8 株細胞株，HiFi＋ONT-UL＋Hi-C／Pore-C，個人化 diploid 組裝 | 〔論文〕Sakamoto … Shiraishi 2026 bioRxiv（PRCGAP），Supp. Table 9，https://doi.org/10.64898/2026.05.28.728591（本 repo 已讀，`research/literature/papers/P12_prcgap_8lines_2026/summary.md`） |
| O1 | 同上（alt read 層級） | HG008 ONT：77.2% 的 alt read 判得出 HP；SNV 層級 HP1 2,432、HP2 2,428、判不出 956（16.4%，n=5,816） | HG008，ONT，NIST phased het（每條 read ≥ 2 個 het、≥ 70% 同邊） | 〔實測〕`lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/README.md`:94、117 |
| O1 | 指派門檻（影響 O1） | 一條 HP ≥ 3 條 mutant read，另一條 ≤ 1 條 | 肺癌 | 〔論文〕Sakamoto 2022 Methods（本 repo B04 summary 第 36 行） |
| O2 | 兩條 HP 都有 alt read 的 SNV 比例 | HG008 ONT 709／5,816（12.2%）；HG008 PacBio 153／4,995（3.1%） | HG008 1+1 區 ClairS PASS | 〔實測〕同上 :118、:153 |
| O2 | 不同 HP 的 SNV 對，read 卻兩個都 alt | 6 條／699 條跨 read（trans 對） | HG008 ONT，truncal × L111 | 〔實測〕`lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/README.md` §5 |
| O2 | 讀到位點時是缺失或別的鹼基 | 約 8% | HG008 ONT，IGV 片段 | 〔實測〕`lab_report/cooccurrence/2026-11-17_cooccur_igv/README.md`:22 |
| O2 | somatic read 標籤（HP1-1／HP2-1）精確度 | precision ≥ 0.98；F1 ≥ 0.98（8 組中 6 組）；無 germline 錨點的 HP3 read recall 0.596（HCC1937） | 8 組 ONT 細胞株 tumor／normal（無 HG008） | 〔論文〕LongPhase-S 2025 bioRxiv §2.5、Fig. 5，https://www.biorxiv.org/content/10.1101/2025.11.20.689492v1 |
| O2 | germline 定相錯誤 | tumor／normal 定相不一致 0.5–1.1%（平均 0.76%）；與外部 THC 比 98.7% 一致 | 肺癌 ONT | 〔論文〕Sakamoto 2022 Results「Phasing analysis of 20 cancer genomes」 |
| O3 | HP 深度平衡 | COLO829：VCF DP 是單條 HP 深度，約 60×／份；HG008 hap1:hap2 SNV 原始 44:56，主要受 LOH 影響 | COLO829 T2T、HG008 | 〔實測〕`lab_report/hp_snv_ratio/2026-11-10_colo829_hp_depth_snv/`、`2026-11-06_hg008_hap_snv_ratio/` |
| O3 | 同上（文獻） | 在 PRCGAP、LongPhase-S、Sakamoto 2022 主文、關鍵字 depth balance／allelic depth 內**沒找到**「每條 HP 深度比例」的整體數字 | — | — |
| O4 | phase block 長度 | N50：normal 634 kb、tumor 1.34 Mb（S21）；20 例中位 665 kb（normal）、1.00 Mb（tumor）；block 覆蓋基因組平均 78% | 肺癌 ONT | 〔論文〕Sakamoto 2022 Table 1、Results「Phasing analysis of 20 cancer genomes」 |
| O4 | 同上 | LongPhase-TO 比 germline phaser 的 block N50 中位提高 2.9 倍（1.1–48 倍），最大 25.2 Mb（HCC1937）；已定相 SNV 比例 0.40 → 0.71（HCC1937） | 6 株細胞株 ONT | 〔論文〕LongPhase-TO 2026 bioRxiv Results「…haplotype contiguity…」，https://www.biorxiv.org/content/10.64898/2026.09.14.751225v1 |
| O4 | 同上（germline） | LongPhase 最大 block 93 Mb（HG002）；ONT ultra-long 每條染色體臂 1–26 個 block | HG002 | 〔論文〕LongPhase 2022 Bioinformatics（preprint 摘要），https://www.biorxiv.org/content/10.1101/2021.09.09.459623 |
| O4 | HG008 讀長（決定 O4、O6） | HG008-T read N50：ONT std 35.5 kb、ONT-UL 83.8–118.7 kb、HiFi 17.8–18.1 kb；深度 38–79× | HG008 | 〔論文〕McDaniel … Zook 2025 Sci Data 12:1195，Table 4，https://pmc.ncbi.nlm.nih.gov/articles/PMC12267650/ |
| O5 | 每條染色體的 mutation:haplotype 比例 | 作者**沒有**比較兩條 HP 的 SNV 數 | PRCGAP 8 株 | 〔論文〕PRCGAP 主文＋補充（本 repo 深讀） |
| O5 | 同上（再分析） | 拷貝數相同的 229 個 20 Mb 區段只有 7 個校正後顯著；HG008 體染色體 2.31 比 2.39 個／Mb（比值 0.97，CI 0.93–1.01）；chrX 0.66（inactive X）；chr5 1.32；COLO829 9.24 比 9.31 個／Mb | PRCGAP、HG008、COLO829 | 〔實測〕`lab_report/hp_snv_ratio/2026-11-06_prcgap_hap_snv_ratio/`、`2026-11-06_hg008_hap_snv_ratio/`、`2026-11-06_colo829_hap_snv_ratio/` |
| O5 | 局部 HP 聚集 | 834 個富集區，其中 190 個 > 80% 突變在一條 HP；占全部突變約 0.35–0.41% | 肺癌（15 例） | 〔論文〕Sakamoto 2022 Fig. 5d（比例為 B04 summary 計算） |
| O5 | 相鄰 SNV HP 獨立 | ≥ 1 kb 沒有否定獨立；< 1 kb 局部同 HP（配對約 2.5–4.5%） | COLO829、HG008 | 〔實測〕`lab_report/hp_snv_ratio/2026-11-07_snv_hp_independence/` |
| O6 | 同 read 可排序的 SNV 對數 | 每例平均 69 對（0–649）；其中 44 對被 short-read 分群分到不同 clone；scDNA 能覆蓋的只有 S8 2 對、S20 13 對 | 肺癌 ONT | 〔論文〕Sakamoto 2022 Results（mutation pairs 段）、Supp. Fig. S9–S10、Note p26 |
| O6 | 跨兩個 SNV 的 read | HG008 ONT：兩個都有參考樹標籤的 SNV 對 1,470 對有 ≥ 1 條 read（≥ 5 條：1,201 對），每對中位 30 條；20 kb 內 845 對，約均勻預期的 2.6 倍 | HG008 ONT，MAPQ ≥ 20 | 〔實測〕`lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/README.md` §5 |
| O6 | cis pattern | 同 HP 的 truncal × L111：只有 L111 alt 3 條、只有 truncal alt 38 條；取每 SNV 一對：10／160＝6.2%，對上單細胞 7%（1 − 111／119） | HG008 ONT | 〔實測〕同上 |
| O6 | 連通 SNV 鏈的跨度 | 中位 102 kb（H1437）、55 kb（H2009）；somatic SNV 87,999、162,334 個 | CASTLE 細胞株，ONT＋UL | 〔論文〕Donmez & Kolmogorov AACR 2026 摘要（只看到搜尋摘要，全文 429 沒抓到）。注意：本 repo 已排除此文（M03），只當背景，不收錄 |

## 2. 每個觀測量：diplosim 能不能對上

diplosim 的行為〔程式〕：
- alt read 全部給 SNV 所在 HP，另一條 HP 的 alt 固定為 0：`diplosim/src/hp.rs:97-98`。
- ref read 依兩條 allele 的預期 ref 分子數做 binomial 分配：`hp.rs:68-104`（`p_other` 在 :93）。
- 每個位置都有 HP（沒有 HP0）；整條染色體只有一個 phase（沒有 PS block）。〔程式〕`hp.rs`、`output.rs`（無 PS 欄位）〔推論：依 11-06 決定移除 HP0／mistag〕
- SNV 位置在染色體上均勻抽樣：`output.rs:33-60`（`--snvs-per-mb` 只縮放基因組長度）。
- 共現只產生「同 HP」SNV 對；跨 read 數 ~ Poisson(coverage/2 × (L − d)/L)，L 是單一固定讀長：`pairs.rs:55-79`（同 HP 篩選 :75、Poisson :79）。

| # | diplosim 會得到 | 能直接比嗎 | 含意 |
|---|---|---|---|
| O1 可定相比例 | 100% | 不能 | 純觀測效果（讀長、het 密度、VAF、門檻）。Sakamoto 2022 顯示它隨 VAF／purity 變，所以「只看已定相」會富集高 CCF SNV。〔論文〕〔推論〕 |
| O2 雙 HP alt／mistag | 0% | 不能 | 真實 3–12%（HG008）來自 phasing 錯、定序錯、或真正的平行突變／CN 事件；diplosim 依設計排除。〔實測〕〔推論〕 |
| O3 HP 深度平衡 | 由 CN 決定，1+1 時期望 1:1 | 部分 | 在真實的 1+1 區、只用已 haplotag 的 read 時，可以比「HP 深度比的離散程度」是否接近 binomial；但真實還有 mapping／haplotag 偏差。〔推論〕 |
| O4 PS 長度 | 整條染色體 | 不能 | 純觀測效果。但它影響 O5、O6：真實的 HP 比例只能在 PS 內比，跨 PS 加總無意義（O1 規則）。〔論文〕Sakamoto 2022 p15；〔推論〕 |
| O5 每 HP 的 SNV 密度比 | 期望 1:1（獨立 50%） | 可以（在拷貝數相同、已定相區） | 這是**生物假設**的直接檢查。真實再分析已經「沒否定」；它只能說明 diplosim 的 50% 假設不被拒絕，不能說明比舊模擬器更接近演化。舊模擬器沒有 HP，所以這一項舊的沒法比。〔實測〕〔推論〕 |
| O5' < 1 kb 局部同 HP、SNV 聚集 | 沒有（位置均勻、HP 獨立） | 可以 | diplosim 會低估：HG008 標籤 SNV 對約均勻預期的 2.6 倍。這是**已知不符**，而且是生物（聚集／kataegis）不是觀測。〔實測〕 |
| O6 跨兩個 SNV 的 read 數 | 由 L、coverage、密度決定 | 部分 | 讀長分布、mapping、缺失會讓真實少於公式；SNV 聚集會讓真實多於均勻。兩個方向相反，總數對上不代表機制對。〔推論〕 |
| O6 cis pattern（11/10/01/00） | 由真值樹與 CCF 決定，無錯誤 | 可以（最有訊息） | 這是唯一直接反映「樹的上下關係」的 HP 觀測量。HG008 truncal × L111 已有真實值（6.2% 對 7%）。但 diplosim 的共現與單點計數分開產生、互相不一致，且沒有錯誤 → 模擬偏樂觀。〔實測〕`2026-11-17_cooccur_igv` |

總結：O1、O2、O4 不能拿來說「新模擬器更接近真實」，因為 diplosim 依設計沒有這些過程；任何差距都是觀測過程造成。O3、O6 可部分比較；O5、O6-pattern 是能碰到生物假設的。

## 3. 怎麼比才公平：候選方案（給使用者選，P4）

前提：要回答的是「新模擬器（有 HP）比舊的（無 HP）更接近真實 long-read 腫瘤資料」。依 N3、P3：資料特徵相似不能證明演化樹正確，只當指標之一。

**方案 A：比較專用的觀測層（只套在模擬輸出上，不改 diplosim 真值）**
- 核心：寫一個獨立的後處理程式，把 diplosim 的真值計數轉成「觀測計數」：每條 read 依讀長分布與 het 密度決定能不能 haplotag（產生 HP0）、以 p_switch 翻 HP（mistag）、以 p_err 改鹼基；PS 用真實 HG008 的 block 邊界切。參數從真實資料估（例如 HG008 的 77.2% 可 haplotag、HP 不一致率）。
- 改哪裡：新工具，例如 `tools/observe_layer.py`；diplosim 不動，真值檔不動（N1）。
- 優點：可以比 O1–O6 全部；真值和觀測仍分開。
- 風險：觀測層參數從 HG008 估，再拿 HG008 比，等於自己對自己（過擬合，見 memory「Simulator not overfit」）；舊模擬器也得套同一層才公平，但舊的沒有 HP，O1–O5 對它無定義。
- 怎麼驗證：參數用 HG008 ONT 估、在 HG008 PacBio 或 COLO829 上比（holdout 平台／株）。
- 傾向：中。值得做，但要先定「差多少算一樣」。

**方案 B：把真實資料濾成高信心子集，再和 diplosim 原始輸出比**
- 核心：真實只留 (1) 1+1 區；(2) SNV 所在 PS 長於某值（例如 ≥ 500 kb，Baker 2026 用此門檻〔論文〕https://www.biorxiv.org/content/10.64898/2026.03.03.709085v1 「Variants for tumor read labels」）；(3) alt read 全部在同一條 HP；(4) MAPQ、base quality 門檻。然後比 O3、O5、O6-pattern。
- 改哪裡：只寫真實資料的過濾腳本；diplosim 不動。
- 優點：不必建模觀測過程；簡單、可解釋。
- 風險：過濾會偏向高 VAF／高 CCF SNV（Sakamoto 2022：VAF ≥ 0.2 時可定相率才上升），所以子集的 CCF 分布和全體不同；模擬側要用同樣的「可定相」條件挑 SNV，否則仍不公平。O1、O2、O4 這三項會被濾掉，不能比。
- 怎麼驗證：報告過濾前後 SNV 數與 VAF 分布；模擬側用相同 VAF 門檻挑子集。
- 傾向：高。和 diplosim「不模擬觀測」的設計一致。

**方案 C：只用對觀測過程不變（或近似不變）的統計量**
- 核心：選比值型統計：同 PS 內 HP1:HP2 SNV 密度比（O5）、同 HP SNV 對中「01／(01+11)」比例（O6，只依樹形與 CCF）、相鄰 SNV 間距分布（O5'）。這些在 mistag、HP0 隨機發生時，期望值近似不變（只有變異數變大）。〔推論〕
- 優點：新舊模擬器都能算其中一部分（間距分布舊的也有）；不用調觀測參數。
- 風險：「近似不變」需要 mistag 與 SNV 無關的假設；若 mistag 集中在低品質區或 CN 斷點，比值會偏。統計量少，檢定力低。
- 怎麼驗證：在 diplosim 上人為加入隨機 HP0／mistag，確認統計量真的不變（模擬內部檢查）。
- 傾向：高，可和 B 合併（B 過濾後再算 C 的統計量）。

排除的做法：直接拿 diplosim 原始的 O1／O2／O4 和真實比（差距必然、無資訊）；把觀測層寫進 diplosim 本體（違反 11-06 決定與 N1）。

每個方案能證明什麼／不能證明什麼：
- 能：HP 層級的生物假設（50% 獨立、聚集、cis pattern）在真實資料裡有沒有被拒絕；新模擬器有哪些已知不符（例如 SNV 聚集 2.6 倍）。
- 不能：演化樹正確（不同樹可產生相同統計量，N3）；舊模擬器在 HP 項目上「較差」（它沒有 HP，不是較差，是沒定義）。新舊比較只能用兩者都有的量（VAF 分布、間距分布）加上 HP 項目的「新增能力」。

## 4. 已發表的 haplotype-aware 模擬器或重建方法，怎麼和真實資料驗證

| 方法 | 類型 | long read？ | 和真實資料怎麼驗證 | 來源 |
|---|---|---|---|---|
| Sakamoto 2022 | 分析流程（WhatsHap 定相＋同 read SNV 對排序＋PyClone-VI／ClonEvol） | 是（ONT） | 2 例 scDNA（10x，短讀）：可覆蓋的 long-read 順序對只有 2、13 對；S14 用 long read 在 branched／linear 中選 linear。局部驗證，不是全樹 | 〔論文〕https://doi.org/10.1038/s41467-022-31133-6 Results、Supp. Fig. S9–S10 |
| HATCHet2 | haplotype- 與 clone-specific CN 推論 | 否（bulk 短讀） | 模擬資料（MASCoTE 系列）＋把多區 scWGS 當 bulk：找回先前單細胞分析的主要克隆與 mirrored-subclonal CNA | 〔論文〕Genome Biol 2024 25:130，https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10370020/ |
| MASCoTE | 模擬器（germline SNP 放到兩條 HP，模擬 CN／WGD 的 clone 基因組） | 否 | 只用於 HATCHet 評估；在專案頁沒找到和真實資料比對 | 〔論文〕https://raphael-group.github.io/projects/mascote |
| tHapMix | 模擬器（用真實 phased BAM 依 HP 拆 read 再混合） | 否（HiSeq） | 真實資料只當 read 來源（NA12878／NA12882，正常）；ploidy 真值用 karyotype 與人工檢查；沒比真實腫瘤分布 | 〔論文〕https://www.biorxiv.org/content/10.1101/057414 Methods「Deriving phased BAM files」 |
| PSiTE | 模擬器（phylogeny-guided，事件可指定在某條 HP） | 否（短讀，ART） | 在 Lai 2024 回顧與 GitHub 說明中沒找到和真實腫瘤比對 | 〔論文〕https://github.com/hchyang/PSiTE；本 repo 已排除使用（memory） |
| Synggen | 模擬器（phased germline SNP＋allele-specific CNA／SNV） | 否（WES／panel） | 在搜尋摘要中只看到合成例子，沒確認和真實比對 | 〔論文〕Bioinformatics 2023，https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9825741/ |
| O'Sullivan & Seoighe 2023 | 模擬器（phased 個人化基因組） | 否 | 只和自己真值比；真實資料只用來估 FFPE 假象參數 | 〔論文〕NAR Cancer 2023，https://pmc.ncbi.nlm.nih.gov/articles/PMC10516706/ Results |
| LongPhase-S、LongPhase-TO | somatic haplotag、purity、LOH | 是（ONT） | 真實細胞株 truth set（SEQC2、NYGC、DeepSomatic）；purity 用真實 tumor／normal read in-silico 混合；HCC1395 LOH 用 CytoScan。read 標籤驗證作者自稱「間接」 | 〔論文〕§1 表中 URL |
| ClairS-TO | tumor-only somatic caller | 是 | 用合成腫瘤（GIAB 樣本 read 混合，SS）訓練，再用真實細胞株（SSRS）增強；以 COLO829 等真實 benchmark 評估 | 〔論文〕https://www.biorxiv.org/content/10.1101/2025.03.10.642523（只讀搜尋摘要） |
| Baker … Spellman 2026 | bulk long read 腫瘤 read 分類＋DPClust 分群 | 是（HiFi，平均 15.5 kb） | 6 例病人腫瘤；HP 只當過濾條件（alt read 全在一條 HP、block ≥ 500 kb）；沒看到分群的獨立驗證（讀到 100k 字元） | 〔論文〕https://www.biorxiv.org/content/10.64898/2026.03.03.709085v1 |
| B01 Liu … Kolmogorov 2026 | 小鼠 sublines ONT 建樹 | 是 | 鼠株高度 inbred，無法做有用的 germline phasing（Wakhan unphased）→ 不是 HP-aware | 〔論文〕本 repo `research/literature/papers/B01_melanoma_longread_2026/summary.md` |
| Numbat | scRNA haplotype-aware CN 與單細胞樹 | 否（population phasing） | matched bulk WGS、細胞株 paired scDNA | 〔論文〕本 repo B07 summary |
| Donmez & Kolmogorov 2026（AACR 摘要） | 同 read SNV 對定時 → 克隆 haplotype phylogeny | 是（ONT＋UL） | 摘要只報 CASTLE 兩株的連通長度，沒看到真值比對 | 〔論文〕搜尋摘要；本 repo 已排除（M03） |

另外：Lai … Karchin 2024（arXiv 2402.09599）回顧 51 個 subclonal reconstruction 模擬方法，評估軸是涵蓋的變異類型、演化假設、可重現性；建議第 2 條是「納入 phased germline 與 somatic 變異」，並指出 long read 可改善 phasing；回顧中沒有把「和真實資料比對」列為評估軸。〔論文〕https://arxiv.org/abs/2402.09599 「Few methods capture…」「Enhancements are needed…」「Recommendations」

**沒找到的：**
- 在 WebSearch（關鍵字：haplotype-aware tumor simulator validation、long-read subclonal reconstruction co-occurrence single-cell、PRCGAP、HG008 phasing）與本 repo 既有調查（`research/literature/surveys/longread_tree_search_2026-10-19/`）內，沒找到把 long-read HP／PS 或同 read 共現放進樹 likelihood、並用真實資料驗證的已發表方法。
- PhyloWGS、LICHeE、SPRUCE、B-SCITE、PICTograph、CloneFinder、DeCiFer：本次沒有逐一核對原文；在本次搜尋結果裡沒看到它們使用 read phasing〔推論，未核原文〕。PairClone 2019 用短讀 SNV pair，不建樹（本 repo survey §3）。TreeClone 已被本 repo 排除（M02），不列。
- "LongClone"、"ClonalTimer" 這兩個名稱：本次搜尋沒出現同名工具。
- HG008 的 phase block N50、somatic SNV 可定相比例：在 McDaniel 2025 Sci Data 前 100k 字元、LongPhase-S、LongPhase-TO 內沒找到（後兩者沒用 HG008）。

## 5. 對決定的意義〔推論〕

- 「新模擬器更接近真實」這個 claim，只能在 O5、O6-pattern 這類生物量上檢查，而且要在真實的高信心子集（方案 B）上比；O1、O2、O4 的差距是設計造成的，報告時要明說「不模擬，不比較」。
- 目前已知的實測不符有兩項：SNV 聚集（真實約 2.6 倍）與 < 1 kb 局部同 HP；這是生物差異，報告時應列為「已知限制」，不是觀測效果。
- 文獻沒有先例可直接套用，所以要先定義「差多少算一樣」再比（N3）。
