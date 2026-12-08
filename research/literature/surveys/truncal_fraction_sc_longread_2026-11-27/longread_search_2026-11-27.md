# Long-read 定序報告 truncal（clonal）SNV 比例的研究：文獻搜尋

日期：2026-11-27。工具：WebSearch（standard 與 extended）＋ WebFetch。只讀網頁，沒下載 PDF。

## 結論

- 在下列來源與關鍵字內，沒找到任何「人類腫瘤、多位病人、用 long read（PacBio HiFi 或 ONT）、逐腫瘤報告 truncal／clonal SNV 比例」的研究。
- 唯一有逐 sample 數字的仍是小鼠 B2905（ONT），且已正式發表（Nat Commun 2026），新細節見 #1：合併所有 SNV 時 clonal 只占 7.89%，逐 subline 平均是 62.23%。兩個數字的分母不同。
- 人類 long-read 世代研究（ROCIT、Sakamoto 肺癌、直腸癌單一病人）有做 clonal 分群或比較治療前後，但正文沒報逐腫瘤的 clonal SNV 比例；clonal 分析多半用 short read。

## 逐篇結果

### 1. 小鼠黑色素瘤 B2905 sublines（已知，補充細節）〔論文，PMC 全文〕
- Liu Y, ..., Kolmogorov M. Nat Commun 2026;17:8740. doi:10.1038/s41467-026-75172-9（PMC13493970；預印本 10.1101/2025.08.28.672865）。
- 平台 ONT；**小鼠**，23 個 single-cell-derived sublines，1 個腫瘤模型。
- 定義（Results, "Phylogeny-guided harmonization with TreeHarmonizer"）："We denote a variant as clonal, subclonal, or private, if they were placed at the trunk, internal branch, or terminal branch of the tree, respectively."
- 數字（Results, "Evolutionary dynamics of somatic SNVs and mutational processes"）：
  - "Of all placed SNVs, 7.89, 8.38 and 83.73% were clonal, subclonal and private, respectively."
  - "Within individual sublines, on average 62.23, 8.69 and 29.08% of SNVs were clonal, subclonal and private, respectively."
- 〔推論〕62.23% 是「單一 subline（單細胞來源）內的 SNV 有多少在 trunk」，不是 bulk 腫瘤的 truncal 比例；7.89% 是全部 SNV 合併（private 會被 23 條分支重複加總）。兩者都不能直接當人類 bulk 的主克隆比例。

### 2. ROCIT（人類，PacBio HiFi）〔論文，PMC 全文正文；補充表未讀〕
- "Genome-wide classification of tumor-derived reads from bulk long-read sequencing"，bioRxiv 2026，doi:10.64898/2026.03.03.709085；PMC12991090。
- 6 個人類腫瘤：2 prostate、4 ovarian。用 DPClust 對 SNV 分群（只收 DeepSomatic long-read 與 SAGE short-read 都 PASS 的 SNV）。
- 正文沒報逐腫瘤 clonal cluster 大小或 CCF。只有方法的門檻（Methods, "SNV subclonal clustering"）："A cluster was identified as the clonal cluster if it had a cancer cell fraction (CCF) of between 0.9 and 1.1 and was assigned at least 30% of the somatic variants."
- 〔推論〕這條門檻只表示被認定的 clonal cluster ≥30%；不是測量值。逐腫瘤數字可能在 Supplementary Table，未確認。

### 3. Sakamoto 等，肺癌 phasing（人類，ONT PromethION）〔論文，PMC 全文前 100k 字〕
- "Phasing analysis of lung cancer genomes using a long read sequencer"，Nat Commun 2022;13:3464，doi:10.1038/s41467-022-31133-6；PMC9203510。
- 20 位日本 NSCLC 病人。long read 用於 phasing；clonal 結構用 **short-read** WGS VAF＋PyClone-VI＋ClonEvol 推。
- 正文沒有逐腫瘤 clonal SNV 比例。相關句："The clonal structure of this case was also verified using PyClone-VI (Supplementary Fig. S9)."（case S14）；"44 mutation pairs were successfully assigned to different clones"；2 例用 10x scDNA-seq 驗證。
- 逐腫瘤數字可能在 Supplementary Fig. S9／Table S6，未讀。

### 4. 局部晚期直腸癌治療前後（人類，ONT R10.4.1＋Illumina）〔論文，bioRxiv 全文前 100k 字〕
- McAuley L, ..., Furney SJ. bioRxiv 2025，doi:10.64898/2025.12.12.693949。
- **1 位病人**，治療前、後腫瘤各 1 份。沒做 clonal／subclonal 分類、CCF 或演化樹。
- 唯一相關數字是兩時間點共有的 SNV："Concordance of SNVs between tumours was similar between technologies with 43.5% and 41.1% of SNVs detected in both ..."（Mutect2／Illumina 與 ClairS／ONT）；"Of all 10,666 SNVs detected across the tumour samples by both Mutect and ClairS, 1,932 (18.1%) were common ..."。
- 〔推論〕「兩時間點共有」≈ 兩份樣本的共同祖先突變，不等於 truncal；受治療與取樣影響。

### 5. LongPhase-TO（細胞株，ONT＋HiFi）〔論文，bioRxiv 全文前 100k 字〕
- "Somatic haplotype reconstruction and variant recalibration from tumor-only long-read sequencing"，bioRxiv 2026，doi:10.64898/2026.09.14.751225。
- **細胞株**：HCC1395、COLO829、HCC1937、HCC1954、H1437、H2009（8 份 ONT、6 份 HiFi，in silico 稀釋）。只估 tumor DNA fraction，沒報 clonal SNV 比例："The tumor DNA fraction reported by LongPhase-TO is not tumor cellular purity."

### 6. 其他看過但不符合
- Long-Read POG（O'Neill 2024 Cell Genomics）：已知，沒報 clonality。〔搜尋摘要〕
- ONT ASHG 2023 poster：12 對 tumor-normal、4 種組織，只提 "haplotype and clone specific CNV calling"，沒有 SNV clonal 比例。〔網頁〕
- scNanoSeq（Sinson, Thompson, Zong, bioRxiv 2023, doi:10.1101/2023.10.09.561356）：21 個乳癌樣本、842 顆細胞。"Nano" 指 NanoSeq duplex，**是 short read**（2×150 bp），不是 nanopore。只報 stem 長度："on average, 2,387, 4,985, and 6,657 mutations per diploid genome for ER+, HER2+, and TNBC, respectively"，沒報比例。不符合 long-read 需求；單細胞例外只適用驗證參考。〔論文，全文前 100k 字〕
- ULI-HiFi（Genome Res 2026;36:1305, doi:10.1101/gr.279354.124）：1 位 FAP 病人的正常、息肉、腺癌，重點是 tandem repeat，沒有 clonal SNV。〔搜尋摘要〕
- Long-read single human cells（bioRxiv 10.1101/2021.04.13.439527）：正常 T 細胞，非腫瘤。〔搜尋摘要〕
- HBV 相關 HCC multisite long-read（Genome Res 2025;35:671）：主題是 SV；此篇在使用者排除清單（B06），不展開。
- CASTLE／DeepSomatic（Nat Biotech 2025）、ClairS（Nat Methods 2026）、smrest：細胞株 benchmark，在搜尋摘要中沒看到 clonality 數字；沒讀全文。

## 用過的搜尋詞（WebSearch）
1. long-read sequencing tumor clonal subclonal SNV cancer cell fraction PacBio HiFi cohort
2. nanopore whole genome tumor phylogeny truncal mutations fraction clonal
3. single-cell long-read DNA sequencing tumor somatic SNV phylogeny HiFi clonal
4. long-read whole genome sequencing tumor normal cohort clonal subclonal mutations proportion nanopore OR PacBio 2025（extended）
5. "long-read" lung cancer phasing somatic mutations clonal evolution stepwise nanopore
6. single-cell whole genome long-read sequencing cancer SMOOTH-seq OR "PTA" HiFi tumor cells clonal SNVs（extended）
7. nanopore tumor-normal sequencing cohort subclonal reconstruction clonal fraction SNVs patients long reads phylogenetic（extended）
8. "long-read" sequencing multi-region tumor evolution "clonal" "subclonal" SNVs patients haplotype-resolved cancer genome 2024 2025 2026（extended）
9. HiFi PacBio pediatric cancer OR leukemia OR myeloma long-read cohort clonal subclonal SNV cancer cell fraction
10. nanopore OR "long-read" glioma OR glioblastoma OR neuroblastoma OR colorectal tumor whole genome clonal evolution SNV timing patients
11. single-cell nanopore whole-genome sequencing cancer cell line SNV phylogeny clonal mutations long reads single cells
12. HCC1395 OR COLO829 OR H2009 long-read subclonal SNVs clonal fraction cancer cell fraction
13. long-read sequencing tumor "clonal" SNVs "trunk" OR "truncal" human patients PacBio HiFi phylogeny ...（extended）
14. long-read nanopore tumor sequencing patients "proportion of clonal mutations" OR "clonal SNVs" OR "subclonal SNVs" percentage（extended）

## 沒找到的（L5 格式）
- 在 WebSearch（standard＋extended）結果，用上列 14 組關鍵字，2026-11-27 搜尋：沒找到人類多病人 long-read 研究逐腫瘤報 truncal／clonal SNV 比例。
- 同上來源，用 SMOOTH-seq／PTA／HiFi single-cell 關鍵字：沒找到 long-read 單細胞 DNA 腫瘤 SNV 演化樹研究。
- 同上來源，用 pediatric／leukemia／myeloma＋HiFi 關鍵字：只找到 SV 相關研究，沒找到 SNV clonality。
- 同上來源，用 HCC1395／COLO829／H2009＋long-read＋subclonal 關鍵字：沒找到 long-read 的細胞株 clonal SNV 比例（HCC1395 的 subclone 結構來自 short-read bulk＋單細胞）。
- 沒查：PubMed／Europe PMC 直接檢索、各篇補充表（ROCIT Supp Table 1、Sakamoto Supp Fig S9／Table S6）、SMaHT、St. Jude long-read 世代、Severus 論文全文。
