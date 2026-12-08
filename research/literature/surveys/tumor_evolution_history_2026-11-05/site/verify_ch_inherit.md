# ch_inherit 核對表（2026-12-01）

章節 cid `inherit`，標題「HP 跟著樹傳下去」，10 張圖。
全文來源：本機 `research/literature/papers/`（B03、B04、P04、S23 的 `fulltext.md`）；其他從 Europe PMC／NCBI efetch 取 PMC 全文 XML，轉純文字後用字串搜尋逐字比對（PMC10449900、PMC9876616、PMC9248884、PMC6444814、PMC7239950、PMC11125557、PMC10621967、PMC9903660、PMC11326269、PMC10504672）。
線索來源（不是證據）：`surveys/hp_tree_evidence_2026-11-20/summary.md`、`research/hp_block_orientation_review_2026-11-26.md`（只取一般概念）。
「怎麼知道的」用這幾類：直接比較、單一腫瘤樹、跨病人統計、模型前提、推論、教科書。本章沒有本 repo 的再分析數字。

## 圖 1　星黏在那一條上

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| DNA 分裂前整條複製，SNV 跟著那條傳給後代 | 教科書知識（半保留複製）；沒有單一論文引用 | — | 教科書 |
| 真 SNV 只在一條 allele 上 | Conbase：「true sSNVs are expected to be observed only on either the maternal or the paternal allele in the population of cells」 | HT-04 Background／Fig. 1 段 | 方法前提 |
| 突變綁在一條 allele、邊下細胞全繼承 | Scuphr：「The mutation is associated with the blue allele」；「all cells under the edge inherit the mutation」 | HT-06 Fig. 1e 圖說；Synthetic dataset experiments | 模型前提 |
| 圖中 1→2→4 細胞 | 示意 | — | — |

## 圖 2　樹上每個後代，都在同一條帶著祖先的星

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 模擬資料照樹位置共有突變 | 「the mutation sites are shared according to their placement in the cell lineage tree」 | HT-06 Synthetic dataset | 模型前提（照前提產生，不是檢驗） |
| 癌症中前提可能被打破 | 「for the cancer case, the infinite sites assumption (ISA …) may be violated due to segmental deletions」 | HT-06 Introduction | 作者自述 |
| b 在橘、c 在藍 | 示意；新 SNV 選哪條的「獨立、各半」在 parents 章處理，這裡只引用該章 | — | — |

## 圖 3　一條 read 同時看到祖先和後代

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 一條 read 直接看兩突變的有無，排先後 | 「In 20 cases, an average of 69 (0–649) mutation pairs could be ordered, for which their presence or absence was represented directly by individual long reads」 | B04 Results，Fig. 3f 段 | 單一腫瘤內（每例） |
| NKAIN4／BIRC7 例子 | 「C > A in the NKAIN4 3'UTR (chr20:63,240,923, VAF: 0.42) and T > A in the BIRC7 exon 6 (chr20:63,239,424, VAF: 0.25)」；相距 1,499 bp 是本章用座標相減 | B04 同段 | 直接讀 read |
| short read clone 分析確認 44 對 | 「44 mutation pairs were successfully assigned to different clones (Supplementary Table S6)」 | B04 同段 | 另一方法交叉確認 |
| 「只有 b 不帶 a 不該出現」的規則 | 「a pattern where one SNV is only found on a subset of the reads reporting the other evidences a linear relationship」；需 infinite sites 與無 copy number gain | P04 Discussion；Extended Data Fig. 10a | 規則（需 ISA） |
| 黑色素瘤 67% | 「In PCAWG melanomas, however, a median 67% of these pairs in diploid regions reflect phylogenetically uninformative biallelic parallel mutations」 | P04 Discussion | 跨病人統計（PCAWG 黑色素瘤） |
| read 數、SNP 字母 | 示意 | — | — |

## 圖 4　不同條的兩顆，read 排不出先後

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| P2RY8 trans | 「the truncal P2RY8 p.V178A mutation was phased in trans with the subclonal p.D177N mutation」 | S23 Results（convergent mutations 段） | read-based phasing |
| ID3 trans | 「the truncal ID3 p.D43G mutation was phased in trans with both p.P56S and p.L64F」 | 同上 | 同上 |
| 3 對太遠 | PTEN V275E／R233*、PHF6 H104fs*／A288D「too distant to phase」；D43G／Q100*「too far apart」 | 同上 | 同上 |
| 作者解讀 | 「supports strong selective pressure for biallelic inactivation of these genes」 | 同上 | 作者解讀 |
| 樹用單細胞建 | CellPhy（v.0.9.254）；PTA 擴增；「sequenced at a depth of 15×」 | S23 Methods | 單一腫瘤樹 |
| truncal／subclonal 的先後來自樹，不是來自 read | 推論：trans 的兩個突變沒有 read 同時蓋到 | — | 推論 |
| 原文沒細節 | read-based phasing 的工具與參數，正文 Methods 沒寫；補充圖 5 沒讀 | — | — |

## 圖 5　跨樣本、跨 block 比 HP，要先對齊

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 編號任意，同一突變兩樣本標不同 HP | 「In 27522 (P), the NRAS G13R mutation was phased by our method to Haplotype 2, but was phased to Haplotype 1 in 27522 (Rel). However, since haplotype numbering is arbitrary, such differences are trivial.」 | HT-09 Results | 直接比較（同一病人兩時間點） |
| 多樣本合併延長 block | 「phase block length can be extended by integrating samples from the same individual」 | HT-09 Abstract | 方法 |
| 同一病人 germline 相位在樣本間不變 | 「the phase of the underlying germline genetic variants is constant between samples from the same patient」 | HT-07 Methods（multi-sample reference phasing） | 方法前提 |
| 99 個腫瘤、336 個樣本 | 「a pan-cancer cohort of 336 samples from 99 tumours」 | HT-07 Abstract | — |
| 用共同 germline SNP 對齊 block 方向 | 一般概念；分相 benchmark（WhatsHap compare 等）也是每 block 試兩種方向。這部分只來自 `hp_block_orientation_review_2026-11-26.md` 的 subagent 擷取，沒讀工具原文，所以圖上只畫概念，不引用工具 | — | 一般概念 |
| block 位置、字母、邊界 | 示意 | — | — |
| 沒放 | HG008 任何數字（依 brief） | — | — |

## 圖 6　打破規則：那一條掉了、被蓋掉、被抄過去

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 三種 LOH 機制（刪除、UPD 整條或整臂、基因轉換） | Takahashi Fig. 1 圖說：「(C) Deletion … (D) Uniparental disomy (UPD): UPD creates a homozygote … when only a chromosome (either the whole chromosome or chromosome arm) is inherited and doubled. (E) Gene conversion: Gene conversion transfers the first inactivating mutation to the active copy」 | HT-03 Fig. 1 | 教科書級概念，作者整理 |
| 轉換長度 200–1000 bp | 「generally, the gene conversion tract length may be ∼200–1000 bp (Chen et al. 2007)」 | HT-03 Introduction | 作者引用他文 |
| 4,978／1.33 百萬（0.38%） | 「We found that 4978 (0.38%) of the 1.33 million somatic mutations satisfied these two conditions … This rate (i.e., 0.38%) can be considered an estimate of the rate at which a site experiences somatic gene conversion throughout life」；1.33 百萬是 (1,1) 區的突變 | HT-03 Results | 跨病人統計（TCGA WXS，3,349,768 突變、32 癌種、9,482 樣本；摘要寫 6,285 樣本） |
| 14.8% | 「This number accounted for 14.8% of the total LOH mutations」 | HT-03 Abstract | 同上 |
| 16%、28%、45%～0.01% | 「9686 patient samples across 33 TCGA tumor types … On average and across all cancers, 16% of genes undergo LOH」；「Approximately 28% of genes undergoing LOH undergo copy-neutral LOH」；「ranging from a median of 45% in adenoid cystic carcinoma to 0.01% in thyroid carcinoma」（後者是 genome-wide LOH rates） | HT-05 Results，Fig. 1d–e | 跨病人統計 |
| 每次分裂的有絲分裂重組速率 | 沒有數字。依 `hp_tree_evidence_2026-11-20` 調查：PubMed 與網頁搜尋內沒找到。本章沒有重新搜尋 | — | 調查範圍內沒找到 |
| 「a 不會變成在橘色那條的單一份」 | 推論，依圖中三種機制的結果；`hp_block_orientation_review` §3.3 也這樣推論 | — | 推論 |

## 圖 7　間接證據：兩群的拷貝數相反，VAF 就對調

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| CHISEL 0.33／0.67 | 「clonal SNVs that occurred before WGD have restricted VAF equal to either ≈ 0.33 or ≈ 0.67 when they are located on the deleted allele or the other allele, respectively. SNVs with both these values of restricted VAF in the two distinct branches clearly support the deletion of two different haplotypes.」 | HT-02 Results，Fig. 4d | 單一腫瘤樹（單細胞，short read） |
| 約 1 萬顆、病人 S0 | 「We applied CHISEL to jointly analyze 10 202 cells from all 5 sequenced sections of breast cancer patient S0」 | HT-02 同節 | — |
| SIGNALS VAF 對調 | 「Parallel copy number events were validated using VAFs of mutations found in these regions, in which—as expected—the VAF distribution inverted between two expected values, depending on allelic composition (Fig. 5d)」 | B03 Results「Haplotype-specific parallel evolution」 | 單一腫瘤內兩群 |
| 作者當前提、HP 由 VAF 推、1｜1 區看不到、比的是兄弟群 | B03 用來驗證 CN 定相（上引句的「validated」）；其餘是推論，依 `hp_tree_evidence` 對 SIGNALS 程式 `R/util.R:462` 的閱讀（本章沒重讀程式） | — | 推論 |
| 2 份／1 份、read 數 | 示意；CHISEL 的實例是 WGD 後兩群各丟一份不同 haplotype | — | — |
| 「如果 a 換過條，兩群就不會剛好相反」 | 推論 | — | 推論 |

## 圖 8　打破規則：同一個位置被打第二次

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| parallel／divergent 定義 | 「two alleles independently mutate to the same or different alternate bases」 | P04 Results 第一段 | 定義 |
| 559（21%）、12,937、5,330、14 | 「we identified 5,330 divergent mutations, 12,937 parallel SNVs and 14 dinucleotide variants in 559 (21%) PCAWG samples」 | P04 Results | 跨病人統計（PCAWG 2,658 WGS） |
| 兩個超高突變大腸癌約 8,000 | 「2 ultra-hypermutated colorectal adenocarcinomas each boasted around 8,000 parallel and 1,700 divergent mutations」 | P04 同段 | 同上 |
| VAF 變高、像 gain | 「Parallel mutation increases the VAF and may be distinguished from local copy number gains by comparing the VAF to the allele frequencies of neighboring heterozygous SNPs」 | P04 Results | 方法 |
| 用 read 排先後會錯 | 見圖 3 的 67% | P04 Discussion | 同上 |
| 作者結論 | 「the model is untenable in most, if not all, tumors at the multi-sample or single-cell level」 | P04 Discussion 末 | 作者推論 |
| 兩條都帶 alt 的 read | 判定規則：「≥2 Ref/Alt and ≥2 Alt/Alt reads」；圖中 read 數示意 | P04 Methods（variant phasing） | — |

## 圖 9　現在的證據長什麼樣子

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| T 細胞 A1、A2 | 「The PacBio A1 and A2 single-cell samples contain a C > G variant at this position that is linked to several nearby SNVs in the region. In the bulk and PacBio B2 samples, the G is absent from the haplotype.」（SORL1 內含子） | HT-01 Fig. 3g 圖說 | 直接比較（正常組織，單一例） |
| CD8+ T 細胞、PacBio | 「Clonally expanded CD8+ T-cells from a human donor」 | HT-01 Abstract | — |
| Kester 95% 過濾 | 「it was determined if phasing between the heterozygous gSNV and the sSNV is concordant in at least 95% of all cells, otherwise the sSNV was discarded」 | HT-08 Methods | 方法前提 |
| 大腸癌 organoid | 論文主題是 colorectal cancer organoid 平行演化（標題：Integration of multiple lineage measurements from the same cell reconstructs parallel tumor evolution） | HT-08 | — |
| PTATO 10–27% | 「only a minority of variants (10%–27%) can be linked to an informative germline variant」 | HT-10 Results | 方法統計 |
| 「丟掉多少，原文沒有報告」 | Kester 沒寫丟掉的數量（依 `hp_tree_evidence`；本章讀 Methods 也沒看到） | — | 原文沒有分析 |
| T、A、C 字母、read 顏色 | 示意；原文沒說是哪個親代 | — | — |

## 圖 10　四個假設，各知道多少

| 元素 | 來源 |
|---|---|
| ① 強、例外 | HT-04（前提）、P04（559／21%） |
| ② 直接檢驗沒找到 | `hp_tree_evidence_2026-11-20`：Europe PMC 數組關鍵字（long read＋phased somatic＋subclone；單細胞 long-read WGS；linked read＋same haplotype；haplotype-resolved／Strand-seq＋癌症）與 PTA 單細胞 176 筆篩 9 篇全文。本章沒有重新搜尋。間接：HT-02、B03；直接正常組織：HT-01 |
| ③ 0.38%（一生累積）；每次分裂速率沒找到 | HT-03；同圖 6 |
| ④ 平均有支持、獨立沒驗證 | 引用 parents 章的結論，本章沒有新證據 |
| 標籤（確定／還不知道／還在爭論） | 整理時的判斷，不是領域評等 |
| 為什麼沒人做 | 推論；數字 10–27% 來自 HT-10 |

## 刻意沒放的

- HG008 的任何結果（brief 規定）。
- diplosim、haploclone、週會方案。
- Rodriguez-Meira 2023、Greer 2017、O'Neill 2024、Rausch 2023：調查判定不能直接回答本章問題，沒畫。
- ch_b parents 章已有的：phasing 原理、block 為什麼斷、HP1≠爸爸、imprinting、cis／trans 的功能差別、50% 平均、chrX。
