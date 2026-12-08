# 線 A：單細胞 DNA 定序的腫瘤演化研究——truncal 比例 vs clone 數（2026-11-28）

## 結論

1. **沒找到一群腫瘤、用單細胞同時報「全部 SNV 的 truncal 比例」與 clone 數的論文。** 讀了 12 篇全文，多腫瘤的研究（Miles、Morita、Zhang PDAC）都只測 driver panel。全基因組或 exome 的研究只有 1–7 個腫瘤。
2. **單細胞一致顯示 bulk 漏掉低頻 subclonal 突變**（S01 Wang 2014、S05 Miles、mCRC scWES 2021、S02 pseudobulk recall）〔論文〕→ bulk 的 truncal 比例偏高，是上限。
3. **bulk 的 clone 數可往兩個方向偏：** 低頻群被合併、clone 數偏少（S03 Hughes）；也可能因突變多、分出更多群（S04 WES 3.5 vs scDNA 2.5，但兩邊突變集不同）〔論文〕。
4. **truncal 比例沒有單一定義。** 同一棵 long read 單細胞衍生樹：占全部 SNV 7.89%，以單一 subline 計 62.23%（S02）〔論文〕。差在每顆細胞的 private 枝。
5. **間接支持「算術效應」：** AML clone 數增加時，最大 clone 的突變數不變（S05，driver 層級）〔論文〕；和 TRACERx421 再分析同方向〔推論〕。
6. 所以單細胞文獻**不能**判定 bulk 的負相關是不是重建假象；只能說 bulk 的兩個量都有已知偏差。

## 表格

| 論文 | 讀取層級 | 相關？ | 一句重點＋引句位置 | 知識庫路徑 |
|---|---|---|---|---|
| Wang 2014 Nature（Nuc-Seq，ER+ 與 TNBC 各 1） | 全文（Europe PMC XML） | 是 | bulk 只有 clonal；單細胞多出 22／145 個 subclonal；clonal 比例 0.44／0.72〔再分析〕（Results ER、TNBC 節；Discussion） | `research/literature/papers/S01_wang_nucseq_breast_2014/` |
| Liu、Goretsky 2026 Nat Commun（23 株單細胞衍生小鼠黑色素瘤，Nanopore） | 全文 | 是 | trunk 占全部 SNV 7.89%、單一 subline 平均 62.23%；pseudobulk 的 subclonal／private recall 較低（Results TreeHarmonizer 節、Fig. 7 節） | `.../S02_liu_longread_melanoma_sublines_2026/` |
| Hughes 2014 PLoS Genet（3 位 sAML） | 全文 | 是 | 單細胞支持 bulk 主結構，但 2 位各 1 個 subclone 被拆成 2 個（Abstract；Fig. 3 圖說） | `.../S03_hughes_saml_singlecell_2014/` |
| Adhikari 2025 CSBJ（6 位 AML，WES vs Tapestri） | 全文 | 部分 | WES 每樣本 clone 中位數 3.5、scDNA 2.5；作者歸因突變覆蓋差（Results 3.3、Table 2） | `.../S04_adhikari_wes_vs_scdna_aml_2025/` |
| Miles 2020 Nature（123 位，Tapestri 31 基因） | 全文 | 部分（driver 層級） | clone 數 CH→MPN→AML 增加；最大 clone 的突變數不變（Results, Extended Fig. 2B–C） | `.../S05_miles_myeloid_scdna_2020/` |
| Zhang 2026 Nat Genet（24 個胰臟腫瘤，snDNA panel） | 全文 | 部分（driver 層級） | driver SNV 平均 74.4% clonal；subclone 數和細胞數不相關（Results 第二節） | `.../S06_zhang_pdac_sndna_2026/` |
| Funnell 2022 Nature（DLP+，HGSC／TNBC） | 全文（關鍵字掃描） | 否 | clone 以 CNA 定義；SNV 只用於 signature 與 pseudobulk；沒有 truncal SNV 比例 | 未建目錄 |
| Leung 2017 Genome Res（2 位 CRC 轉移） | 全文（關鍵字掃描） | 否（只有定性） | 單細胞找到 2.6% 的 APC 前驅 subclone、第二個獨立腫瘤譜系；bulk 看不到（Results, Discussion）。沒有 truncal 比例 | 未建目錄 |
| Morita 2020 Nat Commun（123 位 AML，Tapestri） | 全文（關鍵字掃描） | 否（driver panel） | 55% linear、45% branching；branching 的 Shannon index 較高（1.83 vs 1.35）；scDNA 多找到 FLT3 subclone | 未建目錄 |
| Li 2021 J Hematol Oncol（HCC，letter） | 全文 | 否 | founder Clone-1 帶 9 個突變基因；沒有比例或 clone 數統計 | 未建目錄 |
| Borgsmüller 2023 Cell Genom（24 個公開 scDNA 資料集再處理） | 全文（關鍵字掃描） | 否（題目是演化速率） | 15 個癌症資料集用 CellPhy 建細胞樹；只報 trunk／internal 的 driver，沒報 trunk 長度比例（Table 1） | 未建目錄（見「可再分析」） |
| mCRC scWES 2021 Genome Med（7 位，4 位有單細胞） | 全文 | 部分（定性） | bulk 漏掉低頻 SNV：21.05%–72.73% 的單細胞專有 SNV 在 bulk 只有低 MAF 讀數（Results scWES 節） | 未建目錄 |

## 可再分析的資料（資料線處理；都沒下載）

| 來源 | 內容 | 位置 | 限制 |
|---|---|---|---|
| S02 Liu 2026 | 23 sublines 的 long read SNV／SV 放樹結果；pseudobulk 真值 | Zenodo 10.5281/zenodo.20072601；SRA PRJNA1307171；github.com/KolmogorovLab/TreeHarmonizer | 1 個小鼠細胞株；大小與授權沒核對 |
| S05 Miles 2020 | 146 樣本每細胞 genotype、clone 指派 | github.com/bowmanr/scDNA_myeloid（processed）；dbGaP phs002049（要申請） | 31 基因 panel |
| S06 Zhang 2026 | 24 個腫瘤 processed H5＋腳本 | Zenodo 10.5281/zenodo.17155593；EGA EGAS50000001351（限制） | driver panel；clone 多由 CNV 分出 |
| Borgsmüller 2023 | 15 個癌症 scDNA 資料集的細胞樹（CellPhy）程式 | Zenodo（key resources table 列 DOI，沒打開） | 樹是否放在 repo 沒核對；每資料集 7–71 顆細胞；是細胞樹，不是 clone 數 |

〔推論〕最有用的是 Borgsmüller 的細胞樹：若樹檔在 Zenodo，可對每個資料集算 trunk SNV 比例，再看和分枝結構的關係。但細胞數少，clone 數要另外定義。

## 找過但沒找到的

- Europe PMC（2026-11-28）：TITLE 含 single-cell＋clonal evolution／phylogen*＋cancer 類詞、HAS_FT:Y（20 筆）；"single-cell" AND bulk AND ("number of clones" OR "number of subclones")（921 筆，前 40 筆多為 scRNA 或空間轉錄體）；"single-cell" AND bulk AND underestimat*／overestimat* AND "number of clones"（0 筆）；single-cell＋whole-genome／exome＋CRC／lung／bladder／kidney（9 筆）。在這些查詢內，沒找到多腫瘤、全部 SNV 層級、同時報 truncal 比例與 clone 數的單細胞研究。
- 拿不到全文（只看到書目，不當證據）：Kim 2018 Cell（化療 TNBC，PMC 非 OA）、Gawad 2014 PNAS（兒童 ALL，非 OA）、Wang 2018 Cell Res（HBV HCC，非 OA）、Casasent 2018 Cell（multiclonal invasion，非 OA）、Cancer Lett 2022 CRC 復發 scWGS（期刊非 OA；medRxiv 版 10.1101/2022.03.03.22271700 沒讀）。
- 沒讀：Navin 2011（只 CNA）、McPherson 2025、Lim 2020、"clonal transience" Research Square 預印本（10.21203/rs.3.rs-9130645/v1）、Wu 2017 Oncogene CRC scExome（非 OA）。
- 各篇補充表與圖本身沒看（S01 Supp. Table 5／7、S02 Supp. Table S4、S04 Table 2 只看文字、S06 Fig. 1c）。

## 下載與工作檔

- 全文 XML 與純文字：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/2b5b136f-fa19-4c8e-b087-cfa0dd2797ed/scratchpad/scA/`
- 搜尋與關鍵字腳本：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/2b5b136f-fa19-4c8e-b087-cfa0dd2797ed/scratchpad/scA_tools/`
