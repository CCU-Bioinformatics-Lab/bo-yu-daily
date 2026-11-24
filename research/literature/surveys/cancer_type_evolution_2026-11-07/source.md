# 來源清單：各癌種演化目錄（2026-11-07）

閱讀程度說明：
- **abstract**：只讀 PubMed 摘要。
- **relevant section**：讀摘要，再用 Europe PMC / PMC 全文抽出特定句子。抽句由 WebFetch 的小模型或 `grep` 完成；小模型抽句標「抽句（模型）」，`grep` 抽句標「抽句（grep）」。抽句（模型）只當定位，關鍵數字已盡量對回摘要。
- **full text**：讀全文主體（Results、Discussion、Methods 摘要部分）。

全部只讀，未下載 PDF 進 repo。暫存 XML 放在 session scratchpad，不進 repo。

| ID | 第一作者 年 期刊 | DOI | 閱讀程度 | URL |
|---|---|---|---|---|
| C-01 | Gerstung 2020 Nature（PCAWG evolutionary history） | 10.1038/s41586-019-1907-7 | full text（PubMed PMC 全文主體；基因名用 Europe PMC XML 抽句（grep）補回） | https://pmc.ncbi.nlm.nih.gov/articles/PMC7054212/ |
| C-02 | Dentro 2021 Cell（PCAWG ITH） | 10.1016/j.cell.2021.03.009 | relevant section（摘要 + 抽句（模型），前 100k 字元） | https://pmc.ncbi.nlm.nih.gov/articles/PMC8054914/ |
| C-03 | Watkins 2020 Nature（CIN 與 karyotype order） | 10.1038/s41586-020-2698-6 | relevant section（摘要 + 抽句（模型），前 100k 字元） | https://pmc.ncbi.nlm.nih.gov/articles/PMC7611706/ |
| C-04 | Jones 2008 PNAS（comparative lesion sequencing，CRC） | 10.1073/pnas.0712345105 | abstract | https://pubmed.ncbi.nlm.nih.gov/18337506/ |
| C-05 | Sottoriva 2015 Nat Genet（Big Bang CRC） | 10.1038/ng.3214 | abstract（Europe PMC 全文 XML 只回 150 bytes，未取得全文） | https://pubmed.ncbi.nlm.nih.gov/25665006/ |
| C-06 | Cross 2018 Nat Ecol Evol（CRC adenoma vs carcinoma） | 10.1038/s41559-018-0642-z | abstract | https://pubmed.ncbi.nlm.nih.gov/30177804/ |
| C-07 | Jamal-Hanjani 2017 NEJM（TRACERx 100） | 10.1056/NEJMoa1616288 | abstract（無 PMC 全文） | https://pubmed.ncbi.nlm.nih.gov/28445112/ |
| C-08 | Frankell 2023 Nature（TRACERx 421） | 10.1038/s41586-023-05783-5 | relevant section（摘要 + 抽句（模型），前 100k 字元） | https://pmc.ncbi.nlm.nih.gov/articles/PMC10115649/ |
| C-09 | Al Bakir 2023 Nature（TRACERx metastasis） | 10.1038/s41586-023-05729-x | abstract | https://pubmed.ncbi.nlm.nih.gov/37046095/ |
| C-10 | Mitchell 2018 Cell（TRACERx Renal timing） | 10.1016/j.cell.2018.02.020 | relevant section（摘要 + Europe PMC XML 抽句（模型），前 100k / 251k 字元） | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5927631/fullTextXML |
| C-11 | Turajlic 2018 Cell（TRACERx Renal deterministic trajectories） | 10.1016/j.cell.2018.03.043 | relevant section（摘要 + 抽句（模型），前 100k 字元） | https://pmc.ncbi.nlm.nih.gov/articles/PMC5938372/ |
| C-12 | Nik-Zainal 2012 Cell（life history of 21 breast cancers） | 10.1016/j.cell.2012.04.023 | relevant section（摘要 + Europe PMC XML 抽句（模型），前 100k 字元；PMC 頁面被瀏覽器驗證擋下） | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3428864/fullTextXML |
| C-13 | Gao 2016 Nat Genet（TNBC punctuated CN） | 10.1038/ng.3641 | relevant section（摘要 + Europe PMC XML 抽句（grep）） | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5042845/fullTextXML |
| C-14 | Funnell 2022 Nature（single-cell HGSC/TNBC） | 10.1038/s41586-022-05249-0 | relevant section（摘要 + Europe PMC XML 抽句（模型），前 100k 字元；PMC 頁面被瀏覽器驗證擋下） | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9712114/fullTextXML |
| C-15 | Notta 2016 Nature（pancreatic punctuated） | 10.1038/nature19823 | abstract | https://pubmed.ncbi.nlm.nih.gov/27732578/ |
| C-16 | Yachida 2010 Nature（pancreatic metastasis timing） | 10.1038/nature09515 | abstract | https://pubmed.ncbi.nlm.nih.gov/20981102/ |
| C-17 | Baca 2013 Cell（prostate chromoplexy） | 10.1016/j.cell.2013.03.021 | abstract | https://pubmed.ncbi.nlm.nih.gov/23622249/ |
| C-18 | Gundem 2015 Nature（lethal metastatic prostate） | 10.1038/nature14347 | abstract | https://pubmed.ncbi.nlm.nih.gov/25830880/ |
| C-19 | Körber 2019 Cancer Cell（IDH-wt GBM trajectories） | 10.1016/j.ccell.2019.02.007 | abstract | https://pubmed.ncbi.nlm.nih.gov/30905762/ |
| C-20 | Shain 2015 NEJM（melanoma from precursor lesions） | 10.1056/NEJMoa1502583 | abstract | https://pubmed.ncbi.nlm.nih.gov/26559571/ |
| C-21 | Labidi-Galy 2017 Nat Commun（HGSOC from fallopian tube） | 10.1038/s41467-017-00962-1 | abstract | https://pubmed.ncbi.nlm.nih.gov/29061967/ |
| C-22 | Jan 2012 Sci Transl Med（preleukemic HSC） | 10.1126/scitranslmed.3004315 | abstract | https://pubmed.ncbi.nlm.nih.gov/22932223/ |
| C-23 | Welch 2012 Cell（origin of AML mutations） | 10.1016/j.cell.2012.06.023 | abstract | https://pubmed.ncbi.nlm.nih.gov/22817890/ |
| C-24 | Ding 2012 Nature（relapsed AML WGS） | 10.1038/nature10738 | abstract | https://pubmed.ncbi.nlm.nih.gov/22237025/ |
| C-25 | Landau 2013 Cell（CLL subclonal mutations） | 10.1016/j.cell.2013.01.019 | abstract | https://pubmed.ncbi.nlm.nih.gov/23415222/ |
| C-26 | Gruber 2019 Nature（CLL growth dynamics） | 10.1038/s41586-019-1252-x | abstract | https://pubmed.ncbi.nlm.nih.gov/31142838/ |
| C-27 | Stachler 2015 Nat Genet（paired Barrett's/EAC exome） | 10.1038/ng.3343 | relevant section（摘要 + Europe PMC XML 抽句（grep）） | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4552571/fullTextXML |
| C-28 | Ross-Innes 2015 Nat Genet（Barrett's/EAC WGS） | 10.1038/ng.3357 | abstract | https://pubmed.ncbi.nlm.nih.gov/26192915/ |
| C-29 | Körber 2023 Nat Genet（neuroblastoma early fetal origin） | 10.1038/s41588-023-01332-y | relevant section（摘要 + Europe PMC XML 抽句（模型），前 100k / 323k 字元） | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10101850/fullTextXML |
| C-30 | Caron 1993 Nat Genet（1p36 LOH maternal） | 10.1038/ng0693-187 | abstract | https://pubmed.ncbi.nlm.nih.gov/8102298/ |
| C-31 | Caron 2001 Genes Chromosomes Cancer（two 1p loci, one imprinted） | 10.1002/1098-2264(200102)30:2<168::aid-gcc1072>3.0.co;2-e | abstract | https://pubmed.ncbi.nlm.nih.gov/11135433/ |
| C-32 | Hogarty 2002 Cancer Res（no imprinted 1p36.3 suppressor） | 無 DOI（PubMed 未列） | abstract | https://pubmed.ncbi.nlm.nih.gov/12438240/ |
| C-33 | Coorens 2019 Science（embryonal precursors of Wilms tumor） | 10.1126/science.aax1323 | relevant section（摘要 + PMC 頁面抽句（模型）；Europe PMC REST 回 HTTP 500） | https://pmc.ncbi.nlm.nih.gov/articles/PMC6914378/ |
| C-34 | Rainier 1993 Nature（relaxation of imprinting，H19/IGF2） | 10.1038/362747a0 | abstract | https://pubmed.ncbi.nlm.nih.gov/8385745/ |
| C-35 | Grundy 1994 Am J Hum Genet（UPD infrequent in Wilms） | 無 DOI（PubMed 未列） | abstract | https://pubmed.ncbi.nlm.nih.gov/8304345/ |
| C-36 | Ling 2015 PNAS（single HCC, non-Darwinian） | 10.1073/pnas.1519556112 | abstract | https://pubmed.ncbi.nlm.nih.gov/26561581/ |
| C-37 | Brunner 2019 Nature（normal and cirrhotic liver clones） | 10.1038/s41586-019-1670-9 | abstract | https://pubmed.ncbi.nlm.nih.gov/31645727/ |
| C-38 | Torrecilla 2017 J Hepatol（HCC trunk events） | 10.1016/j.jhep.2017.08.013 | abstract | https://pubmed.ncbi.nlm.nih.gov/28843658/ |
| C-39 | Lawson 2020 Science（normal bladder somatic mutation） | 10.1126/science.aba8347 | abstract | https://pubmed.ncbi.nlm.nih.gov/33004514/ |
| C-40 | Faltas 2016 Nat Genet（chemo-resistant urothelial carcinoma） | 10.1038/ng.3692 | abstract | https://pubmed.ncbi.nlm.nih.gov/27749842/ |
| C-41 | Elrick 2025 Nat Methods（SAVANA，long-read somatic SV/SCNA） | 10.1038/s41592-025-02708-0 | abstract | https://pubmed.ncbi.nlm.nih.gov/40437218/ |

## 抓取失敗與限制

- `pmc.ncbi.nlm.nih.gov` 對 PMC9712114（C-14）、PMC3428864（C-12）回瀏覽器驗證頁。沒有偽裝 User-Agent；改用 Europe PMC REST XML 取得。
- Europe PMC REST `fullTextXML` 對 PMC6914378（C-33）、PMC7611706（C-03）回 HTTP 500；改用 PMC 頁面（當時可讀）。
- Europe PMC REST 對 PMC4575589（C-05 Sottoriva）只回 150 bytes。C-05 只讀摘要。
- C-07（NEJM）沒有 PMC 全文，只讀摘要。
- WebFetch 每次只讀頁面前 100k 字元。長文（C-02、C-03、C-08、C-10、C-11、C-12、C-14、C-29）的後段沒讀。標「沒找到」時都限定在「前 100k 字元」。
- C-01 經 PubMed PMC 工具取得的全文，斜體基因名被去掉。基因名改用 Europe PMC XML `grep` 原句補回。

## 檢索紀錄（說「沒找到」用）

- PubMed `long-read sequencing haplotype-resolved tumor clonal evolution copy number`（2021 起）：0 筆。
- PubMed `nanopore long-read tumor haplotype phasing somatic structural variants cancer evolution`（2021 起）：1 筆（C-41，方法論文）。
- PubMed `hepatocellular carcinoma multiregion sequencing trunk TERT promoter intratumor heterogeneity`：0 筆；`... multi-region whole exome sequencing clonal evolution truncal mutations`：0 筆。改用作者名找到 C-38。
- PubMed `neuroblastoma 1p deletion maternal allele preferential loss`：3 筆（C-30、C-31、C-32 全收）。
- PubMed `Wilms tumor 11p15 paternal uniparental disomy loss of maternal allele`：4 筆；收 C-34、C-35；另兩筆（BWS 診斷、imprinting 綜論）未收。
- 依指示排除的論文，本清單一律未收。
