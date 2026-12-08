# 線 B：單細胞衍生 clone／organoid／colony 與單細胞 WGS——truncal 比例 vs clone 數（2026-11-28）

## 結論

1. **沒找到一群腫瘤同時報「每腫瘤 truncal 比例＋clone 數」的單細胞衍生資料。** 讀了 12 篇全文，6 篇建檔（S20–S25）；每篇 n=1–12 位病人，都沒有 clone 數表。
2. **真值樹裡，trunk 長短主要由 MRCA 的時間與擴張速度決定。** CML（晚 MRCA、快速擴張）→ 長 trunk＋星狀爆發；MPN（driver 在童年以前、慢擴張）→ 短 trunk、長分支；t-MN 依 TP53 狀態兩種都出現（S21、S22、S24）〔論文〕。
3. **每顆細胞的 truncal 比例：** ET 病人 0.30、0.33（S20）〔再分析〕。加上已知的 mCRC tumoroid 0.34–0.71（T42）、HG008 0.62–0.66，範圍約 0.3–0.7。
4. **bulk 推估明顯偏高。** Burkitt（S23）同一批腫瘤：trunk 占樹上全部 SNV 約 6%，占 bulk 看得到的 SNV 約 70%；bulk 看到 98% trunk、74% intermediate、0.5% private〔論文數字、再分析比例〕。
5. **sweep 會抹掉多克隆歷史。** FAP 息肉可以沒有 trunk（0 個共有），腺癌則有 479 個共有的長 trunk（S25）；MPN 接續 sweep 讓祖先克隆消失（S21）〔論文〕。觀察到「高 truncal、少 clone」可能是 sweep 後的狀態（Q2）。

## 表格

| 論文 | 讀取層級 | 相關？ | 一句重點＋位置 | 路徑 |
|---|---|---|---|---|
| Van Egeren 2021 Cell Stem Cell（ET，HSC colony） | 全文 | 是 | 2 位 ET，JAK2 單一 clade，共有 220／398、每細胞 732／1,209 → 每細胞 truncal 0.30／0.33〔再分析〕（Results, lineage trees 節） | `research/literature/papers/S20_vanegeren_et_hsc_lineage_2021/` |
| Williams 2022 Nature（MPN，1,013 colony） | 作者 AAM（Cambridge repository） | 是，質性 | 「長垂直 trunk＋爆發」沒出現；driver 在前 200 個突變內；接續 sweep、祖先克隆滅絕（Results） | `.../S21_williams_mpn_phylogenies_2022/` |
| Kamizela 2025 Nature（CML，1,013 colony） | 全文 | 是，質性 | 長垂直 trunk 只帶 BCR::ABL1，下方快速爆發；MRCA 晚（Results, Fig. 2 段） | `.../S22_kamizela_cml_colonies_2025/` |
| Steemers 2026 Nat Commun（Burkitt，250 顆 PTA 單細胞） | 全文＋補充檔 | **是，最直接** | trunk／intermediate／private = 5,538／2,576／86,714；bulk 偵測 98.4%／74.4%／0.5%（Results 第 1 節）；逐病人 trunk÷全部 0.02–0.19〔再分析〕 | `.../S23_steemers_burkitt_scwgs_2026/` |
| Bertrums 2024 Nat Commun（兒童 t-MN，PTA＋HSPC clone） | 全文 | 是，質性 | TP53 正常：長 clonal、短 subclonal；TP53 缺失：clonal 少、subclonal 數百個（Results, TP53 節） | `.../S24_bertrums_tmn_platinum_2024/` |
| Van Egeren 2026 Nature（FAP 息肉，單一 crypt WGS） | 全文 | 是（癌前） | 息肉 0／21／908 個全 crypt 共有；腺癌 479 個（Results, single-crypt 段） | `.../S25_vanegeren_fap_polyclonal_2026/` |
| Genomic evolution of MPN, Cancer Discov 2026（PMC7619087） | 全文（關鍵字掃描） | 部分 | 203 個 colony（4 位 ET）：triple-negative ET 是梳狀樹、沒有 dominant sweep，作者認為部分可能不是腫瘤（Results, Discussion）；沒有 truncal 比例 | 未建目錄 |
| Nishimura 2023 Nature（乳癌，PMC10432280） | 全文（關鍵字掃描） | 部分 | 單細胞衍生 organoid 只用在**正常**乳腺（測突變速率，O3 背景）；癌是 LCM 微樣本，「long common trunk with short branches」（Results） | 未建目錄 |
| Petljak 2019 Cell（28 株癌細胞株的單細胞亞株） | 全文（關鍵字掃描） | 部分（背景） | 亞株在培養中持續累積 private 突變（APOBEC 間歇爆發、SBS18）；說明細胞株亞株的 private 會被培養放大，會壓低每株 truncal 比例〔推論〕；沒有 truncal 比例 | 未建目錄 |
| Cross 2018 Nat Ecol Evol（PMC6152905） | 全文（關鍵字掃描） | 否（多區域 bulk，不是單細胞） | CRA subclonal 56% vs MSS CRC 45%；分支／trunk 長度比 82% vs 50%（Results）。屬線 1 範圍 | 未建目錄 |
| Medulloblastoma 2025 Nature（PMC12222029） | 全文（關鍵字掃描） | 否 | bulk clonal SNV 密度推 MRCA 時間；沒有單細胞樹 | 未建目錄 |
| Spencer Chapman 等 2025 Nat Genet（ASCT 後 HSC，PMC12283406） | 只下載，未讀 | 未判斷 | 正常造血（O3 背景） | 未建目錄 |

只讀摘要、不當證據：Bolhaqueiro／3D Live-Seq 2021 Nat Genet（PMC8346364，CNA）、胰臟癌 organoid scWGS 2022（PMC9763422，CNA）、MSS CRC tumoroid 突變速率 2025 Sci Transl Med（預印本 PPR812611，測突變速率，不是 truncal）、Clonal organoid 綜述 2021（PMC8569207）。

## 每顆細胞 truncal 比例（目前能湊到的）

| 資料 | 腫瘤 | 每顆細胞（或每株）truncal 比例 | 來源層級 |
|---|---|---|---|
| S20 ET 1、ET 2 | MPN | 0.30、0.33 | 〔再分析〕 |
| T42 mCRC tumoroid（5 位可比病人） | 大腸癌轉移 | 0.34–0.71 | 〔再分析〕（前一份調查） |
| HG008 8 株 | 胰臟癌細胞株 | 0.62–0.66 | 〔實測〕 |
| B2905 23 株（long read） | 小鼠黑色素瘤 | 平均 0.62 | 〔論文〕（前一份調查） |
| S23 Burkitt | 兒童淋巴瘤 | 粗估 0.2–0.7，donor 對不回病人 | 不當證據 |

〔推論〕定義一致：分母都是「該細胞全部 somatic SNV」，包含 MRCA 之前的正常發育突變。血液與淋巴的分母含幾十年的正常老化突變，所以 trunk 占比受「年齡 − MRCA 時間」影響很大。

## 和 bulk 推估差多少

- Burkitt：bulk 偵測後的 trunk 占比約 0.70；單細胞樹上全部 SNV 的 trunk 占比約 0.06〔再分析，S23〕。差異主要來自 private（bulk 只看到 0.5%）。
- t-MN：clonal 全部在 bulk、VAF 約 0.5；subclonal 多數看得到但 VAF 低；private 多數看不到〔論文，S24〕。
- 〔推論〕bulk 的 truncal 比例 ≈ trunk ÷ (trunk＋偵測到的 subclonal)，介於「每顆細胞比例」和 1 之間；HG008 bulk 約 98% 和每株 62–66% 的差距符合這個方向。

## 可再分析的資料

| 資料 | 內容 | 位置 | 大小／授權 |
|---|---|---|---|
| S23 Burkitt 補充檔 | 每類分支 signature 貢獻（近似 SNV 數）、每細胞負擔、細胞 QC | `https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-74121-w/MediaObjects/41467_2026_74121_MOESM3_ESM.xlsx`、`..._MOESM6_ESM.xlsx` | 175 KB、1.4 MB；CC BY（已下載到 scratchpad） |
| S21 MPN | 全部 somatic 突變 VCF（Mendeley，連結未找到）；每病人報告 html；PD6629 範例 read count | GitHub `NickWilliamsSanger/mpn_phylogenies_and_evolution` | 約 109 MB；AGPL-3.0 |
| S25 FAP | processed source data | Zenodo 10.5281/zenodo.13228021；GitHub `cancersysbio/HTAN-FAP` | 未查 |
| S22 CML | Supplementary Tables | Springer static `41586_2025_8817_MOESM4_ESM.xlsx`、`MOESM5_ESM.xlsx` | 未查 |
| 其他原始資料 | BAM／FASTQ | EGA EGAS50000001681（S23）、EGAS00001005141（S24）、EGAD00001007714（S21）、GSA HRA009036（S25） | 受控，不申請 |

〔推論〕若要做「一群腫瘤的 truncal 比例 vs clone 數」，造血 colony 樹（S21 12 位＋S22 9 位，Nangalia lab 同一套流程）是最有希望的公開來源；但 clone 數要先定義（例如「帶 driver 的 clade 數」），而且是血液腫瘤。

## 找過但沒找到

- Europe PMC（2026-11-28）查詢："colony/colonies" AND "whole-genome" AND phylogen* AND (MPN/leukaemia/myeloma/MDS)；"single-cell-derived"／"clonal organoid" AND trunk／truncal；"single gland／single crypt" AND WGS AND phylogen*；"clonal organoids／tumoroids" AND phylogen*；"single-cell-derived clones／sublines" AND WGS；PTA AND single-cell WGS AND 腫瘤 AND phylogen*。WebSearch 2 次。在這些來源與關鍵字內，沒找到逐腫瘤同時報 SNV truncal 比例與 clone 數的單細胞衍生研究。
- 沒找到人類腫瘤的 long read 單細胞衍生亞株研究（除了已讀的 B01 小鼠黑色素瘤與 HG008）。
- 沒讀：Mitchell 2022 Nature（正常造血，PMC9177428）、Fabre 2022（PMC9177423，targeted）、Lee-Six 2018／2019、Moore 2021、Brunner 2019、Coorens、Jager 2018（都是正常組織，只當背景）、Allo-HCT 2024（PMC11602715）、Ribosomopathy 2023（PMC10444798）、Medulloblastoma 單細胞部分。Williams 2022 正式版與 Mendeley VCF 連結。
- 任務提到的「Cereser」「Pich」「Ellis 2021」「Kamizaki」：沒用作者名逐一查。S24 作者名單裡沒有 Pich。任務寫的「Kamizaki」對應到的 CML 論文第一作者是 Kamizela（S22）。

## 下載與工作檔

- 全文 XML 與文字：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/2b5b136f-fa19-4c8e-b087-cfa0dd2797ed/scratchpad/scB/`（每篇一個 PMCID 目錄；Williams AAM 在 `williams2022/`）。
- Burkitt 補充檔與計算腳本：`.../scB/burkitt_supp/`、`.../scratchpad/scripts/bl3.py`。
