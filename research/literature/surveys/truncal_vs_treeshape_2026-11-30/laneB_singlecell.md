# 線 B：單細胞、單細胞衍生 colony／organoid、LCM 微樣本的樹——樹形類別 vs truncal 比例（2026-11-30）

**問題：** 同一癌別（或同一疾病）內，truncal 比例相近時，不同樹形（直線、分支、梳狀／星狀、punctuated）是否都會出現？不同樹形之間 truncal 比例有沒有差？
**本線範圍：** 單細胞 WGS、單細胞衍生 colony／organoid、LCM 微樣本建的樹（比 bulk 更接近真值）。接續 `../truncal_vs_subclones_sc_2026-11-28/`（S20–S25 已讀，本次針對「樹形 vs trunk」重新找段落）。Morita 2020、Miles 2020 已在 `lab_report/sim_vs_real/2026-11-28_*` 算過，本次不重算。

## 結論

1. **最直接的同病內證據：Wilms tumour（T41）。** 嬰兒低突變腫瘤是梳狀樹，trunk 只有 9–26 個共有突變；年紀較大的腫瘤是長 trunk＋大 subclone。作者認為兩者由同一因素連動：需要幾個 driver、MRCA 何時出現、有沒有後續 sweep（T41 fulltext.md:34、38、45）〔論文〕。所以這裡**樹形不同時 trunk 長度也不同**，沒有「trunk 相近、樹形不同」的例子。只有 5 個腫瘤，沒有檢定。
2. **同病內兩種樹形、trunk 長短相反：兒童 t-MN（S24）。** TP53 正常：clonal 長、subclonal 短；TP53 缺失（LFS）：clonal 少、subclonal 分支有幾百個（S24 fulltext.md:39）〔論文〕。決定因素是「MRCA 何時開始擴張（治療結束後 vs 治療中）」。每組只有 1–3 位病人。
3. **再分析 MPN colony 樹（12 位，S21 公開的時間樹）：trunk 比例相近時，兩種樹形都會出現。** 以「到 driver clade MRCA 的時間 ÷ 取樣年齡」近似每顆細胞的 trunk 比例，範圍 0.01–0.70。PD7271（0.09）是 MRCA 後很快爆發的星狀；PD5117（0.12）、PD6634（0.10）是慢擴張、長分支（作者在 S21 fulltext.md:47 也這樣描述）。trunk 比例和爆發指標的 Spearman ρ 約 0.3（n=11），看不出明顯關係〔再分析，近似〕。
4. **再分析 CML colony 樹（8 位，S22 公開表）：樹形都一樣（長垂直 trunk＋爆發），trunk 比例也集中在 0.71–0.88。** 爆發較慢的 2 位（PD51633、PD51635）trunk 比例最低（0.71、0.75）、latency 最長（13–14 年）；trunk 比例 vs latency ρ = −0.45（n=8）〔再分析〕。〔推論〕這是同一個算術關係：MRCA 到取樣越久，post-MRCA 突變越多，trunk 比例越低。
5. **trunk 長短與樹形都受「解析度與取樣範圍」影響，跨研究比較要先對齊。** 同一實驗室 TNBC 的 CNA 樹：Gao 2016 說 trunk 24–132 個 CNA、分支只有 1–3 個（S42:20）；Minussi 2021 用更高解析度，分支距離和 trunk 距離差不多（S43:17）〔論文〕。乳癌 LCM：只看癌是長 trunk＋短分支，加上正常與良性病灶後 trunk 被切開（S41:31）〔論文〕。

〔推論〕總結：在已讀的單細胞／colony／LCM 資料裡，**trunk 長度和樹形常被同一組因素一起決定**（MRCA 時間 vs 取樣時間、擴張速度、driver 數、sweep）。同病內「trunk 相近、樹形不同」只在 MPN 再分析中看到（n=12，時間尺度近似），沒有論文直接檢定「樹形類別之間 trunk 比例差多少」。

## 論文表

| 論文 | 讀取層級 | 相關？ | 一句重點＋引句位置 | 路徑 |
|---|---|---|---|---|
| Lee-Six 2025 Nat Commun（Wilms，organoid＋LCM） | 全文＋Source Data | **是，最直接** | 低突變腫瘤：梳狀、trunk 9–26；高突變：長 trunk＋大 subclone；同因素連動（fulltext.md:34、38、45） | `research/literature/papers/T41_wilms_hypomutated_2025/` |
| Bertrums 2024 Nat Commun（兒童 t-MN，PTA＋HSPC clone） | 全文（S24 已建） | 是 | TP53 缺失：clonal 少、subclonal 幾百個；TP53 正常相反（S24 fulltext.md:39）；clonal 突變多代表 MRCA 在治療結束後（:48） | `.../S24_bertrums_tmn_platinum_2024/` |
| Williams 2022 Nature（MPN，colony） | 作者稿（S21 已建）＋公開時間樹 | 是 | 作者預期的「長垂直 trunk＋爆發」沒出現（S21:38）；慢擴張（長分支）與快擴張（短分支）兩型都有（S21:47） | `.../S21_williams_mpn_phylogenies_2022/` |
| Kamizela 2025 Nature（CML，colony） | 全文（S22 已建）＋公開表 | 是 | 長垂直 trunk 只帶 BCR::ABL1；6 位快速爆發、2 位較慢（S22:26） | `.../S22_kamizela_cml_colonies_2025/` |
| Steemers 2026 Nat Commun（Burkitt，PTA） | 全文（S23 已建） | 部分 | 所有腫瘤單一 clade、長 trunk（S23:23）；復發病人是直線軌跡、沒有 subclonal 分化（S23:47）；沒有逐樹形比 trunk | `.../S23_steemers_burkitt_scwgs_2026/` |
| van Egeren 2026 Nature（FAP，single crypt） | 全文（S25 已建） | 部分（癌前） | 多克隆息肉共有 21 個、單克隆息肉 908 個、腺癌 479 個「long trunk」（S25:33–34） | `.../S25_vanegeren_fap_polyclonal_2026/` |
| Nishimura 2023 Nature（乳癌，LCM） | 全文（關鍵字段落） | 部分 | 只看癌：長 trunk＋短分支；加正常／良性樣本後看到更早歷史（fulltext.md:31） | `.../S41_nishimura_breast_lcm_2023/` |
| Gao 2016 Nat Genet（TNBC，單細胞 CNA） | 全文（作者稿） | 部分（CNA） | trunk 24–132 個 CNA，subclone 只分歧 1–3 個；單株、多株都共用長 trunk（fulltext.md:20、13） | `.../S42_gao_tnbc_punctuated_2016/` |
| Minussi 2021 Nature（TNBC，ACT 單細胞 CNA） | 全文（關鍵字段落） | 部分（CNA） | 分支距離≈trunk 距離（p = 0.52），8 例都持續分支（fulltext.md:17） | `.../S43_minussi_tnbc_act_2021/` |
| Oliver 2022 Nat Commun（生殖細胞腫瘤，LCM，13 例） | 全文（關鍵字段落） | 部分 | truncal 突變是每個侵襲性腫瘤的多數，subclonal 分化晚；逐腫瘤 trunk 比例在 Supplementary Data 11（PMC9372159 正文 Results「Overall, GCT formation…」段）；沒按樹形比較 | 未建目錄 |
| Househam 2022 Nature（EPICC CRC，多區域＋腺體） | 全文（關鍵字段落） | 部分 | 用樹形判斷選擇：多數「balanced」樹＝近中性；C539「unbalanced」帶 KRAS G12C（PMC9684078 Results「We assessed the evolutionary dynamics…」段）；沒有報 trunk 比例對樹形 | 未建目錄 |
| Funnell 2022 Nature（DLP+，HGSC／TNBC） | 全文（關鍵字段落） | 部分（CNA，決定因素） | FBI 腫瘤比 HRD-Dup 有更多 polyploidy 與染色體錯分離（PMC9712114 Results）→ 突變過程影響分支多寡；沒有 SNV trunk 比例 | 未建目錄 |
| Lee 2026 Nat Commun（mCRC tumoroid，治療） | 全文（關鍵字段落） | 部分 | 一個子譜系反覆產生 dominant subclone → 不對稱樹（PMC13408353 Results）；trunk 比例前一份調查已算（T42 0.34–0.71） | 未建目錄 |
| Laks 2019 Cell（DLP，細胞株／PDX） | 只抓全文，未細讀 | 否（CNA、多為細胞株） | — | 未建目錄 |
| Griffin 2023 Nature（BPDCN）、Walkowiak 2026 Nat Commun（雙胞胎）、Tandukar 2025 Nat Commun（cSCC） | 全文（關鍵字掃描） | 否 | 有 trunk／subclone 描述，但沒有樹形 vs trunk 比例的比較 | 未建目錄 |
| Heide 2022 Nature（EPICC 表觀基因體） | 全文（關鍵字掃描） | 否 | truncal 突變只用來估 purity | 未建目錄 |

## 可自行計算的資料

### 已算（本次，〔再分析〕）

**MPN（S21）每病人 driver clade：** 檔案 `data/PDD_TELO.RDS`（31 KB），GitHub `NickWilliamsSanger/mpn_phylogenies_and_evolution`，AGPL-3.0。內容：12 位病人的時間尺度超度量樹（年）與每個 colony 的 driver 狀態。

| 病人 | 年齡 | driver | clade colony 數 | MRCA 年齡 | 時間 trunk 比例 | MRCA 後 5 年內的 coalescence 比例 | 作者描述（S21:47） |
|---|---|---|---|---|---|---|---|
| PD7271 | 24 | JAK2 | 19 | 2.3 | 0.09 | 0.72 | 快速爆發 |
| PD5182 | 54 | JAK2 | 38 | 0.6 | 0.01 | 0.03 | 接續 sweep |
| PD5163 | 38 | JAK2 | 6 | 8.6 | 0.23 | 1.00 | — |
| PD5847 | 46 | JAK2 | 77 | 23.8 | 0.52 | 0.08 | 多 driver 子 clade 快速爆發 |
| PD5179 | 50 | JAK2 | 89 | 17.8 | 0.35 | 0.02 | — |
| PD6634 | 60 | PPM1D | 34 | 6.1 | 0.10 | 0.03 | 慢擴張、長分支 |
| PD9478 | 69 | JAK2 | 72 | 9.6 | 0.14 | 0.01 | — |
| PD6629 | 63 | JAK2 | 35 | 29.8 | 0.47 | 0.47 | DNMT3A clade 慢 |
| PD6646 | 85 | JAK2 | 77 | 59.8 | 0.70 | 0.87 | — |
| PD5117 | 83 | JAK2 | 49 | 10.2 | 0.12 | 0.15 | 慢擴張（>50 年） |
| PD4781 | 87 | JAK2 | 60 | ≈0 | （不可靠） | — | 多 driver 在同一分支 |
| PD5147 | 92 | TET2/PPM1D | 65 | 32.5 | 0.35 | 0.41 | 晚期快速擴張 |

- 定義：時間 trunk 比例 = clade MRCA 年齡 ÷ 取樣年齡（樹以「受孕後年數」為單位）。換成突變數（約 50＋17×年）後數值相近（0.03–0.71）。PD4781 的 MRCA 落在樹根附近，可能是兩條獨立 JAK2 譜系合在一起，排除。
- 結果：時間 trunk 比例 vs 5 年內 coalescence 比例 ρ = 0.28；vs 標準化 coalescence 中位時間 ρ = −0.27（n=11）。
- 限制：時間是作者用突變率換算的；clade 只取最大 driver clade；colony 數 6–89 不等；樹形指標是我定的（沒有用作者的分類）。

**CML（S22）每位病人：** 檔案 `export/v1/per_donor_summary_vREVISION_V1.txt`（5 KB）、`per_colony_burden_etc_vREVISION_V1.txt`（105 KB），GitHub `nangalialab/CML`，授權見 repo LICENSE（約 35 KB，未逐條確認類型）。

| 病人 | 診斷年齡 | trunk 末端突變數 | BCR::ABL1 colony 平均突變數 | trunk 比例 | latency（年） | 年成長率 S |
|---|---|---|---|---|---|---|
| PD51632 | 55 | 1,070 | 1,213 | 0.88 | 4.9 | 194 |
| PD51633 | 52 | 725 | 1,017 | 0.71 | 13.1 | 1.8 |
| PD51634 | 50 | 906 | 1,101 | 0.82 | 6.3 | 27 |
| PD51635 | 61 | 1,039 | 1,387 | 0.75 | 14.0 | 1.1 |
| PD56961 | 36 | 642 | 737 | 0.87 | 3.9 | 268 |
| PD57334 | 22 | 442 | 556 | 0.79 | 3.2 | ~10⁶ |
| PD57335 | 45 | 685 | 823 | 0.83 | 4.4 | 735 |
| PD57332 | 81 | 1,333 | 1,561 | 0.85 | 10.3 | 2.4 |

- 定義：trunk 比例 = BCR::ABL1 clade MRCA 處的突變數（`end_mutcount`）÷ 該病人 BCR::ABL1 colony 的平均 `nsub_adj`。PD57333 沒有 BCR::ABL1 colony，排除。
- 結果：trunk 比例 vs S ρ = 0.40；vs latency ρ = −0.45；S vs latency ρ = −0.98（n=8）。

計算檔與腳本已搬到 `lab_report/sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml/`；輸入副本在 `/big8_disk/boyu114/benchmark_data/Williams2022_MPN_phylogenies/`、`/big8_disk/boyu114/benchmark_data/Kamizela2025_CML_colonies/`。

### 可下載但沒算

| 資料 | 內容 | 位置 | 大小／授權 | 能否算 trunk＋樹形 |
|---|---|---|---|---|
| T41 Wilms Source Data | 7 個腫瘤 Newick（只有拓撲）、每 biopsy 負擔 | `https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-59854-4/MediaObjects/41467_2025_59854_MOESM4_ESM.xlsx` | 357 KB；CC BY（已下載看結構） | 只能判斷樹形；trunk 長度要用正文數字或 EGA |
| S22 CML 完整樹 | 帶突變的樹（`cache/PDD_A.RDS`、`PDD_B.RDS`） | GitHub `nangalialab/CML` | 66 MB、59 MB（>50 MB，沒下載） | 可以，含逐分支突變 |
| S22 CML VCF | 每病人 somatic VCF | Mendeley 10.17632/yg29vx2f35.1 | 每檔約 4–6 MB | 要自己建樹 |
| S21 MPN 範例 | PD6629 帶突變的樹 `example/PD6629.RDS` | GitHub `NickWilliamsSanger/mpn_phylogenies_and_evolution` | 8 MB；AGPL-3.0 | 只有 1 位病人 |
| Oliver 2022 GCT | Supplementary Data（含逐腫瘤 trunk 比例 Data 11、樹 Data 10） | `https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-31375-4/MediaObjects/41467_2022_31375_MOESM4_ESM.xlsx`（另有 MOESM7） | 62 MB、60 MB（>50 MB，沒下載）；Nat Commun CC BY | 可以，13 例 |
| S23 Burkitt 補充檔 | 每類分支突變（前一份調查已用） | 見 `../truncal_vs_subclones_sc_2026-11-28/laneB_sc_derived.md` | 175 KB、1.4 MB；CC BY | 已算過 |
| 受控原始資料 | BAM | EGA EGAD00001009812（T41）、EGAS00001006282（S41）、EGAD00001015353（S22） | 受控，不申請 | — |

## 什麼決定 trunk 長短與樹形（兩者是否連動）

| 因素 | 對 trunk 的影響 | 對樹形的影響 | 證據 |
|---|---|---|---|
| MRCA 出現時間（相對取樣） | MRCA 越晚、離取樣越近 → trunk 比例越高 | MRCA 晚＋快擴張 → 長垂直 trunk＋星狀爆發 | S22:26、T41:38〔論文〕；CML 再分析 ρ(trunk, latency) = −0.45 |
| 擴張速度 | 慢擴張讓 post-MRCA 分支變長 → trunk 比例降低 | 快 → 短分支爆發（星狀）；慢 → 長分支 | S21:47〔論文〕；CML S vs latency ρ = −0.98〔再分析〕 |
| driver 數與 sweep | 每次 sweep 把 subclone 變成 trunk → trunk 拉長 | 多次 sweep → 直線狀、長 trunk；單一 driver、無 sweep → 梳狀 | T41:45、S21（接續 sweep，祖先克隆滅絕）〔論文〕 |
| 治療時間與 TP53 | MRCA 在治療後才擴張 → 治療突變進 trunk | TP53 缺失 → 治療中就分支 | S24:39、48〔論文〕 |
| 取樣範圍與解析度 | 只取癌、低解析度 → trunk 看起來長 | 高解析度 → 看到更多分支 | S41:31、S42:20 vs S43:17〔論文〕 |

〔推論〕上述因素多數**同時**改變 trunk 和樹形，所以「樹形類別」和「truncal 比例」在這些資料裡很難獨立。唯一的反例是 MPN：trunk 比例相近（約 0.1），樹形卻有快爆發與慢擴張兩種；這時決定樹形的是擴張速度，不是 MRCA 時間。

## 能說／不能說

- 能說：「單細胞與 colony 資料中，同一疾病裡可看到不同樹形；在 Wilms、t-MN 這兩個例子，樹形不同時 trunk 長度也明顯不同，作者把兩者歸因於同一因素。」
- 能說：「MPN 12 位病人中，trunk 比例相近的病人可以有不同的擴張樹形（再分析，時間尺度近似）。」
- 不能說：「樹形類別之間 truncal 比例有（或沒有）統計差異。」每個研究 n = 5–12，沒有論文做這個檢定。
- 不能說：血液腫瘤的結果適用於實體腫瘤；也不能把 CNA 樹（S42、S43）的 trunk 比例當成 SNV 比例。

## 搜尋紀錄

- Europe PMC REST（2026-11-30）：
  - `TITLE:"single-cell" AND (TITLE:"tumour evolution" OR TITLE:"tumor evolution" OR TITLE:"clonal evolution" OR TITLE:phylogen*) AND ABSTRACT:"whole-genome" AND OPEN_ACCESS:Y`（7 筆，沒有新的相關論文）。
  - `(colonies OR "single-cell-derived" OR "clonal organoids" OR "laser capture") AND phylogen* AND "whole-genome" AND (trunk OR truncal) AND (cancer OR leukemia OR leukaemia OR lymphoma) AND PUB_YEAR:[2018 TO 2026] AND OPEN_ACCESS:Y`（133 筆，看前 60 筆；找到 T41、Oliver 2022、Walkowiak 2026、Tandukar 2025、Griffin 2023、Lee 2026）。
  - 依題名查 PMCID：Roerink 2018、Minussi 2021、Gao 2016、Laks 2019、Funnell 2022、Househam 2022、Heide 2022、Coorens 2019、Kim 2018、Yan 2026 MPNST。
- 全文：Europe PMC fullTextXML；Europe PMC 回 500 時改用 NCBI efetch（PMC9684078、PMC9372159、PMC9684080）。
- 在上述查詢與已讀全文內，以 trunk／truncal／linear／branch／comb／star／burst／punctuat／MRCA／topolog 掃描，**沒找到**以「樹形類別」分組、比較 trunk 比例的統計分析。
- GitHub API 列檔：`HLee-Six/infant_Wilms`（只有 R 腳本）、`NickWilliamsSanger/mpn_phylogenies_and_evolution`、`nangalialab/CML`。Mendeley API 列檔：10.17632/yg29vx2f35。

## 沒做

- Roerink 2018 Nature（CRC organoid）：Europe PMC 沒有 PMCID 全文；T41 有引用並重畫其中 CRC 樹（T41 Fig. 2g），沒讀原文。
- Kim 2018 Cell（化療 TNBC）：前一份調查已確認非 OA；PMC6132060 本次沒抓。
- Coorens 2019 Science（Wilms 前驅）：PMCID PMC6914378，沒讀；T41 是同實驗室較新的研究。
- Mitchell 2022、Fabre 2022、Lee-Six 2019：正常組織或 targeted，只當背景（O3），沒讀。
- Yan 2026 MPNST（預印本，無 PMCID）、Laks 2019 細讀、Cross 2018／Househam 的逐腫瘤 trunk 數字。
- 下載 >50 MB 的 CML 帶突變樹與 GCT Supplementary Data。
- 全文工作檔：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/81a22b86-4622-48a7-921c-f10c6b9c60ca/scratchpad/laneB/xml/`。
