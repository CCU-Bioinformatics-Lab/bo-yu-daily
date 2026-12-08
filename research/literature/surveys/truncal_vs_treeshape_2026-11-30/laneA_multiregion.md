# 線 A：多區域 bulk 定序 cohort（實體腫瘤）— truncal 比例 vs 樹形類別（2026-11-30）

**問題：** 同一癌別、truncal 比例相近時，直線／分支／星狀（中性）／punctuated 等樹形是否都會出現？反過來，不同樹形類別之間 truncal 比例有沒有差？

**結論**
1. **同一癌別內，多種樹形確實並存。** HCC（Zhai 2017：early 與 late diversification 都有）、NSCLC（Liao 2020：3 個樹形亞型）、CRC（Banerjee 2021：59 分支＋3 直線）、ccRCC（Matsui 2017 phyC：3 群）〔論文〕。綜述 Davis 2017 明寫：同屬分支演化的樹，trunk 可短可長，而且乳癌、腎癌兩種都有〔論文〕。
2. **有論文比較過「樹形類別 vs trunk／ITH 指標」，方向一致：直線或長 trunk 類別的 truncal 比例高，分支類別低。** 例：Liao 2020 branched diversity 亞型 1／3／2 中位數 5.85／3.31／0.30；phyC ccRCC 群 1／2／3 trunk 占 60%／20%／10%；Cross 2018 CRA vs CRC 分支÷trunk 82% vs 50%（p = 0.06）〔論文〕。**但這些比較大多有循環：** 分群輸入本身就是標準化後的邊長（含 trunk 比例），或樹形就是用「分歧早晚」定義〔推論〕。在本次讀過的來源裡，沒找到「先用拓撲（不看邊長）定類別，再比 truncal 比例」、而且控制 clone 數的論文。
3. **我們自己能算：TRACERx421 本機共用副本有 401 棵 CONIPHER 樹＋每腫瘤 perc_subclonal。** 描述性再分析（scratchpad，未建 lab_report）：直線樹 truncal 中位數 LUAD 0.95、LUSC 0.93；分支樹 0.60、0.72。但**直線樹只出現在 ≤5 個 subclone**；同為 3–5 個 subclone 時，直線 0.93（n = 5）vs 分支 0.83（n = 83），範圍重疊（0.77–0.97 vs 0.19–0.97）。LUAD 有 60／204、LUSC 有 50／116 個分支樹的 truncal ≥ 0.76（直線樹的最小值）〔再分析〕。也就是：**truncal 比例相近（約 0.8–0.97）時，直線和分支都會出現；類別差異大部分跟著 clone 數走。**
4. **主要混淆：** clone 數（直線樹定義上 clone 少）、取樣區域數與位置（Liu 2024：只在同一空間區塊內取樣像 linear／neutral，跨區塊像 branched）、病程期別（Cross、Saito 比的是 adenoma vs carcinoma）、腫瘤大小（Liao 2020 亞型 1 較大）、年齡（Uchi 2016：founder 突變數隨年齡增加）、重建方法與標記解析度（Spain 2023：SNV 直線樹在 SCNA 樹上會分化）〔論文〕。
5. **「neutral」不等於短 trunk。** Saito 2018 稱 advanced CRC 為 neutral，但 driver 多在 trunk；Cross 2018 的 CRC 是「palm tree」長 trunk。neutral 描述的是 trunk 之後的 subclonal 動態〔論文〕〔推論〕。

**用到的會議：** 11-25（Q2、Q4、Q5）。全部資料是 short read 多區域 bulk，只當背景與參數依據，不能當驗證參考（需求表：只用 long read）。

## 論文表

| 論文 | 讀取層級 | 相關？ | 一句重點＋引句位置 | 路徑 |
|---|---|---|---|---|
| Liao 2020 Cancer Med（TRACERx100 再分析，NSCLC） | 全文 | **是（同癌別、樹形類別 vs ITH）** | 3 個樹形亞型；branched diversity 5.85／3.31／0.30，ITH index 亞型 1 最高（第 105 行）；亞型 2「long trunks and short branches」（第 107 行）。**循環：** 分群用標準化邊長，trunk 比例是輸入（第 41 行）；亞型 1 腫瘤較大（第 119 行） | `research/literature/papers/T61_liao_nsclc_evolutionary_subtypes_2020/` |
| Matsui 2017 PLoS Comput Biol（phyC） | 全文 | **是（同癌別分群 vs trunk 比例）** | ccRCC 群 1 trunk 占 60%，群 2（平行演化）20%，群 3 10%（第 213 行）；NSCLC「trunk accumulation」vs「balanced accumulation」（第 245 行）。邊長先除以總 SSNV 數（第 105 行）→ 循環；n = 8、11 | `research/literature/papers/T62_matsui_phyc_tree_clustering_2017/` |
| Cross 2018 Nat Ecol Evol（CRA vs CRC） | 全文（作者稿） | **是（同器官、兩種演化模式）** | CRC「palm tree」；分支＋葉÷trunk：CRA 82% vs MSS CRC 50%，p = 0.06（第 47 行）；作者列替代解釋：近期 sweep、空間混合讓 subclonal 看起來 truncal（第 57 行）、MRCA 後時間、ploidy、purity（第 113 行）；有 4 區 down-sampling（第 197 行） | `research/literature/papers/T60_cross_crc_adenoma_carcinoma_2018/` |
| Saito 2018 Nat Commun（早期 vs 晚期 CRC） | 全文 | 部分（driver 層級） | Darwinian 早期病灶 driver 在 branch 25/51 vs neutral 晚期 10/45，p = 0.010（第 35 行）；全部 SNV 的 trunk 比例正文沒報 | `research/literature/papers/T64_saito_crc_darwin_to_neutral_2018/` |
| Zhai 2017 Nat Commun（HCC） | 全文 | 是（並存） | linear＝late diversification、branched＝early diversification，兩種都觀察到（第 109 行）；ITH 用取樣曲線斜率（第 51 行）；n = 9 | `research/literature/papers/T63_zhai_hcc_multiregion_2017/` |
| Davis 2017 BBA Rev Cancer（綜述） | 全文 | 是（定義＋並存） | BE 樹「short trunks and many branches」與「very long trunks and few branches」都有，乳癌、腎癌兩種都見；clone 數受深度與取樣影響（第 33 行）；PE 定義「long root node」（第 45 行）；NE 是 BE 的極端（第 41 行） | `research/literature/papers/T65_davis_navin_evolution_models_review_2017/` |
| Banerjee 2021 iScience（CRC 62 例） | 全文 | 部分（並存、可算） | 59 分支、3 直線；clonal 中位 47%（第 175 行）；8 例沒有 clonal 突變；右結腸 clonal 數多於直腸（第 57 行）→ 解剖位置是混淆 | `research/literature/papers/T66_banerjee_crc_sidedness_multiregion_2021/` |
| Liu 2024 Nat Commun（HCC 235 區） | 全文 | 是（混淆：取樣） | 「blind man and an elephant」：區塊內取樣像 linear／neutral，跨區塊像 branched（第 115 行）；非中性程度在 cohort 內不一（第 97 行） | `research/literature/papers/T67_liu_hcc_phylogeography_2024/` |
| Spain 2023 Cancer Discov（黑色素瘤屍解） | 全文（已建檔） | 部分 | 直線樹 2–3 個 subclone、分支樹 7–13 個（fulltext 第 107 行）；Fig. 2B 的 subclonal÷clonal 只按亞型、化療分組，沒按樹形（第 105 行）；直線 SNV 樹在 SCNA 樹分化（第 113 行） | `research/literature/papers/T04_spain_melanoma_postmortem_2023/` |
| Wang 2020 Nat Commun（早期 LUAD，PMC7695730） | 全文 | 部分（panel） | EM1（無共有 driver）ITH 最高、EM2B（linear）最低，「as expected」（全文 XML 轉文字第 51 行）；只有 panel、每結節 2 個成分、MATH 指標 → 部分是定義 | 未建檔 |
| Gerlinger 2014 Nat Genet（ccRCC 10 例） | 全文 | 否（只有分支） | 10 例全部分支，「linear model inadequately portrays ccRCC evolution」；ITH 隨取樣數增加沒飽和（轉文字第 43、75 行）；沒有類別可比 | 未建檔 |
| Uchi 2016 PLoS Genet（CRC 9 例） | 全文 | 部分（混淆：年齡） | founder 突變數和年齡相關（轉文字第 61 行）→ trunk 長度受年齡影響，和樹形無關 | 未建檔 |
| Lee 2017 Nat Genet（GBM 52 例） | 全文 | 否 | 比的是取樣情境（局部 vs 多灶 vs 復發）的 Nei 距離，不是樹形類別 | 未建檔 |
| Blomain 2025 Cancer Res（UPS 肉瘤，PMC13007602） | 全文 | 否 | 「initial linear evolution followed by subsequent branching」為多數樹形（轉文字第 103 行）；沒按樹形比 truncal | 未建檔 |
| Zhang 2014 Science（肺腺癌 11 例） | 全文 | 否（比的是復發） | 復發 vs 未復發 subclonal 41% vs 24%（轉文字第 27 行）；不是樹形類別 | 未建檔 |
| Ling 2015 PNAS（HCC 單一腫瘤） | 只有摘要 | 不當證據 | 全文 XML 只有摘要；n = 1 | — |
| Jamal-Hanjani 2017 NEJM（TRACERx100） | 拿不到 | 不當證據 | Europe PMC 無 PMCID；資料已併入 TRACERx421 | — |
| 已核對不重查：Dentro 2021、Frankell 2023、Turajlic 2018、Noble 2022 | — | — | 見 `research/literature/surveys/truncal_rate_timing_2026-11-26/*_check.md` | — |

（「轉文字第 N 行」指本線 scratchpad 的 XML 轉純文字檔，未建檔、行號不保證可重現；要引用前應建檔。）

## 可自行計算的資料

| 資料 | 內容（樹形＋clonal／subclonal） | 位置／URL | 授權 | 大小 | 狀態 |
|---|---|---|---|---|---|
| TRACERx421（Frankell 2023） | 401 棵 CONIPHER 樹（edges）、每腫瘤 perc_subclonal、num_subclones、branching_index、num_branches、區域數 | 本機只讀：`/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/`（`derived_tsv/tree_edges.tsv`、`tree_meta.tsv`、`extracted/figurecode/data/20221110_TRACERx421_evolutionary_metrics.tsv`）；來源 https://zenodo.org/records/7822002 | Zenodo open access，記錄頁註明僅限學術、非商業（見本機 README；API 授權欄位空白） | zip 178 MB（已在本機，不重下） | **已用來做下方描述性再分析** |
| TRACERx Renal（Turajlic 2018） | 每腫瘤 evolutionary subtype＋ITH index（driver panel）；沒有每腫瘤 clone 數、沒有全外顯子 | 本機只讀：`/big8_disk/boyu114/benchmark_data/TRACERx_Renal_Turajlic2018/tsv_mmc1/3_S1B.tsv` | PMC 開放存取作者稿 | 小 | 可算「亞型 vs driver ITH」，但作者已報，且是 driver 層級 |
| Banerjee 2021 iScience | Table S2 突變（含 clonal 判定）、Table S4 建樹細節、Data S1 樹圖（PDF） | https://pmc.ncbi.nlm.nih.gov/articles/PMC8254024/ 的 `mmc3.xlsx`、`mmc5.xlsx`、`mmc9.pdf` | CC BY（Cell Press OA；未在頁面核對） | 未知（PMC 對自動請求回挑戰頁，沒繞過） | 未下載；直線只有 3 例，價值低 |
| Liao 2020 Cancer Med | Table S1（樹相似度矩陣／亞型，依圖說推測）、S2、S3 | https://pmc.ncbi.nlm.nih.gov/articles/PMC7774747/ 的 `CAM4-9-9485-s008/9/10.xlsx` | CC BY（Wiley OA；未核對） | 未知 | 未下載（同上）；原始資料就是 TRACERx100，用 TRACERx421 較好 |
| Cross 2018 | Table S6 每腫瘤 trunk／branch／leaf | 作者稿 Supplementary information PDF（`NIHMS78631-supplement-Supplementary_information.pdf`） | 作者稿 | 未知 | 未下載；只有 PDF |
| Zhai 2017 | Supplementary Data 3 每病人突變列表（zip） | `ncomms14565-s4.zip`（Nat Commun） | CC BY | 未知 | 未下載；n = 9 |
| phyC | ccRCC、NSCLC 樹資料 | https://github.com/ymatts/phyC | 未核對 | 小 | 未下載；n = 8、11 |

### TRACERx421 描述性再分析（〔再分析〕，scratchpad，未建 lab_report）

> 主 agent 註（2026-11-30）：這段描述性結果已由 `lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/`（TRACERx＋TCGA，固定規則、分層檢定）取代；以那份為準，scratchpad 檔不保留。

- 規則（看結果前定）：自環 edge（如 `1→1`）視為只有 trunk；所有節點 out-degree ≤ 1 → 直線；trunk 有 ≥2 個子節點且子節點都是葉 → 星狀；其餘 → 分支。subclone 數＝節點數 − 1。truncal 比例 = 1 − perc_subclonal。
- 腳本：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/81a22b86-4622-48a7-921c-f10c6b9c60ca/scratchpad/laneA/scripts/tx_shape.py`；輸出：同目錄 `../tx_shape_out.txt`。scratchpad 可能被清掉；要保留需移到 `tools/`＋`lab_report/`。

| 組 | n | truncal 中位數 | P10–P90 | 範圍 |
|---|---|---|---|---|
| LUAD 只有 trunk | 3 | 1.00 | — | 1.00 |
| LUAD 直線 | 9 | 0.95 | 0.80–0.98 | 0.80–0.98 |
| LUAD 星狀 | 12 | 0.82 | 0.65–0.94 | 0.53–0.97 |
| LUAD 分支 | 204 | 0.60 | 0.22–0.88 | 0.08–0.97 |
| LUSC 直線 | 9 | 0.93 | 0.76–0.98 | 0.76–0.98 |
| LUSC 分支 | 116 | 0.72 | 0.37–0.91 | 0.08–0.97 |
| 全部，1–2 subclone：直線／星狀 | 14／13 | 0.95／0.82 | 0.78–0.98／0.65–0.95 | — |
| 全部，3–5 subclone：直線／分支 | 5／83 | 0.93／0.83 | 0.77–0.97／0.43–0.94 | 0.77–0.97／0.19–0.97 |
| 全部，6–9／10+ subclone：分支 | 124／157 | 0.74／0.53 | — | — |

- **能說明：** 同癌別內 truncal 比例 0.8–0.97 的區間裡，直線、星狀、分支樹都有；分支樹裡有約 1/4–2/5 落在直線樹的範圍（LUAD 60/204、LUSC 50/116 的 truncal ≥ 0.76）。類別間中位數差異大部分和 subclone 數一起變（直線樹只在 ≤5 個 subclone）。
- **不能說明：** 因果；星狀在多區域資料中很少（13 例），而且「星狀」在這裡是拓撲定義，不是中性演化的檢定；樹是 CONIPHER 重建，類別受重建方法與區域數影響；short read、早期肺癌。和 11-28 的偏相關結果一致（控制 subclone 數後 branching_index 偏 ρ 0.06，`lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/`）。

## 成因或混淆（〔推論〕，依上列引句）

| 因素 | 怎麼影響「樹形 ↔ truncal」 | 證據 |
|---|---|---|
| clone 數 | 直線樹定義上 clone 少；clone 越多 subclonal 突變越多 | TRACERx421 再分析；Spain 2023 第 107 行 |
| 分群用了邊長 | 分群輸入含 trunk 比例 → 類別間 trunk 比例必然不同 | Liao 2020 第 41 行；phyC 第 105 行 |
| 取樣區域數與位置 | 同一區塊內取樣像 linear／neutral；區域越多 ITH 越高 | Liu 2024 第 115 行；Gerlinger 2014；Cross 2018 down-sampling |
| 病程期別 | 比較常混了 adenoma vs carcinoma | Cross 2018、Saito 2018 |
| 腫瘤大小、年齡、解剖位置 | 大腫瘤分支多；founder 數隨年齡；右結腸 clonal 多 | Liao 2020 第 119 行；Uchi 2016；Banerjee 2021 第 57 行 |
| 標記解析度 | SNV 直線樹在 SCNA 樹分化 | Spain 2023 第 113 行 |
| sweep 時間、空間混合、purity | 讓 subclonal 看起來 truncal，或讓 trunk 變長 | Cross 2018 第 57、113 行 |

## 對 diplosim（給週會，不是決定）〔推論〕

- 文獻與 TRACERx421 都支持：**truncal 比例和樹形類別有關，但大部分透過 clone 數；同一 truncal 比例下多種樹形都會出現。** 若 diplosim 讓樹形與 truncal 比例各自抽（目前做法），在 truncal 比例 0.8–0.97 的範圍內不違反這些觀測；只有 clone 數也變動時，才需要考慮「直線樹只在 clone 少時出現」。
- 不能把 TRACERx 的類別比例直接當輸入（Q2）：類別受取樣區域數與重建方法影響，且是多區域、short read。

## 搜尋紀錄

- Europe PMC REST（2026-11-30，全部年份）：
  - `"multi-region" AND ("linear evolution" OR "linear tree" OR "linear phylogeny") AND ("branched evolution" OR "branching evolution") AND ("truncal mutations" OR "clonal mutations" OR "trunk")`：21 筆（取 Liao 2020、Wang 2020、UPS 2025、Davis 2017；其餘綜述、方法或已讀）。
  - `(multiregion OR "multi-region") AND ("neutral evolution" OR "punctuated") AND ("proportion of clonal" OR "proportion of truncal" OR "fraction of truncal" OR "fraction of clonal" OR "trunk length")`：15 筆（取 Cross 2018；Frankell 2023、Turajlic 2018 已核對；其餘不相關或模擬）。
  - `(multiregion OR "multi-region") AND ("evolutionary mode" OR "mode of evolution" OR "modes of evolution") AND (truncal OR trunk OR clonal) AND (hepatocellular OR lung OR colorectal OR renal OR glioma OR breast OR esophageal OR gastric OR bladder OR prostate OR pancreatic)`：41 筆（多為綜述；Sun 2017、Noble 2022 已讀）。
  - `(multiregion OR "multi-region") AND ("tree shape" OR "tree topology" OR "phylogenetic tree shape") AND (clonal OR truncal) AND cancer`：51 筆，前 30 筆看標題，沒有新的同癌別類別比較。
  - `(multiregion OR "multi-region") AND ("linear evolution" OR "linear pattern") AND ("branched evolution" OR "branching pattern") AND ("trunk mutations" OR "truncal mutations" OR "ubiquitous mutations") AND (compared OR higher OR lower)`：12 筆（取 Banerjee 2021）。
  - `(multiregion OR "multi-region") AND ("evolutionary pattern" OR "evolutionary patterns") AND ("ubiquitous" OR "trunk") AND ("proportion" OR "percentage")`：61 筆，前 40 筆看標題（取 phyC）。
  - 標題查詢：Cross 2018、Gerlinger 2012／2014、Jamal-Hanjani 2017（無 PMCID）、Ling 2015、Davis 2017、Lee 2017、Zhai 2017、Uchi 2016、Saito 2018、Liu 2024、Zhang 2014、PLANet 2026 Gut（無 PMCID，沒讀）。
- 全文檢索關鍵字（每篇）：linear、branched、neutral、punctuat、truncal、trunk、ubiquitous、proportion of、clonal mutation。
- 沒查：WebSearch、Google Scholar 引用追蹤；Gerlinger 2012 全文只取得沒細讀（2 例，全為分支）；Kim 2015、Noorani、Lopez 2020、Hu 2020（線 1 已讀）、Mullen 2025（線 1 已讀）、Yates 2015（線 1 已讀，本次沒針對樹形重查）、Hessey 2026（線 1 已讀）；各篇 Supplementary 多半沒看（PMC 對自動下載回挑戰頁，沒繞過）。Europe PMC 本日多次 503，部分全文改用 NCBI efetch。
