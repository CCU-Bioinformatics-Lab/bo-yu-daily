# ch_shape 核對表（2026-12-01）

兩章：`shape`「主幹長，樹就比較直嗎？」（9 張圖）、`trunkwhy`「主幹長，是活得久還是突變變快？」（5 張圖）。
「怎麼知道的」用五類：直接比較、單一腫瘤樹、跨病人排序、模型、再分析。〔推論〕是本章自己的推論，圖上已用「推論」或「示意」標出。
論文路徑：`research/literature/papers/<ID>/fulltext.md`（行號是該檔的行）。再分析結果檔在 `lab_report/sim_vs_real/` 下。
全部資料是 short read、panel 單細胞或模型；沒有 long read。

## shape:1 四種模式，各留下什麼主幹

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 直線型：一個主要 clone，中間型少見（虛線節點） | "The resulting LE phylogenetic tree is expected to show a major dominant clone, with only rare intermediates that are persistent from the previous selective sweeps" | T65 fulltext.md:27 | 綜述定義 |
| 直線型主幹被 sweep 拉長 | "A cancer that evolves following a classical model of iterative driver mutations and clonal sweeps throughout its life is expected to have a long trunk of clonal mutations" | T41 fulltext.md:38 | 作者模型推理 |
| 分枝型主幹可短可長（虛線） | "In some tumors, the evolutionary trees have short trunks and many branches … Other trees have very long trunks and few branches … including breast and kidney cancers, as well as lung cancers" | T65:33 | 綜述整理多區域研究 |
| 中性型：很多中間節點、高度分枝；主幹長短沒說（虛線） | "The lineage tree resulting from NE will consist of many intermediate nodes and highly branched structure" | T65:41 | 綜述定義；主幹長度原文沒說 |
| 爆發型：長 root、一或幾個主要 clone | "resulting a long root node and one or a few dominant clones" | T65:45 | 綜述定義 |
| Big Bang：分枝樹自然產生 | "Branched phylogenies naturally follow from the Big Bang model." | T52（E1-03）:71 | 模型＋多腺體資料 |
| trap：晚期大腸癌被稱中性，但 driver 在主幹 | Cross："On the reasonable assumption that positive selection acted on the phylogenetic trunk - the location of almost all tier 1 driver mutations … subclonal selection is absent (neutral dynamics) or weak" | T60:57 | 多區域，單一研究 |

## shape:2 Sweep 把樹枝變成主幹

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 星星數 4／9 → 7／9 | 教學用數字 | — | 示意 |
| sweep 拉長主幹 | "multiple driver mutations are required to transform an older cell, each engendering a clonal sweep and so lengthening the tumour trunk" | T41:45 | 作者模型推理 |
| 多個 clonal driver → clone 少（平均 5 個）、ITH 低 | "These tumors harbored a smaller number of clones (mean = 5, range [1–14]) and had limited ITH" | Turajlic 2018（E1-05），轉引自 `../../truncal_rate_timing_2026-11-26/turajlic2018_noble2022_check.md` §1 | 跨病人排序；driver 層級；clone 由 driver 定義（部分同義反覆） |
| Niida：driver 強 → linear-replacing、clonal 比例大 | "When the value of f is large … driver-branching 0.05 is small, but the clonal mutation proportion is large, which suggests that the linear-replacing process generates a homogeneous tumor" | T40:62 | 模型 |
| Noble：連續 sweep → 近似直線 driver 樹 | "if a population undergoes a succession of non-overlapping clonal sweeps then at most two clones coexist at any time" | Noble 2022（E1-07），轉引自 `turajlic2018_noble2022_check.md` §2 | 模型；driver 樹 |
| trap：全部 SNV 的主幹比例沒被直接量 | 同上核對檔 §3「四篇全文都沒有直接量『全部 SNV 的 truncal 比例 vs 樹形／clone 數』」 | — | 核對結論 |

## shape:3 模型：主幹和樹形由不同的事決定

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 起始前突變全部變主幹 | "A cancer is founded by a single cell that has already acquired a significant mutation burden: these “pre-cancer” mutations will be borne by every cell in the growing tumor" | T45（E1-01）:36 | 模型 |
| δ = 0.72 星狀、δ = 0.99 直線；只畫最早存活的突變 | "When δ = 0.72, the most likely phylogeny including the founding population (type-0) and the first surviving mutations is star-like … when δ = 0.99, the most likely phylogeny is linear" | T80:27 | 模型 |
| 模型沒有 driver | "here we do not consider the effect of new driver mutations … we focus only on the accumulation of neutral mutations" | T80:56 | 模型限制 |
| linear-replacing 與 neutral-branching 同時發生 | "With large md, large mn, and large f … the linear-replacing and neutral-branching processes occur simultaneously." | T40:112 | 模型 |

## shape:4 單細胞：主幹差不多，樹形不同（再分析）

| 元素 | 數字／引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| PD7271：24 歲、MRCA 2.3 歲、主幹比例 0.09、5 年內分岔 0.72 | `mpn_clades.tsv` 第 2 列（age 24, MRCA_age 2.3, time_frac 0.09, frac_coal_within5y 0.72） | `lab_report/sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml/mpn_clades.tsv` | 再分析 |
| PD6634：60.3 歲、MRCA 6.1 歲、0.10、0.03 | 同檔 PD6634 列 | 同上 | 再分析 |
| ρ = 0.28，n = 11 | README 結論 1「ρ = 0.28（n = 11）」 | 同資料夾 README.md | 再分析 |
| 作者描述：PD6634 慢、PD7271 快 | "A clonal burst comprising long emergent branches … implies slow expansion. Examples include … PPM1D-mutated clades in PD6629 and PD6634 … In contrast, a clonal burst of multiple short branches suggests more rapid historical expansion – this is seen for PD7271" | S21:47 | 單一病人樹（作者質性判讀） |
| 12 位、1,013 colony | "whole-genome sequencing of 1013 clonal haematopoietic colonies from 12 patients" | S21 摘要 | — |
| CML 長主幹＋爆發 | "These colonies emerge below a long, vertical branch that only carries one identified driver … The BCR::ABL1-positive clade in six patients has a rapid burst of coalescences" | S22:26 | 單一病人樹 |
| CML 結果檔主幹比例 0.71–0.88 | `cml_trunk.tsv` 7 列的 trunk_frac：0.88, 0.71, 0.82, 0.75, 0.87, 0.79, 0.83 | 同資料夾 `cml_trunk.tsv` | 再分析。README 寫 8 位，但結果檔只有 7 列（缺 PD57332），網站只用 7 |
| 樹的分岔位置、colony 數 | 手畫，只依「MRCA 位置」與「5 年帶內分岔多或少」兩個數字 | — | 示意（圖上已註明） |

## shape:5 有時兩者一起變：Wilms 瘤

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 9–26 個共有突變、private 數百個 | "Hypomutated tumours were characterised by an extremely short trunk of 9–26 shared mutations, followed by private branches hundreds of mutations long" | T41:34 | 單一腫瘤樹（organoid＋LCM），101 個基因組 |
| 突變較多：長主幹＋大 subclone（沒給數字，圖上註明） | "More highly mutated Wilms tumours had far longer trunks and large subclones" | T41:34 | 單一腫瘤樹 |
| 同一因素決定 | "a single particular driver mutation … suffices … a tumour with a comb-like phylogeny will emerge … If, however, multiple driver mutations are required … each engendering a clonal sweep and so lengthening the tumour trunk" | T41:45 | 作者模型推理，無檢定 |
| t-MN：TP53 缺失主幹少、分枝數百 | "fewer clonal mutations were present … the subclonal branches contained hundreds of mutations" | S24:39 | 單一病人樹 |

## shape:6 一大群腫瘤（再分析）

| 元素 | 數字 | 位置 | 怎麼知道 |
|---|---|---|---|
| TCGA N ≥ 3 三段：809／810／810；直線 46／43／48、混合 343／341／204、星狀 420／426／558 | `class_by_truncal_tertile.tsv`「TCGA ALL N>=3」三列 | `lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/` | 再分析 |
| 20 格圖示：1／9／10、1／8／11、1／5／14 | 由上列比例乘 20，最大餘數法四捨五入 | — | 示意換算 |
| 分層檢定 +0.105，p = 0.0005；19 個癌別 | `stratified_tests.tsv` 末列 TCGA POOLED：0.105, 0.000（p 下限 1／2001）；README 結論 2 | 同上 | 再分析 |
| TRACERx 三段各 129，直線 0／4／6 | `class_by_truncal_tertile.tsv`「TRACERx ALL N>=3」 | 同上 | 再分析 |
| LUAD −0.21（p = 0.30）、LUSC +0.07（p = 0.64） | `stratified_tests.tsv` 前兩列：−0.208／0.301、0.070／0.639 | 同上 | 再分析 |
| Tree score 定義來源 | README「Tree score（Raynaud 2018 定義…）」 | T20:58–59 | — |

## shape:7 三個 clone 的樹（再分析）

| 元素 | 數字 | 位置 | 怎麼知道 |
|---|---|---|---|
| TCGA 122／1,125 = 11% | tertile 檔 TCGA ALL N=3：61+33+28 = 122；375×3 = 1,125 | `2026-11-30_truncal_vs_treeshape/` | 再分析 |
| TRACERx 5／18 = 28% | TRACERx ALL N=3：2+1+2；6×3 | 同上 | 再分析 |
| AML 18／19 = 95% | Morita N=3：1+5+12 = 18；2+5+12 = 19 | `2026-11-30_morita2020_truncal_vs_treeshape/class_by_truncal_tertile.tsv` | 再分析 |
| 圖示 1／3／9 格（每格 10%） | 11%→1、28%→3、94.7%→9 | — | 示意換算 |
| AML 123 位、保留 56 棵 | README「123 棵樹 → 保留 56 棵」 | Morita 資料夾 README | 再分析 |
| Dentro 3.11 倍 | "two subclones are 3.11-fold more likely to have sibling than parent-child relationships" | `../../truncal_rate_timing_2026-11-26/dentro2021_check.md` §2（核對檔逐字引全文） | 跨病人（read 對 phasing） |

## shape:8 有的相關是算出來的（再分析＋示意）

| 元素 | 數字／引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 規則：VAF ≥ 0.5 × 最大 VAF | README 方法「truncal = bulk VAF ≥ 0.5 × 最大 VAF 的基因比例」 | Morita 資料夾 README | 再分析定義 |
| 分枝樹上限 2／3 | README「分支樹的兩個 sibling，VAF 總和 ≤ parent，所以至少一個 < 一半最大值，bulk truncal 上限是 2／3」 | 同上 | 〔推論〕算術 |
| 100／80／60、100／60／40 | 教學用數字 | — | 示意 |
| 13%（2／15）、55%（11／20）、91%（19／21） | `class_by_truncal_tertile.tsv` N>=3 三列 | 同上 | 再分析 |
| −0.335，p = 0.001 | `stratified_tests.tsv` | 同上 | 再分析 |

## shape:9 取樣位置

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 區塊內像 linear／neutral，跨區塊像 branched | "we can imagine different mode of tumor evolution can be inferred if we take samples within (linear and neutral evolution) or between different spatial blocks (branched and non-neural evolution)" | T67:115 | 作者想像例子（圖上已說明不是量出的比例） |
| 13 個肝癌、235 個區域 | "235 spatially informed sectors across 13 hepatocellular carcinomas" | T67 摘要 | — |
| 中位數每人 3 個解 | "This dataset exhibits extensive non-uniqueness of solutions (median of 3 solutions per patient). The number of solutions increased when downsampling" | T81:134 | 方法分析（TRACERx 100） |

## trunkwhy:1 速度一路不變時

| 元素 | 原文引句／數字 | 位置 | 怎麼知道 |
|---|---|---|---|
| 3／5 = 6／10 | 教學用數字；「速率抵消」是 `../../truncal_rate_timing_2026-11-26/summary.md` §2 的推導 | — | 〔推論〕算術 |
| ccRCC 每年 87 個、線性 | "there is a statistically significant and linear correlation of mutation burden with age in this cohort, estimated at 87 mutations/year (95% confidence interval [CI]: 80–94; p < 0.001)" | T09（E3-04）:175 | 跨病人相關 |
| 年齡平方項沒改善 | "including a quadratic term for age … Not only did this model fail to significantly improve the correlation" | T09:206 | 跨病人相關 |

## trunkwhy:2 起始前活得越久

本次重新抓 PMC3568331 網頁版，逐字確認下列引句。

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 68%、57%、51%；中位年齡 61、63、69 | "68%, 57%, and 51% of the passenger somatic mutations in the median-age patient with CLL, uterine, or colorectal cancer, respectively, developed before tumor initiation. The median age at diagnosis was 61, 63, and 69 y" | Tomasetti 2013 Results（Fraction…） | 模型＋跨病人回歸 |
| 54 歲起始、61 歲 CLL | "If leukemias take an average of 7 y to reach detection size (14), we can assume that this patient was a 54-y-old when the first driver mutation hit." | Tomasetti Methods（Phase Comparison） | 模型假設 |
| 20 年 → 46.5% | "46.5% of the passenger somatic mutations in the median-age patient would have developed before tumor initiation" | Tomasetti Results | 敏感度分析 |
| 胰臟不自我更新、P = 0.18 | "do not self-renew … no significant correlation (P = 0.18)" | Tomasetti Results／Discussion | 跨病人相關 |
| 676 個腫瘤、whole-exome | 109＋229＋224＋114 = 676 | Tomasetti Results | — |
| 「主幹因此變長」 | 論文沒用 clonal／truncal；模型推導起始前突變「present in each one of the cancer cells」 | `tomasetti2013_check.md` §4 | 〔推論〕 |
| 上排細胞、星星數 | 教學用 | — | 示意 |

## trunkwhy:3 起始後突變變快

PMC7054212 全文 XML 本次重新下載，逐字確認。

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 1–10 倍 | "there appears to be a moderate increase (1–10 times, adding between 20 and 40% of mutations) in cancers" | Gerstung 2020 Results "Chronological time estimates" | 估計（年齡回歸＋6 癌別初發／復發） |
| 5 倍是設定 | "a typical increase of 5× for most cancer types was chosen, with a lower value of 2.5× for brain cancers and a value of 7.5× for ovarian cancer" | Methods "Real-time estimation of WGD and MRCA" | 建模設定 |
| 另一種解釋 | "Early molecular timing is thus caused by a depletion of early CpG>TpG mutations, rather than an inflation of late CpG>TpG mutations." | Extended Data Fig. 9d 圖說 | 作者判讀 |
| 0.69 → 0.31（9／13、9／29） | `truncal_rate_timing_2026-11-26/summary.md` §2 示意計算 | — | 〔推論〕算術，示意 |
| 論文沒把加速連到 clonal 比例 | `gerstung2020_check.md` §E | — | 核對結論 |

## trunkwhy:4 不同時期，不同的突變來源

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| SBS4 0.43（IQR 0.31–0.72）、SBS7 0.16 | "tobacco smoking in lung adenocarcinoma (signature SBS4, median fold change 0.43, IQR 0.31–0.72) … ultraviolet light exposure in melanoma (SBS7; median fold change 0.16, IQR 0.09–0.43)" | Gerstung Results "Timing of mutational signatures" | 跨病人；SBS4 的比較時期原文沒寫明，最可能 early→late clonal（核對檔 §A 推論），圖上寫「早 → 晚」 |
| APOBEC 2.0（IQR 0.8–3.6） | "APOBEC mutagenesis (SBS2 and SBS13) increases in many cancer types from the early to late clonal stages (median fold change 2.0, IQR 0.8–3.6)" | 同上 | 跨病人 |
| MMR 1.8（IQR 1.2–3.0） | "Signatures of defective mismatch repair … increase from clonal to subclonal stages (median fold 1.8, IQR 1.2–3.0)" | 同上 | 跨病人 |
| 相對比例、n = 530 | "Fold changes between relative proportions of early and late clonal mutations … samples (n = 530) with measurable changes" | Fig. 4c 圖說 | — |
| 樹上星星顏色分布 | 教學用 | — | 示意 |

## trunkwhy:5 同一個主幹比例，三種歷史

| 元素 | 原文引句 | 位置 | 怎麼知道 |
|---|---|---|---|
| 6／8 與三種原因的畫法 | 教學用 | — | 示意 |
| 9／11 個樣本 > 500（655–2,652）鉑類 clonal 突變；MRCA 在治療結束時或之後 | "in nine out of eleven t-MN bulk samples … more than 500 (range 655-2652) platinum-induced clonal mutations were detected. This observation indicates that the most common recent ancestor (MCRA) of the t-MN originated at the end or after treatment" | S24:48 | 跨病人＋單一病人樹 |
| 直線／分枝突變量無差異 p = 0.594 | "we do not observe a difference in mutation burden between callable samples reporting linear versus branching read pairs (Figure 4F; Wilcoxon rank sum test, p = 0.594)" | `dentro2021_check.md` §2 | 跨病人 |
| 影響後代的是「有哪些」不是「有幾個」 | `truncal_rate_timing_2026-11-26/summary.md` §6 | — | 〔推論〕，圖上放在「容易誤會」 |
| sweep 拉長主幹（引用 T41） | 見 shape:2 | T41:45 | 作者模型推理 |

## 沒用、刻意排除

- `lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology`（模擬器實驗）：沒用。
- HG008、diplosim、haploclone、週會方案：沒放。
- Werner 2020「腫瘤每分裂突變率高 4–100 倍」、Frankell 2023「LUAD 主幹 SBS4 隨 pack-years 上升」：本次沒能回原文核對，沒放。
- 已在別章的內容只用「圖 {key}」引用：圖 {speed:2}（腫瘤時鐘）、圖 {mtime:7}（CpG>TpG 換年份）、圖 {mtime:8}（Mitchell 腎癌）。
