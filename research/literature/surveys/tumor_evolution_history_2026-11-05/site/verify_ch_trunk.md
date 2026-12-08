# 「主幹有多長」（ch_trunk）逐圖核對（2026-12-01）

核對方式：每個數字回到論文全文（`research/literature/papers/<ID>_*/fulltext.md`、`../fulltext_cache/E*.txt`）用 grep 找原句，或回到 `lab_report/` 的實際輸出檔。引句是英文原文節錄。
「怎麼知道的」分類：直接比較、單一腫瘤樹、跨病人統計、模型、再分析（本 repo 自己算）。
不含 HG008、不含本 repo 模擬器。全部 short read，除非標 long read。

## 圖 1　truncal 比例：樹幹上的星占多少

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| 6／10、2／10 兩棵樹 | 教學示意，圖上標「數字是示意」 | 示意 |
| 主幹比例受 MRCA 時間與分枝影響；兩個 subclone 在 50% 分開 → 主幹 1/3 | T09 Mitchell 2018（Results，timing 段）："...diverged at 50% of molecular time, with the two subclonal lineages accumulating mutations equally and at the same rate as before the most recent common ancestor (MRCA). Then, two thirds of the mutations will be subclonal (one third for each lineage) and one third will arise on the trunk of the phylogenetic tree." | 算術例子（作者） |

## 圖 2　三種量法，三種 truncal

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| 多區域 truncal 定義、「某區 clonal 不一定 truncal」 | E3-11 Frankell 2023："Note that truncal mutations are defined as clonal mutations in every tumour region, but mutations that are clonal in a particular tumour region are not necessarily trun[cal]" | 定義 |
| 單一樣本 subclonal 定義 | E2-04 Gerstung 2020："we identify subclonal mutations, which are present in only a subset of cells and have occurred after the most recent common ancestor (MRCA) of all cancer cells in the tumour sample" | 定義 |
| 單細胞：每顆細胞都有 → 在樹幹 | S02 定義："We denote a variant as clonal, subclonal, or private, if they were placed at the trunk, internal branch, or terminal branch of the tree" | 定義 |
| 細胞圖、星的顏色 | 示意 | 示意 |

## 圖 3　多區域研究：主幹長短依癌別不同

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| 肺癌 383 人，中位數 0.69，IQR 0.49–0.83，最小 0.05、最大 1.00 | CONIPHER-SIM `data/TRACERx_data.tsv`（commit facd2d7）`%MutTruncal`，每位病人取一值，2026-12-01 重算：n = 383、median 0.69、quartiles [0.49, 0.69, 0.83]、min 0.05、max 1.0。表是 TRACERx421 真實病人摘要（見 `research/literature/surveys/truncal_fraction_2026-11-21/summary.md` 補查節；E3-11 Methods："sampled from the empirical distributions of the TRACERx 421 cohort"） | 再分析 |
| CONIPHER 模擬預設 0.5、沒寫理由 | CONIPHER-SIM `src/simulate.py:20` `prop_truncal_snvs=0.5`；README、論文沒寫理由（`truncal_fraction_2026-11-21/summary.md` 結論 1，主 agent 核對過 commit 歷史） | 程式 |
| 食道腺癌 8 人，non-silent 中位數 55.63% 異質（12.6%–69.4%）→ 每區都有約 44% | T08 Murugaesu 2015："8 patients with operable EACs"；"All tumors demonstrated spatial and temporal heterogeneity with a median of 55.63% of non-silent mutations being heterogeneous (range 12.6% to 69.4%)"。44% = 100% − 55.63%，是由中位數換算的近似值（異質的中位數換成共有的中位數，數學上成立，因為兩者相加為 100%） | 跨病人統計＋換算 |
| 腎癌轉移 0.87 vs 原發 0.32，driver 事件 | T02 Turajlic 2018："Consistent with evolutionary bottlenecking, metastases were significantly more homogeneous (proportion of clonal variants = 0.87) compared to primary tumors (proportion of clonal variants = 0.32, p = 3.6 × 10−13, adjusted for the varying number of profiled regions)"。T02 summary：比例是 driver panel 事件（突變＋SCNA），不是全部 SNV | 跨病人統計 |
| 四列單位不同 | 同上各列 | — |

## 圖 4　泛癌單樣本：38 種癌的 clonal 比例

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| 11 個癌別與全部的 n、P10、中位數、P90 | `lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/truncal_by_histology_nrpcc10.tsv`（逐列抄入 `ch_trunk.py` 的 `PCAWG`）：如 CNS-PiloAstro 67 0.288 0.431 0.595；Skin-Melanoma 79 0.661 0.941 1.000；ALL 1901 0.370 0.689 0.898 | 再分析（open 表，未校正值） |
| 再分析和作者對不上（肺鱗癌 16.3% vs 6.1%） | 同資料夾 README「作者怎麼算」節 | 再分析 |
| 作者平均 ± SD | E1-10 Dentro 2021："Squamous cell carcinomas typically show low fractions of subclonal SNVs (head and neck, 9.7% ± 11.9%; lung, 6.1% ± 6.7%; cervix, 20.6% ± 19.6%; mean ± standard deviation), whereas chromophobe renal cell carcinomas (45.2% ± 22.7%), pancreatic neuroendocrine tumors (46% ± 24.7%), and pilocytic astrocytomas (61.3% ± 14.8%)"；"after correction for missed SNVs" | 跨病人統計 |
| 突變量等解釋不了差異 | E1-10："...frequency of WGD per cancer type, and our nrpcc power measure showed that none of these metrics explain this wide variation" | 跨癌別統計 |
| TCGA 多數癌別 clonal 30%–60% | T20 Raynaud 2018（第 79 行）："Tumor types in our human dataset exhibited a variable average number of clonal mutations, with most of them ranging between 30 to 60% of their total number of mutations" | 跨病人統計 |

## 圖 5　分母不同，比例差很多

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| 樹與 3÷29、3÷8、3÷5 | 示意（3 樹幹、2 中間分枝各 1、6 顆細胞各 4 private） | 示意 |
| 小鼠黑色素瘤 long read：全樹 7.89%、每株平均 62.23% | S02（Results，TreeHarmonizer 節）："Of all placed SNVs, 7.89, 8.38 and 83.73% were clonal, subclonal and private, respectively. Within individual sublines, on average 62.23, 8.69 and 29.08% of SNVs were clonal, subclonal and private"。B2905 小鼠細胞株、23 株單細胞衍生 sublines、ONT | 單一腫瘤樹（long read） |
| Burkitt：bulk 抓到 98.4%／74.4%／0.5%；樹幹占全樹約 6%、占 bulk 看得到約 70% | S23（Results，convergent evolution 節）："98.4% (5447/5538) of all truncal mutations ... were detected in bulk sequencing. In contrast, 74.4% (1916/2576) of all intermediate mutations ... Finally, 0.5% (460/86714) of all private branch mutations"。5538 ÷ (5538+2576+86714) = 0.058；5447 ÷ (5447+1916+460) = 0.696（S23 summary 的再分析，本檔重算相同） | 單細胞樹＋再分析 |
| 6 位兒童、250 顆細胞（含正常 B 細胞） | S23 fulltext："250 paired normal and malignant B-cells from ..."、"250 high-quality single-cell genomes"；分組 n = 6 位病人 | 論文 |
| mCRC tumoroid 平均 56.0% | T42："On average, 56.0% of somatic base substitutions detected in a specimen were shared across all tumor samples in a patient (located in the trunk of the phylogenies)" | 單細胞衍生樹 |
| 人類 long read 沒有逐腫瘤 truncal 比例 | `research/literature/surveys/truncal_vs_subclones_longread_2026-11-30/laneD_longread.md`：在 Europe PMC 10 組查詢與 WebSearch 8 組（2026-11-30）內沒找到；ROCIT（L01）6 個腫瘤正文沒報 | 搜尋紀錄（L5 寫法） |

## 圖 6　只看一塊，樹幹會被高估

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| 示意腫瘤與兩棵樹 | 示意 | 示意 |
| PCAWG 5 個前列腺：漏 44%、26% subclonal 看似 clonal | E1-10："Analysis of five distinct multi-region sequenced primary prostate tumors in PCAWG suggests that, on average, in our single-sample analysis, 44% of variants are missed, and 26% of subclonal mutations [appear to be clonal]" | 直接比較（同腫瘤多區域） |
| 單一區域 clonal SNV 66.6% ± 29.8% 仍 clonal | T23 Liu 2020："the majority of single-region clonal SNVs were truly clonal in multi-region reconstruction (66.6 ± 29.8%, mean ± SD)" | 直接比較 |
| 食道腺癌：除 1 個腫瘤外都有 driver illusion of clonality | T08："We found evidence for at least one driver mutation (category 1-3) exhibiting an illusion of clonality in all but one tumor (EAC009)"；"Such mutations appear clonally dominant within one tumor region, but are not detectable in other tumor regions" | 直接比較 |
| 取樣越多塊，subclone 越多（R = 0.6） | T01 Hessey 2026："The number of subclones detected per metastasis increased with the number of metastasis regions sampled (Pearson's R: 0.6, P = 7.64 × 10−27 ...)" | 跨病灶統計 |
| 名詞 illusion of clonality | T24 Tarabichi 2021："Single-sample sequencing, even at high depth, can underestimate the number of subclones, and subclonal populations or mutations can appear clonal (Figure 2). This is called the illusion of clonality" | 綜述定義 |

## 圖 7　測得淺，看起來更 clonal

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| depth 10／40、10% 細胞、5% read | 示意 | 示意 |
| depth 70：VAF 0.1 → 0.98，VAF 0.05 → 0.69 | T11 McGranahan 2015："At a sequencing depth of 70, the probability of detecting mutations at a variant allele frequency (VAF) of 0.1 is estimated to be 0.98; however, the probability is reduced to 0.69 when attempting to detect a variant with a VAF of 0.05" | 模型估計 |
| PCAWG 100% 比例：全部 23.3%、nrpcc ≥ 10 時 4.9% | `2026-11-27_pcawg_truncal_by_histology/truncal_by_histology_all.tsv` ALL 列 frac_eq_1 = 0.233（n = 2,658）；`..._nrpcc10.tsv` ALL 列 0.049（n = 1,901） | 再分析 |
| nrpcc ≥ 10 ≈ 二倍體、purity 50% 的 40× | 同資料夾 README 方法節；E1-10 用 nrpcc ≥ 10 排除 "tumors that would appear completely clonal simply because of a lack of power" | 論文門檻 |

## 圖 8　subclone 越多，主幹比例越低

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| PCAWG 1／2／3+ 個 subclone：75%／53%／36%，n = 1,185／563／60；P10–P90 0.46–0.89、0.29–0.78 | `2026-11-28_pcawg_truncal_vs_subclones/ratio_by_subclones.tsv`：A all 1 1185 0.748 0.464 0.890；2 563 0.533 0.287 0.775；3+ 60 0.359 0.205 0.640 | 再分析 |
| 控制偵測力、突變量、癌別後仍在 | 同資料夾 README 結論 1（nrpcc 分層、突變量三分位、21 個癌別 ρ 全負） | 再分析 |
| TCGA 5,056 個：2 個 clone 0.749、3 個 0.520、5+ 0.116；ρ −0.57；clone 數含根 | `2026-11-28_tcga_raynaud_truncal_vs_subclones/clonal_by_clones.tsv` all 列；README 結論 1、方法節（"clonal mutations are grouped in the root"） | 再分析 |
| TRACERx 401 個：0–2 個 0.939、15+ 0.500；ρ −0.571，控制區域數 −0.555 | `2026-11-28_tracerx_truncal_vs_subclones/truncal_by_subclones.tsv`、`spearman.tsv` | 再分析 |
| Miles 111 樣本 ρ −0.45 | `2026-11-28_miles2020_sc_truncal_vs_clones/README.md` spearman 表（truncal vs K，n = 111，ρ −0.45） | 再分析（單細胞 panel，只有 driver） |
| 原作者沒做這個比較 | `truncal_vs_subclones_2026-11-28/summary.md` 結論 2；Dentro 2021 核對 `truncal_rate_timing_2026-11-26/dentro2021_check.md` | 搜尋紀錄 |

## 圖 9　這個關係從哪裡來：三種可能

| 元素 | 來源與原文 | 怎麼知道的 |
|---|---|---|
| 三個面板的圖、4÷6、4÷8、CCF 點 | 示意 | 示意 |
| 模型：driver 強 → clonal 比例大、單一 | T40 Niida 2020（Results，sensitivity analysis）："When the value of f is large (e.g., f = 10^0.9), driver-branching 0.05 is small, but the clonal mutation proportion is large, which suggests that the linear-replacing process generates a homogeneous tumor" | 模型 |
| 腎癌轉移 0.87 vs 原發 0.32 | 見圖 3 | 跨病人統計 |
| TRACERx clonal 絕對數 ρ +0.13 | `2026-11-28_tracerx_truncal_vs_subclones/spearman.tsv`：all nsub clonal_n - 401 0.132；subclonal_n 偏 ρ 0.801 | 再分析 |
| Liu 2020 同腫瘤換 pipeline ρ −0.80，277／277 | `2026-11-28_liu2020_truncal_vs_subclones/within_sample.tsv`：all_pipelines frac 10 278 4664 −0.799 0.0005 277/277；293 個腫瘤、20 條 pipeline（README） | 再分析 |
| 「分不開」 | `truncal_vs_subclones_2026-11-28/summary.md`「不能說」 | 推論 |

## 原文沒有細節、所以沒畫或另標的

- 各研究的實際樹形：圖 3、圖 8 的分枝數和角度是示意，只有主幹長度代表數字。
- 食道腺癌的 44% 是換算值，原文報的是異質比例。
- PCAWG 再分析和 Dentro 2021 的數字對不上，原因未解（篩選規則或定義不同），所以圖 4 只標再分析，作者數字放在摺疊欄。
- Burkitt 的 250 顆細胞包含正常 B 細胞，圖說已註明。
