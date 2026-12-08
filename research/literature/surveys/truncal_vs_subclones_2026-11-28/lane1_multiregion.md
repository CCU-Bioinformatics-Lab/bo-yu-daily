# 線 1／4：多區域定序 cohort — truncal（clonal）SNV 比例 vs subclone 數（2026-11-28）

**結論**
1. 讀了 17 篇全文（另 1 篇只有摘要）。**沒有一篇直接量「全部 SNV 的 truncal 比例 vs subclone 數」**。PCAWG 再分析（`lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/`）仍是〔再分析〕，沒有前人同樣的比較可對照。
2. 最接近的直接量測：**取樣區域越多，偵測到的 subclone 越多**（Hessey 2026，R = 0.6）；**轉移灶經瓶頸後 clonal 比例 0.87 vs 原發 0.32**（Turajlic 2018 Cell，driver panel）；**monoclonal 播種的轉移灶私有 clonal SNV 較多**（Hu 2020）；**直線樹 2–3 個 subclone、分支樹 7–13 個**（Spain 2023，n = 14，描述性）。
3. 成因的證據分三類，都只是機制或相關，**沒有一篇給因果**：(a) 生物：瓶頸／sweep 讓主幹長、clone 少（Turajlic、Hu、Sun、Sottoriva、Yates；Yates 明說因果方向不清楚）；(b) 取樣與偵測力：區域數、深度影響 clone 數與 clonal 判定（Hessey、Murugaesu、McGranahan、Mullen、Sun）；(c) 計算本身：同一 MRCA 時間下，分支越多，trunk 占比越低（Mitchell 2018 方法段的 2 分支例子）。
4. 樹形：直線 vs 分支和 clone 數同時出現（Spain），但直線 SNV 樹在 SCNA 樹上會分化，「直線」部分取決於重建標記（解析度）。

**用到的會議：** 11-25（Q2、Q5）。全部資料是 short read，只當背景與參數依據，不能當驗證參考。

## 論文表

| 論文 | 讀取層級 | 相關？ | 一句重點＋引句位置 | 知識庫路徑 |
|---|---|---|---|---|
| Hessey 2026 Nature（TRACERx 轉移） | 全文 | 是（取樣） | 每個轉移灶 subclone 數隨取樣區域數增加，Pearson R = 0.6；單區域會低估（fulltext 第 307 行、Ext Data Fig. 1a 圖說第 640 行） | `research/literature/papers/T01_hessey_tracerx_met_2026/` |
| Turajlic 2018 Cell（TRACERx Renal 轉移） | 全文 | 是（瓶頸，driver 層級） | 轉移灶 clonal 比例 0.87 vs 原發 0.32，已校正區域數（第 103、364 行） | `research/literature/papers/T02_turajlic_tracerx_renal_met_2018/` |
| Hu 2020 Nat Genet（P/M 配對） | 全文 | 是（瓶頸，SNV 層級） | monoclonal 播種 → 私有 clonal SSNV 多、共享 subclonal 少；模擬驗證；深度不足會漏 polyclonal（第 41、43、69 行） | `research/literature/papers/T03_hu_curtis_pm_clonality_2020/` |
| Spain 2023 Cancer Discov（黑色素瘤屍解） | 全文 | 是（樹形） | 直線樹 2–3 個 subclone、分支樹 7–13 個；直線 SNV 樹在 SCNA 樹上分化（第 107、113 行） | `research/literature/papers/T04_spain_melanoma_postmortem_2023/` |
| Sun 2017 Nat Genet | 全文 | 是（機制、取樣） | 選擇強但沒完成 sweep → 區域間分歧大；多取區域比加深單樣本更有用（第 54、96 行） | `research/literature/papers/T05_sun_between_region_divergence_2017/` |
| Sottoriva 2015 Nat Genet（Big Bang） | 全文（作者稿） | 是（樹形機制） | 轉化後 sweep 極少 → 分支／星狀樹（第 81、86、90 行） | `research/literature/papers/T06_sottoriva_big_bang_2015/` |
| Yates 2015 Nat Med（乳癌） | 全文 | 是（機制，因果不明） | TNBC 腫瘤越大 ITH 越高；作者：因果方向不清楚，可能大腫瘤難完成 sweep；cluster 門檻 ≥150 個或 ≥2%（第 77、114、264 行） | `research/literature/papers/T07_yates_breast_multiregion_2015/` |
| Murugaesu 2015 Cancer Discov（食道腺癌） | 全文 | 是（取樣） | 單區域造成 illusion of clonality；中位數 55.63% 突變是異質的（第 36、45 行） | `research/literature/papers/T08_murugaesu_eac_multiregion_2015/` |
| Mitchell 2018 Cell（TRACERx Renal timing） | 全文 | 是（計算機制） | 2 個 subclone、50% 時分歧 → trunk 只占 1/3；truncal 比例同時反映 MRCA 時間與樹形（第 391、208、210 行） | `research/literature/papers/T09_mitchell_tracerx_renal_timing_2018/` |
| Mullen 2025 Cancer Discov（胰臟癌） | 全文 | 部分（取樣） | polyclonal 病人轉移樣本數較多（P = 0.00096）；truncal density 和樣本數、driver 數無關；clone 用 CNA 定義（第 93、102、112 行） | `research/literature/papers/T10_mullen_pdac_forest_2025/` |
| McGranahan 2015 STM（TCGA 單樣本） | 全文 | 部分（偵測力） | 深度 70× 時 VAF 0.05 偵測率 0.69 → 少算 subclonal；illusion of clonality（第 43、47、125 行） | `research/literature/papers/T11_mcgranahan_clonal_status_2015/` |
| Martínez-Ruiz 2023 Nature（TRACERx 轉錄體） | 全文 | 否 | 關鍵字 number of clones、truncal、sweep、ITH：主題是轉錄 ITH（I-TED）、ASE，沒有 SNV 比例 vs clone 數 | — |
| Al Bakir 2023 Nature（TRACERx 轉移） | 全文 | 否 | 同上關鍵字：談 metastatic divergence 相對「last clonal sweep」的時間，沒有比例 vs clone 數或樹形相關 | — |
| Gundem 2015 Nature（前列腺轉移） | 全文 | 否 | 同上關鍵字：只有每個樣本 trunk／branch／leaf 比例圖（Fig. 4a 圖說），沒有和 clone 數比 | — |
| Ling 2015 PNAS（肝癌） | 只讀摘要（全文 XML 只有摘要） | 不當證據 | 拿不到全文 | — |
| Jamal-Hanjani 2017 NEJM（TRACERx 100） | 拿不到（Europe PMC 無 PMCID） | 不當證據 | 沒讀 | — |
| Espiritu 2018 Cell（前列腺） | 拿不到（Europe PMC 無 PMCID） | 不當證據 | 沒讀 | — |

（另外讀過全文但已在背景檔處理的不再列：Turajlic 2018 Cell 演化亞型篇、Frankell 2023、Dentro 2021 等。）

## 對研究問題的整理〔推論〕

- **方向：** 所有有方向的證據都和 PCAWG 再分析一致：瓶頸／sweep 多 → clonal 比例高、clone 少；取樣多、深度高 → clone 多、clonal 比例低。
- **因果還是相關：** 生物（瓶頸）有原發 vs 轉移的對照與模擬支持（Turajlic、Hu），但都是 driver 層級或轉移情境；原發灶內 SNV 層級的因果沒有直接證據。取樣效應有直接量測（Hessey）。計算效應是定義必然（Mitchell）。三者在單一 bulk 觀測上分不開。
- **對 diplosim（給週會，不是決定）：** 若讓 clone 數和 truncal 比例相關，依據只能寫「觀測相關，成因混合生物、取樣、計算」；Hessey 的結果表示單一 bulk 的 clone 數是下限，直接拿觀測 clone 數當輸入有 Q2 的過度配合風險。

## 找過但沒找到的

- Europe PMC REST（2026-11-28，全部年份）：
  - `(ABSTRACT:"multi-region" OR ABSTRACT:multiregion) AND (ABSTRACT:"number of subclones" OR ABSTRACT:"number of clones") AND (ABSTRACT:truncal OR ABSTRACT:clonal)`：0 筆。
  - `multiregion sequencing "number of subclones" truncal`：7 筆（取 Mullen 2025、Sun 2017、Murugaesu 2015；其餘為綜述或方法）。
  - `"multi-region" "truncal mutations" "number of subclones"`：9 筆（取 Spain 2023；其餘為方法、綜述、單細胞）。
  - `"proportion of truncal mutations" correlated`：3 筆，不相關（膠質瘤 MRI、早期肺腺癌、MSI 大腸癌）。
  - `"branching index" tumor phylogeny`：4 筆，都是病原體系統發生，不相關。
  - `"multi-region" AND ("number of subclones" OR "number of clones") AND ("proportion of clonal mutations" OR "fraction of clonal mutations" OR "truncal mutation burden" OR "percentage of truncal")`：2 筆（Hessey 2026 讀；Dentro 2021 已讀過）。
  - `"multiregion" AND "linear evolution" AND "branched evolution" AND "truncal" AND (correlat*)`：8 筆，多為綜述，沒有新的原始研究。
- 沒查：WebSearch（本線只用 Europe PMC）、Google Scholar 引用追蹤、各篇 Supplementary 表格、TRACERx 其他篇（Watkins 2020、Grigoriadis 2024 CONIPHER、Abbosh 2017）。
