# PCAWG：truncal（clonal）SNV 比例和偵測到的 subclone 數，控制偵測力、突變量、癌別後還相關嗎？（2026-11-28）

**問題（使用者 2026-11-28）：** 「truncal 比例和 clone 數有關，再幫我更加深入驗證。」

**真值來源：** 沒有真值；PCAWG 單一樣本 consensus 重建（Dentro 2021）的觀測值。讀長：short read WGS（只當參數來源，不能當驗證參考）。輸入：PCAWG open 表。生成程式：`tools/pcawg_truncal_vs_subclones.py`。全部是〔再分析〕，不是作者結論；Dentro 2021、Frankell 2023 都沒做這個比較（`research/literature/surveys/truncal_rate_timing_2026-11-26/dentro2021_check.md`、`frankell2023_check.md`）。

**用到的會議：** 11-25（Q2、Q5）。

## 結論

1. **控制偵測力、突變量、癌別後，相關都還在。** subclone 越多，clonal 比例越低：
   - 全部 1,901 個樣本：0 個 subclone 中位數 1.00 → 1 個 0.75 → 2 個 0.53 → 3+ 個 0.36〔再分析〕。
   - nrpcc 10–20 與 20–40 兩層內都同方向（40+ 只有 11 個樣本，不判讀）。
   - 突變量三分位（低／中／高）內都同方向：1 個 → 3+ 個，0.65→0.29、0.77→0.41、0.79→0.37。
   - 21 個癌別（n ≥ 30）的 Spearman ρ **全部是負的**，19 個 permutation p < 0.05；唯一接近 0 的是 pilocytic astrocytoma（ρ = −0.03）。
2. **不只是「分母變大」的算術。** subclone 越多，**clonal SNV 的絕對數也變少**：中位數 3,609（1 個）→ 2,330（2 個）→ 2,004（3+ 個），subclonal 則 1,139 → 1,842 → 2,415。癌別內 ρ(subclone 數, clonal 數) 21 個裡 20 個為負，13 個 p < 0.05。
3. **但每一組內的範圍都很寬。** 1 個 subclone 的 P10–P90 是 0.46–0.89，2 個是 0.29–0.78，兩組重疊很多。知道 subclone 數，只能粗略推比例。

## 能說明／不能說明

- **能說明：** 在 PCAWG 單一樣本觀測裡，clonal 比例和偵測到的 subclone 數穩定負相關，不是偵測力（nrpcc）、突變量或癌別組成造成的；而且主幹本身（clonal 絕對數）也較小。
- **不能說明：**
  - **因果方向。** 可能的解釋（〔推論〕，無法用這張表分開）：
    - (a) 生物：早期 sweep 讓主幹長、subclone 少（共同原因；Turajlic 2018 driver 層級支持）。
    - (b) 重建解析度：CCF 接近 1 的 ancestral subclone 若被併進 clonal 群，就同時讓「subclone 少」和「clonal 多」；分得開時兩者一起反過來。
    - (c) 遮蔽：clonal 突變很多時 subclone 較難偵測（Dentro 2021 melanoma 那句）。
  - **樹形（直線／分支）。** 這張表只有 subclone 數。
  - **真值。** 這是單一樣本觀測；26% 的 subclonal 看似 clonal（Dentro 2021，5 例前列腺）。
  - 0 個 subclone 組（93 個）的比例依定義是 1，clonal 中位數 28,544 個，多為高突變樣本，不代表真的沒有 subclone。

## 方法（看結果前寫定，沒有調過）

- 輸入：`/big8_disk/boyu114/benchmark_data/PCAWG/icgc25k_open/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt`（共用副本，只讀）。
- 篩選：`is_preferred = TRUE`、`nrpcc ≥ 10`；比例 = clonal ÷（clonal + subclonal）；subclone 分組 0、1、2、3+（`num_subclones`）。
- A：各組比例，總體與 nrpcc [10,20)、[20,40)、[40,∞) 分層。B：總 SNV 數三分位分層。C：各組 clonal、subclonal 絕對數中位數。D、E：癌別內（n ≥ 30）Spearman ρ（subclone 數 vs 比例；vs clonal 數），permutation 2,000 次（seed 1），p 的下限是 1/2001 ≈ 0.0005。
- 指令：
  ```
  python3 -I tools/pcawg_truncal_vs_subclones.py \
    /big8_disk/boyu114/benchmark_data/PCAWG/icgc25k_open/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt \
    lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones
  ```

## 結果檔

- `ratio_by_subclones.tsv`（A、B）、`counts_by_subclones.tsv`（C）、`within_histology_spearman.tsv`（D、E）、`ratio_by_subclones_nrpcc.svg/.png`（圖：A 的中位數；n < 10 的點不畫）。

`counts_by_subclones.tsv`：

```
subclones  n     median_clonal_snvs  median_subclonal_snvs  median_total_snvs
0          93    28544               0                      28544
1          1185  3609                1139                   5145
2          563   2330                1842                   4229
3+         60    2004                2415                   4580
```

![中位數 clonal 比例 vs subclone 數](ratio_by_subclones_nrpcc.png)

**預期與實際：** 預期控制 nrpcc 後相關會變弱（若主要是偵測造成）；實際沒有變弱。預期 clonal 絕對數不變（若純粹是分母效應）；實際也跟著變少。

## 對 diplosim 的意義（給週會，不是決定）〔推論〕

- diplosim 的 clone 數固定 3，比例在範圍內抽時，等於忽略了「比例低的腫瘤常有較多 subclone」。若之後讓 clone 數也變動，可考慮依真實資料讓兩者相關（例如依 subclone 數取不同比例範圍：1 個 0.46–0.89、2 個 0.29–0.78）。但這是觀測值的相關，成因分不出生物與重建解析度，直接當生成規則有過度配合風險（Q2）。

## 文獻搜尋：有沒有人做過同樣的比較（2026-11-28）

**結論：** 在下列來源與關鍵字內，沒找到直接報告「clonal（truncal）比例 vs subclone 數」相關的研究；本實驗的結果仍是〔再分析〕。

- 讀全文：Dentro 2021、Gerstung 2020、Frankell 2023、Turajlic 2018、Noble 2022（`research/literature/surveys/truncal_rate_timing_2026-11-26/` 的 check 檔）。
- Dentro 博士論文第 7 章（ftp.sanger.ac.uk/pub/resources/theses/sd11/chapter_7.pdf，pdftotext 全文）：搜尋摘要說它「依 subclone 數列 subclonal 比例」，實際上「0、1、2、3+」只是 Fig. 7.1 各癌別 subclone 數分布的圖例；沒有 subclone 數 vs 比例的比較。
- CliPP 預印本（bioRxiv 10.1101/2024.07.03.601939v2，TCGA 7,827 個腫瘤）：研究 subclonal mutation load 和預後；全文 HTML 用 number of subclones、clonal fraction 等關鍵字找，沒有這個比較。
- WebSearch（extended，4 組關鍵字：PCAWG clonal fraction vs number of subclones；clonal proportion vs number of subclones multi-region；"number of subclones" "subclonal fraction" correlation；truncal proportion negatively correlated with number of clones）：沒找到；只看到搜尋摘要，未逐篇讀全文。
- 未查：PCAWG 23 篇系列論文逐篇（Nature collection 頁）、Google Scholar 引用追蹤。
