# TRACERx421：truncal 突變比例和 subclone 數，控制取樣區域數、purity、TMB 後還相關嗎？（2026-11-28）

**問題：** PCAWG 看到「clonal 比例和 subclone 數負相關，clonal 絕對數也變少」（`../2026-11-28_pcawg_truncal_vs_subclones/`）。換一個資料集，同樣的關係在不在？能不能拆開成因？

**真值來源：** 沒有真值；TRACERx421 多區域 CONIPHER 重建（Frankell 2023）的觀測值。讀長：**short read WES，多區域**（每個腫瘤 2–11 區，只當參數來源，不能當驗證參考）。輸入：Zenodo 7822002 公開處理後表格（本機共用副本，只讀）。生成程式：`tools/tracerx_truncal_vs_subclones.py`。全部是〔再分析〕，不是作者結論；Frankell 2023 沒做這個比較（`research/literature/surveys/truncal_rate_timing_2026-11-26/frankell2023_check.md`）。

**用到的會議：** 11-25（Q2、Q5）。

## 結論

1. **負相關重現。** 401 個腫瘤，ρ(subclone 數, truncal 比例) = −0.57（permutation p = 0.0005）。中位數：0–2 個 subclone 0.94 → 3–5 個 0.84 → 6–9 個 0.75 → 10–14 個 0.61 → 15+ 個 0.50〔再分析〕。LUAD ρ = −0.54，LUSC ρ = −0.71。
2. **不是取樣區域數造成的。** 區域數和 subclone 數強相關（ρ = 0.72），但：
   - 每個區域數層（2、3、4、5+ 區）內 ρ = −0.49、−0.73、−0.46、−0.56，全部 p = 0.0005。
   - 偏 Spearman 控制區域數 ρ = −0.56；再控制 purity、TMB ρ = −0.68。
   - `*_bootstrapped` 欄（看起來是抽 2 區的平均，見方法）ρ = −0.54。
   - purity、TMB 三分位內 ρ 介於 −0.51 和 −0.71。
3. **和 PCAWG 不同：truncal 絕對數沒有變少。** ρ(subclone 數, clonal 突變數) = +0.13（控制區域數、purity 後 +0.21）；LUSC ≈ 0。subclonal 突變數則強烈增加（偏 ρ = +0.80）。也就是在 TRACERx，比例下降幾乎全部來自 subclonal 突變變多，主幹沒有變短。
4. **樹形（分支程度）和 truncal 比例在控制 subclone 數後幾乎無關。** branching_index 偏 ρ = 0.06（p = 0.25），num_branches 偏 ρ = −0.09（p = 0.06）；只有 LUSC 的 num_branches 偏 ρ = −0.25（p = 0.004）。polyclonal 欄 396／401 是 TRUE，沒有比較價值。
5. **clonal driver 多 → truncal 比例高、subclone 少（控制 TMB、區域數後）。** ρ(clonal driver 數, truncal 比例) 偏 = +0.44；ρ(clonal driver 數, subclone 數) 偏 = −0.25。方向符合 driver 層級的 sweep 假說，但 clonal driver 本身是 clonal 突變的一部分，有部分循環（見「不能說明」）。

## 能拆開哪些成因（〔推論〕）

| 成因 | TRACERx 的證據 | 判斷 |
|---|---|---|
| 取樣區域數（多區域取越多，subclone 越多、truncal 越少） | 區域數層內、抽 2 區版本、偏相關都還在 | **排除為主因** |
| purity、突變量 | 三分位內、偏相關都還在 | **排除為主因** |
| 遮蔽（clonal 多時 subclone 難偵測） | 預期 clonal 數和 subclone 數負相關；實際為正或 0 | **不支持** |
| 生物 sweep：主幹長 → subclone 少 | 突變層級不支持（clonal 數不隨 subclone 數變少）；driver 層級支持（clonal driver 多 → subclone 少） | **只在 driver 層級支持** |
| 定義／重建：每個 subclone 都要有自己的突變群，subclone 越多，subclonal 突變一定越多 | subclonal 數偏 ρ = +0.80，比例下降幾乎全由分子增加造成 | **最能解釋 TRACERx 的模式**；這是部分算術必然，不是生物發現 |

## 能說明／不能說明

- **能說明：** 在 TRACERx 多區域資料，truncal 比例和 subclone 數負相關，取樣區域數、purity、TMB 解釋不了；主因是 subclonal 突變增加，不是主幹變短。PCAWG 看到的「clonal 絕對數變少」在 TRACERx 沒有重現。
- **不能說明：**
  - **因果。** 「更多 subclone ↔ 更多 subclonal 突變」大部分是定義造成的；這張表無法分開「真的有更多 subclone」和「重建切得更細」。
  - **single-sample 的情形。** TRACERx 的 truncal＝所有取樣區域共有（取樣細胞的 MRCA），PCAWG 的 clonal＝單一樣本內 CCF ≈ 1。多區域會把單一樣本看起來 clonal 的突變判成 subclonal，兩者的比例不能直接比。diplosim 只模擬一個 bulk sample，TRACERx 的數字只能當參考範圍。
  - **driver 層級的循環。** clonal driver 數會隨 clonal 突變數增加；控制了 TMB，但沒控制 clonal 突變數本身（控制它就等於控制結果變數的一部分）。
  - **branching_index 的定義** 作者全文沒寫清楚（Europe PMC 全文用 bootstrap、branching index 找，沒找到 Methods 定義），只照欄位名使用。
  - 肺癌、早期、未治療；只有一個癌別系統。

## 方法（看結果前寫定）

- 輸入：
  - `/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/extracted/figurecode/data/20221110_TRACERx421_evolutionary_metrics.tsv`（432 列）
  - 同目錄 `../../derived_tsv/`：`tumour_histology.tsv`（histology_3）、`cluster_ccf_region.tsv`（每腫瘤的區域數＝不同 region 數）、`mutation_table.tsv`（driver）。
- 納入：perc_subclonal、num_subclones 都有值（＝有樹）：401 個（LUAD 228、LUSC 128、其他 45）。
- 欄位核對（看結果前）：perc_subclonal 是 0–1 比例（CRUK0005 0.806，對 PyClone S／(C+S) = 0.839，接近；差異應來自突變子集）。clonal_tmb 等於 mutation_table 裡 PyCloneClonal_SC = C 的數目（12 個腫瘤逐一相符）。`*_bootstrapped`：144 個 2 區腫瘤全部和原值相同，3 區以上 256／257 個不同且常為小數 → 讀成「抽 2 區的平均」〔推論，作者沒寫〕。
- truncal 比例 = 1 − perc_subclonal。subclone 分組 0–2、3–5、6–9、10–14、15+；區域分組 2、3、4、5+。
- A：分組中位數、P10–P90；Spearman ρ，permutation 2,000 次（seed 1），p 下限 1/2001 ≈ 0.0005。
- B：區域數層內 ρ；purity、TMB 三分位內 ρ；偏 Spearman（rank 對控制變數的 rank 做線性回歸取殘差，再算相關，殘差 permutation）控制 regions、regions+purity+TMB；bootstrapped 版本；ρ(subclone 數, clonal 數／subclonal 數)。
- C：subclone 分組內 ρ(branching_index 或 num_branches, truncal)；偏 Spearman 控制 subclone 數＋區域數；polyclonal 只計數。
- D：**偏離原計畫一處**：metrics 表的 num_clonal_drivers、num_subclonal_drivers 在 401 個腫瘤全部是 0（欄位不可用），改由 `mutation_table.tsv` 的 DriverMut = TRUE 且 PyCloneClonal_SC = C／S 計數。ρ 原始與偏（控制 TMB＋區域數）。
- E：A、B 偏相關、C、D 在 LUAD、LUSC 分開算。
- 指令：
  ```
  T=/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002
  python3 -I tools/tracerx_truncal_vs_subclones.py \
    $T/extracted/figurecode/data/20221110_TRACERx421_evolutionary_metrics.tsv $T/derived_tsv \
    lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones
  ```

## 結果檔

- `truncal_by_subclones.tsv`（A，總體、區域層、LUAD、LUSC；含 clonal／subclonal 數中位數）
- `spearman.tsv`（A–E 的 ρ 與偏 ρ）、`spearman_strata.tsv`（區域、purity、TMB 層內）、`shape_within_subclone_bins.tsv`（C）、`by_clonal_drivers.tsv`（D）
- `truncal_by_subclones_regions.svg/.png`（圖：各區域層的中位數；n < 10 的點不畫）

`truncal_by_subclones.tsv`（前 6 列）：

```
stratum  subclones  n    median_truncal  p10    p90    median_clonal_n  median_subclonal_n
all      0-2        31   0.939           0.781  1.000  207              25
all      3-5        83   0.842           0.432  0.951  347              78
all      6-9        123  0.746           0.400  0.899  411              160
all      10-14      88   0.611           0.286  0.817  382              304
all      15+        76   0.500           0.159  0.716  410              544
```

![各區域數層的 truncal 比例中位數 vs subclone 數](truncal_by_subclones_regions.png)

**預期與實際：**
- 預期控制區域數後相關明顯變弱（若主因是多區域取樣）；實際幾乎不變（−0.57 → −0.56）。
- 預期 clonal 絕對數隨 subclone 數變少（重現 PCAWG）；實際沒有（+0.13）。
- 預期 driver 層級支持 sweep；實際方向相符（偏 ρ −0.25），但有循環。

## 對 diplosim 的意義（給週會，不是決定）〔推論〕

- 兩個資料集都看到「subclone 多 → truncal 比例低」，但機制不同：PCAWG 主幹變短，TRACERx 主要是 subclonal 突變變多。後者大多是定義帶來的：模擬時只要每個 subclone 都分到突變，clone 數一多比例就自然下降。diplosim 若之後讓 clone 數變動，固定「每個 subclone 的突變數」就會自然產生這個相關，不必另外綁定比例和 clone 數。這只是候選，要帶到週會。

## 和其他資料集的對照（2026-11-28 同批）

- TCGA 單一樣本（`../2026-11-28_tcga_raynaud_truncal_vs_subclones/`）：ρ = −0.57，clonal 絕對數也變少（−0.25）。
- Liu 2020 同一腫瘤換 pipeline（`../2026-11-28_liu2020_truncal_vs_subclones/`）：同一腫瘤內 ρ = −0.80；同 SNV caller 時 clonal 絕對數也變少。重建方法本身就足以產生單一樣本資料的整個模式。
- 找過但不能用：TRACERx Renal（Turajlic 2018 補充表沒有每腫瘤 clone 數，突變只有 driver panel）；SMC-Het（Salcedo 2025 補充表有 51 個模擬腫瘤的真值 subclone 數與 clonal 比例，但預測只有分數、沒有預測值；真值與預測檔在 Synapse，要登入，沒有嘗試）。
