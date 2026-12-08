# TCGA（Raynaud 2018）：clonal 突變比例和 clone 數，控制深度、突變量、purity 後還相關嗎？（2026-11-28）

**問題：** PCAWG（單一樣本 WGS）看到的「clonal 比例和 subclone 數負相關、clonal 絕對數也變少」，在另一個單一樣本資料、另一套重建方法下是否重現？

**真值來源：** 沒有真值；TCGA 單一樣本 PhyloWGS 重建（每樣本前 50 棵樹依 likelihood 加權平均）的觀測值。讀長：**short read WES，單一樣本**（只當參數來源，不能當驗證參考）。輸入：Raynaud et al. 2018 PLoS Genet S1 Table（CC BY 4.0，下載副本 `/big8_disk/boyu114/benchmark_data/TCGA_Raynaud2018/`）。生成程式：`tools/tcga_raynaud_truncal_vs_subclones.py`（共用 `tools/tracerx_truncal_vs_subclones.py` 的統計函式）。全部是〔再分析〕。作者有分析 clone 數和 Tree score、突變量、CNA、深度的關係，作者報告各癌別 clonal 突變平均占 30–60%（Fig 4A），但在 Europe PMC 全文用 clonal fraction、fraction／proportion of clonal、number of clonal mutations 找，沒看到「clonal 比例 vs clone 數」的比較。

**用到的會議：** 11-25（Q2、Q5）。

## 結論

1. **負相關重現，強度和 PCAWG、TRACERx 接近。** 5,056 個樣本，ρ(clone 數, clonal 比例) = −0.57（p = 0.0005）。中位數：1 個 clone 1.00 → 2 個 0.75 → 3 個 0.52 → 4 個 0.24 → 5+ 個 0.12〔再分析〕。
2. **深度、突變量、purity 解釋不了。** 偏 Spearman 控制三者 ρ = −0.58。三分位內：深度 −0.55／−0.53／−0.56；突變量 −0.61／−0.59／−0.52；purity −0.63／−0.55／−0.46。29 個癌別（n ≥ 30）**全部負相關**，全部 p < 0.05。
3. **clonal 絕對數也變少（和 PCAWG 一致，和 TRACERx 不同）。** ρ(clone 數, clonal 數) = −0.25（控制深度、purity 後 −0.20）；中位數 43 → 37 → 29 → 22 → 14。29 個癌別全部為負，26 個 p < 0.05。subclonal 數偏 ρ = +0.62。
4. **purity 低時效應較強。** 低 purity 層 5+ clone 的 clonal 比例中位數 0.07，高 purity 層 0.29；ρ 從 −0.63（低）到 −0.46（高）。這是重建解析度參與其中的跡象（〔推論〕）。
5. **樹形：控制 clone 數後，Tree score 和 clonal 比例幾乎無關。** 原始 ρ = −0.42，偏 ρ = +0.07；各 clone 數層內 |ρ| ≤ 0.14。原始相關來自「clone 多 → 分支多」（Raynaud 的 Fig 3B）。

## 能拆開哪些成因（〔推論〕）

| 成因 | TCGA 的證據 | 判斷 |
|---|---|---|
| 深度（偵測力） | 深度三分位內不變；深度和 clone 數 ρ = 0.37，但控制後相關不變 | **排除為主因** |
| 突變量 | 三分位內不變 | **排除為主因** |
| purity／重建解析度 | 效應在所有 purity 層都在，但低 purity 層較強 | **部分參與** |
| 單一樣本 vs 多區域的差別 | 兩個單一樣本資料（PCAWG、TCGA）clonal 數都變少；多區域（TRACERx）不變 | 見下方「三資料比較」 |

**三資料比較（〔推論〕）：** 單一樣本時 clone 數多的樣本，「clonal」突變的絕對數較少；多區域時沒有。一個能同時解釋兩者的說法：單一樣本的 clone 數部分反映「把 CCF 接近 1 的突變切成主幹和早期 subclone」的程度——切得越細，clonal 數越少、clone 數越多。多區域的 truncal 用「所有區域共有」定義，比較不受這個切法影響，所以只剩「更多 subclone ↔ 更多 subclonal 突變」的定義效應。這仍無法排除生物 sweep；要分開需要有真值的資料（例如 SMC-Het 模擬）。

## 能說明／不能說明

- **能說明：** 在 TCGA 單一樣本 PhyloWGS 重建，clonal 比例和 clone 數穩定負相關，不是深度、突變量、purity、癌別造成；clonal 絕對數也跟著變少。這和 PCAWG（另一套 consensus 方法、WGS）方向相同。
- **不能說明：**
  - **因果。** 這是觀測相關。
  - **重建正確性。** WES 突變數少（納入樣本 clonal＋subclonal 中位數約 84 個），clone 數是 50 棵樹的加權平均；作者自己指出 clone 數和深度相關（ρ = 0.39）。
  - **重建方法的影響大小。** 只有一種方法（PhyloWGS）。
  - clonal、subclonal 數也是加權平均，不是整數。

## 方法（看結果前寫定）

- 輸入：`/big8_disk/boyu114/benchmark_data/TCGA_Raynaud2018/tsv_s008/1_Sheet1.tsv`（由 `pgen.1007669.s008.xlsx` 轉出，5,593 列）。
- 欄位：number of clones、number of clonal mutations、number of subclonal mutations、mean RMS（突變位點平均 read 數＝深度）、TCGA purity (curated)、Tree score（作者定義：直線樹＝0，分支越多越高）。clone 數含 clonal 的根（作者：「clonal mutations are grouped in the root」；範圍 1–28）。
- 納入：clonal + subclonal ≥ 20：5,056 個。
- clonal 比例 = clonal ÷（clonal + subclonal）。clone 分組（四捨五入）1、2、3、4、5+。
- A：分組中位數、P10–P90；Spearman ρ，permutation 2,000 次（seed 1）。
- B：深度、突變量、purity 三分位內 ρ；偏 Spearman 控制三者；ρ(clone 數, clonal 數／subclonal 數)，偏控制深度、purity。
- C：Tree score vs clonal 比例：原始、偏（控制 clone 數）、各 clone 數層內。
- D（癌別）：n ≥ 30 的癌別內 ρ。表格沒有 driver 與區域欄位，原計畫的 driver（D）與區域（B）分析不能做。
- 指令：
  ```
  python3 -I tools/tcga_raynaud_truncal_vs_subclones.py \
    /big8_disk/boyu114/benchmark_data/TCGA_Raynaud2018/tsv_s008/1_Sheet1.tsv \
    lab_report/sim_vs_real/2026-11-28_tcga_raynaud_truncal_vs_subclones
  ```

## 結果檔

- `clonal_by_clones.tsv`（總體與深度、突變量、purity 三分位內的中位數、P10–P90、clonal／subclonal 數）
- `spearman.tsv`、`within_type_spearman.tsv`（29 個癌別）
- `clonal_by_clones_depth.svg/.png`（圖：深度三分位的中位數）

`clonal_by_clones.tsv`（前 6 列）：

```
stratum  clones  n     median_clonal_frac  p10    p90    median_clonal_n  median_subclonal_n
all      1       150   1.000               0.938  1.000  43               0
all      2       1022  0.749               0.160  0.977  37               14
all      3       1557  0.520               0.069  0.875  29               30
all      4       1129  0.242               0.039  0.785  22               57
all      5+      1198  0.116               0.025  0.487  14               104
```

![深度三分位的 clonal 比例中位數 vs clone 數](clonal_by_clones_depth.png)

**預期與實際：** 預期深度控制後變弱（若主要是偵測力）；實際不變。預期 clonal 數變少（若重現 PCAWG）；實際變少。預期 purity 不影響；實際低 purity 效應較強。
