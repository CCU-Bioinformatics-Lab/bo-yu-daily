# Liu 2020：同一個腫瘤換 pipeline，clone 數和 clonal 比例會一起變嗎？（2026-11-28）

**問題：** PCAWG、TCGA、TRACERx 都看到「clone 多 → clonal 比例低」。其中多少可能只是重建方法造成的？同一個腫瘤的生物固定，只換 pipeline，如果 clone 數和 clonal 比例仍然反向變動，就表示方法本身能產生這個相關。

**真值來源：** 沒有真值；293 個前列腺癌（CPCG）單一區域重建，每個腫瘤 20 條 pipeline（SNV caller：SomaticSniper／MuTect／交集／聯集 × CNA caller：TITAN／Battenberg × 重建：PhyloWGS／PyClone／DPClust／sciClone）。讀長：**short read WGS，單一樣本**（只當方法效應參考）。輸入：Liu et al. 2020 Nat Commun Supplementary Data 01–20（CC BY 4.0，下載副本 `/big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability/`）。生成程式：`tools/liu2020_truncal_vs_subclones.py`。全部是〔再分析〕。作者報告 pipeline 間 clone 數差很多（線 2 文獻摘要：`research/literature/surveys/truncal_vs_subclones_2026-11-28/lane2_pancancer_methods.md`），沒做這裡的「同一腫瘤內 clone 數 vs clonal 比例」比較〔該摘要的轉述，本線沒讀全文〕。

**用到的會議：** 11-25（Q2、Q3、Q5）。

## 結論

1. **方法本身就能產生這個負相關，而且比腫瘤之間更強。** 同一腫瘤內（跨 pipeline）合併 ρ = −0.80（within-sample permutation p = 0.0005），**277／277 個腫瘤各自為負**。腫瘤之間（每腫瘤取 20 條 pipeline 平均）ρ = −0.55〔再分析〕。
2. **排除「1 個 clone＝比例 1」的定義效應後仍在。** 只留 ≥ 2 個 clone 的結果，同一腫瘤內 ρ = −0.52，223／258 個腫瘤為負（事後補充檢查，見方法）。
3. **SNV 集合接近時（同一 SNV caller），clonal 絕對數也跟著變少。** 只看 MuTect 的 8 條 pipeline：同一腫瘤內 ρ(clone 數, clonal 數) = −0.21；SomaticSniper −0.26（都 p = 0.0005）。這和 PCAWG、TCGA 看到的「clonal 絕對數變少」同型。跨所有 pipeline 時 ≈ 0（−0.01），因為不同 caller 的 SNV 總數差一個數量級，蓋過這個效應。
4. 每條 pipeline 內，腫瘤之間 ρ 從 −0.26（MuTect-TITAN-PyClone、Union-Intersect-PhyloWGS）到 −0.98（SomaticSniper-Battenberg-PyClone），20 條全部 p = 0.0005。

## 對三資料成因判斷的意義（〔推論〕）

- **重建解析度（成因 b）已被證明「足以」產生 PCAWG／TCGA 的整個模式**：比例下降、clonal 絕對數下降，都能在生物固定時只靠換方法出現。
- **這不證明生物 sweep（成因 a）不存在**：方法效應存在，不代表腫瘤之間的差異全是方法造成。腫瘤之間的 −0.55 裡，生物和方法的比例分不開。
- 對 PCAWG、TCGA 的負相關，「這是生物訊號」的說法變弱；要說生物，需要有真值的資料或多區域的獨立證據。TRACERx 多區域沒有「clonal 絕對數變少」，也和「單一樣本的 clonal 數變少主要來自重建切法」一致。
- 對 diplosim 驗證（Q3）：把模擬資料重建後，若重建的 clone 數和 clonal 比例一起偏移，那是方法效應，不能當模擬器符合生物的證據；要比「真值樹」和「重建樹」各自的比例。

## 能說明／不能說明

- **能說明：** 同一份資料只換 pipeline，clone 數和 clonal 比例就強烈反向變動；clonal 絕對數也會變少。所以真實資料裡的這個相關不能直接當生物證據。
- **不能說明：**
  - 哪條 pipeline 對。沒有真值。
  - 生物部分有多大。
  - 其他癌別。只有前列腺癌（低突變量、多為單一 clone）。
  - pipeline 間 SNV 數差很大（PyClone 有時只用十幾個 SNV；PhyloWGS 上限 5,000），「方法」包含了 SNV 選擇。同 caller 子集只部分處理這點。

## 方法（看結果前寫定；一項事後補充另標）

- 輸入：`/big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability/tsv_single/`（Supplementary Data 01–20 轉 TSV，每檔 293 列）。
- 欄位：PhyloWGS 檔用 Subclones（含 clonal 根；monoclonal＝1）、Clonal.SNVs 或 Trunk.SNVs（比例）、Num.SNVs；PyClone／DPClust／sciClone 檔用 n_clusters、clonal_snv（＝CP 最高群的 SNV 數 ÷ total_snvs，已逐列核對）、total_snvs。
- 納入：clone 數、比例為數值，SNV 數 ≥ 20：4,773 個「腫瘤×pipeline」，293 個腫瘤。
- A：每條 pipeline 腫瘤之間 Spearman ρ（permutation 2,000 次，seed 1）；合併中位數（clone 1、2、3、4+）。
- W（同一腫瘤內）：在每個腫瘤內對 clone 數與比例分別取 rank、減去腫瘤平均，合併算 Pearson；permutation 在每個腫瘤內打亂比例。全部 pipeline 時腫瘤需 ≥ 10 條有效 pipeline；只 MuTect 或只 SomaticSniper 時需 ≥ 5 條。另算每個腫瘤自己的 ρ 為負的比例。clonal 數＝比例 × SNV 數。
- **事後補充（看過 W 才加）：** 去掉 clone = 1 的列重做 W（全部需 ≥ 5 條，MuTect 需 ≥ 3 條）。目的是檢查 W 是否只是「1 個 clone 時比例必為 1」的定義。輸出 `within_sample_posthoc_excl_monoclonal.tsv`。
- B：每腫瘤 pipeline 平均的 clone 數 vs 比例，腫瘤之間 Spearman。
- 指令：
  ```
  python3 -I tools/liu2020_truncal_vs_subclones.py \
    /big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability/tsv_single \
    lab_report/sim_vs_real/2026-11-28_liu2020_truncal_vs_subclones
  ```

## 結果檔

- `within_sample.tsv`（W）、`within_sample_posthoc_excl_monoclonal.tsv`（事後補充）、`between_sample.tsv`（B）、`per_pipeline_spearman.tsv`（A）、`pooled_by_clones.tsv`
- `within_sample_deviation.svg/.png`（圖：同一腫瘤內，各 clone 數下的 clonal 比例減腫瘤平均）

`within_sample.tsv`：

```
pipelines           y         min_pipelines  n_samples  n_rows  pooled_within_rho  perm_p  samples_with_negative_rho
all_pipelines       frac      10             278        4664    -0.799             0.0005  277/277
all_pipelines       clonal_n  10             278        4664    -0.008             0.5892  144/277
MuTect_only         frac      5              278        1952    -0.498             0.0005  241/267
MuTect_only         clonal_n  5              278        1952    -0.209             0.0005  182/267
SomaticSniper_only  frac      5              265        1720    -0.771             0.0005  210/214
SomaticSniper_only  clonal_n  5              265        1720    -0.261             0.0005  158/214
```

![同一腫瘤內 clonal 比例偏離 vs clone 數](within_sample_deviation.png)

**預期與實際：** 預期同一腫瘤內有負相關但比腫瘤之間弱（若方法只是雜訊）；實際比腫瘤之間更強（−0.80 vs −0.55）。預期 clonal 絕對數不隨方法變（若只是分母效應）；同 caller 時實際也變少。

## 第 10 頁用的腫瘤間分組（2026-11-28 補，12-02 簡報 subclone-evidence）

- 產生：`report/2026_12_02_slides/gen_subclone_evidence.py`（用本工具的 `load()`），輸出 `between_tumour_by_subclones.tsv`〔再分析〕。
- 腫瘤間定義同 B：每個腫瘤取有效 pipeline 的平均（需 ≥ 10 條；實際每腫瘤 10–20 條），293 個腫瘤中納入 **278 個**。ρ = −0.554，和 `between_sample.tsv` 一致。
- x 軸換成 subclone 數＝平均 clone 數 − 1（Subclones 與 n_clusters 都含 clonal 那群）。
- 分組規則（看結果前寫定）：四捨五入（0.5 進位）到整數，分 0／1／2／3+；某組 n < 10 就不畫。每組畫中位數。

| subclone 數 | 腫瘤數 | clonal 比例中位數 | 圖上 |
|---|---|---|---|
| 0 | 25 | 0.831 | 畫 |
| 1 | 194 | 0.693 | 畫 |
| 2 | 55 | 0.605 | 畫 |
| 3+ | 4 | 0.655 | 不畫（n < 10） |
