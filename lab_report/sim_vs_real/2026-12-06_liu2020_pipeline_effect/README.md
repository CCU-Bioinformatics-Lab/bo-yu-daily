# Liu 2020：同一個腫瘤換 pipeline，subclone 數和 truncal 比例變多少？哪一步影響最大？（2026-12-06）

**問題（使用者 2026-12-06）：** 「細看 Liu 2020 的整個 subclone 流程，到底換不同方法有無嚴重影響 subclone 的數量，truncal 比例也有無影響。」對應 12-02 週會第 2 項（R3、R4）。

**真值來源：** 沒有真值；293 個局部前列腺癌（CPCG）單一區域重建。讀長：short read WGS（腫瘤平均 63.9×，>70% cellularity），單一樣本。輸入：Liu et al. 2020 Nat Commun Supplementary Data 01–04、09–20（16 條 factorial pipeline；CC BY 4.0，副本 `/big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability/`）。生成程式：`tools/liu2020_pipeline_effect.py`（公開於本 repo）。全部是〔再分析〕，作者結論另標〔論文〕。

## 結論

1. **會，而且很嚴重。** 同一個腫瘤換 pipeline，subclone 數的範圍中位數是 3 個（IQR 2–4）；86% 的腫瘤差 ≥ 2 個；93% 的腫瘤至少有一條 pipeline 說「0 個 subclone（monoclonal）」。truncal 比例範圍中位數 0.89（IQR 0.77–0.96），96% 的腫瘤差 ≥ 0.5。〔再分析〕
2. **最大的影響來自 SNV caller，不是重建演算法。** 其他步驟固定、只把 SomaticSniper 換成 MuTect：78% 的配對 subclone 變多（中位數 +1），truncal 比例中位數 −0.44；79% 的配對 truncal 比例差 ≥ 0.2。換 CNA caller（TITAN↔Battenberg）中位數差 0、truncal 平均差 0.18；換重建演算法中位數差 0，但 sciClone 與其他演算法的 truncal 差常 ≥ 0.2（約一半配對）。〔再分析〕
3. **pipeline 解釋的變異比腫瘤本身還大。** 有 16 條全跑成功的 66 個腫瘤：腫瘤身分只解釋 subclone 數 14%、truncal 比例 11% 的變異；pipeline 解釋 54%、59%（SNV caller 單獨 31%、54%）。不含 sciClone、178 個腫瘤時方向相同（腫瘤 21%／13%，pipeline 38%／47%，SNV caller 25%／44%）。〔再分析〕
4. 作者自己的數字一致〔論文〕：任兩條 pipeline 的 subclone 數平均差 1.1 ± 1.3；中位數只有 7/16 條 pipeline 同意 subclone 數；MuTect 多找到約 10 倍 subclonal SNV，clonal SNV 數差不多；clonal SNV 在 pipeline 間 Jaccard 33–46%，subclonal 只有 10–15%。

## 流程（論文 Methods，每步都會影響結果）

| 步驟 | 工具與選項 | 怎麼影響 subclone 數、truncal 比例 |
|---|---|---|
| 1 比對 | bwa-aln → GATK realign／recal（hg19） | 16 條都相同 |
| 2 SNV caller | SomaticSniper（-q 1，high-confidence filter）或 MuTect（tumor_lod 10，去掉 REJECT）；之後 deny／allow list，tumour ≥17×、normal ≥10× | MuTect 獨有 SNV 的 VAF 中位數 9.8%（SomaticSniper 獨有 24.0%，兩者共有 28.3%）〔論文〕。低 VAF SNV 多 → 多出低 CCF 群 → subclone 多、truncal 比例低 |
| 3 CNA caller | TITAN（1–5 群選 S_Dbw 最小）或 Battenberg（不合理時手動 refit ≤ 3 次） | 給 purity 與 copy number；兩者估的 purity 只相關 ρ = 0.235〔論文〕 |
| 4 重建演算法 | PhyloWGS（≤ 5000 SNV、2500 MCMC、取 likelihood 最大的樹）、PyClone（只用 clonal CNA 區的 SNV，binomial）、DPClust、sciClone（只用 copy-neutral 區） | 每個演算法用的 SNV 不同：中位數 sciClone 101 個、PyClone 1,343、PhyloWGS／DPClust 約 2,240〔再分析〕 |
| 5 後處理（四種相同） | 群要有 ≥ 5 個 SNV；clonal 群 CP ≥ 10%、subclonal ≥ 2%；CP 差 ≤ 2% 合併；CP 最高的群＝clonal | truncal＝CP 最高那一群。monoclonal 時 truncal 比例＝1（定義） |

## 能說明什麼、不能說明什麼

- **能：** 單一 bulk 樣本的 subclone 數和 truncal 比例，主要由 pipeline（尤其 SNV caller）決定，不是穩定的腫瘤特性。所以拿 PCAWG、TCGA 等觀測值當模擬參數或比較對象時，要先知道它們用哪條 pipeline；不同研究之間的數值不能直接比大小。
- **也能：** SNV caller 同時移動兩個量（MuTect：subclone 多、truncal 低）。這就是之前看到「同一腫瘤內兩者反向變動」的主要來源（`../2026-11-28_liu2020_truncal_vs_subclones/`）。
- **不能：** 判斷哪條 pipeline 對。沒有真值；作者認為 SomaticSniper pipeline「may systematically underestimate subclonal complexity」，MuTect 獨有 SNV 有 C>A 偏多的 artefact 特徵〔論文〕，兩邊都有偏差。
- **不能：** 推到其他癌種。只有前列腺癌（突變量低、多為單一 clone）。
- **不能：** 推到 long read。這裡全是 short read WGS 約 64×。

## 方法

- 16 條 pipeline（不含 union／intersect 的 4 條 PhyloWGS）。載入沿用 `tools/liu2020_truncal_vs_subclones.py` 的 `load()`：clone 數與比例為數值、SNV 數 ≥ 20。subclone＝clone 數 − 1（clone 數含 clonal 群）。
- 1. 每腫瘤（≥ 8 條 pipeline，281 個）取跨 pipeline 的 max − min。
- 2. 單一因子配對：其他兩步固定，只換一步，同一腫瘤內相減。
- 3. 變異比例：OLS，dummy 變數的 R²；主分析用 16 條都成功的 66 個腫瘤；敏感度分析不含 sciClone（12 條都成功，178 個腫瘤）。
- 規則在看結果前寫在程式檔頭；敏感度分析（不含 sciClone）是看到 66 個腫瘤太少後才加的。

```
python3 tools/liu2020_pipeline_effect.py \
  /big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability/tsv_single \
  lab_report/sim_vs_real/2026-12-06_liu2020_pipeline_effect
```

（`-I` 會擋掉使用者的 numpy，這支要不加 `-I` 執行；輸入只有 TSV。）

## 輸出

- `per_tumour_range_summary.tsv`、`per_tumour_range.tsv`、`one_factor_paired.tsv`、`variance_share.tsv`、`by_factor_pooled.tsv`
- `per_pipeline.svg/.png`

`one_factor_paired.tsv`（前 3 列）：

```
comparison                                                pairs  median_d_subclones  share_b_more_subclones  median_d_truncal  share_abs_d_truncal_ge_0.2
SNV caller: MuTect - SomaticSniper (same CNA, algorithm)  1734   1.0                 0.783                   -0.44             0.787
CNA caller: Battenberg - TITAN (same SNV, algorithm)      1725   0.0                 0.141                   0.0               0.278
algorithm: PyClone - PhyloWGS (same SNV, CNA)             927    0.0                 0.313                   0.0               0.178
```

![每條 pipeline 的 subclone 數分布與 truncal 比例](per_pipeline.png)

## 補充：每條 pipeline 內，負相關還在嗎？（使用者 2026-12-06 追問，事後加）

- 全部腫瘤：16 條全部為負（ρ −0.26 到 −0.98，p = 0.0005；`../2026-11-28_liu2020_truncal_vs_subclones/per_pipeline_spearman.tsv`）。
- **去掉 0 個 subclone 的腫瘤（比例按定義＝1）後明顯變弱：** 16 條裡 15 條仍為負，但只有 7 條 p < 0.05（ρ −0.18 到 −0.50）；SomaticSniper-Battenberg-PhyloWGS 反轉為 +0.24（p = 0.04，只剩 52 個腫瘤）。SomaticSniper 類 pipeline 的 ρ ≈ −0.95，大部分來自 41–81% 的腫瘤被判成 0 個 subclone。輸出 `per_pipeline_rho_excl_monoclonal.tsv`（permutation 2,000 次，seed 1）。〔再分析〕
