# Morita 2020 單細胞 panel：truncal 比例 vs clone 數，加 bulk 對照（2026-11-28）

**結論：** 單細胞樹上，truncal 比例幾乎完全由 clone 數決定（ρ = −0.93），因為 panel 樹每個節點只有一個基因，這是定義造成的，不是發現。比較有用的是 C：用**獨立的 bulk VAF** 判 clonal，bulk truncal 比例也隨單細胞葉節點數下降（81 位病人，ρ = −0.56；控制突變數後偏 ρ = −0.51，p = 0.0005）。也就是說，在單細胞看到分支越多的病人，bulk 也看到較少 clonal 突變；這個相關不是單一重建方法自己造出來的。〔再分析〕

- 真值來源：沒有真值。樹是 Morita 作者用 SCITE 從 Tapestri 單細胞基因型推的突變樹（基因層級），經 TreeMHN（Luo 2023，GitHub `cbg-ethz/TreeMHN`）轉存；bulk VAF 來自論文 Supplementary Data 1（bulk NGS）。
- 技術：Tapestri 標靶 panel（279 amplicon，driver 基因），short read；123 位 AML 病人，每樹 1–11 個基因突變。
- 生成程式：`tools/sc_panel_export.R morita` → `python3 -I tools/sc_truncal_vs_clones.py morita`。資料來源與 md5：`/big8_disk/boyu114/benchmark_data/Morita2020_AML_scDNA/README.md`。
- 違反需求表的地方：不是 long read；單細胞資料可當參考（需求表例外），只當旁證。

## 結果〔再分析〕

`truncal_by_clones.tsv`：

| 葉節點數 K2 | 病人數 | 單細胞 truncal 中位數（def2） | bulk truncal：病人數、中位數、P10–P90 |
|---|---:|---:|---|
| 1（直線樹） | 74 | 1.00 | 43，0.80，0.50–1.00 |
| 2 | 35 | 0.20 | 26，0.50，0.25–0.73 |
| 3 | 10 | 0.27 | 9，0.50，0.20–0.67 |
| 4 | 3 | 0.20 | 2，0.20 |
| 5+ | 1 | 0.10 | 1，0.70 |

`spearman.tsv`：

| 檢定 | n | ρ | p |
|---|---:|---:|---:|
| def2 單細胞 truncal vs K2 | 123 | −0.93 | 0.0005 |
| def2 truncal 絕對數 vs K2 | 123 | −0.67 | 0.0005 |
| def1（定義決定，只當示範）truncal vs K1 | 123 | −0.64 | 0.0005 |
| def2 偏：控制突變數 | 123 | −0.94 | 0.0005 |
| K2 vs 突變數 | 123 | +0.42 | 0.0005 |
| C：bulk truncal vs 單細胞 truncal | 81 | +0.52 | 0.0005 |
| C：bulk truncal vs 單細胞 K2 | 81 | −0.56 | 0.0005 |
| C：偏，控制突變數 | 81 | −0.51 | 0.0005 |

`bulk_vs_sc_summary.tsv`：81 位病人有 bulk VAF（42 位整份沒有數值 bulk VAF，排除）。單細胞 truncal 中位數 1.00，bulk 0.60；差值（bulk − 單細胞）中位數 0；bulk 較高 23 位、相同 31 位、較低 27 位。

![](truncal_by_clones.png)

`per_patient.tsv` 前幾行（節選欄位）：

```
tree	sample	n_mut	K1	truncal1	K2	n_truncal2	truncal2	trunk_genes	n_bulk_matched	n_bulk_clonal	bulk_truncal
AML-01_AML-01-001	AML-01-001	3	3	0.3333	1	3	1.0000	FLT3;WT1;NPM1	3	3	1.0000
AML-02_AML-02-001	AML-02-001	5	5	0.2000	1	5	1.0000	DNMT3A;SF3B1;FLT3;RUNX1;JAK2	5	4	0.8000
```

## 預期與實際

- 預期：單細胞樹上的相關會很強，而且大多是定義造成；bulk 規則和單細胞 K2 是否相關不確定。
- 實際：單細胞內部 ρ −0.93，符合「定義造成」。bulk truncal 和單細胞 K2 也負相關（ρ −0.56），強度和 PCAWG／TCGA／TRACERx 的 −0.55 到 −0.80 同一量級。
- 直線樹（K2 = 1）時單細胞 truncal 一律 1.00，但 bulk 只有 0.80（中位數）：bulk 的「VAF ≥ 一半最大值」規則把部分直線樹下游突變判成 subclonal。所以同一個腫瘤，bulk 和單細胞的 truncal 比例本身就會不同，看的是不同定義（單細胞：每個 clone 都有；bulk：VAF 夠高）。

## 能說明什麼、不能說明什麼

- 能：兩種獨立量測（單細胞基因型分支、bulk VAF）指向同一方向，所以「clone 多 → truncal 低」不只是某一套 bulk 分群方法的產物。
- 不能：(1) 不能說是生物 sweep 造成：panel 只有 driver，每多一個分支就多一個非共有突變，算術效應仍在。(2) bulk 和單細胞取自同一病人，兩者都反映同一個真實的 clonal 結構，也都受低頻 clone 偵測限制；兩者一致不能證明因果。(3) 樹是基因層級（同基因多個突變可能合併），經第三方轉存，沒和 Morita 原始圖逐一核對。(4) 單細胞 truncal 的 def1／def2 都受定義強烈限制，不能拿數值本身和 SNV 層級的 bulk 比例比大小。

## 方法（2026-11-28 看結果前寫定，之後不改）

- 輸入：`/big8_disk/boyu114/benchmark_data/Morita2020_AML_scDNA/raw/AML_tree_obj.RData`（123 棵 SCITE 突變樹，基因層級）、`Morita2020_SupplementaryData1.xlsx`（bulk VAF）。
- 樹：每個非根節點是一個基因突變。兩種 clone 定義都報：
  - def1（每個節點都是 clone）：K1 = 非根節點數。truncal 突變 = 每個節點都帶的突變；只有「根只有 1 個子節點」時，該子節點那 1 個突變是 truncal。所以 truncal 比例只會是 0 或 1／K1，**是定義決定的**，只當算術示範。
  - def2（只有葉節點是 clone，內部節點當祖先）：K2 = 葉節點數。truncal 突變 = 從根往下、到第一個分岔前的鏈上的突變（所有葉都帶）。truncal 比例 = truncal 數 ÷ 突變數。**主要結果用 def2。**
- A：K 分組 1、2、3、4、5+；中位數、P10–P90；Spearman＋permutation（2,000 次，seed 1）。
- B：偏 Spearman，控制突變數（樹的節點數）。def2 另報 truncal 絕對數 vs K2。
- C（bulk 對照）：樹標籤 `AML-xx_AML-xx-yyy` 對到 Supplementary Data 1 的 sample ID `AML-xx-yyy`。基因層級：同基因多個突變取 bulk VAF 最大者。bulk clonal 規則（寫定）：bulk VAF ≥ 0.5 × 該病人 bulk VAF 最大值，且 > 0。bulk truncal 比例 = bulk clonal 基因數 ÷ 有 bulk VAF 的樹上基因數。比較：(1) 每病人 bulk truncal 比例 vs 單細胞 def2 truncal 比例（Spearman、差值中位數）；(2) bulk truncal 比例 vs 單細胞 K2 的 Spearman。對不到 bulk VAF 的基因排除，記數。
- 統計函式沿用 `tools/tracerx_truncal_vs_subclones.py`。
