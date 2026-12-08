# Miles 2020 單細胞 panel：truncal 比例 vs clone 數（2026-11-28）

**結論：** 單細胞 panel 資料也看到同一個方向：clone 越多，truncal 比例越低（111 樣本，ρ = −0.45，permutation p = 0.0005）。控制突變數與細胞數後變弱但仍在（偏 ρ = −0.29，p = 0.003）。這裡的「突變」每樣本只有 2–11 個 driver，clone 由基因型組合定義，所以算術效應與 allele dropout 都可能產生這個相關；它不能拆開成因。〔再分析〕

- 真值來源：沒有真值。clone 是作者從單細胞基因型組合直接數出來（bootstrap 95% 下界 ≥ 10 顆細胞），不是從 bulk VAF 推。
- 技術：Mission Bio Tapestri 標靶 panel（myeloid driver amplicon），short read；每樣本 125–13,340 顆細胞。輸入：作者公開的 `final_sample_summary.rds`（MIT，GitHub `bowmanr/scDNA_myeloid` commit 4f4dc95）。疾病：AML 60、sAML 14、MPN 11、CH 9、其他 5、pheno 對不到 12（共 111 樣本；一病人一樣本後 98 個，pheno 對不到的樣本各算一位）。
- 生成程式：`tools/sc_panel_export.R miles`（RDS → TSV）→ `python3 -I tools/sc_truncal_vs_clones.py miles`。資料來源與 md5：`/big8_disk/boyu114/benchmark_data/Miles2020_scDNA_myeloid/README.md`。
- 違反需求表的地方：不是 long read；但需求表允許單細胞資料當參考。這裡只當「單細胞層級也看不看得到同一相關」的旁證，不當模擬輸入。

## 結果〔再分析〕

`truncal_by_clones.tsv`（K = 非 WT clone 數，作者定義）：

| K | 樣本數 | truncal 中位數 | P10–P90 |
|---|---:|---:|---|
| 1 | 2 | 1.00 | 1.00–1.00 |
| 2 | 7 | 0.50 | 0.00–0.80 |
| 3–4 | 23 | 0.33 | 0.00–0.50 |
| 5–8 | 31 | 0.00 | 0.00–0.33 |
| 9+ | 48 | 0.00 | 0.00–0.28 |

`spearman.tsv`（重點）：

| 檢定 | n | ρ | p |
|---|---:|---:|---:|
| truncal vs K | 111 | −0.45 | 0.0005 |
| truncal vs K_p（不分 het／hom） | 111 | −0.43 | 0.0005 |
| truncal **絕對數** vs K | 111 | −0.36 | 0.0005 |
| 偏：控制突變數、細胞數 | 111 | −0.29 | 0.003 |
| K vs 突變數 | 111 | +0.67 | 0.0005 |
| K vs 細胞數 | 111 | +0.40 | 0.0005 |
| 一病人一樣本 | 98 | −0.42 | 0.0005 |
| 只看 AML | 60 | −0.56 | 0.0005 |
| 突變數 = 3／4／5–6／7+ 分層內 | 36／15／23／20 | −0.31／−0.43／−0.42／−0.11 | 0.07／0.12／0.05／0.64 |

![](truncal_by_clones.png)

`per_sample.tsv` 前幾行：

```
sample	subject	dx	n_cells	n_mut	K	K_p	n_truncal	truncal
MSK10	9	MPN	857	7	8	7	2	0.2857
MSK100	79	AML	4170	6	36	18	0	0.0000
MSK102	80	AML	451	3	6	4	1	0.3333
```

## 預期與實際

- 預期：和 bulk 一樣是負相關；若主要是算術效應，truncal 絕對數應該不太變（TRACERx 的情形）。
- 實際：負相關成立。和 TRACERx 不同，truncal **絕對數**也隨 K 下降（ρ −0.36）；48 個 K ≥ 9 的樣本中位數是 0 個 truncal 突變。〔推論〕可能原因：CH／MDS 常是多個獨立起源的 clone（沒有共同 driver）；allele dropout 產生「少一個突變」的假 clone，同時讓 K 變大、truncal 變少。這份資料分不開這兩者。

## 能說明什麼、不能說明什麼

- 能：在單細胞直接數 clone（不經 bulk VAF 分群）時，truncal 比例和 clone 數也是負相關。所以這個相關不只來自 bulk 的 VAF 分群方法。
- 不能：(1) 不能說是生物 sweep 造成：K 和突變數 ρ +0.67，panel 只有幾個 driver，每多一個 clone 通常就多一個非共有突變（算術效應）。(2) 不能排除單細胞特有的偏差：allele dropout、doublet 會造成假 clone，而且方向剛好讓 truncal 變少。(3) panel 突變只是 driver，不是全基因組 SNV；數值不能直接和 PCAWG／TRACERx 的 SNV 比例比大小。(4) 混了 CH、MPN 等前驅或非 AML 狀態。
- 沒有同腫瘤 bulk 資料（repo 內沒有 bulk VAF），沒做 C。

## 方法（2026-11-28 看結果前寫定，之後不改）

- 輸入：`/big8_disk/boyu114/benchmark_data/Miles2020_scDNA_myeloid/raw/final_sample_summary.rds`（111 樣本）、`pheno_updated.csv`。
- clone：作者的最終 clone（基因型組合，bootstrap 95% 下界 ≥ 10 顆細胞）。去掉全部突變都是 0 的組合（WT 細胞）。
- 帶突變：基因型 1（het）或 2（hom）。
- K（主要）：非 WT clone 數（作者定義，het／hom 不同算不同 clone）。K_p（次要）：非 WT clone 裡，「有哪些突變」的相異組合數（不分 het／hom）。
- truncal 突變：所有非 WT clone 都帶的突變。truncal 比例 = truncal 數 ÷ 該樣本 panel 突變數（`NGT` 欄數）。也報 truncal 絕對數。
- 排除：沒有非 WT clone 的樣本。
- A：K 分組 1、2、3–4、5–8、9+；每組中位數、P10–P90；Spearman ρ＋permutation（2,000 次，seed 1）。K_p 同樣做。
- B：偏 Spearman，控制突變數與細胞數（`NGT` 列數）；突變數分層（3、4、5–6、7+）內 ρ；一病人一樣本（取細胞數最多的樣本）重做 A；只取 AML 重做 A。
- 統計函式沿用 `tools/tracerx_truncal_vs_subclones.py`（ranks、permutation、偏 Spearman）。
- 沒有 bulk 資料可比（repo 內沒有 bulk VAF），不做 C。
