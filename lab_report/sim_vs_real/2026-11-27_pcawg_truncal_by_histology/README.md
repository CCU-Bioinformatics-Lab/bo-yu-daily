# PCAWG 各癌別的 truncal（clonal）SNV 比例範圍（2026-11-27）

**問題（使用者 2026-11-27）：** PCAWG 有多少癌別？每個癌別的 truncal 比例最小、最大是多少？用途是當 diplosim `prop_truncal_snvs` 範圍的資訊來源（short read，不能當驗證參考）。

**用到的會議：** 11-25（Q2：觀察值不等於完整歷程；Q5：每個參數寫依據與限制）。

## 結論

1. **38 個癌別**，nrpcc ≥ 10 的樣本 1,901 個（每位捐贈者一個 preferred aliquot）〔再分析〕。
2. **全部合計：** 中位數 0.689，IQR 0.521–0.816，P10–P90 0.370–0.898，最小 0.020、最大 1.000〔再分析〕。和 TRACERx 383 位肺癌病人（中位數 0.69、IQR 0.49–0.83）幾乎一樣〔repo〕`research/literature/surveys/truncal_fraction_2026-11-21/`。
3. **癌別差很大：** 中位數最低是 pilocytic astrocytoma 0.431、chromophobe RCC 0.461；最高是 melanoma 0.941、papillary RCC 0.860、肺鱗癌 0.840。
4. **每個癌別內部的範圍也很寬：** 多數癌別最小值 < 0.3、最大值接近 1。所以單看 min／max 會太寬，P10–P90 比較能代表常見範圍〔推論〕。
5. **比例 = 1 代表「沒測到 subclone」，不代表真的沒有。** 不限 nrpcc 時 23.3% 的樣本是 1；nrpcc ≥ 10 時降到 4.9%。偵測力越低，看起來越 clonal，和 Dentro 2021 的方向一致〔再分析〕。

## 方法

- 輸入：`/big8_disk/boyu114/benchmark_data/PCAWG/icgc25k_open/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt`（open，2026-10-25 下載，共用副本只讀）。
- 欄位：`num_clonal_snvs`、`num_subclonal_snvs`（PCAWG-11 consensus，Dentro 2021；數值是期望值，非整數）、`nrpcc`、`is_preferred`、`histology_abbreviation`。
- 比例 = clonal ÷（clonal + subclonal）。只取 `is_preferred = TRUE`（2,658 個）。
- nrpcc ≥ 10：Dentro 2021 的偵測力門檻（約等於二倍體、purity 50% 的 40×）。規則在看結果前寫定，沒有調過。
- 指令：`python3 -I tools/pcawg_truncal_by_histology.py <table> lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology`

## 結果（nrpcc ≥ 10，依中位數排序）

完整表：`truncal_by_histology_nrpcc10.tsv`；不限 nrpcc：`truncal_by_histology_all.tsv`。

| 癌別 | n | min | P10 | 中位數 | P90 | max |
|---|---|---|---|---|---|---|
| CNS-PiloAstro | 67 | 0.181 | 0.288 | 0.431 | 0.595 | 0.749 |
| Kidney-ChRCC | 45 | 0.094 | 0.190 | 0.461 | 0.775 | 0.836 |
| Panc-Endocrine | 84 | 0.076 | 0.212 | 0.462 | 0.774 | 0.924 |
| Prost-AdenoCA | 151 | 0.047 | 0.257 | 0.531 | 0.739 | 0.895 |
| CNS-Medullo | 114 | 0.109 | 0.252 | 0.570 | 0.871 | 1.000 |
| Lymph-CLL | 92 | 0.075 | 0.409 | 0.621 | 0.843 | 0.885 |
| Lung-AdenoCA | 12 | 0.485 | 0.525 | 0.662 | 0.809 | 0.938 |
| Breast-AdenoCA | 121 | 0.339 | 0.458 | 0.700 | 0.861 | 1.000 |
| Panc-AdenoCA | 192 | 0.248 | 0.441 | 0.701 | 0.862 | 1.000 |
| ColoRect-AdenoCA | 47 | 0.206 | 0.445 | 0.747 | 0.880 | 1.000 |
| Kidney-RCC.clearcell | 81 | 0.348 | 0.565 | 0.752 | 0.857 | 1.000 |
| Ovary-AdenoCA | 97 | 0.293 | 0.528 | 0.759 | 0.900 | 1.000 |
| Liver-HCC | 176 | 0.284 | 0.529 | 0.799 | 0.935 | 1.000 |
| Lung-SCC | 41 | 0.486 | 0.678 | 0.840 | 1.000 | 1.000 |
| Skin-Melanoma | 79 | 0.321 | 0.661 | 0.941 | 1.000 | 1.000 |
| **全部（38 癌別）** | **1,901** | **0.020** | **0.370** | **0.689** | **0.898** | **1.000** |

（表中只列 n ≥ 10 的代表癌別；其餘見 TSV。n < 10 的有 7 個：Bone-Benign 8、Bone-Epith 5、Cervix-AdenoCA 2、Breast-DCIS 1、Bladder-TCC 8、Breast-LobularCA 7、Myeloid-MDS 2，不宜解讀。）

**預期與實際：** 預期跨癌別範圍很寬、中位數約 0.6–0.8（11-21 文獻）。實際符合；意外的是全部合計和 TRACERx 幾乎相同。

## 能說明／不能說明

- **能說明：** 單一 bulk、short read WGS 觀察到的 truncal 比例，跨 38 個癌別的常見範圍約 0.37–0.90。
- **不能說明：** 真值比例。這是 bulk 觀察值，偵測力有限時偏高（第 5 點）；PCAWG 的 1,901 個和 Dentro 2021 報告的 1,705 個 powered 樣本篩選條件不同，數字不能直接對上論文。
- 只當 diplosim 參數範圍的資訊來源；違反 long read 需求，不能當驗證參考。用哪個範圍（單一癌別或跨癌別、P10–P90 或 IQR）屬參數設計，帶到週會（M1）。

## 作者怎麼算、和再分析差在哪（2026-11-27 回原文核對）

來源：Dentro 2021 全文 PMC8054914（Results「Pervasive ITH across cancer types」、STAR Methods「Power correction」「Power analysis and sample filtering」）。原句由 web-fetch subagent 逐字擷取，主 agent 沒有自己開原文；Methods 從 TrackSig 之後（約後 30%）沒有逐字讀。

**作者的做法〔論文〕：**
- **數字是平均 ± 標準差，而且是校正後的值：**「The fraction of subclonal SNVs identified (after correction for missed SNVs) varies widely across cancer types.」；肺（鱗癌）6.1% ± 6.7%、頭頸 9.7% ± 11.9%、子宮頸 20.6% ± 19.6%、chromophobe RCC 45.2% ± 22.7%、PanNET 46% ± 24.7%、pilocytic astrocytoma 61.3% ± 14.8%（「mean ± standard deviation」）。
- **校正什麼：** variant calling 會漏掉低 VAF 的 SNV，所以「subclonal cluster sizes (number of mutations) would be significantly underestimated」。兩個方法分別校正：PhylogicCorrectBias 把 cluster 的 CCF 每次往下調 0.01，收斂後回報校正後的 CCF 和期望突變數；SpoilSport 校正 cellular prevalence，並估「真實／觀察」突變數比。兩者合併：CCF 取平均，突變數取幾何平均。
- **校正的範圍：**「These values reflect SNVs missed in detected subclones, not in subclones that remain undetected because of limited sequencing depth.」也就是說，只補「已偵測到的 subclone 裡漏掉的 SNV」，沒偵測到的 subclone 不補。
- **樣本篩選：** nrpcc ≥ 10（「to exclude tumors that would appear completely clonal simply because of a lack of power」）；normal 樣本的腫瘤污染 < 2%；沒有任何 artifact signature 活性；多樣本病例只取代表樣本。Methods 沒寫這些規則剛好得到 1,705 個。
- nrpcc = ρ·cov ／（ρ·ψt + (1−ρ)·ψn），ψn = 2（公式由 subagent 從亂碼重建）。
- 每個樣本的「subclonal 比例」怎麼定義，讀到的部分沒有明寫〔推論：subclonal SNV ÷ 全部 SNV〕。

**再分析和作者的差別：**

| 差別 | 作者 | 本實驗 |
|---|---|---|
| 統計量 | 平均 ± SD | 中位數、P10–P90 |
| 校正 | 校正後 | open 表的 `num_clonal_snvs`／`num_subclonal_snvs`（非整數期望值）；是否已校正，表的 README 沒寫 |
| 篩選 | nrpcc ≥ 10 ＋ 污染 < 2% ＋ 無 artifact signature | 只用 nrpcc ≥ 10 和 `is_preferred` |
| 樣本數 | 1,705 | 1,901 |

**直接比較（nrpcc ≥ 10，subclonal 比例的平均 ± SD）〔再分析〕：**

| 癌別 | 本實驗 | 作者 |
|---|---|---|
| Lung-SCC（n = 41） | 16.3 ± 12.4% | 6.1 ± 6.7% |
| Head-SCC（34） | 22.0 ± 16.5% | 9.7 ± 11.9% |
| Cervix-SCC（16） | 32.5 ± 17.2% | 20.6 ± 19.6% |
| Kidney-ChRCC（45） | 52.6 ± 21.3% | 45.2 ± 22.7% |
| Panc-Endocrine（84） | 52.1 ± 21.0% | 46 ± 24.7% |
| CNS-PiloAstro（67） | 55.4 ± 12.4% | 61.3 ± 14.8% |

- 癌別的高低順序一致，但數字對不上：低 subclonal 的鱗癌，本實驗高約 10 個百分點；pilocytic astrocytoma 反而低 6 個百分點。
- 校正只會「補回漏掉的 subclonal SNV」，應該讓 subclonal 比例變高。作者的鱗癌數字卻比本實驗低，所以差距不能只用「本實驗沒校正」解釋〔推論〕。原因未解：可能是篩選規則、「subclonal」的定義（例如 superclonal cluster 的處理）或 open 表與論文版本不同。
- **因此：** 本實驗的數字只能標「再分析，open 表」，不能和論文數字混用；要引用作者結論，用作者的平均 ± SD。
- **待查：** open 表欄位是否為校正後的值（PCAWG-11 的 README 或 Synapse 說明）；作者每個樣本的 subclonal 比例定義（Methods 後段未讀）。

## open 表的 SNV 數是不是校正後的值（2026-11-27）

**結論：不是。** open 表的 clonal＋subclonal 等於實際 call 到的 SNV 數，沒有補回漏掉的 SNV〔再分析〕。

- **文件：** 本機 `evolution_and_heterogeneity/README.md`、`subclonal_reconstruction/README.md` 只列檔名與存取權限，沒有欄位定義。WebSearch（關鍵字 `icgc_sample_annotations_summary_table`、`num_subclonal_snvs`、PCAWG-11 GitHub）沒找到說明。
- **檢查方法（看結果前寫定）：** 若有校正，subclone 會被補上期望的漏失 SNV（作者說平均 14%），所以表中總數會大於 MAF 實際 SNV 數，而且 subclonal 比例越高，超出越多。
- **資料：** ICGC consensus PASS MAF（`final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`），每個樣本數 `Variant_Type == SNP` 的列；1,950 個 ICGC 樣本對得上（TCGA 樣本不在 open MAF）。
- **結果：**

| 組別 | n | 表總數 ÷ MAF SNV 數（中位數） | P5–P95 |
|---|---|---|---|
| 沒有 subclone | 475 | 1.006 | 0.991–1.031 |
| 有 subclone | 1,475 | 1.002 | 0.976–1.023 |

| subclonal 比例 | n | 中位數 |
|---|---|---|
| 0–0.2 | 318 | 1.003 |
| 0.2–0.4 | 528 | 1.002 |
| 0.4–0.6 | 434 | 1.001 |
| 0.6–0.8 | 163 | 1.000 |
| 0.8–1.0 | 32 | 1.002 |

- 總數和實際 SNV 數幾乎相等，也不隨 subclonal 比例上升，所以表的數字是**未校正的觀察值**；非整數是因為每個 SNV 以機率分到各 cluster〔推論〕。少數比值 < 0.98 的樣本可能是 MNV 或過濾差異，未追。
- **對前一節的意義：** 未校正值的 subclonal 比例本該比校正後低，但本實驗的鱗癌（16.3%）反而比作者（6.1%）高。所以差距不是校正造成的，原因仍未解（篩選規則、subclonal 的定義、或論文用的 reconstruction 版本與 open 表不同）〔推論〕。
- 這也表示本實驗的比例和 diplosim「依深度抽 read 後測得到的比例」屬於同一類：都是沒校正的觀察值。
