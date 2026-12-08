# Morita 2020 單細胞樹：樹形類別 vs bulk truncal 比例（第 9 頁的同一套統計，2026-11-30）

**結論：** 和 TCGA／TRACERx 不同，Morita 的樹大多是直線，而且 truncal 越高、直線越多。N = 3 時，19 棵樹裡有 18 棵是直線（95%）。N ≥ 3 時，各 truncal 三分位的直線比例是 13% → 55% → 91%。固定 clone 數後，非直線樹的 truncal 排名比直線樹低 0.335（p = 0.001）〔再分析〕。但這個相關有一大部分是算法造成的：兩個 sibling clone 的 VAF 加起來不能超過 parent，所以分支樹在「VAF ≥ 一半最大值」規則下，最多只有一個 sibling 會被算成 clonal〔推論〕。不能當作「sweep 造成直線」的證據。

- 真值來源：沒有真值。樹是 Morita 作者用 SCITE 從 Tapestri 單細胞基因型推出的突變樹（基因層級），經 TreeMHN 轉存。truncal 來自同一位病人的 bulk VAF（論文 Supplementary Data 1）。
- 技術：Tapestri 標靶 panel（只有 driver 基因），short read，AML 123 位病人。不是 long read；屬於需求表允許的單細胞例外，只當旁證。
- 生成程式：`Rscript tools/sc_panel_export.R morita <AML_tree_obj.RData> <dir>` → `python3 -I tools/morita_truncal_vs_treeshape.py <dir>/morita_trees.tsv /big8_disk/boyu114/benchmark_data/Morita2020_AML_scDNA/raw/Morita2020_SupplementaryData1.xlsx lab_report/sim_vs_real/2026-11-30_morita2020_truncal_vs_treeshape`
- 用到的會議：11-25（Q2、Q3）。

## 方法（看結果前寫定）

- 每個突變節點算一個 clone，root 是正常細胞。root 只能有一個子節點（單一 founder），否則算 polyclonal 排除。N = 突變節點數，只留 N ≥ 3。
- Tree score、r、類別和 `tools/truncal_vs_treeshape.py` 完全相同（直接呼叫）。N = 3 時，直線 = A→B→C，分支 = A→{B, C}。
- truncal = bulk VAF ≥ 0.5 × 最大 VAF 的基因比例；樹上每個基因都要有 bulk VAF。
- 三分位與分層檢定（N 層：3、4、5+；2,000 次，seed 1）同第 9 頁的程式。

## 結果

`filter_log.tsv`：123 棵樹 → 保留 56 棵（N < 3：23；polyclonal：13；缺 bulk VAF：31）。

`class_by_truncal_tertile.tsv`：

```
N_set  tertile  truncal_range  n   linear  mixed  star
N>=3   T1_low   0.20-0.40      15  2       8      5
N>=3   T2_mid   0.50-0.71      20  11      8      1
N>=3   T3_high  0.75-1.00      21  19      2      0
N=3    T1_low   0.33           2   1       0      1
N=3    T2_mid   0.67           5   5       0      0
N=3    T3_high  1.00           12  12      0      0
```

`stratified_tests.tsv`：非 linear − linear = −0.335（n = 56，p = 0.001）；star − 非 star = −0.325（p = 0.005）。

## 預期與實際

- 預期：如果像 TCGA，直線少、和 truncal 只有弱相關。
- 實際：直線很多（N = 3 時 95%，TCGA 11%、TRACERx 28%、diplosim 66%），而且和 bulk truncal 強相關，方向和 TCGA 相反。

## 能說明／不能說明

- 能：在 driver panel 單細胞樹裡，3 個突變的樹幾乎都是直線。這說明「N = 3 時直線多少」很依賴資料類型和建樹方法〔推論〕。
- 不能：
  - **truncal 和樹形不是獨立量測。** 分支樹的兩個 sibling，VAF 總和 ≤ parent，所以至少一個 < 一半最大值，bulk truncal 上限是 2／3；直線樹沒有這個上限。表裡 N = 3 的 truncal = 1.00 全是直線，正是這個限制〔推論〕。
  - **N 的定義不同。** 這裡一個 clone = 一個 driver 基因；TCGA／TRACERx 的 clone 是 SNV 群。數值不能直接比大小。
  - **樣本少**：N = 3 只有 19 棵，低三分位只有 2 棵。
  - 只有 AML、只有 driver；SCITE 對低頻細胞群的偵測有限。
