# 同癌別、truncal 比例相近時，樹形類別有沒有不同？TRACERx421 + TCGA（2026-11-30）

**問題（使用者 2026-11-30）：** 同一個癌別、truncal 比例相近時，直線、分支等不同樹形類別是否都會出現？反過來，不同樹形類別之間的 truncal 比例有沒有差？類別定義可以寬鬆。

**真值來源：** 兩份資料都沒有真值，都是重建出來的樹。TRACERx421 是多區域 short read WES，用 CONIPHER 重建（Frankell 2023，Zenodo 7822002 共用副本）；TCGA 是單一樣本 short read WES，用 PhyloWGS 重建，每個樣本取前 50 棵樹加權平均（Raynaud 2018 S1 Table）。兩份都只當參數與背景參考，不能當驗證參考。生成程式：`tools/truncal_vs_treeshape.py`，畫圖用 `plot.py`。全部結果是〔再分析〕。

**用到的會議：** 11-25（Q2、Q3、Q5）。

## 結論

1. **同癌別、同 truncal 區間裡，多種樹形都會出現。** 每個癌別的每個 truncal 三分位裡，都同時有 mixed 樹和 star 樹。直線樹很少：N ≥ 3 時，TRACERx 有 10／387 個，TCGA 有 137／2,429 個（約 6%）〔再分析〕。
2. **把 clone 數固定後，樹形和 truncal 比例只有弱相關，而且方向和「sweep → 主幹長 → 樹較直」相反。**
   - TCGA：19 個癌別合併後，分支樹的 truncal 排名比直線樹高 0.105（排名尺度 0–1，p = 0.0005）。5 個癌別顯著為正，沒有一個顯著為負。
   - TRACERx：沒有一致的差異。LUAD −0.21（p = 0.30），LUSC +0.07（p = 0.64）。星狀 vs 非星狀只在 LUSC 顯著（+0.15，p = 0.014）。
3. **N = 3（等於 diplosim 的 3 個 clone）時，真實資料的直線比例遠低於 diplosim。** TCGA 有 11%（122／1,125），TRACERx 有 28%（5／18），diplosim 是 66%。TCGA 在 truncal 低的三分位裡直線較多（16%），高的三分位裡較少（7.5%）〔再分析〕。這個差距可能部分來自重建：單一樣本時，兩個 subclone 的 CCF 加起來 > 1 才會被判成直線〔推論〕，所以這個數字不能直接當真實比例。
4. **對原問題的回答：** 在這兩份資料裡，truncal 比例不能決定樹形類別。比例相近的腫瘤，樹形各式各樣。看得到的相關很弱，而且主要出現在單一樣本重建的 TCGA；有多區域的 TRACERx 沒有一致方向。這是「在兩份 short read 重建資料裡沒看到強相關」，不是「已證明無關」。

## 方法（看結果前寫定，沒有調過）

- **Tree score**（Raynaud 2018 定義，`research/literature/papers/T20_raynaud_pancancer_ith_2018/fulltext.md:58-59`）= 1 − 葉節點平均深度 ÷（N − 1）。N 是 clone 數，包含 clonal（根）clone。直線樹 = 0；所有 subclone 都直接接在根上（星狀）= 1 − 1／(N − 1)。
- 定義 r = Tree score ÷ 該 N 的星狀最大值（0 = 直線，1 = 星狀）。類別：linear r < 0.25；mixed 0.25–0.75；star r > 0.75。N = 3 時實際只有兩種樹（r = 0 或 1）；TCGA 的 N = 3 mixed 表示前 50 棵樹意見不一。
- TRACERx：N = 預設樹（`derived_tsv/tree_edges.tsv`）的節點數，Tree score 由邊算出；truncal = 1 − perc_subclonal；分 LUAD（219）、LUSC（123），Other 只放進合併。
- TCGA：N = round(number of clones)，只留 |N − round| < 0.25；Tree score 用作者發表的值；truncal = clonal ÷（clonal + subclonal），且 clonal + subclonal ≥ 20；只看 N ≥ 3 樣本數 ≥ 30 的癌別（19 個）。
- 只看 N ≥ 3（N ≤ 2 一定是直線）。N 分層：TRACERx 3、4、5、6–7、8–10、11–15、16+；TCGA 3、4、5、6+。
- A：各癌別內依 truncal 三分位數類別（N ≥ 3 全部，以及 N = 3）。
- B：癌別 × N 層內，比較 linear 和非 linear 的 truncal 排名。統計量是各層的「層內 truncal 排名 ÷ (n+1)，非 linear 平均減 linear 平均」，再用 n_lin × n_non ÷ n 加權平均。在層內打亂標籤 2,000 次（seed 1），p 下限 1／2001 ≈ 0.0005。star vs 非 star 用同樣方法。
- 指令：
  ```
  python3 -I tools/truncal_vs_treeshape.py /big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002 \
    /big8_disk/boyu114/benchmark_data/TCGA_Raynaud2018/tsv_s008/1_Sheet1.tsv lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape
  python3 lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/plot.py lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape
  ```
  （plot.py 需要 matplotlib，matplotlib 裝在 user site，所以不加 `-I`；它只讀本資料夾的 TSV。）

## 結果

![左：N = 3 各 truncal 三分位的類別比例（虛線 = diplosim 直線 66%）；中：N ≥ 3；右：同癌別、同 N 層內的分層檢定](class_by_truncal.png)

`stratified_tests.tsv`（重點列；diff > 0 表示分支樹或星狀樹的 truncal 較高）：

| 資料 | 癌別 | n | 非 linear − linear | p | star − 非 star | p |
|---|---|---:|---:|---:|---:|---:|
| TRACERx | LUAD | 219 | −0.208 | 0.30 | +0.023 | 0.66 |
| TRACERx | LUSC | 123 | +0.070 | 0.64 | +0.147 | 0.014 |
| TRACERx | 合併（癌別 × N） | 342 | −0.035 | 0.76 | +0.072 | 0.070 |
| TCGA | 合併（19 癌別 × N） | 2,267 | +0.105 | 0.0005 | +0.045 | 0.001 |

TCGA 各癌別：「非 linear − linear」顯著為正的有 BLCA、KIRC、LGG、LUSC、STAD（p < 0.05），沒有顯著為負的。有 5 個癌別（ACC、LUAD、PAAD、PRAD、TGCT）在 N ≥ 3 時完全沒有直線樹，無法比較。

`class_by_truncal_tertile.tsv`（全部癌別合併）：

```
dataset  type  N_set  tertile  truncal_range  n    linear  mixed  star
TRACERx  ALL   N>=3   T1_low   0.08-0.54      129  0       75     54
TRACERx  ALL   N>=3   T3_high  0.80-0.97      129  6       84     39
TCGA     ALL   N=3    T1_low   0.00-0.33      375  61      75     239
TCGA     ALL   N=3    T2_mid   0.33-0.69      375  33      69     273
TCGA     ALL   N=3    T3_high  0.69-1.00      375  28      65     282
```

`per_tumour_tracerx.tsv` 前幾行：

```
id	type	N	tree_score	r	class	truncal
CRUK0005	LUAD	15	0.481	0.518	mixed	0.194
CRUK0057	LUAD	6	0.450	0.562	mixed	0.678
```

其他檔：`per_sample_tcga.tsv`、`truncal_by_class_stratum.tsv`（每個癌別 × N 層，各類別的樣本數與 truncal 中位數）。

## 預期與實際

- 預期（sweep 假說）：truncal 高的腫瘤樹較直。實際：TRACERx 沒有一致方向；TCGA 方向相反（分支樹的 truncal 略高），效應小。
- 預期直線樹在 N = 3 時不少（diplosim 66%，CONIPHER 模擬器的來源）。實際：TCGA 11%、TRACERx 28%。這也符合 Dentro 2021 報告的「兩個 subclone 是兄弟的機率是親子的 3.11 倍」〔論文〕`research/literature/surveys/truncal_rate_timing_2026-11-26/dentro2021_check.md:16`。

## 能說明／不能說明

- **能說明：** 在這兩份重建資料裡，同癌別、同 truncal 區間內，樹形類別各式各樣，所以 truncal 比例不能決定樹形。固定 clone 數後，兩者最多只有弱相關。
- **不能說明：**
  - **真值。** 兩份都是重建樹。樹形判定和 clonal 判定都受重建方法影響（Liu 2020 的再分析顯示，同一腫瘤只換 pipeline，clone 數和 clonal 比例就會一起變，`../2026-11-28_liu2020_truncal_vs_subclones/`）。TCGA 的正向相關可能是方法效應〔推論〕：單一樣本重建時，CCF 大的 subclone 會被判成直線，而 subclone 的大小也會影響 clonal 群怎麼切。
  - **因果。** 只是相關。
  - **TRACERx 直線樹太少**（N ≥ 3 只有 10 個），「linear vs 非 linear」的檢定力很低；比較可靠的是 mixed vs star。
  - **long read、單細胞層級**：這裡沒有。單細胞的對照見論文線（`research/literature/surveys/truncal_vs_treeshape_2026-11-30/`）。
- **對 diplosim（給週會，不是決定）：** (a) 樹形和 truncal 比例獨立抽，在這兩份資料裡沒有被否定。(b) diplosim 在 N = 3 時直線 66%，和真實重建資料（11–28%）差很多；這是新的、可能更重要的落差，但要先排除重建偏差，才能判斷該不該改。這一點要帶到週會。
