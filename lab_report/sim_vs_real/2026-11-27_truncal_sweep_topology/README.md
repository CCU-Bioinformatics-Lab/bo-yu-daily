# 只調 truncal 比例（0.37–0.90），看 diplosim 真值樹的拓樸（2026-11-27）

**問題（使用者 2026-11-27，週報第 8 頁）：** 固定其他參數，只讓 truncal 比例在 0.37–0.90 之間變，模擬 10,000 次，樹的拓樸怎麼分布？

**比較對象：** 模擬器直接產生的**真值樹**（Q3），沒有重建。

**用到的會議：** 11-25（Q3、Q5）。

## 結論

1. **拓樸和 truncal 比例無關。** 3 個 clone 只有兩種拓樸：直線（main → A → B）66.2%、分支（main → A、main → B）33.8%。五個比例區間的直線比例都在 64.3–67.4%〔實測〕。
2. **subclone 的 CCF 也和比例無關。** 較大 subclone 的 CCF 中位數 0.62–0.64，較小的 0.22–0.24，各區間幾乎相同〔實測〕。
3. **只有每個 subclone 的 SNV 數跟著變。** 中位數從 285 個（比例 0.37–0.48）降到 72 個（0.80–0.90）〔實測〕。
4. **原因〔程式〕：** diplosim 先產生樹（`diplosim/src/topology.rs:109` `simulate_topology`），再切 SNV（`diplosim/src/evolution.rs:273` `snv_assignment`）。truncal 比例只在第二步用到，所以不會改樹形或 CCF。
5. **意義〔推論〕：** 在 diplosim 裡，truncal 比例只改「每個 subclone 有幾個 SNV」，也就是之後重建時 subclone 好不好認，不改演化樹本身。這和真實腫瘤「突變數量不決定後代」的方向一致（`research/literature/surveys/truncal_rate_timing_2026-11-26/summary.md` 第 6 節），但原因不同：diplosim 是程式順序造成的，真實腫瘤是 driver 等因素決定的。

## 設定

- 固定：3 個 clone、1,000 個 SNV、深度 40、purity 1.0（`fixed-sim-params`），HP 各半（預設），沒有 CNA。
- 變動：每個 seed 用 `random.Random(seed).uniform(0.37, 0.90)` 抽一個 truncal 比例。範圍取 PCAWG 全部樣本 nrpcc ≥ 10 的 P10–P90（`../2026-11-27_pcawg_truncal_by_histology/`）。
- seed 1–10,000；3 次失敗（重複位置停止，seed 5585、6633、9746），成功 9,997 次。
- 指令：
  ```
  python3 -I tools/diplosim_truncal_sweep.py diplosim/target/release/diplosim 1 10000 0.37 0.90 \
    lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology/sweep_10000.tsv -- \
    --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0
  ```
- 拓樸規則：main clone 有 2 個子 clone = 分支；1 個 = 直線。

## 結果

`summary_by_bin.tsv`（每列是一個 truncal 比例區間）：

| 比例區間 | n | 直線 | 分支 | 直線 % | 每個 subclone 的 SNV 數（中位數） | 較大 subclone CCF（中位數） | 較小 subclone CCF（中位數） |
|---|---|---|---|---|---|---|---|
| 0.37–0.48 | 2,176 | 1,458 | 718 | 67.0 | 285 | 0.629 | 0.230 |
| 0.48–0.59 | 2,059 | 1,323 | 736 | 64.3 | 231 | 0.639 | 0.219 |
| 0.59–0.69 | 1,885 | 1,255 | 630 | 66.6 | 180 | 0.624 | 0.236 |
| 0.69–0.80 | 2,066 | 1,366 | 700 | 66.1 | 127 | 0.623 | 0.216 |
| 0.80–0.90 | 1,811 | 1,220 | 591 | 67.4 | 72 | 0.629 | 0.231 |
| 全部 | 9,997 | 6,622 | 3,375 | 66.2 | 151 | 0.629 | 0.226 |

`sweep_10000.tsv` 前幾行：

```
seed	prop_truncal	shape	truncal_snvs	sub_snvs	sub_ccf
1	0.4412	linear	442	2,556	0.698,0.487
2	0.8767	linear	877	12,111	0.579,0.312
3	0.4961	linear	497	275,228	0.274,0.167
```

（`sub_snvs`、`sub_ccf` 依 CCF 由大到小，逗號分開。）

**預期與實際：** 預期拓樸不變（讀程式後），實際相符。直線約 2／3 是 CONIPHER `make_tree` 加隨機修剪的結果，不是生物設定。

## 能說明／不能說明

- **能說明：** diplosim 的 truncal 比例只影響 subclone 的 SNV 數，不影響真值樹的拓樸與 CCF。
- **不能說明：** 真實腫瘤的拓樸分布；也沒有重建，所以不能說比例怎麼影響「重建出的樹」。SNV 數變少會讓 subclone 更難重建，這一步沒跑（haploclone 新實驗暫停中）。
