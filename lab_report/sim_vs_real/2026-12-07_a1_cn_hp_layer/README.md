# A1：開拷貝數後，新舊模擬器在 HP 層和總 VAF 上和三株細胞比（2026-12-07）

**問題（12-02 週會第 3 項；使用者 2026-12-07 選方案 A1）：** diplosim（新）和 CONIPHER `tx_simulation`（原版）用同一套拷貝數參數，輸出和三株真實細胞（HG008、HCC1395、COLO829）哪裡像、哪裡不像？HP 資訊有沒有讓新版多出可比的量？

**真值來源：** 沒有真值；三株都是細胞株觀測。讀長：HG008、HCC1395 用 ONT bulk；COLO829 用 Sohn 2026 的 somatic SNV 表（Fiber-seq HiFi 呼叫）。輸入：一個 bulk sample。生成程式：本資料夾（公開於本 repo）。全部是〔再分析〕。

**用到的會議：** 12-02（R5、R6）、11-25（Q2）、11-04（N3）。

## 結論

1. **總 VAF：新舊兩條曲線幾乎重疊**（中位數 diplosim 0.432、CONIPHER 0.417）〔實測〕。這是預期的：diplosim 的樹、深度、alt 都照 CONIPHER 產生，HP 是之後才拆（`diplosim/docs/porting_map.md` §4）〔程式〕。所以在總 VAF 上分不出新舊。
2. **HP 層只有 diplosim 有。** CONIPHER 沒有 HP 輸出，這些量無法比較〔程式〕。
3. **diplosim 和 HCC1395 接近，和 HG008、COLO829 不像。** hVAF 中位數：diplosim 0.75、HCC1395 0.78、HG008 1.00、COLO829 1.00。HP 深度占比中位數：diplosim 0.69、HCC1395 0.83、HG008 0.58〔實測〕。
4. **差別多半不是來自拷貝數。** 細胞株幾乎都是主幹突變，模擬設定一半 SNV 在 subclone（`prop_truncal_snvs` 0.5），所以 hVAF 的差別主要來自樹與主幹比例〔推論〕。COLO829 的作者只留兩個 passage 都有的突變，也讓 hVAF 偏高〔論文〕。

## 能說明／不能說明

- **能：** 開拷貝數後，新舊在總 VAF 上沒差；新版多出的 HP 層統計和 HCC1395 接近，和 HG008、COLO829 有差。
- **不能：** 證明樹或演化過程對（N3）。不能說新版比原版「更逼真」：唯一的差別是 HP 層，而原版沒有這層，答案事先就知道（`research/literature/surveys/sim_validation_methods_2026-11-18/summary.md` 第 2 點）。三組各一株細胞株，每種癌 n=1。

## CN 參數（三組共用一套）

三株都沒有論文給出逐狀態比例，依使用者指示改用原始資料檔；COLO829 的 sCNV 總量用論文數字。

| 狀態（基因組比例） | HG008 | HCC1395 | COLO829 | 平均（模擬用） |
|---|---:|---:|---:|---:|
| 1+1 | 0.434 | 0.020 | 0.220 | 0.225 |
| 1+0 | 0.516 | 0.028 | 0.000 | 0.181 |
| LOH 且 ≥ 2 份（2+0、3+0…） | 0.031 | 0.535 | 0.266 | 0.277 |
| 沒有 LOH 的 gain | 0.019 | 0.410 | 0.514 | 0.315 |

- HG008：NIST CNV v0.6 PASS〔實測〕`lab_report/hg008_tree/2026-10-25_hg008_truth_tree_plausibility/tables/cn_class_genome.tsv`。
- HCC1395：ASCAT 5kHz 體染色體分段〔實測〕`lab_report/hcc1395/2026-10-30_ascat_hcc1395_5khz/tables/HCC1395_5khz.segments.txt`。
- COLO829：78% 有 sCNV〔論文〕P13；LOH 765 Mb（2 份 471、3–4 份 294）〔實測，ONT R10 批，不是 Sohn 那批〕`lab_report/hp_snv_ratio/2026-11-06_colo829_loss_events/README.md`；基因組 2,875 Mb；gain = 0.78 − LOH。
- 模擬器參數：`prop_pos_lost` 0.458、`prop_pos_gained` 0.315、`loss_events` = loss_B:cnloh_B 2:3、`gain_events` 預設、truncal CNA、不開 WGD。CONIPHER 沒有「同位置第二次 CNA」，兩邊都不開，所以「LOH 後再 gain」用 cnLOH 代替。
- 檢查：diplosim 100 次的狀態比例 gain 0.315、1+1 0.227、LOH ≥ 2 份 0.275、1+0 0.183〔實測〕，和目標一致。
- 其他固定值：3 clones、1,000 SNV、purity 1、40×、`prop_truncal_snvs` 0.5；各 100 個 seed（1–100）。

## 統計定義（`stats.py`）

X＝SNV 所在 HP，O＝另一條。只用有 HP tag 的 read。保留 X 上 alt ≥ 3、且 ≥ 90% tagged alt 在 X 的 SNV。

- hVAF＝X 上的 alt ÷ X 上的 read。
- HP 深度占比＝X 上的 read ÷（X＋O 上的 read）。
- 總 VAF＝全部 alt ÷ 全部 read（含未 tag）。
- COLO829 的 DP、AD 是比對到 SNV 那條 HP contig 的 read，只能算 hVAF。

## 結果（`stats_summary.tsv`）

```
source    stat     n      q10    q25    median q75    q90
HG008     hvaf     9840   0.500  0.926  1.000  1.000  1.000
HG008     share_x  9840   0.382  0.466  0.582  1.000  1.000
HG008     vaf      9840   0.304  0.405  0.500  0.909  1.000
HCC1395   hvaf     28563  0.254  0.412  0.778  0.978  1.000
HCC1395   share_x  28563  0.378  0.522  0.833  1.000  1.000
HCC1395   vaf      28563  0.186  0.274  0.424  0.639  0.966
COLO829   hvaf     44808  0.698  0.979  1.000  1.000  1.000
diplosim  hvaf     87955  0.231  0.412  0.750  1.000  1.000
diplosim  share_x  87955  0.379  0.487  0.688  1.000  1.000
diplosim  vaf      87955  0.150  0.264  0.432  0.636  1.000
CONIPHER  vaf      89262  0.133  0.241  0.417  0.615  1.000
```

圖：投影片 `report/2026_12_09_slides/` 第 9–12 頁（`gen_a1.py`）。

**三株 VAF 依拷貝數拆開（`vaf_by_cn.py` → `vaf_by_cn.tsv`，第 10 頁）〔實測〕：**
- HG008（9,840）：1+1 47%、LOH 剩 1 份 48.6%、LOH 剩 ≥ 2 份 1.7%、gain 2.7%。0.5 的峰主要是 1+1，1 的峰是 LOH 剩 1 份；0.5 附近也有 LOH 剩 1 份的 SNV，原因未查（subclone，或 p23 與 NIST 拷貝數不同）。
- HCC1395（25,588，有 ASCAT 的位點）：LOH 剩 ≥ 2 份 47.6%、gain 47.6%，VAF 散在 0.2–1。
- COLO829（44,808）：只有 hVAF；那條 HP 1 份 25.6%、2 份 65.6%、3 份 4.3%、≥ 4 份 4.5%；81% 的 hVAF 在 0.95–1。

**預期與實際：** 預期總 VAF 新舊相同；實際相同。預期 HP 層 diplosim 和真實有差；實際和 HCC1395 接近、和 HG008／COLO829 差在 hVAF＝1 的比例。

## 限制

- 模擬深度固定 40×，真實深度不同（HG008 約 45×、HCC1395 約 55×、COLO829 每條 HP 約 60×），會影響分布寬度。
- 真實資料有未 tag 的 read 與 phasing 錯誤（N1），模擬沒有。
- CN 逐位置獨立抽，沒有區段；同一段內不同 HP 的 SNV 不會連動（A2 要處理的缺口）。
- HG008 SNV 用 ClairS PASS，限 NIST CNV PASS 區段內（`hg008_ont_hp_counts_allcn.tsv`，12,263 個）。

## 指令

```
python3 lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/run_sims.py SIM_DIR 100     # 約 3 分鐘；CONIPHER 需 pandas、scipy（不要用 -I）
python3 lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_counts_allcn.py lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv --jobs 24
python3 lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/stats.py SIM_DIR
```
`run_sims.py` 用替身模組代替 CONIPHER 的 `IPython.display` 與 `graphviz`（只用來顯示、畫樹圖，不影響資料）。
