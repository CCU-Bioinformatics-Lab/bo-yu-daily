# LOG autoexp 20261210b

## 開場（17:52–17:56）
- 新 branch `autoexp/20261210b`、tag `autoexp-start-20261210b`；凍結 binary 在 `autoexp_20261210b_data/bin/`（diplosim realism-20261210 5d21911、haploclone_base）。
- 開場檢查見 PROTOCOL 追加 1。全開設定的單棵試跑（seed 101，沒有提高密度）：預先分群 5 群，hVAF 0.997／0.917 兩群 → 主幹被切開，和上一輪一致。

## 主線 (A) 嘗試 A0：消融基線（無雜訊 vs 全開，seed 組 O＝100）
- 預期：全開時主幹切開在多數樹出現（上一輪 8–10／10），compat_ok 明顯掉；無雜訊時 compat_ok 高、主幹幾乎不被切開。
- 其他解釋：密度壓縮（30／Mb）本身或 gamma／cis 改變了位置與 pairs 結構，影響 C4 樹項；所以每項都還要單獨開。
- 放棄條件：全開與無雜訊的 compat_ok 差 < 0.10 且主幹切開差 < 0.10 → 雜訊整體對建樹沒有影響，逐項消融只報描述，`--noise-profile` 的依據改成「資料逼真度」(B)。
- 重跑：`.claude/skills/autoexp/scripts/job run abl_none_o100 -- bash autoexp/20261210b/abl/run_cfg.sh none_o100 100 ""`；全開把第三個參數換成全開旗標（PROTOCOL (A) 真值參數）。

## 第二線 (B) B0：COLO829 逐位點表
- 做法：上一輪 bulk 流程（`autoexp/20261210b/bulk/{prep,worker}_colo829.py`，只換真值 VCF、phased germline、CRAM 路徑；NYGC 真值沒有 bed，用全部 chr1–22、X）。42,993 SNV，約 247 萬 phased het。
- 重跑：`python3 autoexp/20261210b/bulk/prep_colo829.py COLO829 && job run colo829_tab -- bash autoexp/20261210b/bulk/run_colo829.sh`。

### 17:57 A0 結果（`abl/summ.py none_o100 all_o100`）
| 設定 | 棵數 | 群數對 | compat_ok | 主幹切開 | 多切 | 少切 | 樹完全對 | 群對關係 |
|---|---|---|---|---|---|---|---|---|
| 無雜訊 | 79 | 35 | 35 | 0 | 17 | 11 | 30 | 292／305 |
| 全開 | 80 | 24 | 16 | **80** | 70 | 2 | 13 | 525／575 |
- 各格 compat_ok（N3d40／N3d60／N5d40／N5d60）：無雜訊 14／18／0／3；全開 3／1／8／4。N5 在全開反而變多：主幹多切一群剛好抵掉原本的少切，是巧合，不是改善 → 判斷看 N3 格與「主幹切開」「多切」。
- 沒觸發放棄條件；逐項消融（abl_batch2）已開跑。
- 資源修正：haploclone 不受 RAYON_NUM_THREADS 限制，每棵約用 5–6 核；PAR 16 × 2 個 job 時負載衝到 190 → 停掉 abl_batch、改 PAR＝5 重跑（`job run abl_batch2 -- env PAR=5 bash autoexp/20261210b/abl/run_all.sh`）。被停掉的半成品移到 `autoexp_20261210b_data/trash/`。
