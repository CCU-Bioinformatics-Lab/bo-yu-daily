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
