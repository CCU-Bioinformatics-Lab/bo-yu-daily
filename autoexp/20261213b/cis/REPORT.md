（子代理原文，B1：diplosim 成簇 SNV 共用讀數＋對重建的影響，2026-12-13；主代理未改寫）

## 結論
- **偵測得到的影響很小，不顯著。** 40 棵樹（K=3），cis 0.07 時，「把共用讀數的 SNV 當成獨立」在 exact（多數決）上只比沒有 cis 少 2 棵：19 → 17（成對 0:2，p 0.5）。共用讀數版和現行獨立讀數版一樣是 17，K 對 31–32，K 沒有被切多。失敗主因仍是切太少（每 120 次約 21–24 次）。
- **x1 預測的方向在 cis 0.3 的壓力測試裡看得到，但仍不顯著。** 共用讀數版 exact 15（相對 uni 0:4，p 0.12），切太多 9／120 次（uni 3 次）。
- **合併修正（1 kb 內同 HP 事件縮成一個單位，只用第一個 SNV 的計數，之後展開）幾乎沒效果。** 0.07 時共用版 17 → 18、獨立版 17 → 19；0.3 時共用版 15 → 17。全部 p ≥ 0.5。
- **逼真度：方向對了，但共用版做得太徹底。** 群內 VAF 變異比（x1 定義，10 seed，約 70 群、每群 ≥3 SNV）：獨立讀數 0.51；共用讀數 0；HG008 ONT 0.10、UL 0.15、PacBio 約 0。真實值在兩者之間，接近共用；ONT 剩下的變異推測來自每條 read 的錯誤（未模擬）。

## diplosim 改動
- 分支 `cis-shared-reads-20261213b`，worktree `/bip8_disk/boyu114/autoexp_20261213b_data/src/diplosim_cis`，commit `153d140`（功能）、`1e09c3c`（DECISIONS.md）。沒有 push、merge、co-author 行。
- 新旗標 `--cis-shared-reads`（預設關）：衛星 SNV 沿用錨點的 depth、alt 數和 HP 拆法（只在每個 clone 基因型相同時共用；無 CN 事件時一定相同）。`_pairs.tsv` 同群配對 11＝該 HP alt 數、00＝ref 數；群內與群外 SNV 的配對複製錨點那一對的計數。`--pair-read-error` 在 RNG stream 10 重抽。開啟時 `_info.tsv` 記 `cis_shared_reads`。
- 不加旗標時 3 組參數 × 3 seed 和 main `d3e4d2c` 逐位元相同。`cargo test --release` 35 全過（新增 1）。測試執行檔 `/bip8_disk/boyu114/autoexp_20261213b_data/cis/bin/diplosim_cis`。

## 檔案
- `autoexp/20261213b/cis/`：`run.sh`、`collapse.py`、`expand.py`、`sim_focus_vaf.py`、`score_cis.py`；結果 `score.txt`、`focus_vaf_sim.txt`、`focus_vaf_hg008_recheck.txt`。
- 資料 `/bip8_disk/boyu114/autoexp_20261213b_data/cis/{uni,ind,shr,ind_col,shr_col,ind30,shr30,ind30_col,shr30_col}/s50xx`（中間檔未刪）。

## 要注意的地方
- 合併修正用觀測 HP：0.07 時平均每棵 59 個多 SNV 事件，58 個只含同一 clone。haploclone 不受影響，應是 7% 衛星太少，不足以拉動預先分群。
- x1 的「0.10–0.15」是兩個中位數相除；逐群比值中位數 0.15（ONT）、0.02（PacBio）、0.24（UL），平均 > 1.5（長尾）。HG008 有 exp＝0 的群（VAF 1），x1 的 focus_vaf.py 算出 NaN；重算時排除。
- 建議：保留旗標當選項（預設關）；現在不必改 haploclone。

## 重跑（在 /bip8_disk/boyu114/main_work）
1. `AUTOEXP_JOBS=autoexp/20261213b/jobs .claude/skills/autoexp/scripts/job run cis_run -- bash autoexp/20261213b/cis/run.sh`（約 12 分鐘）
2. `... job run cis_run30 -- bash autoexp/20261213b/cis/run.sh ind30 shr30`
3. `python3 autoexp/20261213b/cis/score_cis.py > autoexp/20261213b/cis/score.txt`
4. `python3 autoexp/20261213b/cis/sim_focus_vaf.py <arm> $(seq -f "/bip8_disk/boyu114/autoexp_20261213b_data/cis/<arm>/s%g/sim" 5001 5010)`
5. `cd /bip8_disk/boyu114/autoexp_20261213b_data/src/diplosim_cis && cargo test --release`
