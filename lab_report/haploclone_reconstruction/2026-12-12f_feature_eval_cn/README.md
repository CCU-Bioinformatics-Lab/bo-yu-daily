# 特徵檢查 3：拷貝數區域裡重測 HP 和讀數配對（2026-12-12，計畫先寫定）

**使用者 2026-12-12：** 「在拷貝數區域重測 HP 和讀數配對」。檢查 1、2 全是 1+1。

**設定（看結果前寫定）：**
- 同 50 棵樹（直線 25＋分支 25）：用 `--design` 照 1+1 那批的真值（樹形、CCF、每個 clone 的 SNV 數）重建，再加主幹拷貝數事件，比例照 CONIPHER 預設：gain 0.5（gain_A／gain_B／gain_both 各三分之一）、loss 0.3（loss_B、cnloh_B 各半），只放主幹（CONIPHER 預設）。`--cn-contiguous`（拷貝數連成片段）。SNV 位置與讀數由 seed 重新抽，所以不是逐位元同一份資料。
- 讀數配對照拷貝走：`--pair-copy-reads --pair-copy-tree`；讀長 20 kb、每 Mb 5 個 SNV；沒有讀錯。其他固定參數同前（3 clone、1000 SNV、purity 1.0、40×）。
- 轉檔用 `autoexp/20261211b/convert4.py`（每個 SNV 帶片段狀態；segments.tsv 有各片段拷貝數）。
- 三組：nohp（data.tsv）、hp（HP 預先分群）、hpp（hp＋讀數配對）。haploclone main `a4fb55f`（預設預先分群，不開 `--precluster-segstate`）。
- 主指標：整棵樹全對（分直線／分支）；hp vs nohp、hpp vs hp 各做配對 McNemar，p < 0.05 算有用。另和 1+1 結果並列（4／19／28 of 50）。
- 重跑：`bash run.sh`；`python3 score.py > summary.txt`。

## 結果（`summary.txt`、`why_hp.txt`）〔實測〕
| 整棵樹全對（50 棵） | 1+1（檢查 1、2） | 拷貝數區域 |
|---|---|---|
| 不給 HP | 4 | 5 |
| 給 HP | 19 | **14**（vs 不給 HP 12:3，p 0.035） |
| 給 HP＋讀數配對 | 28 | **24**（vs 給 HP 10:0，p 0.002） |

依樹形：直線 不給 HP 1 → 給 HP 12 → ＋配對 14（共 25）；分支 4 → 2 → 10（共 25）。

- **HP 在拷貝數區域仍有用，但效果變小**（合計 p 0.035；直線樹 1 → 12 很清楚；分支樹 HP 單獨沒幫上）。
- **讀數配對在拷貝數區域仍有用**（10:0，p 0.002；分支樹 2 → 10），配對照拷貝走（`--pair-copy-tree`）。
- **給 HP 掉分的原因：** 1+1 對、拷貝數區域錯的有 7 棵：SNV 分錯 3、樹形錯 4。分錯的 SNV 有 70% 在自己 HP 被 gain 的片段（全部 SNV 只有 47%）→ gain 後突變有 1 份或 2 份，VAF 換算 CCF 時份數猜錯，SNV 被分到錯的群。haploclone main 的預先分群沒有開 `--precluster-segstate`（branch，預設關），對這類多重性處理較弱。
- 限制：拷貝數事件只放主幹；SNV 位置與讀數由 seed 重抽，和 1+1 不是逐位元同一份資料；每棵 1 個 haploclone seed。

### 追加：預先分群改用 `--precluster-segstate`（使用者 2026-12-12「用 segstate 加跑那兩組」）
- haploclone branch `precluster-segstate-20261211c`（`c2b80d3` = main `a4fb55f` ＋ 這個選項，預設關），開 `--precluster-segstate`；同一份拷貝數輸入。兩組：hps（給 HP＋segstate）、hpps（再加讀數配對）。和 hp、hpp 配對比較，判準同上。
- 重跑：`bash run_seg.sh`；`python3 score_seg.py > summary_seg.txt`。
- **結果（`summary_seg.txt`）〔實測〕：**

| 拷貝數區域（50 棵） | 預設預先分群 | segstate | 配對 |
|---|---|---|---|
| 分群一對一：給 HP | 27 | **34** | 8:1，p 0.039 |
| 整棵樹全對：給 HP | 14 | 21 | 10:3，p 0.09 |
| 整棵樹全對：＋讀數配對 | 24 | **29** | 7:2，p 0.18 |

  - segstate 把拷貝數區域的分群救回到 1+1 的水準（一對一 34 vs 1+1 的 33）；整棵樹全對 ＋配對 29，和 1+1 的 28 相當。
  - 整棵樹全對的提升方向一致但未達 p < 0.05（50 棵、一次 seed）；分群（一對一）的提升顯著。
  - 結論：拷貝數區域的掉分主要來自預先分群的份數換算，segstate 可以補回。使用者 2026-12-12 決定合併：haploclone main 本地 fast-forward 到 `c2b80d3`（未 push），選項預設關。
