# 評估規則（2026-12-15 16:00 寫定，開跑前；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- 資料：`base/run.sh <set> <seed0>`。diplosim readseed-20261214 06d05a7（`/bip8_disk/boyu114/autoexp_20261215_data/bin/diplosim_rs`，md5 dd29c3e7），設定同上一輪 H3（hsdf）：完整 read 模式、壞 read 7% 後丟掉（`--drop-bad-reads`）、好 read 錯誤 0.014／0.003、`--site-error-disp 6 --depth-disp 0.2`、36 kb、5.3／Mb、40×、purity 1、1000 SNV、HP 錯標 0.002。轉檔 `tools/diplosim_to_haploclone.py`。
- 基線：A7（`autoexp/20261214/a7/sc7od_na.py`，`A7_RV=4.72`，arm `a7c`）；參照 SC7（`autoexp/20261213b/r3/sc7_na.py`）。E 0.016、eps 0.014。
- 評分：`autoexp/20261214/bin/score_set.py <set_dir> <seed0> <armA> <armB> <setting>`（exact、compat、k、o2o，逐 K 與合計，McNemar）。
- 新特徵（indel／MNV 標記等）在 diplosim 新 branch、預設關；同一棵樹有沒有特徵用同一個 seed；預設輸出必須逐位元不變（cmp）。
- 第二線另一個評估單位：CCF 差設計樹（`lab_report/haploclone_reconstruction/2026-12-15_ccf_gap_limit/` 的設計，CCF 差 0.02–0.30、大 clone 250／小 clone 25、每格 20 seed），量「合併」比例；只當描述與中間量，不判採用。

## 怎麼判斷一個做法有用
- **主指標：** 整棵樹全對（exact）。
- **觀察指標：** 相容集合（compat）、群數對（k）、K=3／4／5 子集全對。容忍：相容集合退步不超過 max(3, 1 倍讀數重抽雜訊 SD)（上一輪意外 8：容忍 3 小於雜訊 5.5，所以改成依雜訊）；K 子集全對任一減少 ≤ 2。主指標與觀察指標衝突時以主指標為準，但觀察指標超出容忍就不採用；兩者都寫進 REVIEW。
- **雜訊：** 開場量兩種，結果追加在檔尾：(a) 切分雜訊：調參組 seed mod 3 三份，A7 全對的份間全距；(b) 讀數重抽雜訊：同一組樹用 `--read-seed` 1／2／3 重抽 read，A7 全對與相容集合的 SD。
- **採用門檻：** 調參組比 A7 全對多 ≥ max(4, 切分全距 + 1, 2 × 讀數重抽 SD)，且配對 McNemar p < 0.05；觀察指標在容忍內。
- **比較用的切分：** 每個做法都在同一組調參樹（seed 3001–3120）上配對比較；讀數重抽雜訊用同樣 3 個 read seed。
- **貢獻 vs 一般改進：**
  - 貢獻：新的 long read 資訊或用法——同讀數配對的方向性（單向不一致）、逐 read 品質（從 read 自己的生殖系位點）、indel／MNV／SV 當配對標記、read 層甲基化。
  - 一般改進：群數準則的門檻或多重檢定方式、先驗、解碼、調參、校準、加速、換 seed。
  - 消融時兩類分開報。
- **保留組：** 1 份，seed 9241–9360（K 3／4／5 各 40），新 seed、同設定。只做 1 次最終判定，規則同調參組。要開第二份，在檔尾追加理由且一律換新 seed（上一輪教訓）。
- **受保護檔案：** 評分腳本（`autoexp/20261214/bin/{score,score_set,feasible_trees}.py`）、基線（`autoexp/20261213b/r3/{sc7,sc7_na}.py`、`autoexp/20261214/a7/{sc7od,sc7od_na}.py`）、diplosim 執行檔、`base/run.sh`。雜湊存 `protected.sha256`。
- **護欄怎麼判：** 調參組 120 棵合併判，另報 K 子集；PacBio 型（好 read 0.004／0.0016、無壞 read、無位點變異）只描述不判定（Rv 沒有 PacBio 校準，上一輪限制）。

## 探索軌（門檻見 skill 的 outer.md）
- 現有分數：A7 的逐棵全對與 MAP 樹的對數似然。
- 調參資料：調參組。
- 容忍差距 T：開場從 A7 的 2–3 個典型改動（Rv × 0.5、E × 1.5、bootstrap 次數減半）量全對變化的中位數，追加在檔尾。

## EDA 檢查（開場跑，寫結果）
- 評估單位與切分：以 diplosim seed 為單位；調參組 3001–3120（上一輪也用作調參組，A7 是在它上面選的 → 本輪基線在調參組上可能偏高，判定以保留組為準）；保留組 9241–9360 從沒用過（上一輪用到 9240）。
- 缺值：配對表沒列的 SNV 對 = 沒有共同 read，不是 0。模擬沒有假 SNV，結論標「無假 SNV」。
- 表面差異（`eda/read_stats.txt` vs `eda/sim_stats.txt`）：真實 ONT 蓋到 ≥2 SNV 的 read 14.0%，模擬 9.1%；≥3 是 4 倍（成簇，同一事件）；真實 subclonal SNV 有 alt-alt 夥伴 8.4%，模擬 14.7%。依賴配對量的結論要分「模擬」與「真實」報；配對方法在真實資料可能拿到較少訊號。
- 單筆敏感度：報拿掉被讀數重抽翻轉的樹之後的版本（讀數重抽三次中全對不一致的樹）。

## 資料與參數來源
- 真實校準只用 HG008（共用副本）。錯誤率、Rv（4.72）沿用上一輪，不在本輪重調。
- 調參只用調參組；保留組在判定前不看。

## 已知的評估漏洞
- **循環**：A7 的過度分散模型和 diplosim 的雜訊機制同形（上一輪限制）。新做法若用到逐 read 錯誤率，diplosim 的壞 read 是「整條 read 一個錯誤率」，和真實的局部錯誤可能不同；採用前在真實 HG008 上量 read 自估錯誤率和實際錯誤的一致度。
- **新標記密度**：indel／MNV／SV 標記的密度與錯誤率必須用 HG008 實測值；更高密度只算上限。
- **調參組重用**：A7 在 3001–3120 上選出，基線數字可能偏樂觀，對新做法不利，不會造成假陽性。
