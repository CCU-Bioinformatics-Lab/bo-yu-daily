（子代理原文，S1：SV 校準＋SV–SNV 連結 oracle，2026-12-13；主代理未改寫）

## S1 報告（SV 校準＋SV–SNV 連結 oracle）

**結論：照真實 SV 數放，8 棵排樹失敗樹中有 0 棵得到新的兄弟連結**（三種讀長都是 0／8）。依卡片的放棄條件，第二線（SV 當 clone 標記）只剩上限價值。要放到 10 倍真實數（260 個），才有 3／8（20 kb）、0／8（36 kb）、1／8（111 kb）。分群失敗的 17 棵在真實數下也是 0／17 得到新連結。

### 1. 真實 SV 數量
**HG008 NIST v0.6 draft（GRCh38 PASS）**：211 筆記錄，BND 成對只算一次後是 175 個事件。
- clonal 146、subclonal 29，subclonal 佔 17%。
- subclonal 依類型：會改拷貝數的（DEL／DUP）20 個，中位 VAF 0.14；不改拷貝數的（倒位）5 個；其餘 4 個。另有 9 個 VAF < 5% 被濾掉的。

**8 株選殖株**（每株的 Severus somatic VCF，PacBio；PASS、VAF ≥ 0.25 才算帶有，跨株位置差 ≤ 1 kb 視為同一個 SV）：
- 共 307 群：truncal 66、private 130、不符合樹的組合 94（多半是 call 漏掉或假陽性；把 VAF 低於 0.25 的弱 call 也算進來後，其中 21 群變成 truncal）。
- 落在樹內部分枝的 SV 只有 17 個（6 條分枝：A 10、{2D6,2E6} 3、{SC14,SC28} 3、{SC24,SC9} 1、另兩條 0）。同樣 6 條分枝上有 649 個 SNV，等於每 100 個 subclonal SNV 約 2.6 個 SV。truncal 是 66／7,784 ≈ 0.85%。
- 這 17 個裡不改拷貝數的（BND／INS）約 2／17。

**模擬怎麼設**：1000 個 SNV 配 `--n-sv 26` 當「真實、各類型都算」（偏寬，因為把會改拷貝數的也當成標記）；`--n-sv 5` 當「只算不改拷貝數的」；`--n-sv 260` 當上限。

**文獻（PubMed 只核對到摘要）**：PCAWG 2,658 個全基因組（https://doi.org/10.1038/s41586-020-1969-6）；Li 2020 SV 型態，16 個 signature（https://doi.org/10.1038/s41586-019-1913-9）；Cortés-Ciriano 2020，有幾種癌症的 chromothripsis 超過 50%（https://doi.org/10.1038/s41588-019-0576-7）；Dentro 2021，95.1% 的樣本有 subclonal 擴張，摘要只說有 subclonal SV 型態（https://doi.org/10.1016/j.cell.2021.03.009）。**每個腫瘤幾個 SV、subclonal 佔幾成，摘要裡沒有，未核實**，所以校準只用 HG008 的數字。

### 2. 工具（diplosim）
- 在自己的 worktree `/bip8_disk/boyu114/autoexp_20261213b_data/src/diplosim_sv` 開 branch `sv-link-20261213b`，commit `c2c6e31`：把 `sv-20261211c` 合併進 main `d3e4d2c`（params、lib、output、tests、DECISIONS 有衝突，已解）。沒有 push，也沒有合併回 main。
- **合併時發現並修了兩個問題**：
  - SV 原本用亂數串流 6／7／8，和 `--noise-profile` 的串流 6 撞到，改成 10／11／12。代價是同 seed 下 SV 的輸出和舊版 `2de33af` 不同。
  - `_sv_pairs.tsv` 原本會列出 drop-zero-alt 已經丟掉的 SNV，改成和 `_pairs.tsv` 同一規則，不列沒被呼叫的 SNV。
- `cargo test --release` 38 個全過（zero-alt 測試多加了 SV–SNV 的檢查）。不加 `--n-sv` 時，輸出和 main 執行檔逐位元相同（3 seed × 2 組參數，含 noise-profile ont 與 pair-read-error，6／6）。DECISIONS.md 已加一列。
- **配對模型檢查**：450 次模擬、1350 個 clone 對，沒有任何違反（兄弟之間出現 N11 = 0 次；親子之間「子代有 alt、祖先沒有」= 0 次）。

### 3. Oracle：clone 對有沒有可用的連結 read
「有連結」的定義：兄弟對要有一列同時 N10 > 0 且 N01 > 0；親子對要有 N11 > 0。設定照 PROTOCOL（3 clone、1000 SNV、40×、purity 1.0）。

| 讀長／密度 | SV 數 | 排樹失敗 8 棵：兄弟對只靠 SNV 就有連結 | 加 SV 後新增 | 分群失敗 17 棵：新增連結的樹 | 50 棵親子對：SNV／新增（共 125 對） |
|---|---:|---:|---:|---:|---:|
| 20 kb／5 | 5／26／260 | 1／8 | 0／0／3（s22 s26 s45） | 0／0／2 | 107／0／2／7 |
| 36 kb／5.3 | 5／26／260 | 5／8 | 0／0／0 | 0／0／1 | 117／0／0／4 |
| 111 kb／5.3 | 5／26／260 | 5／8 | 0／0／1（s36） | 0／0／0 | 123／0／0／0 |

（「新增」三個數對應 SV 數 5／26／260；分群失敗看的是 17 棵 × 3 對 = 51 對。）

- 8 棵排樹失敗樹的兄弟對，在 20 kb、SV 26 個時：SNV 有連結的資訊列共 4 列，SV–SNV 是 0 列。260 個 SV 時 SV–SNV 有 6 列。
- **附帶發現**：這 8 棵在 20 kb 只有 1 棵的兄弟對有 SNV 連結，換成 HG008 型的 36 kb 就有 5 棵，而且只靠 SNV 配對。讀長的影響比 SV 大得多。不過這只是「有沒有連結」的計數，haploclone 還沒有在 36 kb 資料上跑過。

### 4. 判定
真實 SV 數下 0／8 ≤ 1，符合放棄條件 → 第二線只報上限。限制：
- SV 在模擬裡是點標記，分枝依 SNV 數比例抽。
- 模擬沒有讀錯誤（`--pair-read-error` 為 0）。
- HG008 選殖株的 SV 是 Severus 的 call，不是 NIST 的 benchmark。

### 檔案與重跑
- 存在 `autoexp/20261213b/s1/`：`hg008_sv_counts.{py,txt}`、`hg008_clone_sv_patterns.{py,txt}`、`check_identical.sh`、`sim.sh`、`links.py`、`links.tsv`、`summarize.py`、`summary.tsv`。
- 重跑：`python3 autoexp/20261213b/s1/hg008_sv_counts.py`；`python3 autoexp/20261213b/s1/hg008_clone_sv_patterns.py 0.25`；`AUTOEXP_JOBS=autoexp/20261213b/jobs .claude/skills/autoexp/scripts/job run s1_sim -- bash autoexp/20261213b/s1/sim.sh`；`python3 autoexp/20261213b/s1/links.py > links.tsv`；`python3 autoexp/20261213b/s1/summarize.py links.tsv`
- 還沒刪的中間檔（刪除被權限擋下）：`/bip8_disk/boyu114/autoexp_20261213b_data/s1/sim`（128 MB）與 `s1/check`（3.4 MB）。
