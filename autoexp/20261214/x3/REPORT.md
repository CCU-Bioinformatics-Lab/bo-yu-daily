（子代理原文，diplosim branch `sitedisp-20261214`，2026-12-14；主代理未改寫）

## 報告：diplosim 加入位點層級過度分散（`sitedisp-20261214`）

兩個旗標都做好、校準完成。旗標關閉時，輸出和 `badreads-20261214` 逐位元相同。`cargo test --release` 54 個全過（原 50 個加新 4 個）。建議值：HG008 ONT 用 `--site-error-disp 6 --depth-disp 0.2`。單 seed 的 VAF 離散度落在約 2.0–3.1，波動大，所以我改用 50 個 seed 的平均來選值。

**Commit 與位置**
- worktree `/bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_sd`，branch `sitedisp-20261214`，由 9dd931a 開出。
- 一個 commit：`0368d4b`（沒有 Claude 共同作者行）。沒有合併回 main，也沒有 push。
- 執行檔 `/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_sd`，md5 `ba24cd0ca8b6deadc3be542b90482cc6`。

**做法**（改動在 `src/reads.rs`、`src/params.rs`、`src/output.rs`）
- **`--site-error-disp R`**（預設 0）：每個 SNV 位點抽一個錯誤倍數 m ~ Gamma(形狀 1/R，尺度 R)，用 RNG stream 18。這個位點上每條 read 的 alt→ref 和 ref→alt 錯誤率都乘上 m，上限 0.5。好 read、壞 read、自己 HP 和另一 HP 都一樣套用。
- **`--depth-disp V`**（預設 0）加 **`--depth-block B`**（預設 50000 bp）：read 起點的 Poisson 速率乘上一個分段常數因子 f ~ Gamma(1/V, V)，每條染色體每 B bp 一段，兩個 HP 共用同一個因子，用 stream 19。每個起點視窗按區段分開抽。
- 兩個旗標都只能在完整模式（`--read-patterns --bad-read-frac > 0`）使用，否則報錯。值為 0 時不抽任何亂數。開啟時 `_info.tsv` 會多 `site_error_disp`、`depth_disp`、`depth_block` 三列。
- `DECISIONS.md` 加了 2026-12-14d 一列；`--help` 寫了校準值。

**校準**（你給的參數；離散度＝Σ(x−np)²／Σnp(1−p)，只算 TRUE_CCF = 1 的位點、看自己 HP）

| 設定 | VAF 離散度 seed 1–5 | VAF 離散度 50 seed | 深度 var/mean seed 1–5 | 深度 var/mean 50 seed |
|---|---|---|---|---|
| 基線（兩者關） | 0.95 | — | 1.04 | — |
| V = 0.2 | 1.01 | — | 4.10 | 4.04 |
| **R = 6 ＋ V = 0.2（建議）** | **2.52** | **2.77** | **4.11** | **4.04** |
| 只開 R = 7 | 2.46 | 2.70 | 1.04 | 1.00 |

- 只開 R 時，50 seed 的結果：R = 5 → 2.32、R = 6 → 2.53、R = 7 → 2.70。
- V 本身也會把 VAF 離散度推高一點，所以兩者一起用時，R 取 6 就夠。
- 開 V 後平均自己 HP 深度從 20.0 變成 20.5（seed 1–5）／20.1（50 seed）。

**驗證**
- 位元相同：3 個 seed 用 diff 比對，測試裡也有 FNV 雜湊檢查。
- 新增 4 個測試：
  - 開 R 時，read、細胞、真等位和 bad 旗標都不變，每位點讀錯的離散度 > 2。
  - 開 V 時，深度 var/mean > 2.5，平均深度在 ±10% 內；計數等於 read 加總，pair 數等於 read 內的配對數。
  - 旗標組合的檢查。
- `tools/diplosim_to_haploclone.py` 能正常轉換開了 R6 和 V0.2 的輸出（976 SNV、73 對）。

**範例指令**
```
/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_sd --n-clones 4 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --site-error-disp 6 --depth-disp 0.2 --seed 1 --out OUT
```

**限制**
- 上限 0.5 讓平均錯誤率略降：truncal VAF 從 0.972 變 0.978（R = 6）。
- m 每個位點只有一個，不分 read 品質。真資料裡高 ref 比例也可能來自 mapping 或 CN，這個模型都當成讀錯處理。
- 深度因子是固定長度區塊，沒有 GC 或 mappability 的位置結構。兩個 HP 共用同一因子，所以不會產生 HP 之間的深度不平衡。
- SV 的 `_sv.tsv` 不受這兩個旗標影響。
- PacBio 的 12.3 倍沒有校準。
- 只用 HG008 ONT 一個資料集校準，所以預設維持關閉。

**留下的暫存檔**（刪除被擋，未清理）：`/bip8_disk/boyu114/autoexp_20261214_data/sd_tmp/` 下的 `runs/`、`runs20/`、`runs50/`、`ident/`、`conv/`、`peek/`、`scripts/`（measure.py、fnv.py、patch_reads.py、hashes.txt）。另外新增的 worktree 是 `/bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_sd`。
