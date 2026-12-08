# haploclone 三種加速改法的浮點數差異（2026-12-07，進行中）

## 問題

10-27 沒採用三種加速改法（不看順序的 memo key、SIMD 版 libm、改 FFT 設定），理由是「會改變浮點數」，但沒量過差多少（haploclone `docs/decisions.tsv` 第 132、136 列）。這次每種改法各實測一次：

1. 單點：同一棵樹、同一份資料，`log_p` 和原版差多少。
2. 一組簡單實驗：抽到的樹（MAP 群數、樹形）和速度有沒有變。

## 三種改法怎麼做（haploclone branch `exp/float-variants`，`src/variant.rs`、`src/tree.rs`）

用環境變數 `HAPLOCLONE_FLOAT_VARIANT` 切換；不設定時走原本的路徑，`cargo test --release` 全部通過（golden 測試含逐位比對）。

| 名稱 | 對應 10-27 的改法 | 做法 |
|---|---|---|
| `memo_unordered` | 不看順序的 memo key | `log_s` 先把子節點依數值排成固定順序，再查快取、做卷積（PhyClone 原版的快取不看順序） |
| `fast_math` | SIMD 版 libm | `log_s` 的兩個逐格迴圈（縮放用的 `exp`、卷積結果的 `ln`）改用自己寫、無分支、可向量化的 `exp_v`／`ln_v`；累加的 `logaddexp` 是逐格依序算的，無法向量化，維持 glibc |
| `fft_all` | 改 FFT 設定 | 卷積一律走 FFT。原本 grid < 1000 用直接卷積，預設 grid 101 根本不走 FFT，所以「改 FFT 設定」對現在的設定沒有作用；改成一律 FFT 才有意義 |

沒有用現成的 SIMD 數學函式庫：本機 cargo 快取沒有，`sleef` 要另外下載且多半要 nightly。

## 結果（目前）

### 1. 自寫數學函式的誤差（`float_probe ulp`，各 200 萬個隨機值，和 glibc 比）〔實測〕

| 函式 | 範圍 | 最大誤差 | 平均 | 和 glibc 不同的比例 |
|---|---|---|---|---|
| `exp_v` | x ∈ [−745, 0] | 1.0 ulp | 0.04 ulp | 5.8% |
| `ln_v` | x ∈ [1e−100, 1e3] | 2.0 ulp | 0.005 ulp | 0.7% |

### 2. 單點：同一棵樹的 `log_p`（`point.tsv`、`point_truth.tsv`）〔實測〕

20 棵樹 × base／A1，分別用 11-20 的 MAP 樹（多為直線）和真值樹（一半是分支）。三種改法算出的 `log_p`、`log_p_one` 和原版**逐位相同，160 個比較全部差 0**。

原因〔推論〕：
- 直線樹每個節點只有一個子節點，不做卷積，`memo_unordered`、`fft_all` 用不到。
- 個別格點的差異約 1e−16，最後加進約 2,600 的 `log_p`，小於它的 1 ulp（約 4.5e−13），被吸收掉。

所以「會改變浮點數」在最終的 `log_p` 上看不到；要看抽樣路徑有沒有分岔。

### 3. 短跑：同 seed 的 trace 是否分岔（樹 7，base，1 條 chain，burn-in 20、iteration 100）〔實測〕

| 改法 | trace 和原版比 | 時間（原版 43–47 秒） |
|---|---|---|
| `memo_unordered` | 120 次 iteration 逐位相同 | 45 秒 |
| `fast_math` | 逐位相同 | 40 秒（約快 7–12%） |
| `fft_all` | 第 0 次就分岔，抽到的樹不同 | 42 秒 |

`fast_math` 第一版（有分支、迴圈裡有除法）反而慢 20–90%，改成無分支版才變快。短跑只有 1 條 chain、同時開 1–4 個 run，時間只當參考。

### 4. 一組簡單實驗（進行中）

- 20 棵樹（11-20 基準輸入）× base × seed 1 × 4 種版本（原版＋三種），共 80 次 run；設定同 11-20（burn-in 1000、iteration 3000、4 條 chain、binomial）。
- 任務順序打亂，四種版本分攤同樣的伺服器負載。
- 比較：trace 是否和原版逐位相同、MAP 群數與樹形、時間。原版 seed 1 對 seed 2（11-20 已有）當「換 seed 本來就會有的差異」。
- 腳本 `run_variants.sh`；輸出在 `/bip8_disk/boyu114/float_variants_2026-12-07/`。
