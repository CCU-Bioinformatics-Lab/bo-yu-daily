# 單純條件基準：純腫瘤、固定深度，haploclone 找不找得回 clone 數與樹形（2026-11-20）

**狀態：** 完成（2026-11-20）。設定與判定在跑之前寫定；結果見 §4。用到的會議：2026-11-18（主軸第 2 項、P5、P6）。標記：〔實測〕〔程式〕〔推論〕。

**真值來源：** 模擬（diplosim）。**讀長：** diplosim 直接產生每個位置的 ref／alt 計數（含 HP1／HP2），不產生 read 或 BAM。**輸入：** 一個 bulk sample 的計數。**生成程式：** 本 repo `diplosim/`（branch `diplosim-v1`）。

## 1. 問題

最單純的條件下（純腫瘤、固定深度、SNV-only、全部 1+1），haploclone 能不能從計數找回正確的 clone 數和樹形？加 HP（A1）和不加（base）結果是否不同？

## 2. 設定（使用者 2026-11-20 決定）

- diplosim：`--n-clones 3 --n-snv 1000 --coverage 60 --min-tumour-purity 1 --max-tumour-purity 1`，seed 1–20（20 棵樹）。其他參數用 diplosim 預設（主幹 SNV 比例 0.5、HP 各 50%、每個 SNV 獨立）。
- 3 群＝3 個腫瘤 clone（含主幹 clone），不含正常細胞；正常細胞只是樹根，purity 1 時不貢獻 read〔程式〕`diplosim/src/topology.rs:1`。
- 3 個 clone 只有兩種樹形：直線（主幹 → A → B）或分支（主幹 → A、主幹 → B）。
- haploclone（branch `rust-port`，不改程式）：`base`（只看計數）和 `a1`（計數＋HP），`-d binomial -b 1000 -n 3000 --num-chains 4`，haploclone seed 1、2。
- 指令：`python3 tools/run_diplosim_haploclone_batch.py /bip8_disk/boyu114/pure_tumor_baseline_2026-11-20 --sim-seeds 1-20 --hc-seeds 1,2`（參數全用預設）。

## 3. 判定（使用者 2026-11-20 決定，跑之前寫下）

每一次重建（樹 × 模式 × seed）判兩件事：

1. **clone 數一樣：** 重建的 clone 數＝真值 clone 數（3）。
2. **樹形一樣：** 重建樹和真值樹的拓樸形狀相同（不看 clone 編號、不看每個 SNV 分到哪群，只比有根樹的形狀）。

**完整重建成功＝1 且 2。** 不用 SNV pair 指標（pair_acc、ARI）判定，也不要求 SNV 分對群。

報告：每種模式的「clone 數一樣」次數與「完整重建成功」次數，分母 40（20 棵 × 2 seed），另列每棵樹的真值樹形與結果。

**已知限制（跑之前寫下）：** 3 個 clone 只有兩種形狀，所以「clone 數對時樹形也對」的機率本身就高；它不能證明 clone 的 CCF 或 SNV 歸屬正確〔推論〕。

## 4. 結果〔實測〕`summary.tsv`、`per_run.tsv`、`per_tree.tsv`

跑完時間 2026-11-20 約 21:50；80 次重建全部完成，沒有 outlier SNV。20 棵樹中直線 12 棵、分支 8 棵。

| 模式 | 真值樹形 | 重建次數 | clone 數一樣 | 完整重建成功 | 平均重建 clone 數 |
|---|---|---|---|---|---|
| base | 全部 | 40 | 12 | 7 | 2.25 |
| base | 直線 | 24 | 6 | 4 | 2.17 |
| base | 分支 | 16 | 6 | 3 | 2.38 |
| A1（加 HP） | 全部 | 40 | 26 | 18 | 2.65 |
| A1（加 HP） | 直線 | 24 | 16 | 16 | 2.67 |
| A1（加 HP） | 分支 | 16 | 10 | 2 | 2.62 |

兩個 haploclone seed 的結果幾乎一樣（40 對中 37 對相同），所以 40 次不是 40 個獨立結果；**以樹為單位**（P-1 審查 11-20 指出，我重算核對）：

| | clone 數一樣（兩個 seed 都對） | 完整重建（兩個 seed 都對） | 完整重建（至少一個 seed 對） |
|---|---|---|---|
| base | 6／20 棵 | 2／20 棵 | 5／20 棵 |
| A1（加 HP） | 13／20 棵 | 9／20 棵 | 9／20 棵 |

配對比較：A1 對、base 錯的樹 7 棵；base 對、A1 錯的 0 棵。clone 數對的重建，每群 CCF 和真值差 ≤ 0.04。

**「全猜直線」基準：** clone 數對時一律排成直線，A1 會對 16／26 次（實際 18），base 會對 6／12 次（實際 7）。所以完整重建的增加幾乎全來自 clone 數，樹形判斷沒有比猜更好。

### 4.1 clone 數：加 HP 多找回的，都是 CCF 接近主幹的子 clone

- 比 base 多找回的 7 棵（1、2、6、9、13、14、17），都有一個子 clone 的 CCF 在 0.56–0.95，base 把它和主幹（1.00）併成一群（重建 CCF 0.92–0.99）。
- 和第 5 節的推論一致：1+1、purity 1 時，A1 在該 HP 內預期 VAF ＝ CCF，base 是 CCF ÷ 2；CCF 越接近 1，A1 越分得開主幹〔推論〕。
- 兩種模式都失敗的 7 棵（3、4、8、10、12、19、20）：兩個子 clone 的 CCF 差 ≤ 0.18（3、4、8、10、12、19），或子 clone 和主幹只差 0.02（20）。

### 4.2 樹形：clone 數對時，分支樹幾乎都被排成直線

- 分支樹 clone 數對的 A1 重建有 10 次，只有 2 次樹形對（同一棵，seed 5）；其餘 8 次都排成直線（樹 6、7、9、18）。
- 原因〔推論，數學〕：只有一個 sample 時，分支樹的兩個子 clone CCF 加起來 ≤ 父 clone。這時「大的子 clone 再生出小的」這條直線也符合「父 ≥ 子的和」，兩種樹形都說得通，計數分不出來。
- 反過來，直線樹只有子 clone CCF 和 > 1 時（樹 1、10、13、14、17、20）才只能是直線。A1 在其他 6 棵直線樹（2、3、4、11、15、16）也排成直線，所以直線樹的高成功率有一部分來自 A1 偏好直線，不全是資料的證據〔推論；偏好來源未查，可能是 prior 或搜尋〕。base 沒有這麼偏：分支樹 clone 數對的 6 次中 3 次排成分支（樹 18 兩個 seed 都對、樹 5 一次），也在直線樹 15、16 的 seed 1 排成分支。

### 4.2b 兩個 P-1 審查補的事實（11-20 核對）

- **clone 大小差很大**〔實測〕`per_tree.tsv` 欄 `snvs_per_clone`（依 CCF 由大到小）：樹 8 的 0.48 clone 只有 1 個 SNV，任何 bulk 方法都找不到；樹 9 的 0.56 clone 23 個、樹 11 的 0.42 clone 28 個、樹 5 的 0.05 clone 20 個。原因是第 2 步隨機切段（`diplosim/src/evolution.rs:270-283`）。所以「真值 3 群」裡有的群本來就偵測不到；評分前應先定義「可偵測」，或並列已知真值 CCF 時的上限。
- **直線偏好的一個候選來源**〔程式〕：haploclone（同 PhyClone）的樹 prior 減掉 multiplicity＝Σ ln(子節點數!)（`haploclone/rust/src/prior.rs:269`、`tree.rs:132-134,459-462`）。分支樹的 truncal clone 有 2 個子節點，多扣 ln 2；likelihood 打平時直線比分支的 prior 多 2 倍。但 base 在樹 15、16 仍排成分支，所以不是唯一原因（MAP 是取樣中 log_p 最高的一次，`post.rs:475`）〔推論〕。查法：看 trace 中各樹形的取樣比例。
- **已知結果：** 單一 sample 樹形不唯一，文獻上有 sum rule／pigeonhole 與 perfect phylogeny mixture 解不唯一的討論（審查列 Popic 2015、El-Kebir 2015、Nik-Zainal 2012、Pradhan & El-Kebir 2018、Qi 2019；**未逐篇核對原文**）。本結果是在本設定下重現，不是新發現。

### 4.3 結論

- 加 HP 在單純條件下多找回 clone：clone 數一樣 6 → 13 棵（共 20 棵；配對 7 比 0）。完整重建 7 → 18 次（共 40 次）幾乎全來自 clone 數，樹形判斷沒變好。
- 改善主要在「子 clone 的 CCF 偏高（0.56–0.95）」的樹；CCF 接近的兩個子 clone（差 ≤ 0.18）加不加 HP 都分不開。界線不清楚：樹 15（0.59）、18（0.64）base 也分得開；樹 7、14（差 0.15）A1 分得開、樹 3（差 0.18）分不開。每個 clone 的 SNV 數沒控制，可能也有影響〔推論，未查〕。
- 分支樹形在單一 sample、只有 SNV 時大多不可辨認；這是資料本身的限制，不是 HP 的問題〔推論〕。
- 和 11-12 實驗（5 群、purity 0.7–0.9、coverage 400，沒看到 HP 改善樹形）的差別可能來自 purity 1 與 3 群（主幹附近的子 clone 比例較高）〔推論，未測〕。

**能證明：** 在這組設定下，haploclone 加 HP 時找回 clone 數的次數較多；失敗集中在可解釋的 CCF 情況。
**不能證明：** 真實資料上會一樣（模擬和 haploclone 都用 binomial，見 `research/literature/surveys/sim_standards_2026-11-19/` 結論 3）；只有 20 棵樹、一種深度、一種 purity。

## 5a. diplosim 怎麼產生一棵樹和計數（回答 11-18 P6；讀程式寫成）

| 步驟 | 做什麼 | 隨機？ | 程式（`diplosim/src/`） |
|---|---|---|---|
| 1 樹形 | 隨機二分樹，剪到 3 個腫瘤 clone，上面接正常細胞當根。3 群時直線約 68%、分支約 32%（300 seed 實測，`research/literature/surveys/sim_standards_2026-11-19/`） | 是 | `topology.rs:109-112` |
| 2 SNV 放到枝上 | 1,000 個 SNV 中 50% 放主幹；其餘隨機切成連續幾段，每條枝一段 | 是 | `evolution.rs:270-283` |
| 3 SNV 落哪條 HP | 每個 SNV 獨立，HP1、HP2 各 50% | 是 | `hp.rs:28` |
| 4 clone 比例 | 3 個 clone 的細胞比例 ~ Dirichlet(1,1,1) × purity；CCF ＝ 自己加後代的比例 | 是 | `sequencing.rs:59-66` |
| 5 計數 | 深度 ~ Poisson(60)；alt ~ Binomial(深度, 預期 VAF)；再依 HP 分成 HP1、HP2 的 ref／alt | 是 | `sequencing.rs:144-151`、`hp.rs:68` |

第 4 步讓有些樹的子 clone 和主幹 CCF 很接近（例：seed 1 的 0.95 對 1.00），這種樹在 60× 下本來就難分〔推論〕。

## 5. haploclone 怎麼從計數得到 clone 和樹（回答 11-18 P6；讀程式寫成）

haploclone 是 PhyClone 0.8.0 的 Rust 移植，再加上 HP 模式〔程式〕`/bip8_disk/boyu114/haploclone/docs/PORTING.md` §1–2。PhyClone 的計數模型沿用 PyClone 的 binomial 模型〔程式〕`rust/src/data/pyclone.rs:1-2`。所以 11-18 問的「和 PyClone 的關係」是：計數模型來自 PyClone，建樹來自 PhyClone，A1 是本研究新寫的。

| 步驟 | 做什麼 | 沿用／新寫 | 程式 |
|---|---|---|---|
| 1 讀入 | 每個 SNV 的 ref、alt read 數、copy number、purity；A1 另讀 HP1、HP2 分開的 ref／alt | 沿用（base）；新寫（A1） | `rust/src/data/pyclone.rs:49`、`rust/src/data/hp.rs:41` |
| 2 每個 SNV 的 CCF 分數 | CCF 從 0 到 1 切成 101 格（`main.rs:200`），每格算「CCF 是這個值時，看到這組 read 數的機率」（binomial） | 沿用／新寫 | base `pyclone.rs:103-130`；A1 `hp.rs:177-339` |
| 3 樹的分數 | 一個節點＝一群 SNV（一個 clone）。父節點的 CCF 至少等於子節點 CCF 的和；用卷積把子節點併上來，算整棵樹的 likelihood；再乘樹的 prior（FSCRP） | 沿用 | `rust/src/tree.rs:1-10`、`rust/src/prior.rs:1-5` |
| 4 搜尋樹 | burn-in 1,000 次：SMC 把 SNV 一個一個放進樹；之後 3,000 次：particle Gibbs、移動單個 SNV、剪下子樹接到別處、更新 prior 參數。4 條 chain 平行 | 沿用 | `rust/src/run.rs:1-2`、`mcmc.rs:1-3`、`smc.rs:1-8` |
| 5 輸出 | 從所有取樣的樹中選 joint likelihood 最高的一棵（MAP）；輸出每個 SNV 的 clone、clone 的 CCF、樹（newick） | 沿用 | `rust/src/post.rs:475`、`main.rs:75` |

**base 和 A1 只差第 2 步**〔程式〕：
- base：預期 VAF ＝ purity × CCF × 帶突變的 copy 數 ÷ 總 copy 數，用全部 read。1+1、purity 1 時，預期 VAF ＝ CCF ÷ 2（`pyclone.rs:104-117`）。
- A1：只用 SNV 所在 HP 的 read（加上沒 HP 的 read 另算一項）。1+1、purity 1 時，該 HP 內預期 VAF ＝ CCF（`hp.rs:296-330`）。不知道 SNV 在哪條 HP（沒有帶 HP 的 alt read）時，兩條 HP 各算一次取平均（`hp.rs:177-191`）。
- 推論（P-1 教授審查 11-20 的 Fisher information 粗算，我重算核對）：1+1、purity 1、read 全部有 HP 時，base 的資訊量 n／[φ(2−φ)]，A1 是 n／[2φ(1−φ)]，比值 (2−φ)／[2(1−φ)]：CCF 0.5 時 1.5 倍、0.75 時 2.5 倍、0.9 時 5.5 倍，CCF 低時接近 1 倍。增益來源不是「VAF 放大一倍」，而是 HP 內 VAF 接近 1 時 binomial 變異趨近 0。模擬的 read 全部有 HP，所以這是上限；但 1+1 時 HP 不提供「誰是誰的祖先」的資訊，樹形只能靠 CCF 大小與 sum rule 決定〔推論，11-12 實驗一致〕`../2026-11-12_diplosim_haploclone_hp_vs_base/`。
