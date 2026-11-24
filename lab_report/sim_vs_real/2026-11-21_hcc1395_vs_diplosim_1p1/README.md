# HCC1395 1+1 區的真實 HP 計數 vs diplosim 固定參數模擬（2026-11-21）

真值來源：真實端沒有真值，是 HCC1395 ONT 純腫瘤（`t50_n00`，SRR25005626 子取樣，longphase-s germline 模式 haplotag）在 ASCAT 1+1 區的 SEQC2 SNV 觀測；模擬端是 diplosim。讀長：ONT long read。輸入：每個 SNV 分 HP 的 ref／alt 計數。生成程式：本目錄 `stats.py`、`per_tree.py`。
用到的會議：11-18（待辦 1、P3）、11-04（N3）。HCC1395 暫停已由使用者 2026-11-21 解除（`../../../diplosim/DECISIONS.md`）。標記：〔實測〕本實驗計算；〔推論〕本檔推論。

## 問題

固定參數的模擬 bulk 計數（3 群、1,000 SNV、purity 1.0、每個 SNV 隨機 HP）在單一 SNV 的統計量上，像不像真實的 long read 腫瘤 BAM？

**能證明：** 模擬的計數在哪些統計量上落在真實值附近、哪些不像。**不能證明：** 樹或演化過程正確（N3）；只有一份細胞株資料、1,094 個 SNV。

## 做法

1. 真實端：沿用 `../../2026-10-25_hcc1395_hp_split/tables/per_snv_hp.tsv`（從 `/big8_disk/boyu114/hcc1395_hp_split/tagged_t50_n00.cram` pileup 而來，`-q 20 -Q 7`），只取 ASCAT total 2、minor 1 的 SNV：1,094 個。purity：longphase-s 0.992、SEQC2 約 0.99（`docs/data_input.md`）。1+1 區中位深度 40×（四分位 32–48×）；全部 37,327 個位點中位數 51×、平均 54.9×。
2. 模擬端：diplosim 固定參數，但深度改成 40× 對齊真實：`--n-clones 3 --n-snv 1000 --coverage 40 --min/max-tumour-purity 1 --seed 1..20`，再用 `tools/diplosim_to_haploclone.py` 轉成 `data_hp.tsv`。輸出在 scratchpad，不進 repo，重跑約 1 分鐘。另附 60× 現有 20 棵（`/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work/in*/`）的合併數字 `summary_60x_sim.txt`。
3. 判準（看結果前定）：每個統計量，真實值落在 20 棵模擬樹的最小到最大之間，算「同範圍」；否則「較高／較低」。

## 結果〔實測〕`per_tree_40x.tsv`

| 統計量 | HCC1395 1+1 | 模擬 20 棵（最小–中位–最大） | 判定 |
|---|---:|---:|---|
| 中位深度 | 40 | 40–40–40.5 | 同範圍（刻意對齊） |
| 深度 VMR（變異數÷平均） | 5.70 | 0.93–1.00–1.08 | 較高 |
| VAF 第 1 四分位 | 0.289 | 0.026–0.173–0.395 | 同範圍 |
| VAF 中位數 | 0.417 | 0.237–0.374–0.463 | 同範圍 |
| VAF 第 3 四分位 | 0.541 | 0.500–0.500–0.526 | 較高 |
| alt read 都在同一條 HP 的 SNV 比例 | 0.972 | 1.000 | 較低 |
| 落在 HP1 的 SNV 比例 | 0.440 | 0.464–0.497–0.524 | 較低 |
| SNV 所在 HP 上 VAF ≥ 0.9 的比例 | 0.773 | 0.501–0.564–0.978 | 同範圍 |
| HP1 深度比例的四分位距 | 0.212 | 0.100–0.108–0.117 | 較高 |

另：真實端 alt read 有 HP tag 的比例 86.5%，模擬 100%（模擬器刻意不產生 unphased，N1）。

## 解讀

- **像的：** 中位數層級的量都落在模擬範圍內：VAF 的位置、SNV 所在 HP 上 VAF ≥ 0.9 的比例（真實 0.773 偏高，HCC1395 以 clonal SNV 為主）。單一 SNV 的 alt 幾乎只在一條 HP（97.2%），支持「一個 SNV 在一條同源染色體上」。〔實測〕
- **不像的都是「散布」：** 深度 VMR 5.7 對 1.0、HP 深度比例的四分位距 0.21 對 0.11、VAF 第 3 四分位 > 0.5。這和 `../../2026-10-31_hcc1395_purity_holdout/2026-11-03_diplosim_vmr_t50_repeats/` 的結論一致：模擬用 Poisson／binomial，真實資料比它散。〔實測〕原因可能是觀測面（覆蓋不均、mapping）或 ASCAT 1+1 標錯（10-25 已見 (2,1) 區 minor HP 比例 0.394，不是 0.5）〔推論〕。
- **alt 不在同一條 HP 的 2.8%：** 模擬是 0%；可能是 phase 切換或 mistag，屬觀測限制（N1）〔推論〕。
- **HP1 比例 0.44：** 真實的 HP1／HP2 只是每個 phase block 內的任意標號，跨 block 加總不能解讀成親源（O1）；偏離 0.5 可能來自少數大 block 的方向〔推論〕。
- **對研究的意義：** 模擬計數的「中心」有真實 long read 資料支持，「散布」不足；這正是 `sim_standards_2026-11-19` 指出的 inverse crime 風險（模擬與 haploclone 都用 binomial）。這些都不能證明 HP 演化樹正確（N3）。

## 限制

一份細胞株（高度非整倍體），1+1 區只有 1,094 個 SNV，CN 來自 ASCAT 估計；模擬 20 棵樹的範圍是 min–max，不是正式的預測區間。

## 追加：用 HCC1395 計數跑 haploclone，能不能得到 3 群的樹（2026-11-21）

**問題（使用者）：** 只用上面這 1,094 個 1+1 區 SNV 的計數跑 haploclone，能不能跑出 3 群的演化樹？diplosim 固定參數是 3 個腫瘤 clone（含主幹），所以想看真實資料是否也是 3 群。

**能證明：** haploclone 在這份真實資料上，跑出幾群、各群 CCF 多少、換 seed 時穩不穩定，以及加 HP 有沒有改變結果。**不能證明：** 樹對或錯。HCC1395 沒有真值樹；群數和模擬一樣，也不代表樹或演化過程一樣（N3、P3）。

### 做法

1. 輸入：`make_haploclone_input.py` 把上面的 1,094 個 SNV 轉成 `data.tsv`（base）和 `data_hp.tsv`（A1）。CN 設 1+1，purity 0.99。`snv_hp` 取有 HP tag 的 alt read 較多的那條。
2. 第一輪（上一個對話）：全部 1,094 個 SNV，base 和 A1 各跑 seed 1、2。
3. 第二輪：第一輪發現有一群幾乎全是 alt=0 的位點（見結果）。拿掉 104 個 alt=0 的 SNV，剩 990 個，base 和 A1 各跑 seed 1–5。
4. 參數兩輪相同：`-d binomial -b 1000 -n 3000 --num-chains 4`（`run_haploclone.sh`）。haploclone 執行檔在 branch `pair-pool`（HEAD `bdb1891`），2026-11-15 編譯。
5. 彙整：`haploclone_summary.py` → `haploclone_clones.tsv`（每次執行的每一群一列）、`haploclone_clones.png`。執行輸出留在 scratchpad，沒有進 repo。
6. 分群一致度用 ARI，比較的是同一種模式下不同 seed 的分群。

### 結果〔實測〕

![haploclone 分群](haploclone_clones.png)

`haploclone_clones.tsv` 前幾列：

```
input      mode seed tree               clone_id ccf_rank n_snv ccf  clonal_prev frac_alt0 frac_alt_le2
with_alt0  a1   1    (((2)1,3)0)root;   0        0        797   0.97 0.25        0.001     0.001
with_alt0  a1   1    (((2)1,3)0)root;   3        1        134   0.5  0.5         0.000     0.007
with_alt0  a1   1    (((2)1,3)0)root;   1        2        5     0.22 0.19        0.000     0.000
```

**第一輪（含 alt=0，1,094 SNV）：** 4 次執行都是「主幹 + 3 群」，但其中一群不是真的 clone。

- 主幹：base 約 665 個 SNV，CCF 1.0；A1 約 800 個，CCF 0.97。
- 大 subclone：base 約 263 個，CCF 0.6；A1 約 130 個，CCF 0.5。
- 小群：5–17 個 SNV，CCF 0.17–0.22。
- 近 0 群：約 150 個 SNV，CCF 0.02–0.03。在 base seed 1，這群 151 個 SNV 中有 103 個 alt=0、30 個 alt=1。全部輸入只有 104 個 alt=0，幾乎都被收進這一群。這些應是 SEQC2 列表上有、但這份子取樣 BAM 沒觀察到 alt 的位點，是輸入造成的假群。〔推論〕
- 樹形：同一模式換 seed 就變，例如 base seed 1 是三群並排，seed 2 是鏈狀接一支。

**第二輪（去掉 alt=0，990 SNV）：**

| 模式 | 群（CCF 由高到低，SNV 數） | 樹形，5 個 seed | 同模式 seed 間 ARI（最小–平均–最大） | 5 個 seed 標籤都一樣的 SNV |
|---|---|---|---|---|
| base | 主幹 CCF 1.0（652–676）→ 0.6（250–276）→ 0.1（62–64） | 5/5 都是鏈狀 `(((2)1)0)` | 0.627–0.658–0.692 | 775/990 |
| A1 | 主幹 CCF 0.97（797–802）、0.5（127–132）、0.08–0.09（58）；3/5 次多一群 3–7 個 SNV 的 CCF 0.27 | 5 個 seed 有 4 種接法 | 0.934–0.951–0.970 | 904/990 |

- 拿掉 alt=0 後，近 0 群消失了，換成一個 CCF 約 0.1 的群（base 64 個 SNV）。這群的支持很弱：64 個中 32 個只有 1 條 alt read，19 個只有 2 條（base seed 1）。
- base 和 A1 的分群差很多（ARI 平均 0.394）。base seed 1 和 A1 seed 3 的交叉表顯示，主要差在 base 放進 CCF 0.6 群的 250 個 SNV 中，有 157 個被 A1 放進主幹。
- base 的 seed 間 ARI 只有 0.66 左右，但依 CCF 排名對齊後，88.6–89.5% 的 SNV 標籤相同。不一致的 SNV 主要在主幹和 0.6 群之間來回。

### 解讀

- **「3 群」只在數目上成立。** 去掉 alt=0 後，base 穩定得到「主幹 → CCF 0.6 → CCF 0.1」三群的鏈狀樹，5 個 seed 樹形都一樣。但第三群一半的 SNV 只有 1 條 alt read 支持，分不出是真的低比例 subclone，還是低 VAF 的 call 錯誤或殘留雜訊。〔實測＋推論〕
- **加 HP（A1）讓分群更穩，但樹形更不穩。** A1 的 seed 間 ARI 是 0.95，base 是 0.66。但 A1 的樹形 5 個 seed 有 4 種，而且常多出一個 3–7 個 SNV 的小群。〔實測〕
- **base 和 A1 對「哪些 SNV 是主幹」看法不同。** A1 把大約 130 個 SNV 從 subclone 移進主幹，主幹 CCF 也從 1.0 變 0.97。沒有真值，不能說哪個對。〔實測〕
- **和 diplosim 的關係：** 真實資料的重建結果和「3 群」不矛盾，但不能據此說模擬的樹接近真實（N3、P3）。真實資料的 VAF 比模擬散（見上方 VMR），這可能讓 haploclone 多切或少切群。〔推論〕

### base 和 A1 為什麼分得不一樣〔實測〕`base_vs_a1_vaf.tsv`

兩種模式看的量不同〔程式〕`/bip8_disk/boyu114/haploclone/src/data/hp.rs:290-330`：
- **base：** 只用總 ref／alt 計數，和原版 PhyClone 一樣。1+1 區、純腫瘤的主幹 SNV，預期 VAF 約 0.5。
- **A1：** 只用 SNV 所在那條 HP 上的 read（加上沒有 HP tag 的 read），另一條 HP 的 read 不用。主幹 SNV 在所在 HP 上的預期 VAF 約 1.0。

拿 base seed 1 和 A1 seed 3（去掉 alt=0 那一輪），依兩邊的分群把 SNV 分組，比三個中位數。`snv_hp` 為 NA 的 SNV 不算。產生程式：`base_vs_a1_vaf.py`。

| base 判 | A1 判 | SNV 數 | 總 VAF（base 看的） | 所在 HP 上的 VAF（A1 看的） | 所在 HP 佔該位點已定相深度 |
|---|---|---:|---:|---:|---:|
| 主幹（CCF 1.0） | 主幹（0.97） | 623 | 0.515 | 1.000 | 0.533 |
| **subclone（0.59）** | **主幹（0.97）** | **155** | **0.316** | **1.000** | **0.333** |
| subclone（0.59） | subclone（0.49） | 86 | 0.268 | 0.446 | 0.610 |
| 小群（0.10） | 小群（0.09） | 50 | 0.033 | 0.067 | 0.539 |
| 主幹（1.0） | subclone（0.49） | 33 | 0.406 | 0.600 | 0.714 |
| 小群（0.10） | subclone（0.49） | 4 | 0.104 | 0.583 | 0.170 |
| 小群（0.10） | 主幹（0.97） | 2 | 0.084 | 0.962 | 0.090 |

- **155 個 SNV 被 base 判成 subclone、被 A1 判成主幹。** 它們在所在 HP 上的 read 全部帶 alt（中位 1.000）。但那條 HP 只拿到該位點三分之一的 read（中位 0.333），所以總 VAF 只有 0.316，base 就把它們當成 CCF 0.6 的 subclone。〔實測〕
- **反方向也有，33 個。** 所在 HP 拿到七成的 read（0.714），總 VAF 被拉高到 0.406，base 判主幹。A1 只看所在 HP 的 VAF 0.600，判 subclone。〔實測〕
- **解讀：** base 和 A1 的差別，主要來自兩條 HP 的深度不均。這份資料兩條 HP 的深度比例很散：四分位距 0.21，模擬只有 0.11（見上方第一節）。A1 不受深度不均的影響，所以在這份資料上 A1 的主幹判斷比較合理；base 的 CCF 0.6 subclone 裡，有一部分可能其實是主幹。〔推論；沒有真值，不能確認〕
- **對模擬的意義：** diplosim 兩條 HP 的深度比較均勻，所以模擬資料上 base 和 A1 的差別，會比真實資料小。用模擬評估「加 HP 有沒有幫助」時，可能低估 A1 的好處。〔推論〕

### 限制

- 一份細胞株、990 個 SNV；1+1 由 ASCAT 估計。
- 子取樣深度中位 40×，低比例群的 SNV 只有 1–2 條 alt read。
- base 只有 5 個 seed、A1 只有 5 個 seed；ARI 是分群一致度，不是正確率。
- 沒有和 SEQC2 的 SuperFreq clonality 或 10x scCNV 的 subclone 證據比對。
