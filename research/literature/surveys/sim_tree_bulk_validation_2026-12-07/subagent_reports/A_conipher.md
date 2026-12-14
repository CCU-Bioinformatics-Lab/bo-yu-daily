# A. CONIPHER（TRACERx_simulation_tool）怎麼證明模擬的樹與 bulk 資料合理（2026-12-07）

問題：TRACERx 模擬器的作者，怎麼證明（1）模擬的演化樹像真實腫瘤，（2）模擬的 bulk 定序資料像真實 TRACERx 資料？重點是「逼真度」，「重建能力」只簡述。

來源與版本：
- 〔論文〕Frankell et al. 2023 Nature 616:525（TRACERx 421），PMC10115649 網頁全文：Methods「A realistic simulation framework for tumour evolution」及其下四小節、Extended Data Fig. 4 圖說；Supplementary Note（Springer ESM `41586_2023_5783_MOESM1_ESM.pdf`）「Benchmarking the performance of tumour phylogenetic reconstruction」。
- 〔論文〕Grigoriadis et al. 2024 Nat Protoc 19:159（CONIPHER），UCL Discovery AAM（`McGranahan_CONIPHER_AAM.pdf`）主文「Benchmarking and evaluating the performance of CONIPHER」；Supplementary Methods（Springer ESM `41596_2023_913_MOESM1_ESM.pdf`）§4.1–4.4、§5、Supp Fig 2–4 圖說。
- 〔程式〕`research/simulation_pipeline_research/upstream/TRACERx_simulation_tool@facd2d7`（HEAD）。Zenodo 資料是 `8c8d173` 產生的（本機筆記 `notes/05_OTHER_SIMULATORS.md`）；兩版模擬路徑只差 `make_simulation.py:11` 讀哪張表與輸出路徑。
- 下載檔只放 scratchpad，沒有進 repo。
- 已有內容只引用不重做：`notes/05_OTHER_SIMULATORS.md`、`notes/12_sim_truth_survey/A_bulk.md` §4、`literature/surveys/truncal_fraction_2026-11-21/summary.md`、`sim_standards_2026-11-19/subagent_reports/G_tree_topology.md` §2、`sim_validation_methods_2026-11-18/subagent_reports/A_simulator_papers.md` §1.1。

## 1. 結論

1. **作者沒有做「模擬 vs 真實」的逼真度驗證。** 在下面兩篇論文、兩份補充文件與 `eval/` 中，用 simulat／realistic／empirical 搜尋，都沒找到把模擬輸出（樹形、clone 數、VAF、深度、CN 狀態）和 TRACERx 真實資料並排比較的圖、表或統計檢定。
2. **「像真的」全靠輸入端：** 從 383 位 TRACERx 病人摘要表抽參數（SNV 數、truncal 比例、sample 數、purity、coverage、gain／loss 比例、WGD），再加上固定範圍（clone 數 8–30、每 sample 3–8 個 clone）和文獻慣例（Dirichlet(1)、Poisson 深度、Binomial alt）。論文用的字眼是 "realistic"、"grounded in biological reality"，但這是設計意圖，不是檢驗結果。
3. **論文描述和程式有落差：** 論文說每個節點的 SNV 數來自經驗分布，程式只抽總數和 truncal 比例，subclonal SNV 用隨機切點分配；論文說 coverage 每個 sample 各抽一次，程式每顆腫瘤只抽一次；論文列出 {4,1} CN 狀態，我實跑 30 次沒出現。
4. **作者唯一碰到真實資料的地方是 CRUK0063，** 它比的是各建樹方法在真實資料上的結果「合不合理」。這是方法比較，不是模擬器逼真度。
5. **全部依據都來自 NSCLC 的 short-read 多區域 WES。** 作者說框架可以換成其他癌種的資料，但沒有示範。

## 2. 樹的逼真度：作者做了什麼、沒做什麼

### 做了的（全部在輸入端）

| 樹的特徵 | 作者怎麼設定 | 依據 | 來源 |
|---|---|---|---|
| clone 數 n | 依 sample 數分組，從 {8..16}、{12..24}、{22..30} 均勻抽 | "of clones observed in the TRACERx 421 cohort as well as in previous studies" | 〔論文〕Frankell Methods「Simulating tumour phylogenetic tree topology」；〔程式〕`make_simulation.py:30,38`（`np.arange(8,16)` 實際是 8–15，其餘類推） |
| 拓樸 | full binary tree 隨機切葉、再隨機剪葉到 n 個節點；加一個 normal root | "because every tree with n nodes can be equivalently expanded and refined into a full binary tree"（引 El-Kebir 2015） | 〔論文〕同上；〔程式〕`topology.py:9-71` |
| truncal 比例 | 從 TRACERx 病人的 `%MutTruncal` 抽，只取 < 0.90 | "sampled from the empirical distributions of the TRACERx 421 cohort"；門檻 "proportion of truncal mutations <90%" | 〔論文〕Frankell Methods；〔程式〕`make_simulation.py:92`、`evolution.py:48-50` |
| 每條 subclonal 枝的 SNV 數 | subclonal SNV 隨機排列後，用 `len(edges)-2` 個均勻隨機切點切段 | 論文說 "The number of mutations in the MRCA and all nodes … were sampled from the empirical distributions"；程式沒有這一步 | 〔程式〕`evolution.py:35-45`；〔論文〕Frankell Methods「Simulating the evolution of somatic mutations」 |
| CNA／WGD 放在哪條枝 | truncal 或 subclonal，比例從表抽；WGD 狀態（clonal／subclonal／無）從病人分布抽 | "according to the empirical distributions of SCNAs" | 〔程式〕`make_simulation.py:55-60,93-96`；`evolution.py:184-210` |
| ISA、constant multiplicity | 強制成立 | "simulations were generated using these same assumptions to reflect the requirements of corresponding methods" | 〔論文〕Frankell Methods；〔程式〕`make_simulation.py:63`、`evolution.py:295-323` |

### 沒做的

- **沒有把模擬樹的樹形統計和真實 TRACERx 樹比較。** 比如分岔數、樹深、linear／branching 比例、枝長分布。在 Frankell Methods、ED Fig 4 圖說、Supp Note，以及 CONIPHER AAM 主文與 Supp Methods 4 內，用 simulat／topology／realistic 搜尋，都沒找到。〔論文〕
- **clone 數範圍沒有附分布或統計。** 原文只說「觀察到的範圍」和 "previous studies"，沒有引用文獻編號。〔論文〕
  - 再分析〔實測〕：同一張表的 `NClusters`（真實資料）依 sample 數分組：
    - ≤3 個 sample（195 人）：中位數 7，IQR 4–9。模擬範圍是 8–15，真實中位數低於模擬下限。
    - 4–7 個 sample（159 人）：中位數 13，IQR 9–17。模擬範圍 12–23。
    - >7 個 sample（29 人）：中位數 20，IQR 16–31。模擬範圍 22–29。
  - 程式沒有讀 `NClusters` 欄（`make_simulation.py:32` 的 `sample_parameters` 裡沒有它）。
  - 限制：`NClusters` 可能包含後來被建樹步驟移除的 cluster，和模擬的「樹上 clone 數」定義不一定相同〔推論〕。
- **拓樸依據是組合學，不是生物學。** 從 binary tree 剪葉，得不到一個節點有 ≥3 個子節點的樹（見 `G_tree_topology.md` §2）。〔推論〕
- **沒有演化動力學。** 沒有 fitness、選擇、clone 滅絕或時間；clone 比例和樹無關（見 §3）。〔程式〕`topology.py` 和 `evolution.py` 都沒有這類參數。

## 3. bulk 資料的逼真度

### 做了的（輸入端）

- coverage、purity、sample 數從 TRACERx 表抽。〔論文〕Supp Methods 4.1："the number k of tumour samples and the tumour purity µ of each sample are sampled from the TRACERx distributions"；"γs is the sequencing coverage (sampled from TRACERx cohort distributions)"。〔程式〕`make_simulation.py:90-91,98`
- 計數模型：`t ~ Poisson(f/ρ · γ)`、`v ~ Binomial(t, ψ)`，依據是 "as in previous cancer sequencing studies"。〔論文〕Supp Methods 4.1；〔程式〕`sequencing.py:95-104`
- CN 狀態：論文說模擬的狀態 "included the most common copy number states observed in previous pan-cancer sequencing studies (for example, allele-specific copy numbers {2,1}, {3,1}, {4,1}, {3,2} and {4,2} for gains and {1,0} and {2,0} for deletions)"。〔論文〕Frankell Methods
- noise：一個假 cluster，每個 sample 的 CCF 從 U{0.01..0.99} 抽。〔程式〕`noise.py:4-23`；〔論文〕"noisy and artefactual mutations as SNVs with ψ computed using randomly chosen values of clone proportions"

### 沒做的

- **沒有把模擬的 VAF、深度、CCF 分布或 CN 狀態頻率和 TRACERx 真實資料比較。** 在上述來源內沒找到任何並排圖、分布比較或檢定。〔論文〕
- `eval/eval_functions.ipynb` 只有 ARI、mutation descendant accuracy、presence／absence、truncal、noise 分類，都是重建結果對真值；沒有讀任何真實資料。〔程式〕`eval/eval_functions.ipynb` cell 1–11
- 「CN 狀態符合常見狀態」只是論文斷言，沒有附頻率。再分析〔實測〕：我用 `simulation()` 跑 30 次（15 nodes、600 位點、gain 0.25、loss 0.36、mutloss 0.15，無 WGD／clonal WGD／subclonal WGD 各 10 次），統計每個 clone × 位點的 (A,B)：
  - 有出現：{2,1}、{3,1}、{3,2}、{4,2}、{1,0}、{2,0}。
  - **沒出現 {4,1}。** 原因是程式每個位點最多一個 CNA 事件（`evolution.py:303-318` 用 `create_event_dict` 不重複取位點），再加上可能一次 WGD。
  - 也出現論文沒列的 {4,0}、{4,4}、{3,3}。
  - 參數是我選的，不是從表抽的；結論限於這組設定。
- **模擬結構和真實 bulk 資料有落差，作者沒討論：**
  - CN 以「位點」為單位獨立指定，沒有 segment，也和座標無關。〔程式〕`evolution.py:115`
  - CHR／POS 在模擬結束後才隨機撒，用的是 hg18 的染色體長度。〔程式〕`conversion.py:35-44`（chr1 = 247,199,719）
  - 同一顆模擬腫瘤的所有 sample 共用一個 coverage。論文寫 γs 是每個 sample 的值，程式只抽一個純量。〔程式〕`make_simulation.py:69,91`、`sequencing.py:11,95-98`
  - purity 的做法：從表中所有 region 隨機抽兩個值（可能來自不同病人），當 U(min,max) 的上下限，每個 sample 再各抽一次。〔程式〕`make_simulation.py:90`、`sequencing.py:54`
  - 深度只有 Poisson，沒有 overdispersion；alt 只用 Binomial。〔程式〕`sequencing.py:98,103`
  - 每個 leaf 都強制出現在某個 sample（`all_leaf_observed=True`）。〔程式〕`make_simulation.py:68`、`sequencing.py:20-25,58-62`
- **Simulated Dataset 3（36 份，50×／100×／200×／400×）** 是手動設的深度，用途是看 CONIPHER 在低深度的表現，不是比逼真度。〔論文〕Supp Methods 4.2、4.3

### 補：Zenodo benchmark 用的是真實表〔實測，再分析〕

README:48 說附的表是「randomly simulated」（見筆記 05），所以要先確認 benchmark 到底抽的是哪張表。

- 2026-10-22 重跑時，用逐 byte 比對反推出 300 份 Zenodo 模擬的 `coverage`（`lab_report/simulator_choice/2026-10-22_pairtree_conipher_sim_rerun/conipher_*_vs_zenodo.tsv` 的 `coverage_found`）。
- 結果：300／300 都在真實表 `TRACERx_data.tsv` 的 Coverage 值集合裡（412 個相異值）。假表 `simulated_TRACERx_data.tsv` 的範圍只有 319–662，Noise 組有 51 份、No-Noise 組有 61 份落在這個範圍外。
- 推論：作者產生 Zenodo 資料時，讀的是真實 TRACERx 摘要表（或它的母集合），不是 repo 當時附的假表。〔推論〕
- 限制：只核對了 coverage 一欄；沒有核對 `n_positions` 等其他欄。

## 4. 重建能力驗證（簡述）

- 真值：模擬器輸出的 clone tree（`_treeedges.tsv`）、每個 SNV 的 cluster、TRUE_CCF、noise 標記。〔程式〕`conversion.py:30-31`；`eval/eval_functions.ipynb` cell 1
- 資料集：
  - Dataset 1：150 份，含 noise 與 mutation loss。
  - Dataset 2：150 份，沒有 noise 和 loss，只跑建樹。
  - Dataset 3：36 份，變深度。
  〔論文〕CONIPHER AAM 主文、Supp Methods 4.2
- 指標：
  - 分群 ARI。
  - mutation descendant（ancestral relationship）accuracy：SNV pair 的祖先關係。
  - mutation presence precision。
  - truncal sensitivity；找到正確 truncal cluster 的份數（CONIPHER 141／150）。
  - noise cluster 被移除的份數（77／150）。
  - SCE、edge probability 與 accuracy 的關係。
  - 執行成功率與時間。
  〔論文〕CONIPHER AAM「Benchmarking and evaluating…」；Frankell ED Fig 4e、Supp Note
- 沒有報整棵樹完全正確的比例，也沒有報 clone 數對不對（見 `notes/12_sim_truth_survey/A_bulk.md` §4）。
- 真實資料 CRUK0063（5 個原發 region＋1 個淋巴結＋1 個復發）沒有真值，只看各方法的 truncal 指派與 presence／absence 合不合理（"CONIPHER provided the most realistic reconstruction"）。〔論文〕Supp Methods §5、Supp Fig 4

## 5. 參數來源表

批次預設指 `make_tx_simulations()`，也就是論文 benchmark 用的流程。`tx_simulation()` 單獨呼叫時的預設值另列。

| 參數 | 值或分布（批次） | 來源類型 | 對應真實量 | 證據 |
|---|---|---|---|---|
| `n_nodes`（clone 數） | 依 sample 組均勻抽 {8–15}、{12–23}、{22–29}；不分組時 8–29 | 固定範圍（論文稱依 TRACERx 與 previous studies） | 樹上 clone 數；程式不讀表中的 `NClusters` | `make_simulation.py:22,30,38`；Frankell Methods |
| 拓樸 | 隨機 binary＋剪葉 | 演算法規則 | 樹形 | `topology.py:9-71` |
| `n_samples` | 組內病人 `NSamples` 隨機抽一位 | 真實病人分布 | 多區域取樣數 | `make_simulation.py:32,98` |
| `n_positions`（SNV 數） | 病人 `NMutations`，只取 >150 | 真實病人分布＋門檻 | 突變負荷 | `make_simulation.py:97`；Frankell Methods "number of somatic SNVs >150" |
| `prop_truncal_snvs` | 病人 `%MutTruncal`，只取 <0.90（`tx_simulation` 預設 0.5） | 真實病人分布＋門檻 | truncal SNV 比例（"clonal in every tumour region"） | `make_simulation.py:92`、`simulate.py:20` |
| subclonal 枝的 SNV 數 | 均勻隨機切點 | 隨機（論文稱經驗分布，程式不符） | 各枝長度 | `evolution.py:35-45` |
| `prop_pos_gained`／`prop_pos_lost` | 同一位病人成對抽 | 真實病人分布 | 基因組 gain／loss 比例 | `make_simulation.py:95-96` |
| `prop_gained_truncal`／`prop_lost_truncal` | 各自獨立抽一位病人 | 真實病人分布（彼此和上一列的相關性沒有保留） | truncal CNA 比例 | `make_simulation.py:32,98` |
| WGD | 病人 WGD 狀態（clonal 236／subclonal 52／False 95，以 383 人計）；subclonal 時 1 次 | 真實病人分布 | WGD | `make_simulation.py:59-61,93-94`；〔實測〕表統計 |
| CN 事件種類 | gain_A／B／both；loss_B、cnloh_B；mutation loss 用 loss_A／cnloh_A；每位點最多一個 | 固定規則（依 Jamal-Hanjani／pan-cancer 模型） | allele-specific CN | `evolution.py:191-194,275` |
| `prop_mutloss_positions` | U{0.10..0.25}（Dataset 2 為 0） | 固定範圍，沒寫理由 | 被 CNA 刪掉的 SNV 比例 | `make_simulation.py:39`；筆記 05 |
| `mutloss_truncal` | True／False 各半 | 隨機 | loss 是否打到 truncal SNV | `make_simulation.py:41` |
| `fract_noise` | U{0.05..0.10}，1 個 noise cluster（Dataset 2 為 0） | 固定範圍，沒寫理由 | 假陽性／artefact 突變比例 | `make_simulation.py:40,73` |
| 每個 sample 的 clone 數 n̂ | U{3..8} | 固定範圍（"typically observed … in previous pan-cancer studies"） | 一個 region 內的 clone 數 | `make_simulation.py:51-52`；Frankell Methods |
| clone 比例 u | Dirichlet(1)×purity | 文獻慣例（"as done in previous studies"） | region 內 clone 組成 | `sequencing.py:35`；Supp Methods 4.1 |
| purity | 從 region purity（>0.2）抽兩個當上下限，每 sample U(min,max)（`tx_simulation` 預設 0.7–0.9） | 真實 region 分布（間接） | tumour purity | `make_simulation.py:90`、`sequencing.py:54` |
| coverage | 隨機抽一個 region 的 Coverage，全部 sample 共用（`tx_simulation` 預設 400；Dataset 3 固定 50／100／200／400） | 真實 region 分布 | 平均深度 | `make_simulation.py:91`、`sequencing.py:95-98` |
| 深度／alt 模型 | Poisson(f/ρ·γ)／Binomial(t, ψ) | 文獻慣例 | 每位點深度、alt 數 | `sequencing.py:95-104` |
| SNV allele | 永遠在 A（帶突變的那條） | 定義（"without loss of generality"） | 沒有 HP 意義 | `evolution.py:166-176`；Frankell Methods |
| CHR／POS | 依 hg18 染色體長度比例隨機撒 | 隨機 | 座標（和 CN 無關） | `conversion.py:35-44` |
| `minimum_branch_length`、`constant_multiplicity` | 1、True | 為了符合建樹方法的假設 | — | `make_simulation.py:62-63`；Frankell Methods |

## 6. 能證明什麼、不能證明什麼

能證明：
- 參數的邊際值落在 TRACERx 421（NSCLC）觀察過的範圍內，包括 SNV 數、truncal 比例、sample 數、purity、coverage、gain／loss 比例、WGD。〔程式＋論文〕
- Zenodo benchmark 確實是從真實摘要表抽的（以 coverage 核對）。〔實測〕

不能證明：
- **模擬的樹形像真實腫瘤。** 拓樸是組合學規則，clone 數範圍沒有附分布，而且在 ≤3 個 sample 的組比表中 `NClusters` 偏大。〔推論＋實測〕
- **模擬的 bulk 輸出（VAF、深度、CCF、CN 狀態頻率）像真實。** 作者沒有比較過。〔論文〕
- **參數之間的聯合結構被保留。** 除了 gain／loss 成對抽，其餘參數各自從不同病人抽。〔程式〕
- **適用 NSCLC 以外的癌種。** 所有分布都來自 TRACERx 421 NSCLC 的 short-read 多區域 WES。作者寫 "can also be used … based on other large sequencing datasets of other cancer types"（Frankell Methods），但沒有示範。依本專案需求表，TRACERx 屬 short read，只能當參數背景，不能當驗證參考。〔論文＋推論〕
- **模擬資料和建樹方法無關。** 模擬刻意遵守 ISA 與 constant multiplicity，"to reflect the requirements of corresponding methods"。這讓 benchmark 偏向遵守這些假設的方法，包括 CONIPHER 自己。〔論文＋推論〕

對本週第 3 項（比較新舊模擬器的逼真度）的意義〔推論〕：
- CONIPHER 只給了「參數從真實抽」這個先例，沒有可以直接沿用的「輸出 vs 真實」比較方法。
- 要主張 diplosim 比原版逼真，比較方法要自己設計，CONIPHER 文獻提供不了。

## 7. 未決問題

- Frankell ED Fig 4a–d 是示意圖還是資料圖：只讀了圖說，沒看圖。依圖說用詞（"Simulation of tree topology" 等）推論是示意圖。
- 論文說每個節點的 SNV 數來自經驗分布，程式是均勻切點。作者是否用過另一個沒公開的版本，在 repo 歷史（`git log` 從 `503174e` 起）裡沒找到對應程式。
- `NClusters` 的定義（是否含被移除的 cluster），以及 383 人和 401／421 人的差別：沒查。
- Zenodo 其他抽樣欄（`n_positions`、`prop_truncal_snvs` 等）是否也都在真實表裡：本機的 Zenodo 解壓目錄已刪（`/big8_disk/boyu114/phyclone_dataset/CONIPHER_rerun/zenodo` 不存在），只核對了 coverage。
- CN 狀態實跑只用一組我選的參數，沒有照表抽參數重跑；{4,1} 是否在別的設定下會出現（例如 subclonal WGD 後再加 subclonal CNA），沒有窮舉。
- CONIPHER Supp Methods §4.4 的頁面有部分在 pdftotext 輸出裡斷掉，沒有逐字讀完。和逼真度無關。
