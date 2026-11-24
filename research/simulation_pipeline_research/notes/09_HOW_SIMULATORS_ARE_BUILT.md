# 09 現有模擬器怎麼一步一步建出來

調查日期：2026-11-07。用途：腫瘤演化教學網站的知識來源（白話、繁體中文）。本檔只描述「現有工具怎麼建」，不提議 diplosim 怎麼改。

標記：〔論文〕附 DOI；〔程式〕附 `檔案:行號`（本機 submodule）或 GitHub repo＋commit；〔實測〕本 repo 既有的執行結果（附出處）；〔推論〕分析推論，沒有直接證實。AI 的回答不當證據；本檔所有程式行為都回到原始碼核對過。

已有分析直接引用，不重做：[01](01_PAPER_SIMULATION_DESIGN.md)、[02](02_CODE_PIPELINE.md)（PhyClone FS-CRP）、[05](05_OTHER_SIMULATORS.md)（Pairtree、CONIPHER）、[07](07_SISTEM.md)（SISTEM）、[08](08_SIMULATOR_COMPARISON.md)（三方比較）、`research/literature/papers/M07_smchet_benchmark_2024/summary.md`（SMC-Het）、`diplosim/docs/conipher_steps.md`。

## 1. 結論

1. **所有通過範圍測試的生成器，都是同一個四層骨架：先抽樹 → 把突變放到樹上 → 決定每個 clone 占多少細胞 → 從比例算期望 VAF，再抽 read。** 真值和觀測資料在同一次執行中寫出。〔程式，見 §4 各節〕
2. **差別主要在第一層（樹怎麼來）和第四層（read 怎麼來）。** 樹有四種來源：隨機組合規則（FS-CRP、Pairtree、CONIPHER、MASCoTE）、細胞生長模擬（SISTEM、MACHINA）、使用者手寫（HeteroGenesis）、人工設計（SMC-Het）。read 有兩種：直接抽計數（Binomial），或真的產生 read、比對成 BAM（HeteroGenesis＋w-Wessim、SMC-Het＋BAMSurgeon）。〔程式＋論文〕
3. **這次新找到、通過範圍測試的有 3 個：MACHINA `simulate`、HeteroGenesis（＋w-Wessim）、SMC-Het 的 BAMSurgeon 流程。** 其中只有 MACHINA 會自己長出樹。〔程式＋論文，見 §2〕
4. **不通過的 9 個，原因都在兩條測試之一：** 沒有 per-SNV 的 ref／alt 計數（OncoSimulR、MASCoTE、MOBSTER、CNAqc），或真值不是 clone tree（CHESS、Treeomics、CloneSig、ClonalSim），或沒有公開生成程式（PhyloWGS）。〔程式＋論文，見 §7〕
5. **所有通過的生成器都沒有 long read，也都沒有「同一條 read 上兩個 SNV 共現」。** 有 haplotype 標籤的只有 SISTEM（allele 0／1）、HeteroGenesis（A／B copy）、SMC-Het（PhaseTools 分 phase 的 read pool）和 diplosim（A＝HP1、B＝HP2）。〔程式＋論文〕

## 2. 範圍測試：哪些生成器通過

測試規則（使用者規則）：

- **條件 A：** 最終輸出能直接餵給 PhyClone 類的 bulk 建樹工具：每個 bulk sample、每個 SNV 的 ref／alt 計數，或能產生這些計數的 BAM。
- **條件 B：** 真值直接就是一棵 clone tree（clone、parent、SNV 屬於哪個 clone）。

| 生成器 | A：bulk 計數 | B：clone tree 真值 | 結果 | 主要證據 |
|---|---|---|---|---|
| PhyClone `fscrp.py`＋`sim_data_on_tree.py` | 是（Binomial 計數） | 是 | **通過**（已分析） | [02](02_CODE_PIPELINE.md) |
| Pairtree `pearsim` | 是（`.ssm` var／total） | 是（parent 向量） | **通過**（已分析） | [05](05_OTHER_SIMULATORS.md) |
| CONIPHER `TRACERx_simulation_tool` | 是（`_TX.tsv`） | 是（`_treeedges.tsv`） | **通過**（已分析） | [05](05_OTHER_SIMULATORS.md)、`diplosim/docs/conipher_steps.md` |
| SISTEM | 是（`readcounts.tsv`；但 alt 沒有抽樣） | 是（`clone_tree.nwk`） | **通過，有保留**（已分析） | [07](07_SISTEM.md) |
| diplosim（本 repo） | 是（`_TX.tsv`＋HP 欄） | 是 | **通過** | §4.8 |
| **MACHINA `simulate`** | 是（`reads_seed*.tsv`） | 是（`T_seed*.tree`、clustering） | **通過（新）** | §4.5 |
| **HeteroGenesis＋w-Wessim** | 間接：產生每個 clone 的 FASTA，再模擬 exome read → BAM | 是（使用者給的 `structure`） | **通過（新），樹要自己給** | §4.6 |
| **SMC-Het（BAMSurgeon 流程）** | 間接：BAM → MuTect VCF 的 ref／alt | 是（設計樹） | **通過（新），樹是人工設計** | §4.7 |
| PhyloWGS | 有現成 `.ssm` 資料 | 資料夾內沒找到真值樹 | 不通過：沒有生成程式 | §7 |
| OncoSimulR | 否 | 有 clone 譜系 | 不通過 | §7 |
| CHESS（Chkhaidze 2019） | 是 | 否（細胞譜系） | 不通過 | §7 |
| Waclaw 2015 | 摘要層沒找到 | — | 不通過（未讀程式） | §7 |
| MASCoTE | 否（只有 CNA，沒有 somatic SNV） | 是 | 不通過 | §7 |
| Treeomics | 程式沒公開 | 否（病灶樹） | 不通過 | §7 |
| CloneSig | 是 | 否（沒有樹） | 不通過 | §7 |
| ClonalSim | 是 | 否（只有分組） | 不通過 | §7 |
| CNAqc／MOBSTER | 否 | 否 | 不通過 | §7 |

已排除、不比較：clonesim（read 層只產生 single-cell 資料，見 [08](08_SIMULATOR_COMPARISON.md) 開頭）、VISOR、PSiTE（使用者 2026-10 已排除，見 memory「Simulator scope rule」）。

## 3. 共同骨架（流程圖）

```text
           ┌────────────────────────────────────────────────────────────┐
 第 1 層   │ 樹：clone 有幾個、誰是誰的 parent                            │
 樹        │  隨機規則（FS-CRP／Pairtree／CONIPHER）                       │
           │  或 細胞生長模擬（SISTEM／MACHINA）                           │
           │  或 使用者給、人工設計（HeteroGenesis／SMC-Het）              │
           └──────────────┬─────────────────────────────────────────────┘
                          ▼
 第 2 層   每個 SNV 放到一條邊（或一個 clone）上；子 clone 繼承 parent 的 SNV
 突變      （infinite sites）。有的工具再加 CN 事件、mutation loss、WGD
                          ▼
 第 3 層   每個 sample：purity、每個 clone 的細胞比例
 比例      （Dirichlet，或生長模擬後數細胞）→ CCF ＝ 子樹比例總和
                          ▼
 第 4 層   期望 VAF ＝ Σ 比例 × 帶突變 copy 數 ÷ Σ 比例 × total CN
 read      → depth（固定／Poisson／負二項）→ alt ~ Binomial
           或 真的產生 read（每個 clone 的基因組 → read → 依比例混合 → BAM）
                          ▼
 第 5 層   真值檔（樹、SNV→clone、比例、CN）＋給建樹工具的輸入檔
 輸出
```

〔推論：由 §4 各生成器的程式歸納〕

## 4. 逐一拆解（通過的生成器）

### 4.1 PhyClone FS-CRP 生成器

來源：上游 `Roth-Lab/PhyClone` commit `2738324`，`phyclone/tests/utilities/`。細節見 [02](02_CODE_PIPELINE.md)。論文：Hurtado et al. 2025，〔論文〕doi:10.1093/bioinformatics/btaf344。

1. **樹層：** 先用 CRP 把 SNV 分群（`fscrp.py:69` `simulate_labels`）。cluster 依大小由小到大加入；每加一個，就從目前的 root 中隨機挑 0 到全部個當它的 children（`fscrp.py:104` `simulate_tree`）。所以最大的 cluster 一定是 root。clone 數由 CRP 的 α 間接決定。〔程式〕本機 FS-CRP_Loss 的 100 棵真值樹全部符合「root 最大」。〔實測，[02 §4.1](02_CODE_PIPELINE.md)〕
2. **突變層：** CRP 分群就是「SNV 屬於哪個 clone」。ISA（每個 SNV 只在一個 node）。repo 內沒有 mutation loss 和 CN 擾動的生成程式。〔程式，[02 §4.7](02_CODE_PIPELINE.md)〕
3. **比例層：** 每個 sample 抽 Dirichlet(1,…,1) 當 clonal prevalence，post-order 加總成 CCF（`fscrp.py:7`、`fscrp.py:14`）。purity 是固定參數 `tumour_content`（預設 1.0）。〔程式〕
4. **read 層：** 每個 SNV、每個 sample 獨立抽 total CN（U[min_cn, max_cn]）和 genotype；算 ξ；alt ~ Binomial(depth, ξ)，depth 固定（`sim_data_on_tree.py:86`、`:121`）。CN 沒有 segment，也不跟著 clone 走。〔程式〕
5. **輸出：** 不寫檔，只寫進 networkx 節點屬性。〔程式，[02 §1](02_CODE_PIPELINE.md)〕

### 4.2 Pairtree：`pearsim`

來源：本機 submodule `upstream/pearsim`（`f22db48`）；576 份 benchmark 實際用 `0b9b249`（行號略不同）。論文：Wintersinger et al. 2022，〔論文〕doi:10.1158/2643-3230.BCD-21-0092。細節見 [05](05_OTHER_SIMULATORS.md)。

1. **樹層：** 每個新 node 以 0.75 的機率接在「前一個 node」下面，否則從已有 node 中均勻挑一個 parent（`pearsim/simulator.py:16-27`，`mu = 0.75` 在 `:20`）。clone 數 `-K` 直接指定。〔程式〕結果偏線性：576 棵中 153 棵（27%）是一條直線。〔實測，[08 §7](08_SIMULATOR_COMPARISON.md)〕
2. **突變層：** 每個 cluster 先分 1 個 SNV，其餘 SNV 依 Dirichlet(1) 抽出的機率分到各 cluster（`simulator.py:82-91`）。ISA，沒有 mutation loss。576 份的 CN 參數 `-C` 是 0。〔程式＋[05](05_OTHER_SIMULATORS.md)〕
3. **比例層：** 每個 sample 的 η ~ Dirichlet(α)，維度含 normal root；φ ＝ 祖先矩陣 × η（`simulator.py:44-67`，Dirichlet 在 `:49`）。576 份用 `--alpha 0.1`。purity 只隱含在 1 − η_root。〔程式〕
4. **read 層：** alt ~ Binomial(T, ω·φ)，T 固定，ω ＝ 0.5（diploid）（`simulator.py:69-75`、`:291`）。〔程式〕
5. **輸出：** `.truth.pickle`（parent 向量、φ、η）、`.params.json`（clusters）、`.ssm`（var_reads、total_reads）。〔程式，[05](05_OTHER_SIMULATORS.md)〕

### 4.3 CONIPHER：`TRACERx_simulation_tool`

來源：本機 submodule `upstream/TRACERx_simulation_tool`（`facd2d7`）。逐步對照見 `diplosim/docs/conipher_steps.md`（S1–S11）。論文：Grigoriadis et al. 2024，〔論文〕doi:10.1038/s41596-023-00913-9。

1. **樹層：** 葉子 1..n 遞迴二分；每次左邊的葉子數從 1..n−1 均勻抽（`src/topology.py:9-19`、`:32-43`）。加一個 normal root 接到 trunk（`:21-29`）。再隨機刪葉子，直到剩 `n_nodes`＋1 個節點（`:46-61`）。〔程式〕150 棵中 149 棵的最大分岔數是 2。〔實測，[08 §7](08_SIMULATOR_COMPARISON.md)〕
2. **突變層：** `prop_truncal_snvs` 比例的 SNV 放在 normal → trunk；其餘切段分給其他邊，每邊至少 1 個（`src/evolution.py:35-61`）。每個 SNV 是一個獨立 position，自己抽 CN 事件（gain／loss／cnLOH）、WGD、mutation loss，再隨機洗牌事件順序（`evolution.py:75-105`、`:191-355`）。SNV 一律在 allele A（`evolution.py:163-180`）。〔程式〕
3. **比例層：** 每個 sample purity ~ U(min, max)；隨機挑 3–8 個 clone；比例 ＝ Dirichlet(1) × purity，normal ＝ 1 − purity（`src/sequencing.py:28-63`）。〔程式〕
4. **read 層：** VAF ＝ Σ 比例 × 突變 copy ÷ Σ 比例 × (cnA＋cnB)（`sequencing.py:66-92`）；depth ~ Poisson(coverage × 該位點 CN ÷ 平均 CN)（`:95-99`）；alt ~ Binomial(depth, VAF)（`:102-104`）。選用的雜訊：一部分 SNV 改屬假 cluster（`src/noise.py:5-24`）。〔程式〕
5. **輸出：** `_TX.tsv`、`_treeedges.tsv`、`_cloneprops.tsv`、`_events.tsv`、`_info.tsv`（含 seed）。300 份可逐 byte 重現。〔程式＋實測，[05](05_OTHER_SIMULATORS.md)〕

### 4.4 SISTEM

來源：`samsonweiner/sistem` `627f888`（PyPI 1.0.5）。細節見 [07](07_SISTEM.md)。論文：Weiner & Bansal 2025，〔論文〕doi:10.1093/bioinformatics/btaf634。

1. **樹層：** clone 層級的 agent 生長：每代依 fitness 抽 birth／death，新的 driver 事件產生新 clone；結束時每個 site 依 clone 大小多項抽細胞；回溯祖先建樹，用 coalescent 解多分岔，刪掉太小的 clone（`ancestry.py` L237–298、L339–369；`lineage/lineage.py` L91–279）。clone 數沒有直接參數。〔程式〕
2. **突變層：** 每條邊的 passenger SNV 數 ~ Binomial(邊長〔代數〕, `SNV_pass_rate`)（`lineage/mutation.py` L57–62）。CN 是 region（預設 5 Mb）上的 focal／arm／整條染色體／WGD 事件，各自作用在 allele 0 或 1；child 複製 parent 基因組再套事件。deletion 刪到 SNV 時自然產生 mutation loss。〔程式，[07 §8–9](07_SISTEM.md)〕
3. **比例層：** 由生長後抽到的細胞數決定，不能直接指定。purity 由 `ncells_normal` 決定，各 site 幾乎相同。只有 leaf 帶細胞數。〔程式＋實測，[07 §4、§6](07_SISTEM.md)〕
4. **read 層：** DP ~ Poisson(coverage × 不加權平均 CN／2)；**alt ＝ round(DP × fraction)，沒有抽樣，fraction 也沒有用 CN 加權**（`data/reads.py` L296–302）。〔程式＋實測〕
5. **輸出：** `clone_tree.nwk`、`SNV_events.tsv`（含 Allele）、`CNA_events.tsv`、`observed_CNPs.tsv`、`readcounts.tsv`。clone 比例只在 pickle。〔程式，[07 §5](07_SISTEM.md)〕

### 4.5 MACHINA `simulate`（新）

來源：`elkebir-group/machina`（BSD-3）。HEAD `822330b` 的 `src/simulation/` 目錄列表只有 `simulation.h`、`simulationmain.cpp`、`cell.cpp` 等，沒有 `simulation.cpp`；`simulation.cpp` 的行號引用自 commit `16509b1`（該檔最後一次出現的版本）。〔程式〕論文：El-Kebir, Satas & Raphael 2018，〔論文〕doi:10.1038/s41588-018-0106-z。用途是多病灶（primary＋metastasis）。

1. **樹層：** 從一顆 founder 細胞開始做 agent-based 生長（`simulation.cpp:314` `init`、`:591` `simulate`）。每代每顆細胞以 birthRate ＝ 0.5(1＋s₀)^(1＋driver 數) 複製，否則死亡；s₀ ＝ 0.1 × logistic 因子（carrying capacity `K` 預設 5e4）（`src/simulation/cell.cpp` `performGeneration`；`simulationmain.cpp:124`）。細胞會遷移到新 site（`simulation.cpp:526` `migrate`，`-mig` 預設 1e-6）。結束後，只保留頻率 ≥ `_mutFreqThreshold` 的「可觀測突變」，把它們組成 clone tree（`simulation.cpp:922` `constructCloneTree`）。標頭註明模型來自 Reiter, Bozic, Chatterjee & Nowak 2013（`simulation.h:20`）。〔程式〕
2. **突變層：** 每次分裂，只有一個子細胞多一個新突變（`cell.cpp` 註解 "only cell j acquires a single new mutation"）。driver 以 `driverProb`（預設 1e-7）發生（`simulationmain.cpp:105`、`:121`）。clone 由可觀測突變定義，同一 clone 的突變寫成一個 cluster（`writeObservedClustering`，`simulation.cpp:1811`）。ISA；沒有 CN 事件。〔程式〕
3. **比例層：** 每個 sample 用 Gamma 抽樣模擬 Dirichlet（參數 ＝ 3 × 該 leaf 在 site 的比例）；正規化後 < 0.1 的 leaf 設為 0，再重新正規化（`simulation.cpp:155-185`，`simulateReadCounts` 內）。purity 是固定參數 `-P`（預設 1）（`simulationmain.cpp:115`、`:123`）。〔程式〕
4. **read 層：** depth ~ Poisson(`-C` coverage，預設 200)（`simulation.cpp:127`、`:202`）；頻率 < 0.1 設為 0；alt ~ Binomial(depth, 頻率 × purity ÷ 2)（"heterozygous diploid"，`:205-218`）；選用的定序錯誤率用 Binomial 互換 ref／alt（`:224-229`）。〔程式〕
5. **輸出：** `T_seed*.tree`／`.dot`（clone tree）、`T_seed*.labeling`（clone 在哪個 site）、`G_seed*.tree`（migration graph）、`clustering_observed_seed*.txt`、`drivers_seed*.txt`、`reads_seed*.tsv`（`simulationmain.cpp:26-76`）。〔程式〕

### 4.6 HeteroGenesis＋w-Wessim（新）

來源：`GeorgetteTanner/HeteroGenesis`（GPL-3.0，`4c9a142`）、`GeorgetteTanner/w-Wessim2`（`b3c3fa2`）。論文：Tanner et al. 2019，〔論文〕doi:10.1093/bioinformatics/bty1063。

1. **樹層：** **不產生樹。** 使用者用 `structure` 參數寫「clone、和 parent 的演化距離、parent」，例如預設 `clone1,0.2,germline,clone2,0.8,clone1`（`heterogenesis_vargen.py:66-68`、`:186-198`）。〔程式〕
2. **突變層：**
   - 先做 germline：每條染色體有 A、B 兩份 copy，加 germline SNV／indel／CNV（可從 dbSNP 抽）（`heterogenesis_vargen.py:664-688`）。〔程式〕
   - somatic 事件總數 ＝ 基因組長度 × 速率（SNV 預設 1e-5／bp）（`:616`）。每個事件依「演化距離 ÷ 總距離」的機率分給某個 clone（`:567-569` `chooseclone`、`:693-713`）。〔程式〕
   - 依樹的順序處理 clone：先 deepcopy parent 的所有變異和染色體 copy，再把自己的事件洗牌後依序套上（`:720-760`）。〔程式〕
   - SNV 依「染色體長度 × copy 數」挑染色體，再隨機挑一份 copy（A、B 或複製出的 copy）（`:281-285`、`:341-383`）。CNV 長度、倍數用 lognormal；aneuploidy 可以是整條染色體或 WGD，新 copy 繼承原 copy 的所有變異（`HeteroGenesis_Workflow.md` 第 5 步）。〔程式〕
3. **比例層：** 使用者給 clone 比例檔（例：germline 0.2、clone1 0.65、clone2 0.15，`example_clones.txt`）。germline 的比例就是 1 − purity。〔程式〕
4. **read 層：**
   - `freqcalc.py` 只算期望值：每個變異的 copy 數 × clone 比例加總，寫成 bulk VCF 的 AF:TC:CN:PH（PH ＝ 在 A 或 B）（`freqcalc.py:164`、`:186`）。這一步沒有抽樣。〔程式〕
   - 真的 read：對每個 clone 的 FASTA 跑 w-Wessim（in silico exome capture，BLAT 對 probe；w-Wessim2 用 ReSeq 加 Illumina 錯誤），依 clone 比例合併 read（README）。〔程式，README〕ref／alt 計數要再比對、call variant 才得到。〔推論〕
5. **輸出：** 每個 clone 的 `cloneX_variants.txt`（事件順序）、每份 copy 的 FASTA、`cnv.txt`（phased major／minor）、clone 與 bulk 的 VCF。〔程式，README〕

### 4.7 SMC-Het 的 BAMSurgeon 流程（新）

> 2026-11-10 補：模擬框架的程式在 CPAN `BOUTROSLB/NGS-Tools-BAMSurgeon-v1.0.0`（2024 論文 Code availability 指向它），不在 GitHub。phase a／b 每個 node 每條染色體剛好各一半（`bin/make_yaml_het.pl:240-244`）。見 [11](11_SIMULATOR_EVOLUTION_ASSUMPTIONS.md)。

來源：Salcedo et al. 2024，〔論文〕doi:10.1038/s41587-024-02250-y（本 repo M07）；框架的前一篇 Salcedo et al. 2020，〔論文〕doi:10.1038/s41587-019-0364-z；BAMSurgeon：Ewing et al. 2015，〔論文〕doi:10.1038/nmeth.3407。

1. **樹層：** **人工設計。** 51 棵：25 棵依 PCAWG 人工建樹、16 棵依文獻、10 棵是一個乳癌的邊界案例。〔論文 2024 p.3，M07 summary〕PCAWG 樹有多種可能 topology 時隨機選一棵，並平衡 branching 與 linear。〔論文，M07 summary〕
2. **突變層：** 每個 node 設 SNV／SV／indel 數；SNV「半隨機」放置，符合指定的 trinucleotide signature 與 replication timing。保留演化順序：除了 deletion，子 clone 帶 parent 的所有突變。CNA 是整條染色體長度的事件。〔論文 2024 Methods，`pmc_fulltext.txt:279`〕
3. **比例層：** 每個 node 的 CP（cellular prevalence）與 purity 寫在設計裡。〔論文〕
4. **read 層（read-level spike-in）：**
   1. 以 GIAB GM24385（HG002）300× Illumina BAM 為底，用 PhaseTools 定相（phased contig 中位約 85 kb）。
   2. 依「phase × 染色體」切成 sub-BAM（每份代表一條 parental copy）。
   3. 每個 read pool 依 CP 與 fractional copy 數下採樣，模擬 subclone 與 CNA。2020 年 Methods 寫的是：每個 window 保留 floor(w × p) 對 read。
   4. 用 BAMSurgeon 在各 read pool 修改 read，spike-in SNV／SV／indel。
   5. 合併回 tumor BAM，再用 MuTect 叫 SNV、Battenberg 叫 CNA 與 purity。
   〔論文 2024 Methods；2020 Methods（WebFetch 摘要，原文未逐字核對 floor(w × p)）〕
5. **輸出：** EGA 的模擬 BAM（EGAS00001002092）、Synapse 的 VCF、Battenberg 輸出與真值檔（syn2813581）。〔論文 2024 Data availability〕模擬框架程式在 CPAN `NGS-Tools-BAMSurgeon-v1.0.0`（Perl）。〔論文 2024 Code availability〕在 GitHub `smc-het-challenge` 組織的 repo 列表（2026-11-07）中，沒找到這個模擬框架的程式。〔程式〕

### 4.8 diplosim（本 repo）

來源：`diplosim/src/`（branch `diplosim-v1`）。設計紀錄：`diplosim/DECISIONS.md`。對照對象是 CONIPHER `facd2d7` 的 S1–S11（`diplosim/docs/conipher_steps.md`）。

標記：**沿用**＝照 CONIPHER 的函式移植（附對應函式）；**新寫**＝CONIPHER 沒有；**刪除**＝CONIPHER 有、diplosim 拿掉。

| 層 | 步驟 | diplosim 的做法 | 沿用／新寫 |
|---|---|---|---|
| — | S1 參數 | `simulate()`（`lib.rs:65`）收 `Params`（`params.rs:60`）。固定**一個** bulk sample，所有 clone 都在這個 sample 裡；不提供 `n_samples`、`min/max_clones_per_sample`、`all_leaf_observed`（DECISIONS 2026-10-29） | 沿用 `tx_simulation`（`simulate.py:13`），刪掉多 sample 參數 |
| 樹 | S2 建樹 | 葉子遞迴隨機二分 → 加 normal root → 隨機剪葉（`topology.rs:57` `split`、`:68` `make_tree`、`:97` `prune_tree`、`:109` `simulate_topology`） | 沿用 `topology.py:9-64` |
| 突變 | S3 SNV 放到邊上 | truncal 比例放 normal → trunk，其餘切段分給其他邊（`evolution.rs:273` `snv_assignment`） | 沿用 `evolution.py:48` |
| 突變 | S4 CNA | 每個 position 抽 gain／loss／cnLOH、mutation loss（`evolution.rs:421` `cna_assignment`） | 沿用 `evolution.py:191-355` |
| 突變 | S4' 第二個 truncal CNA | `prop_pos_second_cna`（預設 0 ＝ CONIPHER）：已有 truncal CNA 的位置再接最多 3 個（`evolution.rs:318` `extra_truncal_cnas`） | 新寫（DECISIONS 2026-10-31） |
| 突變 | S5 WGD | clonal／subclonal WGD（`evolution.rs:297` `wgd_assignment`） | 沿用 `evolution.py:75-88` |
| 突變 | S6 事件順序 | 每個 position 洗牌事件，從 trunk 往下套到 `[cnA, cnB, mut]`（`evolution.rs:342` `concat_all_events`、`:390` `mutation_node_assignment`） | 沿用 `evolution.py:101-132` |
| 突變 | H1 SNV 在哪條 HP | 每個 SNV 以 `prop_snv_on_b`（預設 0.5）落在 B（`hp.rs:28` `draw_alleles`）；落在 B 時把該 position 的 A、B 對調（`hp.rs:37` `relabel`） | 新寫（DECISIONS 2026-10-30） |
| 比例 | S7 clone 混合 | purity ~ U(min, max)；所有非 root clone ~ Dirichlet(1) × purity；normal ＝ 1 − purity（`sequencing.rs:59` `simulate_sample`） | 沿用 `sequencing.py:28-63`（只留一個 sample） |
| read | S8 期望 VAF | Σ 比例 × 突變 copy ÷ Σ 比例 × total CN（`sequencing.rs:82` `expected`） | 沿用 `sequencing.py:66-92` |
| read | S9 計數 | depth ~ Poisson(coverage × CN ÷ 平均 CN)；alt ~ Binomial(depth, VAF)（`sequencing.rs:133` `make_sequencing_data`，`:144-151`） | 沿用 `sequencing.py:95-104` |
| read | H2 HP 拆分 | alt 全給 SNV 所在的 HP；ref 依兩條 allele 的 copy 數（clone 比例加權、含 normal）用 1 次 Binomial 拆成 HP1／HP2（`hp.rs:68` `split_counts`） | 新寫（DECISIONS 2026-10-30） |
| read | S10 假 cluster 雜訊 | 移除；HP0、mistag、base error、depth dispersion 也一併移除 | 刪除（DECISIONS 2026-11-06） |
| 輸出 | S11 輸出 | 隨機 CHR／POS（`output.rs:31` `assign_loci`）；`<name>.tsv`、`_TX.tsv`、`_treeedges.tsv`、`_cloneprops.tsv`、`_info.tsv`（`output.rs:84` `write_all`） | 沿用 `conversion.py:4-44`、`simulate.py:89-95` |
| 輸出 | 真值 `truth/` 與 HP 欄 | `HP1_REF`、`HP1_ALT`、`HP2_REF`、`HP2_ALT`、`ALLELE` 欄（`output.rs:100-101`）；`truth/genotypes.tsv`、`snv_edges.tsv`、`events.tsv`（`output.rs:235` `write_truth`） | 新寫 |

〔程式〕

第一階段實驗設定（2026-11-07）：`--prop-pos-gained 0 --prop-pos-lost 0`，不產生 CNA／LOH，WGD 預設關閉；程式預設值沒有改。〔DECISIONS 2026-11-07〕

## 5. 四層對照表

| 生成器 | 樹層 | 突變層 | 比例層 | read 層 |
|---|---|---|---|---|
| PhyClone FS-CRP | CRP 分群＋由小到大接成樹；root 最大 | CRP 群＝clone；ISA；無 CN 事件 | 每 sample Dirichlet(1)；purity 固定 | 每 SNV×sample 獨立抽 CN；Binomial，depth 固定 |
| Pairtree pearsim | 0.75 機率接前一個 node；偏線性 | 每群 ≥1，其餘依 Dirichlet(1) | 每 sample Dirichlet(α)，含 normal | Binomial(T, 0.5·φ)，T 固定，無 CN |
| CONIPHER | Yule 式隨機二分＋剪葉 | 每邊切段；每 position 獨立 CN、WGD、mutation loss | 每 sample 3–8 clone，Dirichlet(1)×purity | Poisson depth（隨 CN）＋Binomial |
| SISTEM | clone agent 生長＋coalescent 解多分岔 | 每邊 Binomial(代數, rate)；region CN 綁在 allele 0／1 | 生長後數細胞；purity 各 site 相同 | Poisson depth；alt＝round，無抽樣、無 CN 加權 |
| MACHINA | 細胞 agent 生長（logistic、driver、遷移）→ 可觀測突變組成 clone tree | 每次分裂 1 個新突變；ISA；無 CN | 每 sample Gamma→Dirichlet；< 0.1 歸零；purity 固定 | Poisson depth＋Binomial(freq·purity/2) |
| HeteroGenesis＋w-Wessim | 使用者給（含演化距離） | 事件數依距離分給 clone；繼承 parent；落在 A／B copy；CNV、aneuploidy、WGD | 使用者給比例檔 | 每個 clone 的 FASTA → exome read → 依比例混合 → BAM |
| SMC-Het | 人工設計 51 棵 | 設計的 SNV 數、signature、整條染色體 CN | 設計的 CP、purity | HG002 BAM 依 phase 分 pool → 下採樣 → BAMSurgeon spike-in → BAM |
| diplosim | 沿用 CONIPHER | 沿用 CONIPHER＋新寫 HP1／HP2（50%） | 一個 sample，所有 clone，Dirichlet(1)×purity | 沿用 Poisson＋Binomial＋新寫 HP 拆分 |

〔程式＋論文，見 §4〕

## 6. 樹形生成器：常見的隨機樹模型

一句話：**不同的隨機樹模型，會產生不同「胖瘦」的樹。** 越平衡的模型，兩邊子樹大小越接近；越不平衡的模型，越像一條長梯子或一條直線。

| 模型 | 怎麼長 | 傾向的形狀 | 在哪裡用到 | 來源 |
|---|---|---|---|---|
| Uniform（每種樹機率相同） | 所有標號樹等機率，可用 Prüfer 序列抽 | 對 binary cladogram 的 uniform（PDA，β ＝ −1.5）比 Yule 不平衡 | PhyClone 論文的 forest prior `1/(|b|+1)^(|b|−1)`；MASCoTE 用 Prüfer 序列抽樹（`src/Evolution.py:28-100`，`raphael-group/mascote` `dd93162`） | 〔論文〕Aldous 2001 doi:10.1214/ss/998929474（PDA ＝ β −1.5）；〔論文〕btaf344 補充 S1.3；〔程式〕。clone tree 每個 node 都有標號，和 cladogram 不同，平衡程度能否直接類比是〔推論〕 |
| Yule（pure birth）＝ Kingman coalescent 的形狀 | 每個 lineage 以相同速率分裂；每次分裂，左邊大小在 1..n−1 均勻 | 比 PDA 平衡；真實大型物種樹介於兩者之間 | CONIPHER 的 `split` 正是「左邊葉子數均勻抽」（`topology.py:12`），剪葉前是 Yule 式 binary tree；SISTEM 用 coalescent 解多分岔 | 〔論文〕Aldous 2001：Yule、Markov、coalescent 是同一個模型；Markov β ＝ 0，β 越大越平衡。CONIPHER＝Yule 是〔推論，依程式〕 |
| Branching process（birth–death） | 細胞以 birth／death 速率分裂或死亡；可加 selection、空間限制 | 依參數而定；空間結構會改變演化模式（快速擴張、逐步分化、branching、近中性） | MACHINA（logistic＋driver）、SISTEM（clone agent）、CHESS（空間格點）、Treeomics 的模擬 | 〔論文〕Noble et al. 2022 doi:10.1038/s41559-021-01615-9；〔程式〕§4.4、§4.5 |
| CRP／FS-CRP | CRP 分群，再把群接成樹 | PhyClone 程式版：root 一定是最大群，parent ≥ child | PhyClone 測試程式 | 〔程式＋實測〕[02 §4.1](02_CODE_PIPELINE.md) |
| 「接前一個 node」規則 | 以 μ 機率延長目前的枝 | μ ＝ 0.75 時偏線性，27% 是直線 | Pairtree pearsim | 〔程式＋實測〕§4.2 |
| TSSB（tree-structured stick breaking） | 兩層 stick breaking：「停在這個 node」的 stick ~ Beta(1, λ^depth·α)，「往哪個 child」的 stick ~ Beta(1, γ) | α、λ 控制深度（λ < 1 時越深越容易停下），γ 控制分岔數 | PhyloWGS 的 tree prior（`tssb.py:185`、`:214-217`，`morrislab/phylowgs` `2205be1`）；PhyClone 的 TSSB benchmark | 〔論文〕Adams, Ghahramani & Jordan 2010（arXiv:1006.1062）；〔程式〕。λ、γ 對形狀的影響是〔推論，依公式〕 |
| treeCRP | CRP 的樹狀延伸 | 論文報告和 TSSB 的還原能力相近 | PhyloWGS 團隊的比較 | 〔論文〕Deshwar, Vembu & Morris 2015，PSB 20:20–31（PMID 25592565，PubMed 沒有 DOI） |

教學重點〔推論〕：

- 模擬器選的樹模型就是「真值樹長怎樣」的假設。換一個模型，benchmark 的難度就變了。例如 Pairtree 偏線性、CONIPHER 偏 binary、FS-CRP 的 root 一定最大。
- 只有 branching process 類的模型，樹形來自生物機制（分裂、死亡、選擇）。其他模型的樹形來自數學規則，不保證像真實腫瘤。
- [08 §7](08_SIMULATOR_COMPARISON.md) 已指出：沒有一個工具拿模擬樹和真實腫瘤樹比過分布。

## 7. 不通過的生成器與理由

| 生成器 | 論文 | 檢查了什麼 | 為什麼不通過 |
|---|---|---|---|
| PhyloWGS | doi:10.1186/s13059-015-0602-8 | `morrislab/phylowgs` `2205be1` 的檔案列表 | `phylowgs_sims/` 只有 100 份 `emptysim.*` 的 `.ssm`／`.cnv` 資料。在 repo 檔名關鍵字 sim、gen 內沒找到生成程式。`tssb.py` 是推論用的 prior，不是資料生成器。〔程式〕 |
| OncoSimulR | doi:10.1093/bioinformatics/btx077 | `rdiaz02/OncoSimul` `26d96c7` 的 `R/OncoSimulR.R` | `samplePop` 的 whole-tumour 取樣只輸出「每個基因頻率 ≥ `thresholdWhole`（預設 0.5）就記為 1」的 0／1 向量（`OncoSimulR.R:279-323`、`:1587-1590`），沒有 ref／alt 計數。有 clone 譜系圖（`plotClonePhylog`，`:1469`）。〔程式〕 |
| CHESS（Chkhaidze 2019） | doi:10.1371/journal.pcbi.1007243 | `kchkhaidze/CHESS.cpp` `6af3a0a` | 有 bulk 計數：depth（固定／Poisson／overdispersed beta-binomial），alt ~ Binomial(depth, 0.5 × 帶突變細胞比例），alt < min_reads 丟掉（`src/CellSample.cpp:35-87`、`:121-141`）。但真值是細胞層級譜系（每次分裂 Poisson 個新突變，`src/Cell.cpp:155-163`），`clone_id` 是細胞類型，同一類型內的 SNV CCF 不同。所以真值不是 clone tree。沒有 CN，purity 1。〔程式＋推論〕 |
| Waclaw 2015 | doi:10.1038/nature14971 | PubMed 摘要 | 摘要只描述空間模型和異質性。在摘要中沒找到 read count 輸出；程式未讀。〔論文〕 |
| MASCoTE | HATCHet 論文 doi:10.1038/s41467-020-17967-y | `raphael-group/mascote` `dd93162` 的 `src/*.py`、README | 有隨機樹（Prüfer）和 haplotype-specific CNA／WGD，產生 read 與 BAM。但在 `src/*.py` 關鍵字 snv、somatic、point 內沒找到 somatic SNV。只能測 CNA，不能給 per-SNV 計數。〔程式〕 |
| Treeomics | doi:10.1038/ncomms14114 | 論文 Methods；`reiterlab/treeomics` `913d047` 檔案列表 | 模擬用 multi-type branching process，depth 負二項。但真值主要是「病灶（site）之間的樹」。repo 檔名關鍵字 sim、bench 內沒找到模擬程式，論文只說模擬的 phylogeny 放在 GitHub。〔論文＋程式〕 |
| CloneSig | doi:10.1038/s41467-021-24992-y | `judithabk6/clonesig` `ec9d0fc` 的 `clonesig/data_loader.py` `SimLoader` | 有 beta-binomial 計數、lognormal depth、隨機 CN（`data_loader.py:462-541`）。但只有 J 個 clone 的 CCF，沒有樹；CCF 依序遞減（`mixin_init_parameters.py:73-79`）。每個 SNV 的 CN 獨立抽。〔程式〕遞減 CCF 只和線性樹一致是〔推論〕。 |
| ClonalSim（Bioconductor） | — | `bioc/ClonalSim` `6048f4b` 的 `R/` | 有負二項 depth＋Binomial alt（`R/noise_model.R:113`、`:195`）。clone 關係只用「共享突變的 clone 群組」表示；預設 `n_mut_shared = list("2 3 4", "3 4", "1 2")`（`R/simulateTumor.R:88`）。{1,2} 和 {2,3,4} 部分重疊，不能排成一棵 ISA 樹。〔程式＋推論〕 |
| MOBSTER `random_dataset` | doi:10.1038/s41588-020-0675-5（未用 PubMed 核對） | `caravagnalab/mobster` `85c898f` 的 `R/random_dataset.R` | 只從 Beta＋Pareto 混合抽 VAF 值（`random_dataset.R:25-100`），沒有 read 計數，也沒有樹。〔程式〕 |
| CNAqc | — | `caravagnalab/CNAqc` `4b7cea4` 的 `R/` 檔名 | 在 `R/` 檔名關鍵字 simul、random 內沒找到模擬器。它是 QC 工具。〔程式〕 |

## 8. 缺口

1. **long read：** 所有通過的生成器都沒有 long read。HeteroGenesis、MASCoTE、SMC-Het 的 read 都是 Illumina short read。〔程式＋論文〕
2. **同一條 read 上的共現：** 沒有一個生成器在計數層輸出。BAM 類（HeteroGenesis、SMC-Het）在 read 層原則上帶有共現，但 short read 很少同時覆蓋兩個 SNV。〔推論〕（共現已從 CLAUDE.md 需求表拿掉，2026-11-04。）
3. **隨機樹＋read 層同時具備：** MACHINA 有隨機樹但只有計數；HeteroGenesis 和 SMC-Het 有 BAM 但樹要人工給。〔程式＋論文〕
4. **單一 bulk sample：** MACHINA、CONIPHER、Pairtree、SISTEM 的設計都以多 sample 為主；diplosim 改成一個 sample。〔程式〕
5. **樹形的生物依據：** 只有 branching process 類（SISTEM、MACHINA、CHESS）的樹形來自生物機制。所有工具都沒有拿模擬樹和真實腫瘤樹比過分布（[08 §7](08_SIMULATOR_COMPARISON.md)）。〔推論〕
6. **CN 模型：** FS-CRP、CloneSig 的 CN 是每個 SNV 獨立抽；CONIPHER、diplosim 是每個 position 獨立的 CN 歷史，沒有 segment。有 segment／region 的是 SISTEM、HeteroGenesis、MASCoTE、SMC-Het。〔程式〕

## 9. 查證範圍與失敗紀錄

- GitHub：用 `gh api` 讀 repo 檔案列表與檔案內容（2026-11-07）。下載的原始碼暫存在 scratchpad `gh/`，沒有 clone 進主 repo。
- 論文：PubMed（metadata 與 DOI）、PMC 全文（Chkhaidze 2019、Treeomics、Salcedo 2020，經 WebFetch 摘要；以這些摘要為依據的句子都已標出），Aldous 2001（作者網站 PDF，`pdftotext` 後逐字核對）。
- 沒有找到或沒有查：
  - 「TumorSim」：在 Web 搜尋關鍵字 "TumorSim" simulator 內沒找到同名的獨立工具。
  - TNSim（`lnmxgy/TNSim`）、CNAsim、tumorevo：搜尋時看到，但沒有讀程式，本檔不判定。
    - TNSim 補查（2026-11-10，讀 README，repo 最後 push 2018-05-26）：三支 C++ 程式。NorSim 在 reference 上給正常樣本加 germline 變異，並記下 heterozygous 位點；TumSim 從 parent 的 `.sim` 繼承變異、再加自己的 SNV／indel（README 寫可指定一段高密度區；程式實際用 `-H` 檔，可多段；另有預設 1/3 的 SNV 兩條同時突變，見 [11](11_SIMULATOR_EVOLUTION_ASSUMPTIONS.md)），分枝之間用 `-C`／`-N` 互相避開同一位點，所以樹要使用者一個 subclone 一個 subclone 串；ReadGen 從每個 `.sim` 抽 Illumina 型 short read（預設 100 bp，可單端或 paired-end）輸出 FASTQ。只假設二倍體，沒有 CN、比例、樹的真值檔。〔程式：README〕座標細節見 [10](10_SNV_COORDINATES.md)。
  - MOBSTER 的 DOI 沒有用 PubMed 核對。
  - SMC-Het 的 CPAN 模擬框架（Perl）沒有下載閱讀；§4.7 的 read 層步驟只依論文 Methods。
  - MACHINA HEAD `822330b` 的目錄沒有 `simulation.cpp`，原因未查；行號用 `16509b1` 的版本。
