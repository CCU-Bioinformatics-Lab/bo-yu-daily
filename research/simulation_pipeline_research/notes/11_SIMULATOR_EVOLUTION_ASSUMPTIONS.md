# 11 會用座標的四個模擬器，符不符合腫瘤演化假說（2026-11-10）

問題（使用者 2026-11-10）：11-11 投影片第 9 頁列了「模擬時會用座標的工具」：SISTEM、HeteroGenesis、SMC-Het、TNSim。它們的機制符不符合腫瘤演化假說？本檔只描述現有工具，不決定 diplosim 怎麼改（M1）。

做法：4 個 subagent 各查一個工具，讀程式與論文，逐條對照假說清單（`research/literature/surveys/tumor_evolution_history_2026-11-05/09_core_hypotheses.md`、`summary.md`、`04_haplotype_distribution.md`、`08_parent_of_origin.md`）。主 agent 抽查了每個工具最關鍵的行號，都和回報一致：
- SISTEM：`genome/chromosome.py:63-66, 98`（淺拷貝與 `add_SNV`）
- HeteroGenesis：`heterogenesis_vargen.py:250-254, 281-285`
- SMC-Het：CPAN `bin/make_yaml_het.pl:230-253`、`lib/NGS/Tools/BAMSurgeon/Somatic.pm:557`
- TNSim：`TumSim(v3.0).cpp:20-29, 212-222, 774-777`

其餘行號是 subagent 回報，未逐一重抓。原始碼暫存在 session scratchpad，沒有放進 repo。沒有執行任何一個工具。

標記：〔程式〕附 `檔案:行號`＠commit；〔論文〕附段落或原句；〔推論〕。

版本：SISTEM `627f888`；HeteroGenesis `4c9a142`（w-Wessim2 `b3c3fa2`）；SMC-Het 用 CPAN `NGS-Tools-BAMSurgeon-v1.0.0`（2016-05-25）與 BAMSurgeon tag 1.2＝`30901c2`；TNSim `5d20fae`（repo 只有 2 個 commit，2018-05-26）。

## 1. 結論

1. **四個都不是「演化過程」模擬，只有 SISTEM 有族群動態。**
   - SISTEM 用有選擇的 birth–death 生長長出樹。
   - HeteroGenesis、TNSim 的樹由使用者給。
   - SMC-Het 的樹是人工設計，參考 PCAWG 與文獻。
   - 子 clone 繼承 parent 的突變，四個都有。〔程式＋論文〕
2. **SNV 落在哪條 HP：四個都假設兩條機會相等。** 差別在細節：
   - SISTEM、HeteroGenesis：機率和份數成正比。
   - SMC-Het：每個 node、每條染色體剛好一半，是確定性的，和份數無關。
   - TNSim：het 時 50%；但預設 1/3 的 SNV 兩條同時突變，這不符合生物機制。
   - 四個都讓 SNV 彼此獨立，都沒有 kataegis 那種同一條上的 cis 成簇。這和 diplosim 現在的「獨立 50%」一致。〔程式〕
3. **四個都不分父母，也沒有 Xi 突變較多。** SISTEM、HeteroGenesis 預設只做 chr1–22；SMC-Het 2024 排除 X、Y；TNSim 只假設二倍體。〔程式＋論文〕
4. **最接近生物的部分是 CN 和 SNV 的時序。** SISTEM、HeteroGenesis、SMC-Het 都會讓 gain 前的 SNV 被複製（multiplicity > 1），CN loss 會帶走 SNV。TNSim 沒有 CN。第一階段只做 SNV、關掉 CNA，所以這部分現在用不到。〔程式〕〔推論〕
5. **沒有一個工具的論文為 SNV 放置或 HP 分配給生物依據，也沒有拿真實腫瘤驗證這部分。** 驗證只到：DICE-bar 建樹評估（SISTEM）、exome coverage（HeteroGenesis）、模擬值對設計值（SMC-Het）、摘要說統計特徵相近（TNSim）。〔論文〕

## 2. 對照表

符合＝符合假說；部分＝部分符合；不符＝不符合；—＝不涉及。

| # | 假說 | SISTEM | HeteroGenesis | SMC-Het | TNSim |
|---|---|---|---|---|---|
| 1 | 樹的來源；克隆演化 | 符合：birth–death＋driver 長出樹；部分：passenger 事後加、< 5% 的 clone 從真值刪掉 | 部分：使用者給樹，子 clone 繼承 parent | 部分：51 棵人工設計，參考 PCAWG 與文獻；branching／linear 刻意平衡 | 部分：使用者一層一層串，子代繼承 parent |
| 2 | ISA；突變丟失 | 符合：ISA 近似；deletion 帶走 SNV | 部分：同一 copy 嚴格 ISA；loss 帶走 SNV | 部分：只有整條 copy 刪除會丟；有 seed 重用風險 | 嚴格 ISA（`-N` 擋兄弟同位點）；沒有丟失 |
| 3 | 選擇；driver vs passenger | 符合：driver 受選擇、passenger 中性 | — | —（CP 抄自真實腫瘤，間接帶入） | — |
| 4 | 分子時鐘 | 符合：passenger ~ Binomial(代數, rate)；不符：速率全程固定 | —：「演化距離」只是分配比例 | —：枝長＝設計的 SNV 數 | —：`-r` 是每層一次加完的比例 |
| 5 | 區域突變率、signature、context | 不符：均勻、無 context | 不符：均勻（可改給清單） | 部分：trinucleotide signature＋replication timing | 部分：只有使用者指定的高密度區 |
| 6 | SNV 落在哪條 HP | 機率 ∝ 份數，二倍體 50%，獨立，無 cis | 機率 ∝ 整條 copy 數，二倍體 50%，獨立，無 cis；focal gain 不改機率 | 每 node 每染色體剛好一半，和份數無關，獨立，無 cis | het 50%、獨立；**預設 1/3 兩條同時突變（不符）**；高密度區沒有 cis |
| 7 | parent-of-origin；chrX | — | —；chrX 不符（預設不含） | —：男性底板，2024 排除 X、Y | — |
| 8 | CN／LOH／WGD 與 SNV 時序 | 部分：原理對；同一邊 SNV 固定排在 CNA 後；淺拷貝高估 multiplicity | 符合：gain 前 SNV 被複製；事件順序隨機洗牌 | 部分：只到整條染色體；node 內固定先 SNV 後 gain | 不符：LOH 只作用在單一鹼基；沒有 CN |
| 9 | clone 比例、purity、消失 | 符合：由族群動態產生；部分：真值刪掉小 clone | —：使用者給比例檔 | 部分：抄自真實腫瘤的估計值 | 部分：要使用者自己合併 FASTQ |
| 10 | 作者的依據與驗證 | 有演化動機；SNV／HP 無依據；主文無真實樹比較 | 功能清單，無引用；只驗證 exome coverage | 參數來自真實腫瘤；只比模擬值對設計值 | 只拿到摘要 |

diplosim 對照（〔程式〕，`tumor_evolution_history_2026-11-05/summary.md` 結論 1）：隨機樹＋隨機放置的 SNV，沒有時間、選擇、座標；每個 SNV 獨立 Bernoulli(0.5) 選 HP（`src/hp.rs`）。第 6 列和四個工具同類；第 5、8 列四個工具有、diplosim 沒有，但第一階段用不到。

## 3. 各工具重點

### SISTEM（Weiner & Bansal 2025, doi:10.1093/bioinformatics/btaf634）

- **樹：** clone 是 agent。每代依 fitness 抽 birth 數，birth 機率＝(fitness／平均 fitness) × Etot／(Etot＋Ntot)，也就是 logistic 生長。分裂時可能出新 driver，產生新 clone。〔程式 `lineage/cell.py:169-178`、`ancestry.py:109-150`〕
- **作者自己承認的代價：** "The cost of this optimization is the inability to simulate passenger mutations and cell-to-cell variability during the branching process."〔論文 §2 第 4 段〕
- **HP：** 依拷貝長度（region 數）抽一條 copy，它的 allele 0／1 就是 HP。〔程式 `genome/genome.py:68-85`、`lineage/mutation.py:141-165`〕
- **固定速率：** "SISTEM uses constant mutation rates across lineages"。〔論文 Discussion 第 2 段〕
- **程式問題 a：** 同一條邊上順序固定：driver 事件 → passenger CNA → passenger SNV。所以同一條邊的 gain 永遠不會複製同一條邊的 SNV。〔程式 `lineage/reevolve.py:37-42`〕
- **程式問題 b：** `SNVChromosome.copy` 用 `copy.copy(self.SNVs)`，內層 dict 和原拷貝共用；`add_SNV` 直接改內層 dict。所以 arm／整條 duplication、WGD 之後，新 SNV 如果落在重複前已有 SNV 的 region，兩份拷貝會同時帶這個 SNV，multiplicity 被高估。focal amp 另外拷貝內層 dict，沒有這個問題。〔程式 `genome/chromosome.py:63-66, 79-86, 98`，主 agent 已核對〕〔推論：subagent 用自寫腳本模擬同樣的 Python 拷貝語意；沒有執行 SISTEM，影響大小沒量〕

### HeteroGenesis（Tanner et al. 2019, doi:10.1093/bioinformatics/bty1063, PMC6691334）

- **用途：** "testing how sampling affects the ability of subclonal deconvolution pipelines to elucidate different evolutionary trajectories from known ground truths"。〔論文 §3.1〕
- **HP：** 先依「整條 copy 數 × 長度」選染色體，再從現有 copy 均勻選一條。〔程式 `heterogenesis_vargen.py:281-285`，主 agent 已核對〕
  - focal gain 後，新 SNV 只寫進 amplified 區的第一份，所以 focal CNV 不改變 HP 機率。〔程式 `heterogenesis_varincorp.py:298-302`〕
- **chrX：** `all` 只含 chr1–22。〔程式 `heterogenesis_vargen.py:252`，已核對〕
- **作者給的依據只是功能清單：** "(i) multi-level subclone phylogenies, (ii) individual chromosome and whole-genome aneuploidy, (iii) overlapping copy number variants … (iv) variants occurring in a flexible order and (v) distinct germline and somatic variants"。〔論文 §1〕
- **唯一的真實比較是 read 層：** "79.7% of bases aligning on or near target and a mode coverage of 28x"。〔論文 §3.2〕
- **預設不是 SNV-only：** 預設有 2 個 aneuploid 事件、各 250 個 somatic CNV。〔程式 `heterogenesis_vargen.py:81-95`〕

### SMC-Het（Salcedo et al. 2024, doi:10.1038/s41587-024-02250-y；框架 Salcedo et al. 2020, doi:10.1038/s41587-019-0364-z）

- **只從真實腫瘤取 5 個摘要參數：** "the only information used to design them from real tumours was: (i) purity, (ii) number of subclones, their CCFs and branching or linear relationship, (iii) number of clonal and subclonal CNAs, (iv) number of SNVs per subclone, and (v) proportions of detected trinucleotide signatures."〔論文 2024 Supplementary Note 2，`M07_smchet_benchmark_2024/supplement.txt:130-195`〕
- **模擬框架的程式在 CPAN，不在 GitHub：** `BOUTROSLB/NGS-Tools-BAMSurgeon-v1.0.0`，2024 論文的 Code availability 指向它。這更正 [09 §4.7](09_HOW_SIMULATORS_ARE_BUILT.md) 的「GitHub 沒找到」。
- **HP：** `snv_a`、`snv_b` 用同一個公式 `cb × SNV_node／SNV_total × rate`，不看是哪一條，所以兩條數量相等。〔程式 `bin/make_yaml_het.pl:240-244`，已核對〕
  - 範例 `share/somatic.yaml` 有 85 個 node 兩條都有，全部相等。〔實測，subagent〕
  - 51 個實際設計檔沒找到，可能在 Synapse syn2813581（要登入）。
- **位置：** 依 trinucleotide context 和 100 kb replication timing 做拒絕抽樣。〔程式 `bin/generate_signature.pl:213-256`〕〔論文 2020 Methods〕
- **CN：** 只有整條染色體。同一 node 內，gain 一律在 SNV 之後套用。〔程式 `Somatic.pm:557` 註解 "currently applies all gain AFTER mutations applied to node"，已核對〕
- **seed 風險：** 每次抽位置都傳同一個 seed（預設 12345），兩條共用同一個 callable bed。所以同一染色體的兩次呼叫可能抽到相同位置。〔程式 `Somatic.pm:508`、`generate_signature.pl:117-122`〕〔推論，沒有執行〕
- **phase 不是整條染色體一致：** PhaseTools 的 phase set 中位約 85 kb，連不起來的 block 隨機旋轉。〔論文 2020 Methods "Phasing"〕

### TNSim（Geng et al., ICIC 2018, LNCS 10955:371–382, doi:10.1007/978-3-319-95933-7_45）

- **HP：** `BB_RATE = 0.33333` 的機率讓兩條同時寫入同一個 alt（GTYPEBB）；其餘 50% 選一條。〔程式 `TumSim(v3.0).cpp:27, 217-222`，已核對〕
  - somatic 同合子一般要靠第二次事件（例如 LOH），一次事件同時改兩條不符合一般機制。〔推論〕
- **README 和程式不一致：**
  - README 的 `-A normal AB rate [0.5]` 在程式裡是 `LOH_NOR_AB_RATE`，預設 1e-5。〔程式 `:29, 776`，已核對〕
  - README 的 `-p／-n／-l` 在程式裡不存在。實際是 `-H <file>`，可以多段，有 4 種形狀。〔程式 `:297-363, 777`〕
- **LOH 只作用在單一鹼基**，不是一段區域。〔程式 `:365-403`〕
- **沒有 seed 參數：** `srand(time(0))`，結果無法重現。〔程式 `:274, 764`〕
- **論文：** 不開放全文，只拿到摘要。摘要寫 "Clonal architecture is preassigned as one or more clonal lineages"。

## 4. 對 diplosim 的含意〔推論〕

- **這四個工具沒有提供「SNV 落在哪條 HP」的新生物機制。** 它們和 diplosim 一樣假設兩條機會相等、彼此獨立，所以不改變 `parental_snv_2026-11-07` 的方案比較。
- **差別在「和份數成正比」：** SISTEM、HeteroGenesis 依份數加權。這個規則只有在有 CN 時才和 50% 不同，屬於 CNA 階段的問題。
- **沒有工具能當 cis 成簇的範本。** 要做的話，仍然只能參考 [10](10_SNV_COORDINATES.md) 的 MosaicSim kataegis 機制。
- **若之後借用程式，要避開已知問題：**
  - SISTEM 的淺拷貝與同一邊順序固定。
  - SMC-Het 的 seed 重用。
  - TNSim 的 BB rate。

## 5. 沒查到／不確定

- **Supplementary 沒讀到：**
  - SISTEM：MSK-MET 實驗與模型細節。
  - HeteroGenesis：Box S1、Fig. S5–S8。
  - SMC-Het 2020 的 selection、RT 細節。
- **TNSim 論文全文：** Springer 要登入，所以第 10 列只根據摘要。
- **SMC-Het 的 51 個實際設計檔、WGD 實作、phase 0／1 對應哪位親代：** 都沒找到。
- **沒有執行任何工具：**
  - SISTEM 淺拷貝問題的影響大小沒量。
  - SMC-Het seed 風險是否真的造成重複位置，沒確認。
