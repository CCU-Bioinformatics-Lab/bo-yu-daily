# I. 模擬器「可信」的標準：文獻怎麼規定、diplosim 怎麼對（2026-11-19）

範圍：老師要的是「訂出模擬器標準的論文」：一個可信的模擬要包含什麼、可信度要怎麼論證。
不重複：`research/literature/surveys/sim_validation_methods_2026-11-18/summary.md`、`subagent_reports/A_simulator_papers.md`、`B_stat_methods.md`。A 已寫過 Ewing 2015、Salcedo 2020 的「模擬對真實比較」、Dentro 2021 的兩組模擬、SimBench、Lai 2024 的一句話結論；本檔只補「規則、理由」這個角度，以及 A 沒讀到的段落。
讀法：全文來自 Europe PMC fullTextXML（`https://www.ebi.ac.uk/europepmc/webservices/rest/PMCxxxx/fullTextXML`）；SEQC2 兩篇從 NCBI efetch 取得（Europe PMC 回 500）；Lai 2024 讀 arXiv PDF；Boulesteix 2013 讀 PLoS XML。
diplosim 現況的描述引用自上面的 summary.md（我沒有重讀程式），用之前要回程式核對。

## 0. 結論先寫

1. **沒有一份「腫瘤模擬器標準」是社群公認的。** Lai 2024 回顧 51 個方法後，第 1 條建議就是「需要廣泛接受的 protocol」，第 8 條是「社群一起訂標準」，代表到 2024 年還沒有〔論文〕§3。Sonrel 2023 也說計算生物學的 benchmark「typically no pervasive standards」〔論文〕§2。
2. **但一般準則對「可信模擬」的要求相當一致**，可以收成 8 條（§1 表）。最常出現的三條：(a) 用經驗摘要統計量比模擬和真實資料（Weber 2019、Crowell 2023、SimBench）；(b) 模擬設定、seed、程式公開到能重現（Morris 2019、Lai 2024、Sonrel 2023）；(c) 不能只用一種模擬或一種情境，要多個 data-generating mechanism、甚至多個模擬器（Morris 2019、Weber 2019、Dentro 2021）。
3. **「資料像真實」不保證「benchmark 結論像真實」。** Crowell 2023 實測：最像真實的模擬器（muscat），方法排名反而和真實資料不一致；中等像的 SPsimSeq 給出最一致的排名〔論文〕Discussion。這直接支持 N3 與 P3：資料層相似只是指標之一。
4. **腫瘤社群 benchmark 的模擬可信度，主要靠三件事論證：** 樹形取自真實腫瘤（SMC-Het 51 棵中 41 棵來自已發表或 PCAWG 的樹）、參數分布取自真實隊列（PCAWG purity、coverage 的 beta-binomial 擬合）、以及「觀測值對設計值」的內部核對（observed vs expected CCF、BAF、trinucleotide）〔論文〕§2。
5. **HP／phasing 有明確文字要求，但都是 short read 時代的論述。** SMC-Het：「it is critical that genetic variants - both somatic and germline - are fully phased, as they are in real genomes」〔論文〕；Lai 2024 建議 2「including phased germline and somatic alterations」〔論文〕；Salcedo 2025 把 long read 的 mutation-to-mutation／mutation-to-SNP phasing 列為未來機會〔論文〕。在我查的來源內，沒找到專為 long read、haplotype-aware 腫瘤模擬訂的標準（§3）。
6. **對 diplosim 最大的缺口〔推論〕：** (i) 樹形與 clone 比例目前沒有取自真實腫瘤的依據（Dirichlet(1)、CONIPHER 隨機樹）；(ii) 只有一組固定設定（3 clones、1000 SNV、深度 60、purity 1），Morris 與 Weber 都要求多個 data-generating mechanism；(iii) depth 分布未對真實資料校準（HG008 VMR 4.66，Poisson≈1，summary.md 結論 3）；(iv) 沒有 trivial baseline（全部一群、隨機）。最容易補的是 (iv) 與「設計值對觀測值」的內部核對。

## 1. 一般準則（跨領域）

### 1.1 Weber et al. 2019 Genome Biol「Essential guidelines for computational method benchmarking」

來源：PMC6584985，https://doi.org/10.1186/s13059-019-1738-8

| 規則 | 原文依據 | 理由 | diplosim 可否滿足〔推論〕 |
|---|---|---|---|
| 要證明模擬反映真實資料的相關性質，方法是比較兩者的經驗摘要統計量；比哪些量依情境而定（scRNA 比 dropout 與 dispersion-mean，甲基化比相鄰 CpG 相關，mapping 比錯誤 profile） | 「it is important to demonstrate that simulations accurately reflect relevant properties of real data, by inspecting empirical summaries of both simulated and real datasets」〔論文〕§Selection (or design) of datasets | 只有真值不夠，模擬不像真實時，效能數字無法外推 | 計數層可比：depth 分布、VAF 分布、HP 間 depth 比例（summary.md 方案一）。要先決定「HP 計數資料」該比哪些量；文獻沒有現成清單 |
| 簡化模擬可以用來測基本情境、scalability、stability，但「overly simplistic」要避免 | 同段 | 太簡單的模擬給不出有用的效能資訊 | P5 的「純腫瘤、固定深度」屬於允許的「basic scenario」。報告要寫明它是基本情境，不是真實度宣稱 |
| 資料集不能太簡單也不能太難（FlowCAP-II 例子：有的資料集多個方法滿分，有的全部失敗） | 同段 | 兩種極端都分不出方法 | 3 clones、1000 SNV、深度 60、purity 1 可能偏「太簡單」：若 haploclone 與 base 都近滿分，就無法看出 HP 的貢獻（11-13「沒看到改善」可能部分來自這點，未驗證） |
| 「diversity of evaluations」：多種指標、多種資料集，涵蓋實際會遇到的範圍 | 同段 | 才能「credibly extrapolated」 | 目前只優化一個 bulk sample（研究需求），但樹形、群數可以多樣 |
| 模擬資料的另一優點是要多少有多少，用來估變異、做統計推論 | 同段 | | 每個設定跑多棵樹、多 seed，報變異（不是只報平均） |
| 半模擬（semi-simulated）：真實資料＋in silico spike-in，可得到較真實的變異與相關 | 同段 | 真實背景帶來真實的雜訊結構 | 需要真實 long-read BAM 與 read 層操作；diplosim 只輸出計數，做不到。這是設計上的取捨，應在報告寫出 |
| 參數調整要中立：不能新方法精調、對手用預設 | §Parameters and software versions | 「researcher degrees of freedom」造成過度樂觀 | haploclone 對 base PhyClone 時，兩邊用同一組設定（目前預設路徑 bit-identical 的規則有助於此） |
| 非決定性方法要報不同 seed 的變異；可做 null comparison | §Evaluation criteria: secondary measures | | haploclone 是 MCMC，要報多 seed 結果 |
| 樹這類輸出要較複雜的指標；自訂指標要檢查它在各種預測值下的可靠性 | §Evaluation criteria: key quantitative performance metrics | | 與 P6、memory「clone-level, not pair scores」一致 |

### 1.2 Morris, White & Crowther 2019 Stat Med「Using simulation studies to evaluate statistical methods」（ADEMP）

來源：PMC6492164，https://doi.org/10.1002/sim.8086

- **規則：事先寫出 ADEMP：Aims、Data-generating mechanisms、Estimands、Methods、Performance measures**，而且 methods 段照這個順序報告〔論文〕Abstract、§6.1「The "methods" section」。理由：「If the simulation study has been planned and written out before it is executed, the methods section is largely written」，也方便別人重現〔論文〕§6.1。
  - diplosim〔推論〕：P6 要求的「是否含正常細胞、樹形、棵數、突變數、指標精確定義」幾乎就是 D、E、P。可以直接用 ADEMP 當報告骨架：A＝HP 是否改善 clone 數與樹；D＝diplosim 設定；E＝clone 數、clone 指派、樹；M＝haploclone 對 PhyClone base；P＝clone 數正確率、整棵樹正確率。
- **規則：區分 proof-of-concept 與 stress test**；兩種都有用〔論文〕§3.1 Aims。若要在「realistic」情境比方法，要回答「Does the data‐generating mechanism favor certain methods over others? How can this be checked and justified?」；常見理由是引用 motivating data，但「in the absence of a broad spectrum of such motivating data, there is a risk of failing to convince readers」〔論文〕§3.1。
  - diplosim〔推論〕：diplosim 的 HP 模型（每個 SNV 獨立、50%）正好是 haploclone 的假設，這是「DGM 偏向某方法」的典型情況。要明說：在 diplosim 上 haploclone 好，只是「假設成立時」的 proof-of-concept。
- **規則：多個 DGM；因子盡量 factorial 變化**（不只 one-at-a-time），計算量不夠時可用 fractional factorial 或「預測再檢查」〔論文〕§3.2。
- **陷阱清單（§3.2）：** 其中一條「Failing to distinguish between what the simulator can know and what the estimator can know」〔論文〕。diplosim〔推論〕：這和 N1「真值與觀測分開」同一件事；例如 haploclone 不應拿到 truth 的 clone 指派或 purity 真值，除非刻意設計成 oracle 實驗並標明。
- **規則：n_sim 依 Monte Carlo SE 決定，並報告 Monte Carlo SE**；回顧的 87 篇裡只有 4 篇說明 n_sim 怎麼選〔論文〕§5.3；結果不要報到比 Monte Carlo SE 更精細的位數〔論文〕§6.2。
  - diplosim〔推論〕：例如「完整重建成功率」是比例，n 棵樹時 SE≈√(p(1−p)/n)；20 棵、p=0.5 時 SE≈0.11，報兩位小數沒有意義。
- **規則：設定與保存 random seed／RNG state**〔論文〕§4.1。diplosim 已有 seed（summary.md 結論 1）。
- 實務數據：回顧 97 個參數式模擬中，只有 27 個依資料設定參數〔論文〕§3.2。

### 1.3 中立性：Boulesteix, Lauer & Eugster 2013 PLoS One；Pawel et al. 2023 Biom J

- Boulesteix 2013「A plea for neutral comparison studies in computational sciences」（PMC3634809；Europe PMC 全文 500，改讀 PLoS XML，https://doi.org/10.1371/journal.pone.0061562）。**中立比較的三個條件：** A. 文章主軸是比較本身，不是提出新方法；B. 作者合理中立；C. 評估標準、方法、資料集以理性方式選擇〔論文〕§「Over-optimism and the Need for Neutral Comparison Studies」。並說新方法論文裡的比較應視為「valuable illustrations but, strictly speaking, not as comparison studies」〔論文〕同節。注意：這篇主要在談真實資料比較，不是模擬。
  - diplosim〔推論〕：diplosim 和 haploclone 由同一人設計，條件 A、B 都不滿足。依 Boulesteix 的定義，這份 benchmark 是「新方法的 illustration」，報告時不要寫成中立比較。可補救的是條件 C：事先寫明資料、指標怎麼選。
- Pawel, Kook & Reeve 2023「Pitfalls and potentials in simulation studies」（arXiv:2203.13076，Biom J e2200091；只讀 arXiv 摘要頁）：作者故意做一個不應更好的方法，靠 questionable research practices 讓它在模擬中勝過對手；建議 pre-register simulation protocol、鼓勵中立模擬研究、公開程式與資料〔論文〕Abstract。
  - diplosim〔推論〕：可行的對應做法是「先寫 ADEMP 再跑」，並保留沒改善的結果（11-13「沒看到改善」就是應保留的負結果）。
- 沒讀到：Boulesteix et al. 2018 Biom J「On the necessity and design of studies comparing statistical methods」（Europe PMC 無 PMC 全文）。

### 1.4 Crowell et al. 2023 Genome Biol「The shaky foundations of simulating single-cell RNA sequencing data」

來源：PMC10061781，https://doi.org/10.1186/s13059-023-02904-1

- **做法：** 12 個真實資料集當 reference，16 個 reference-based 模擬器；gene-level 5 個、cell-level 6 個、global 3 個摘要統計量；每個摘要用 KS 統計量與 Wasserstein（1D）、2D KS 與 EMD（2D）比模擬對 reference〔論文〕Methods「Quality control summaries」「Evaluation statistics」。另外比「同一組分析方法在模擬與真實資料上的排名」〔論文〕Results「Batch simulators yield over-optimistic…」。
- **規則一：每次提出或使用模擬器，都附上 reference 對模擬的比較。**「Having such reference-simulation comparisons available every time that a simulator is proposed or used, as well as in every (non-neutral) benchmark would add credibility」〔論文〕Discussion。
- **規則二（警告）：資料像真實 ≠ benchmark 結果像真實。**「simulators that better mimic reference datasets do not necessarily yield more similar method comparison results」；clustering 在所有模擬器上都一致地過度樂觀〔論文〕Discussion。
- **規則三：哪些摘要量重要，要看任務。** 整體表現好的模擬器不保證適合特定任務；「An open question that needs to be answered is what summaries are important for a given task」〔論文〕Discussion。
- **de novo 與 reference-based 的取捨：** de novo 彈性大但可能不真實；reference-based 較真實但受限於輸入；「The most truthful model for real data is real data」；de novo 模擬的結論「should be treated with caution」〔論文〕Background、Discussion。
- diplosim〔推論〕：diplosim 是 de novo（參數式），屬 Crowell 說要謹慎看待的一類。規則二對本研究最重要：即使 HP 計數統計和 HG008 很像，也不能推出「haploclone 在真實資料上的改善會一樣」。最接近 Crowell 規則二的檢查，是 O6 的 HG008 bulk 路線：看 haploclone 對 base 的差異方向在模擬與真實是否一致（SMC-Het 也是這個邏輯，見 summary.md）。

### 1.5 Sonrel et al. 2023 Genome Biol（62 個 single-cell benchmark 的 meta-analysis）

來源：PMC10189979，https://doi.org/10.1186/s13059-023-02962-5

- 發現：有用模擬資料的 46 篇中，只有 19 篇公開模擬資料；中間結果只有 19% 公開、效能結果 29%；66% 只測預設參數；評估指標中位數 4 個，少於方法數與資料集數〔論文〕§「Overall design of benchmarks」「Code/data availability…」。
- 規則：中立是「desired attribute, although not absolutely required」；建議用 workflow system、container、provenance tracking，讓 benchmark 可延伸〔論文〕同上、Abstract。
- diplosim〔推論〕：公開模擬輸出（或可重現的 seed＋參數＋版本）是最低要求；repo 是公開的，但要注意大型輸出被 `.gitignore` 擋住，報告時寫明重現指令即可。

### 1.6 SimBench（Cao et al. 2021）

A §1.23 已整理（13 個資料性質、KDE 統計量、生物訊號比例）。這裡只補一點〔推論〕：SimBench 和 Crowell 都把「生物訊號是否保留」和「資料分布是否相似」分開評，和 P3 的兩個問題分開一致。

## 2. 腫瘤社群 benchmark 的模擬標準

### 2.1 Ewing et al. 2015 Nat Methods（ICGC-TCGA DREAM SMC-DNA，BAMSurgeon）

來源：PMC4856034，https://doi.org/10.1038/nmeth.3407（A §1.5 已寫比較結果；這裡寫規則）

- **為什麼模擬：** 沒有完整定性的腫瘤基因體，site-by-site 驗證有偏差，false negative 尤其難研究〔論文〕Results「Generating synthetic tumors with BAMSurgeon」。
- **既有兩種做法的缺點（作者的設計理由）：** de novo read 模擬只能近似錯誤 profile，且難加多種 VAF 模擬 subclone；混 dbSNP 位點則只能用已知可偵測的變異〔論文〕同節。
- **規則：模擬器的可信度用「結論對無關因素不敏感」來論證**：同一組突變、不同 read split、不同 aligner（BWA／NovoAlign）、不同背景細胞株（HCC1143／HCC1954），caller 排名大致不變〔論文〕Results 同節、Online Methods「BAMSurgeon robustness」。
- **規則：防過擬合**：用 held-out 約 10% 基因體檢查，training 與 held-out 表現 Spearman ρ=0.98〔論文〕Fig. 3a 說明。
- 加突變時「can avoid making mutations incongruent with existing haplotypes」〔論文〕同節：haplotype 一致性在 2015 年就被當成真實度條件。
- diplosim〔推論〕：可借「對無關因素不敏感」：同一棵樹、不同 seed（只改計數抽樣），haploclone 對 base 的結論應不變。這不需要真實資料，成本低。

### 2.2 Salcedo et al. 2020 Nat Biotechnol「A community effort to create standards for evaluating tumor subclonal reconstruction」（SMC-Het 標準篇）

來源：PMC6956735，https://doi.org/10.1038/s41587-019-0364-z（summary.md 已寫模擬對真實的比較；這裡寫「標準」本身）

- **規則一：評估拆成 7 個子任務**：SC1A purity、SC1B lineage 數、SC1C 各 subclone 的 cellular prevalence 與突變數、SC2A／2B SNV 指派（hard／soft）、SC3A／3B 祖先關係（hard／soft）〔論文〕Results「How can subclonal reconstruction methods be evaluated?」。
- **規則二：SC2、SC3 的指標必須滿足三個條件**：預測 lineage 數偏離真值時分數下降；指派到錯 lineage 的突變比例增加時下降；指派到 noise lineage 的比例增加時下降〔論文〕Results「Features of tumor subclonal reconstruction」。再用 9 位專家對 30 種樹形、每種 7–8 種錯誤情境排序（共 2,088 個排序），選與專家最一致的指標；SC3 另加 Clonal Fraction，因為專家認為「合併兩個 subclone」比「clone 和 subclone 合併」輕微〔論文〕同節。
- **規則三：模擬必須含真實腫瘤的已知突變類型與過程**：在 BAMSurgeon 加上 (1) variant phasing、(2) allele-specific CNA（含 WGD）、(3) translocation、(4) trinucleotide signature、(5) replication timing〔論文〕「Simulating accurate subclonal tumor genomes」。
- **規則四（phasing）：**「it is critical that genetic variants - both somatic and germline - are fully phased, as they are in real genomes. Without phasing, allele-specific copy number changes cannot be simulated correctly」〔論文〕「Phasing of mutations」。不 phase、只指定 VAF 時，發生在 duplication／deletion 之後的 SNV 頻率會錯〔論文〕「Simulation of a tumor BAM with underlying tree topology」。
- **規則五：每個模擬特徵都要核對「觀測值對設計值」**：trinucleotide context、CCF、copy-number segment 的 logR 與 BAF，在所有模擬中逐一比〔論文〕「Selection」段末、Fig. 4。
- 作者選模擬的理由：沒有深度單細胞 DNA 金標準；沒有能配任意樹形的單細胞資料；成本低；BAMSurgeon 已證明能重現錯誤 profile〔論文〕「Simulating accurate subclonal tumor genomes」。
- diplosim〔推論〕：
  - 規則一、二可以直接當 haploclone 評估指標的依據：「clone 數」對應 SC1B、「SNV 指派」對應 SC2、「樹」對應 SC3。這比自訂指標更容易向老師說明，也符合 P6。
  - 規則四：SNV-only、沒有 CNA 時，「phasing 對 VAF 的影響」這個理由不適用；diplosim 的 HP 拆分是為了 haploclone 的輸入，不是為了 CNA 正確。要誠實寫：SMC-Het 要求 phasing 的理由主要來自 CNA。
  - 規則五最容易補：例如檢查 diplosim 輸出的每 clone VAF 均值是否等於設計的 CCF/2、HP1／HP2 alt 是否只出現在指定 HP、HP 比例是否接近 50%。這是內部檢查，不證明真實度。

### 2.3 Salcedo et al. 2025 Nat Biotechnol「Crowd-sourced benchmarking of single-sample tumor subclonal reconstruction」（SMC-Het 結果篇）

來源：PMC11994449，https://doi.org/10.1038/s41587-024-02250-y。A、summary.md 都沒讀這篇。

- **樹形設計：** 51 棵樹；16 棵依已發表的腫瘤 phylogeny，25 棵依人工重建的 PCAWG 樹，10 棵是單一乳癌的變體，各測一個 edge case 或演算法假設（special cases）；另有 8–128× 的 titration series〔論文〕Results「Challenge design」、Methods「Tumor designs and simulations」。PCAWG 樹有多種可能拓樸時隨機挑一個，並在整組中平衡 branching 與 linear〔論文〕Methods。
- **參與者盲測：** 只拿到 MuTect SNV 與 Battenberg CNA，其他腫瘤與演化資訊都不給〔論文〕Results。
- **參考演算法：** 主辦方加了 random chance、PCAWG brute-force clustering、「所有 SNV 放在 VAF 眾數一群」、DPClust、PhyloWGS〔論文〕Results 同節。
- **排名的不確定性：** 對 median score 與 rank 做 1000 次 bootstrap 95% CI〔論文〕Extended Data「Rank generalizability assessment」。
- **計數層模擬的先例：** neutral tail 實驗不是 read 層模擬，而是「based on simulated read counts」，並用 alt read ≥3 模擬 caller 的偵測〔論文〕Methods「Neutral tail simulation and analysis」。PCAWG 的 SimClone1000 也用同樣的 mincount=3（Dentro 2021，PMC8054914，Methods「A grid approach…」）。
- **作者列出的模擬器待改進：** terminal subclone 內持續的 branching evolution、空間效應、mutation calling 錯誤特性；「As read lengths increase, additional opportunities will arise to use mutation-to-mutation and mutation-to-SNP phasing … Incorporation of this signal may resolve ambiguous phylogenies」〔論文〕Discussion。
- diplosim〔推論〕：
  - 「樹形來自真實腫瘤」是社群做法；diplosim 目前只有 CONIPHER 隨機樹（summary.md 方案二已指出枝長落在 HG008 分布尾端）。可選的方向是除了隨機樹，另加幾棵「依已發表樹設定」的固定樹；但 diplosim 目前沒有讀入固定樹的參數（summary.md 方案一 O6 段），要改模擬器，走 M1。
  - 「trivial baseline」低成本、可立即補：全部一群、隨機分群。haploclone 與 base 都要明顯優於它們，結果才有意義。
  - 「計數層模擬＋alt≥3 偵測門檻」有社群先例，可用來說明 diplosim 只輸出計數不是孤例；但 alt≥3 是模擬 caller 的觀測限制，依 N1 不應放進 diplosim 本體，只能放在比較腳本中，並寫清楚。
  - Salcedo 2025 把 long read phasing 列為「未來機會」，可以當成 haploclone 研究動機的引用；不能當成「標準要求」。

### 2.4 Dentro et al. 2021 Cell（PCAWG heterogeneity）：A 沒寫到的規則

來源：PMC8054914，https://doi.org/10.1016/j.cell.2021.03.009（A §1.7 已寫兩組模擬的分工）

- **參數取自真實隊列：** PhylogicSim500 的 purity 從 PCAWG consensus purity 分布抽；coverage 用 beta-binomial，參數由所有 PCAWG normal coverage 擬合，平均深度從 PCAWG tumor 平均 coverage 分布抽（總平均 53.6×）〔論文〕STAR Methods「Simulation of subclonally heterogeneous samples – PhylogicSim500」。
- **防止方法擬合模擬設計：** SimClone1000 的真值與 grid 設計都保密；並在多個層級加雜訊（grid 抽樣、輸入值、給方法的 purity 輸入值與模擬用的不同）〔論文〕STAR Methods「A grid approach to simulations of tumors – SimClone1000」。
- **兩個獨立模擬器結論一致才算穩健**：consensus 方法在兩組模擬中都排前段〔論文〕STAR Methods「Performance on simulated data」。
- **解析度極限：** 即使最純的樣本，所有方法都無法穩定分出 CCF 相差 <0.07 的 clusters〔論文〕STAR Methods 同段。
- **真實資料的 phasing 統計（可當樹形參考）：** 在 haploid 區、兩個 SNV 都屬 subclone 的配對中，兩個 subclone 為 sibling 的機會是 parent-child 的 3.11 倍（pan-cancer，下界）〔論文〕Results「Further characterization of ITH using mutation phasing」。phasing 推論需要 infinite sites 假設；作者用模擬估計違反數的下界〔論文〕STAR Methods「Infinite Sites Assumption」。
- diplosim〔推論〕：
  - depth：PCAWG 用真實資料擬合的 beta-binomial，而 HG008 的 depth VMR 4.66 也顯示過度離散。若要讓 depth 更真實，這是改模擬器機制，要先寫 N2 知識文件、帶週會；而且 depth 分析目前暫停（P5）。這裡只記錄「社群做法是用真實資料擬合」。
  - 「CCF 相差 <0.07 分不出」可以當 diplosim 的樹設定檢查：若 diplosim 產生 CCF 很接近的 clones，重建失敗是可預期的，報告要分開統計。
  - branching：linear 3.11 是短讀長 PCAWG、pan-cancer、成對 subclone 的統計，可和 diplosim 樹分布比（屬 summary.md 方案二），但要寫明這是 PCAWG 再分析，不是作者對單一樣本的結論。

### 2.5 SEQC2（Fang et al. 2021、Xiao et al. 2021 Nat Biotechnol）

來源：Fang 2021 PMC8532138（https://doi.org/10.1038/s41587-021-00993-6）；Xiao 2021 PMC8506910（https://doi.org/10.1038/s41587-021-00994-5）。

- SEQC2 的主軸是**真實參考樣本**（HCC1395／HCC1395BL）與 reference call set，不是模擬器標準。模擬只用在訓練分類器：BAMSurgeon 在 normal replicate（pseudotumor）中加約 100,000 個 in silico SNV，兩個 training set 交叉驗證〔論文〕Fang 2021 Methods。
- **可借的原則：用已知的物理關係檢查一致性**：把 tumor DNA 與 normal DNA 依 100%–0% 混合，真實 somatic SNV（CN-neutral 區）的 VAF 應隨 tumor fraction 線性變化，定義 purity fitting score＝MRSE 的倒數〔論文〕Fang 2021 Results、Methods「Validate somatic mutations with tumor titration series fitting scores」。
- 作者自述限制：HCC1395 的基因體「does not necessarily represent TNBC cancer genomes accurately」〔論文〕Fang 2021 Introduction。
- diplosim〔推論〕：HCC1395 驗證已暫停，不提新實驗。只借原則：「已知關係的線性檢查」可以當 diplosim 的內部檢查（例如設定 purity p 時 VAF 均值應約為 p×CCF/2），不需要 HCC1395 資料。
- 在 Fang 2021、Xiao 2021 全文中，用 simulat／in silico／BAMSurgeon 搜尋，沒找到針對 subclone 或 haplotype 模擬的標準。

### 2.6 Lai et al. 2024（arXiv 2402.09599，51 個模擬方法回顧）：完整建議清單

來源：https://arxiv.org/pdf/2402.09599（v1；未見期刊版）。A 只寫了一句「建議清單沒有和真實資料比對」；這裡列出全部。

- **評估維度：** 支援的 germline／somatic 變異類型、clonal hierarchy 模型、定序方式、usability、多樣本或多模態、是否考慮定序與 caller 錯誤〔論文〕Introduction。
- **重現性的最低要求：** 公開 (1) 模擬 read、或 (2) 變異的高階摘要、或 (3) 有文件的程式＋必要參數；有隨機性時「a random seed must be included」〔論文〕「Less reproducibility is seen in custom simulation methods」。42 個重建演算法中只有 11 個公開自訂模擬程式，只有 2 個用獨立發表的模擬器〔論文〕同節、「Custom simulation methods predominate」。
- **演化模型的批評：** coalescent 模型多數沒有 selective sweep，且假設 well-mixed；branching process 方法多不允許 clone 間不同 fitness〔論文〕「Assumptions about the process of tumor evolution vary」。
- **8 條建議〔論文〕Recommendations：** 1 標準化模擬方法；2 涵蓋多種變異，「including phased germline and somatic alterations, where possible」；3 支援 WES／panel；4 改善錯誤模型（特別是 scDNA）；5 多樣本與空間；6 文件化並分享程式與參數；7 bulk＋single-cell 跨模態；8 社群合作訂標準。
- **long read：** 只說模擬方法可接現有 long-read read 產生器，用於 benchmark〔論文〕「Enhancements are needed for emerging technologies」。
- diplosim〔推論〕：
  - 建議 2：diplosim 有 somatic HP，但沒有 germline het SNP（只輸出 somatic SNV 的 HP 計數）。haploclone 直接拿 HP 標籤，不需要 germline SNP，這是刻意的簡化；報告應寫明「假設 phasing 完美」。
  - 建議 6 與重現性要求：diplosim 有 seed、CLI 參數、公開 repo，基本滿足。
  - 建議 4、錯誤模型：N1 決定不在模擬器產生觀測錯誤，與 Lai 建議方向不同；理由要寫進報告（真值與觀測分開；觀測限制要在比較時另外處理）。
  - 建議 5、7：多樣本只當上限參考（研究需求），單細胞可當驗證或建樹材料；與 Lai 方向部分一致。
  - 演化模型批評：CONIPHER 隨機樹沒有 fitness 參數（我沒核對 CONIPHER 程式；用之前要查）。

## 3. haplotype-aware 或 long-read 腫瘤模擬的要求

查找範圍：上面全部論文全文；Web 搜尋「haplotype-aware tumor subclonal reconstruction long-read simulation phased mutations benchmark」；LongPhase-S 預印本全文頁。

- **有明確文字的要求（都來自 short read 或回顧）：**
  - SMC-Het 2020：體細胞與 germline 變異要「fully phased, as they are in real genomes」〔論文〕§2.2 規則四。
  - Ewing 2015：加入的突變不應與既有 haplotype 矛盾〔論文〕§2.1。
  - Lai 2024 建議 2：phased germline and somatic alterations〔論文〕§2.6。
- **只列為未來方向、沒有訂規則：** Salcedo 2025 Discussion（long read 的 mutation-to-mutation、mutation-to-SNP phasing）〔論文〕；Lai 2024（接 long-read read 產生器）〔論文〕。
- **long-read 方法論文的模擬做法（不是標準）：** LongPhase-S（bioRxiv 10.1101/2025.11.20.689492）只用真實 tumor／normal ONT BAM 依比例 subsample 混合，模擬 purity 1.0–0.2；沒有模擬 somatic 突變的 HP 指派；作者承認細胞株與混合「may underrepresent the genomic complexity, stromal admixture, and spatial heterogeneity of primary tumors」〔論文〕§4.6、Discussion（經 WebFetch 讀取，未逐字核對 PDF）。ClairS／ClairS-TO 的混樣見 A §1.22。
- **沒找到：** 在上述來源與關鍵字內，沒找到任何論文為「long read、haplotype-aware、有 clone tree 真值的腫瘤 bulk 模擬」訂出應包含的項目或驗證方法。這和 summary.md 結論 5 一致。
- **memory 提醒：** TreeClone、PCDH 相關論文已被使用者排除，本檔沒有使用。PairClone（mutation pairs）也談 SNV 對，但 diplosim 的共現程式已在 11-18 移除，本檔不展開。

## 4. 收斂：diplosim 對照「可信模擬」清單〔推論〕

| # | 文獻要求 | 來源 | diplosim 現況 | 能補嗎、成本 | 走 M1 嗎 |
|---|---|---|---|---|---|
| 1 | 事先寫 ADEMP，報告照 ADEMP 順序 | Morris 2019；Pawel 2023 | 沒有成文 | 能，只寫文件 | 否（報告格式） |
| 2 | 設計值對觀測值的內部核對 | Salcedo 2020；SEQC2 原則 | 沒有成文的檢查 | 能，一支腳本 | 否（測試／檢查） |
| 3 | trivial baseline（一群、隨機） | Salcedo 2025 | 沒有 | 能，低成本 | 驗證方法選擇，建議帶週會 |
| 4 | 多個 DGM（樹形、群數、深度、purity），factorial | Morris 2019；Weber 2019 | 一組固定設定 | 能，但深度、purity 暫停（P5）；樹形、群數可先做 | 帶週會 |
| 5 | 樹形或參數取自真實腫瘤 | Salcedo 2025；Dentro 2021 | CONIPHER 隨機樹、Dirichlet(1) | 要改模擬器（讀入固定樹） | 是 |
| 6 | 模擬對真實的經驗摘要比較 | Weber 2019；Crowell 2023；SimBench | 未做（summary.md 方案一、二） | 待使用者選路線 | 使用者選（P4 例外） |
| 7 | 結論對無關因素不敏感（seed、split） | Ewing 2015 | 未做 | 能，低成本 | 否 |
| 8 | 模擬與真實的方法排名或方向一致 | Crowell 2023；SMC-Het | 需要 HG008 bulk 路線（O6，分開報告） | 已有路線 | 已在計畫中 |
| 9 | 公開程式、參數、seed | Lai 2024；Sonrel 2023 | 基本滿足 | — | 否 |
| 10 | 中立性 | Boulesteix 2013；Weber 2019 | 模擬器與方法同一作者，不中立 | 無法完全補；明說是 illustration，參數中立 | 否 |
| 11 | phasing 要真實 | SMC-Het 2020；Lai 2024 | 每個 SNV 獨立 50%、phasing 完美 | 依 11-12 定案維持；報告寫明假設 | 否 |

**能證明什麼、不能證明什麼：** 滿足 1、2、3、7、9 只能證明「模擬做得乾淨、可重現，結論不是亂數造成」；不能證明真實度。6 只證明資料層相似（N3）；Crowell 2023 實測顯示它也不保證方法排名可外推。8 是最接近「可信」的證據，但真實端只有一份樣本（HG008），且參考樹本身是重建結果（P1）。

## 5. 沒讀到或沒核對的

- Boulesteix et al. 2018 Biom J（無 PMC 全文）；Pawel 2023 只讀摘要頁。
- SimBench 全文本次沒重讀（PMC8642349 下載失敗），引用 A §1.23。
- LongPhase-S 透過 WebFetch 摘要讀取，未逐字核對。
- CONIPHER 樹生成是否有 fitness 參數：本檔沒查程式。
- diplosim 的 depth 分布模型與各參數，只引用 summary.md，沒重讀 `diplosim/src/`。
