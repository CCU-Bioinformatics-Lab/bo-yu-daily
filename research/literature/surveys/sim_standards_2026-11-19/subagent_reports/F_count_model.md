# F：bulk 計數模型該長什麼樣：文獻證據（2026-11-19）

範圍：每個 SNV 的 depth 分布、alt 計數模型（binomial 或 beta-binomial）、long read 異型合子位點的 allele 不平衡、模擬計數的真實感判準。已避開 `sim_validation_methods_2026-11-18/summary.md` 與 `subagent_reports/` 寫過的項目（Williams 2018 ABC、SMC-Het、VISOR、SCOUT／ProCESS）。Williams 2018 這裡只取它的過度離散（overdispersion）估計值，前一份調查沒有這部分。
用到的會議：11-18（P3、P4）、11-04（N1、N3）。

## 結論先寫

1. **diplosim 的計數模型就是這個領域模擬器的標準作法。** PhyloWGS 論文的模擬用 `d ~ Poisson(r)`、`a ~ Binomial(d, …)`〔論文〕PhyloWGS（Deshwar 2015，PMC4359439）「Applying PhyloWGS to simulated data」。CONIPHER 的 tx_simulation 用 `poisson.rvs` 和 `binom.rvs`〔程式〕`research/simulation_pipeline_research/upstream/TRACERx_simulation_tool/src/sequencing.py:98,103`。Pairtree 的模擬器 pearsim 把 depth 固定，alt 用 binomial〔程式〕`upstream/pearsim/simulator.py:69-75`。diplosim 沿用 CONIPHER〔程式〕`diplosim/src/sequencing.rs:144-151`。所以「和別人一樣」成立，但這不等於「和真實資料一樣」。
2. **真實資料一般比 binomial 分散，但幅度不大，而且多半來自 short read。** 已發表的 ρ（beta-binomial overdispersion）估計值在 1.3×10⁻⁶ 到 0.0105 之間（Williams 2018，short read，25 個樣本）〔論文〕。換算到深度 54，變異數放大 1.0–1.56 倍〔推論〕。HG008 ONT 的 HP read 比例離散度是 binomial 的 2.93 倍，換算 ρ ≈ 0.036。這比 Williams 列的任何一個樣本都大〔推論〕。
3. **常用重建工具的預設值，隱含的過度離散都很小。** PyClone-VI 預設 `--density binomial`，precision 200。PhyClone 預設 beta-binomial，precision 400〔程式〕。換算到深度 54，變異數放大 1.26 倍與 1.13 倍〔推論〕。haploclone 的 HP 模式只實作 binomial〔程式〕`haploclone/rust/src/main.rs:447-448`、`data/hp.rs:1`。
4. **long read 的 depth 也不是 Poisson，但整體最接近均勻。** T2T-CHM13 用自己的組裝當參考：HiFi 34.70 ± 7.03、ONT 116.16 ± 16.96〔論文〕。換算成 VMR（變異數除以平均值），HiFi 是 1.42、ONT 是 2.48。如果把多出來的變異當成乘法型（CV² 固定），換算到深度 54，兩者 VMR 都約 1.7〔推論〕。HG008 在 1+1 區的 VMR 是 4.66，比這個上限參考值高很多。
5. **「模擬計數要多像才算像」，在讀過的來源裡沒有人替 per-SNV 計數定過判準。** 最接近的是 ReSeq（short read）：它比 base-coverage 分布和 k-mer spectrum，並用 negative binomial 加二次項的 mean-variance 關係〔論文〕。long read 模擬器（PBSIM3）只比 error 特性，在全文內沒看到 depth 分布的比較〔論文〕。

## 1. Read depth 分布

| 來源 | 讀長／平台 | 結果 | 標記 |
|---|---|---|---|
| Lander & Waterman 1988, Genomics 2:231-239（PMID 3294162） | 理論 | 隨機選 clone 的覆蓋理論，是「隨機放置 → Poisson」的經典出處。摘要沒寫 Poisson，正文未讀 | 〔論文〕摘要 |
| Ross 2013 Genome Biol（PMC4053816） | PacBio RS（CLR）、Illumina、Ion Torrent | 摘要：「Pacific Biosciences coverage levels are the least biased, followed by Illumina」。Table 2：P. falciparum（19% GC）在 GC ≤10% 窗格的相對覆蓋，PacBio 0.89、MiSeq 0.58、Ion 0.39。〈Per-base bias〉用 Poisson 當隨機放置的基準 | 〔論文〕Abstract、Motif bias 段 Table 2 |
| Jain 2018 Nat Biotechnol（PMC5889714） | ONT R9.4，GM12878，約 30× | Fig. 1c 拿 depth 和 λ = 27.4 的 Poisson 比，只畫圖，沒有檢定。正文 median depth 26×，96.95% 的鹼基 ≥1 read。全基因組平均 25.63（s.d. 63.20），最大值 44,391，被重複序列撐大 | 〔論文〕「Sequencing data set」、Fig. 1 legend、Methods「Base-call analysis」 |
| Wenger 2019 Nat Biotechnol（PMC6776680） | PacBio HiFi 13.5 kb，HG002 | 「Average mapped coverage of the genome is 28-fold, with minimal difference across [GC] content」（Supp Fig. 2d–e，用 500 bp 窗格）。MAPQ 60 可比對的比例：HiFi 97.5%，2×250 bp short read 94.8% | 〔論文〕「CCS Library Preparation and Sequencing」、「Increased Mappability」 |
| Nurk 2022 Science, T2T-CHM13（PMC9186530） | HiFi、ONT，參考序列就是自己的組裝 | 「HiFi coverage 34.70 ± 7.03, ONT coverage 116.16 ± 16.96」；99.86% 的組裝落在平均值 ±3 SD 內。衛星序列有覆蓋增減，而且 HiFi 和 ONT 方向有時相反。HiFi 在 GA-rich 區有 dropout | 〔論文〕「Assembly validation and polishing」、Fig. 2／3 legend |
| Browne 2020 GigaScience（PMC7016772） | 細菌；Illumina、PacBio、ONT | ONT 的覆蓋看不出 GC 偏差；MiSeq、NextSeq 在 GC 約 45–65% 以外偏差強。這段只來自搜尋摘要，全文沒讀，**只當背景** | 〔論文〕未讀全文 |
| ReSeq（Schmeing 2021 Genome Biol，PMC7896392） | **short read，只當背景** | 「Modeling the counts at each site with a Poisson would only account for statistical duplications. Therefore, we use a negative binomial」；`σ² = μ + αμ + βμ²` | 〔論文〕「Coverage model」 |

**用這些數字對 diplosim 的推論：**
- T2T 數字的條件是最好的情況：同一個體、用自己的組裝當參考、細胞株沒有 aneuploidy。即使這樣，VMR 也 >1。換算到深度 54，VMR 約 1.66（HiFi）與 1.69（ONT）〔推論〕。計算：先算多出來的 CV²（HiFi 0.0122、ONT 0.0127），再換算 `VMR = 1 + CV²·54`。限制：論文沒寫 SD 是逐鹼基還是用窗格算的；而且乘法型的假設沒有驗證過。
- HG008 的 VMR 是 4.66，SD 約 15.9，CV 約 0.29〔實測，來自前一份調查 D〕。比 T2T 的上限參考值高約 2.8 倍。可能的原因：GRCh38 參考、腫瘤細胞株的 CN 異質性沒有被 1+1 過濾完全排除、ClairS PASS 的選取、樣本製備。這些原因都還沒拆開〔推論〕。
- 「depth 應該 Poisson」在讀過的 long read 論文裡沒有人主張。Jain 2018 只畫了 Poisson 對照，沒有檢定〔論文〕。

## 2. alt 計數模型：各工具怎麼選、有沒有用真實資料估過

| 工具 | 推論用的 likelihood | 有沒有估 overdispersion、用什麼資料 | 標記 |
|---|---|---|---|
| PyClone（Roth 2014） | binomial 或 beta-binomial（mean + precision s，所有 SNV 共用同一個 s） | s 的 prior 是 Gamma(1, 10⁻⁴)；理由是「Next generation sequencing data are often overdispersed」，引用 Heinrich 2012。補充資料沒有列出 s 的後驗值 | 〔論文〕補充資料〈Addressing overdispersion〉 |
| PyClone-VI（Gillis & Roth 2020，PMC7730797） | 同上，但 precision 固定不估 | 「we fix the precision term of the Beta-Binomial emission distribution, rather than estimating it」。PCAWG 與 TRACERx 都改用 **Binomial** 跑。DREAM 用 beta-binomial | 〔論文〕「Inference」「PCAWG data」「TRACERx data」 |
| PyClone-VI 程式 | 預設 `--density binomial`；`--precision 200`；說明寫「Use beta-binomial for high coverage sequencing」 | — | 〔程式〕`pyclone_vi/cli.py:56-60,111-116`（GitHub master） |
| PhyClone（Gillis 2025，PMC12964358） | 預設 beta-binomial，precision 400（「The higher the value the more similar the Beta-Binomial is to a Binomial」） | 論文 benchmark 用 beta-binomial；pre-clustering 用 PyClone-VI binomial。沒看到 precision 是用真實資料估的 | 〔程式〕`phyclone/cli.py:299-306,389-397`；〔論文〕「2.4.2 Program parameters」 |
| haploclone（本地） | base 模式沿用 PhyClone（預設 beta-binomial、400）；**HP 模式 a1／a2 只有 binomial** | — | 〔程式〕`haploclone/rust/src/main.rs:184,202-204,412,447-448`；`data/hp.rs:1` |
| PhyloWGS（Deshwar 2015） | binomial | 模擬：`d ~ Poisson(r)`、ref ~ Binomial | 〔論文〕「Applying PhyloWGS to simulated data」 |
| Pairtree（Wintersinger 2022，PMC9780082） | 「binomial sequencing noise model」 | pearsim：depth 固定、alt ~ binomial | 〔論文〕「Using Pairwise Ancestry…」；〔程式〕`pearsim/simulator.py:69-75`、`pairtree/lib/lhmath_native.py:22-30` |
| SciClone（Miller 2014，PMC4125065） | VAF 用 beta mixture；另有 binomial、Gaussian | 「our tests suggest that the beta mixture model works best in practice」：用 AML 資料看 consensus clustering，沒有估離散度 | 〔論文〕Discussion |
| DPClust | binomial mixture（依 MOBSTER 的描述）。原始的 Nik-Zainal 2012 寫「allele frequencies … have binomial distributions」 | — | 〔論文〕MOBSTER「Relation to other models」；Nik-Zainal 2012（PMC3428864） |
| MOBSTER（Caravagna 2020，PMC7610388） | VAF 用 Beta + Pareto tail；read count 是 binomial | 「All current subclonal reconstruction methods assume that variant read counts … present as a mixture of Binomial or Beta-Binomial」；「we can in principle use Beta-Binomial distributions to account for coverage overdispersion」 | 〔論文〕Introduction、「Input data and conceptualization」 |
| CONIPHER tx_simulation | 模擬：Poisson depth、binomial alt | — | 〔程式〕`TRACERx_simulation_tool/src/sequencing.py:98,103` |
| Tarabichi 2021 指南（PMC7867630） | — | 「it is unclear whether they [beta-binomial／NB] are better-suited for subclonal reconstruction from DNA data」 | 〔論文〕「Overview」的 noise model 段 |

### 有用真實資料估過的數字

- **Williams 2018 Nat Genet（PMC6475346），short read，只當背景。** 方法：在已知 VAF = 0.5 的 clonal cluster 右半邊，用 MCMC 擬合 `BetaBin(D, 0.5, ρ)`，再把 ρ 放進模擬〔論文〕Methods「Bioinformatics analysis」。數值在 Supp Table「S7 - Overdispersion parameter」（論文寫 S6，但 xlsx 的工作表叫 S7），共 25 列：
  - breast ρ = 0.0040；AML ρ = 0.0023；s4990 系列 ρ = 0.0063–0.0105；胃癌 ρ = 1.3×10⁻⁶ – 0.0019〔論文〕補充 xlsx（Europe PMC supplementaryFiles 下載）。
  - 作者自己寫：「some of the over-dispersion is likely artificial and introduced by the cellularity correction」〔論文〕。
  - 換算到深度 54（`1 + 53ρ`）：最大值 0.0105 → 1.56 倍；AML → 1.12 倍〔推論〕。
- **Heinrich 2012 NAR（PMC3315291），WES，short read，只當背景。** 異型合子位點降採樣到 20 reads：變異數 0.017，binomial 預期 0.012（約 1.4 倍）。作者歸因於 PCR 擴增的分支過程。mapping bias 讓平均值從 0.5 偏到 0.54，但「systematic … do not influence the variance」〔論文〕「High variance of heterozygous allele frequencies…」「Heterozygous allele frequencies」。這是 PyClone 引用的過度離散依據。
- **長讀長：** 在 Europe PMC、NCBI PMC、Web 搜尋內，用「beta-binomial／overdispersion／allele balance」加「nanopore／HiFi／long read」關鍵字，沒找到用 long read 估 somatic 或 germline alt 計數 ρ 的論文。

### 和 HG008 比（〔推論〕）

| 量 | 隱含的變異數倍數（深度 54） | 換算的 ρ | 
|---|---|---|
| PhyClone 預設 precision 400 | 1.13 | 0.0025 |
| PyClone-VI 預設 precision 200 | 1.26 | 0.005 |
| Williams 2018 最大 ρ | 1.56 | 0.0105 |
| HG008 ONT HP read 比例離散度 | 2.93〔實測，前一份調查〕 | 0.036（precision ≈ 26） |

注意：HG008 的 2.93 是「HP read 比例」，不是 alt VAF，兩者不能直接等同。它也混進了 phasing 錯誤、haplotag 失敗（只有 77% 的 reads 有 tag），這些是 N1 說不模擬的觀測限制。

## 3. long read 異型合子位點的 allele 不平衡與 reference bias

- **Jain 2018（ONT R9.4，Scrappie basecaller）：** chr20 上 46,098 個異型合子 SNP。`d = |0.5 − A/(A+B)|`，平均 d = 0.13，90% 的位點 d ≤ 0.27；「Results were similar when stratified by SNP type」〔論文〕Methods「Base-call analysis」。
  - 我的換算：depth ~ Poisson(26) 加 binomial(0.5) 時，平均 d = 0.079、q90 = 0.167；要到平均 d ≈ 0.13，需要 ρ ≈ 0.06–0.07〔推論，numpy 模擬 10⁶ 個位點〕。
  - 限制：2017 年的 basecaller，read identity 約 84%，所以 d 裡面混了 base error；chr20 每個位點的實際深度不知道。現在的 ONT（R10、Q20+）不能直接套這個數字。
- **reference bias：** 只找到 short read 的直接量測（Heinrich 2012：0.5 → 0.54，WES，**short read，只當背景**）。long read DNA 的 reference bias 量化，在上述搜尋範圍內沒找到。找到的 long read 資料是 RNA（例如 NAR Genom Bioinform 2026「The promise of long-read RNA-seq: reducing bias in analyses of allele imbalance」，PMC13434171，未讀全文）。組織類型和問題不同，只當背景（O3）。
- **haplotag 比例：** 只找到 ONT 廠商文件寫「>92% of all sequenced nucleotides」能分到一條 haplotype（ULK 資料，算的是鹼基，不是 reads）。同行審查論文裡，read 層級的 haplotag 比例在搜尋範圍內沒找到。

## 4. 有沒有人替模擬的 per-SNV 計數定「真實感」判準

- **ReSeq（short read，只當背景）：** 判準是 base-coverage 分布、重複 read 數、k-mer spectrum。它用 R（相對偏差總和）量化 k-mer spectrum 的差距。作者結論：「all current simulators do an unsatisfactory job of reproducing, e.g., the k-mer spectrum of real data」，又說「methods tested on simulated data score nearly perfectly」〔論文〕Background、「Comparison of coverage distributions」「Comparison of k-mer spectra」。這是 read 層級的判準，不是 per-SNV 計數，但「均勻覆蓋 → 工具分數偏樂觀」這個論點可以直接援用。
- **Escalona 2016 Nat Rev Genet（PMC5224698）：** 回顧文章，把「Sequencing depth」列為模擬器的一個特徵，原因是隨機與 PCR GC bias〔論文〕「Sequencing depth」。沒有定量判準。
- **PBSIM3（PMC9713900，long read）：** 和真實 reads 比的是 error 的不均勻性、indel 大小、homopolymer；在全文以「depth／coverage distribution」搜尋，沒有找到 depth 分布的比較〔論文〕。
- **Williams 2018：** 從真實資料估 ρ 再放回模擬，這是讀過的來源裡唯一「用真實資料校準計數離散度」的腫瘤演化模擬（細節已在前一份調查 A §4）。
- **結論：** 在 MOBSTER、PyClone(-VI)、PhyClone、PhyloWGS、Pairtree、SciClone、Tarabichi 2021、ReSeq、Escalona 2016、PBSIM3 的全文內，都沒找到替模擬 per-SNV ref／alt 計數事先定「差多少算一樣」的判準。

## 對 diplosim 的意涵（只列可能，不建議實作；依 M1，帶到週會決定）

1. **有一個循環驗證（inverse crime）的風險：** diplosim 用 binomial 產生資料，haploclone 的 HP 模式也用 binomial 擬合〔程式〕。模擬驗證會高估 haploclone 在真實資料上的表現。真實 HG008 的 HP 離散度約是 binomial 的 3 倍〔推論〕。這和 P3「能重建回原樹 ≠ 符合真實」直接相關。
2. **N1 要先釐清：** 過度離散的來源，一部分是生物（CN 異質性、subclone 混合），一部分是觀測（PCR、mapping、phasing）。目前沒有文獻能幫 long read 拆開這兩部分。2026-11-06 拿掉了 `depth_dispersion`，這是使用者的決定。要不要加 beta-binomial 或 NB，是設計決定（M1），要帶到週會。
3. **可以馬上做的、不改模擬器的事〔推論〕：** 拿已發表的 ρ 範圍（0–0.0105，short read）和 HG008 的 0.036 當 PPC 統計量的參考帶。這可以併進前一份調查的「方案一」，當成一個附加檢查。

## 沒核對或沒找到的

- Lander–Waterman 1988 只讀了摘要；Browne 2020 只讀了搜尋摘要。
- PyClone 2014 正文沒有全文可讀；只讀了補充資料 PDF（UBC 作者頁）。
- Pairtree 模擬細節在補充資料，沒讀，改看 pearsim 程式。
- HG008 ONT 的 GIAB 預印本沒讀。
- long read 的 somatic VAF ρ、long read DNA 的 reference bias、read 層級的 haplotag 比例：在上述來源與關鍵字內都沒找到。
