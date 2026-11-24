# 模擬器怎麼驗證：和真實資料、真實演化比（2026-11-18）

對應 11-18 週會待辦 1（P3、P4）：由 AI 開放提出比較方案，**交使用者選路線**。用到的會議：11-18、11-11（O6）、11-04（N1、N3）。
調查方式：5 個 subagent（A 模擬器文獻、B 統計方法、C 演化證據、D 本機程式與資料、E HP 觀測量），原始報告在 `subagent_reports/`。subagent 摘要不算證據；下面標〔實測〕的是我重跑核對過的。

## 結論先寫

1. **只比 ref／alt 總計數，分不出新舊模擬器。** 同 seed、`--prop-snv-on-b 0`（舊）和 0.5（新）的 `diplosim.tsv` 前 12 欄（含 REF_COUNT、VAR_COUNT、DEPTH）md5 完全相同〔實測〕（3 clones、1000 SNV、深度 60、purity 1、seed 3）。原因：HP 拆分在 CONIPHER 計數之後才做（`diplosim/src/sequencing.rs:144-151`、`src/hp.rs:68-104`）〔程式〕。所以「同一棵樹給新舊模擬器」用同一個 seed 就自動成立，而且兩者的差只在 HP 欄和 `_pairs.tsv`。
2. **新舊能分出差異的量很少，而且答案幾乎可以預先知道。** 真實 HG008 的 alt read 大多只在一條 HP（見 3），新模擬器一定比「沒有 HP」的舊模擬器像。這個比較資訊量低（B §3）〔推論〕。更有用的問題是：**diplosim 和真實資料還差在哪、差多少**。
3. **真實資料有 diplosim 刻意不模擬的觀測限制（N1）。** HG008 ONT（`/bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv`，5,816 SNV，1+1 區）：unphased read 22.8%、兩條 HP 都有 alt 的 SNV 12.2%（709 個）、depth VMR 4.66（Poisson ≈ 1）、中位深度 54〔實測〕。直接比一定「不像」，比較前要先處理這些限制。
4. **演化層級已有一個反例。** HG008 8 株的樹，末端枝長 CV 0.383 落在 diplosim 分布第 1.2 百分位；內部枝／末端枝 0.241 在第 5.1 百分位；Colless 13 在第 82.9 百分位（不矛盾）〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/diplosim/comparison.tsv`。限制：一棵樹、細胞株、末端枝含選殖後培養的突變。這一層新舊模擬器相同（樹生成沒改），所以只能說 diplosim／CONIPHER 共同的樹生成模型離真實多遠。
5. **文獻前例很少。** 在 A、E 讀的論文與回顧內，沒找到「同一棵 clone tree 給兩個模擬器，再和真實資料比」的前例；也沒找到有 clone tree 真值、用 long read、又和真實資料量化比對過的腫瘤模擬器。多數模擬器的「真實感」來自輸入（從病人抽參數、用真實 read 當底），有比輸出的也多半只看圖、沒事先定「差多少算一樣」。最接近的量化做法是 Williams 2018 的 ABC＋後驗預測區間（VAF，short read）〔論文〕A §4。

## 流程圖：兩個問題分開

```mermaid
flowchart LR
  Q[模擬器像不像真實？] --> Q1[資料層：計數像不像真實 BAM]
  Q --> Q2[演化層：樹形、枝長、clone 比例像不像真實腫瘤]
  Q1 --> P1[方案一：HP 計數的後驗預測檢查]
  Q1 --> P3[方案三：分類器雙樣本檢定]
  Q2 --> P2[方案二：單細胞／8 株的樹統計]
  P1 & P3 -.不能證明.-> T[樹是對的（N3）]
```

## 候選方案

### 方案一：HP 計數層的後驗預測檢查（PPC），新舊同 seed

- **核心想法：** diplosim 用 diplosim 自己的隨機樹（不是 HG008 樹），深度、purity 設成 HG008 的值（54、1.0），跑多棵；在 HG008 過濾後的高信心子集上算同一組統計量；**事先**定「真實值落在模擬 95% 區間內算一樣」。舊模擬器用同 seed，HP 欄改成「alt 隨機分到兩條 HP」的對照。
- **統計量（候選）：** 同 HP 內 VAF 分布、HP1 depth 比例的離散度、alt 只在一條 HP 的比例、depth VMR、同 HP SNV 對的 11／10／01／00 比例、cis／trans 對的 AA 比例（真實 HG008：trans 6 條 AA，cis 330 條，D 報告，未重算）。**2026-11-18 更新：** 使用者暫時移除 diplosim 的共現程式（`diplosim/DECISIONS.md` 2026-11-18），SNV 對的兩項先不納入，只剩單一 SNV 的 HP 統計量。
- **觀測限制怎麼處理（要選）：** (a) 真實端過濾：只用 phased read、1+1 區、高信心 PS；(b) 只用對 HP0／mistag 近似不變的比值統計；(c) 另寫觀測層，只套在模擬輸出做比較（不放進模擬器，守 N1）。E、B 都傾向 (a)＋(b)。
- **改哪裡：** 新寫一支比較腳本（讀 `data_hp.tsv`、`lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/pairs.tsv` 和 diplosim 輸出）。不改模擬器。trans 對 diplosim 不輸出（`pairs.rs:75-77`），在腳本裡從 truth 重算。成本約 1–2 小時寫、幾秒跑（D）。
- **能證明：** diplosim 在哪些 SNV／SNV 對層級特徵上和一份真實 long-read 腫瘤一致，哪些不一致。
- **不能證明：** 樹或演化過程正確（N3）；只有一份樣本，樹形、群數、purity 都是 n=1。過濾後的子集偏向高 VAF。
- **風險：** 變回 HCC1395 式的「為對上統計量而調參」（已暫停，`DECISIONS.md` 2026-11-04）。要事先寫明：只檢查、不調參。
- **O6：** 用 diplosim 隨機樹，不模擬 HG008 樹，不違反 O6。若要改用 HG008 參考樹當輸入，diplosim 目前沒有讀入固定樹的參數（樹只來自 `topology.rs:109-112`），要改模擬器（走 M1），而且和 O6「HG008 不模擬」衝突，需要使用者或老師同意例外。

### 方案二：演化層，用單細胞與 8 株的樹統計比 diplosim 的樹分布

- **核心想法：** 把真實樹的統計量放進 diplosim 樹分布裡看百分位：樹形（Colless）、枝長（末端枝 CV、內部／末端比）、truncal 比例（HG008 8 株 0.62，C 報告）、clone 比例（119 顆細胞分群比例，對 diplosim 的 Dirichlet(1)，`sequencing.rs:59-66`）。真實樹有兩個來源：8 株參考樹（已有），和本週待辦 3 的「119 顆單細胞獨立建樹」。
- **改哪裡：** 沿用 `tools/hg008_vs_diplosim.py`；加 119 細胞樹後再跑一次。不改模擬器。
- **能證明：** diplosim 的樹生成假設是否涵蓋一個真實（細胞株）樹。現有結果已顯示枝長落在尾端。
- **不能證明：** 病人腫瘤的情況（體外演化、沒有免疫與空間限制、只有一個腫瘤）；分不出新舊模擬器（樹生成相同）。
- **風險：** 若要因此改枝長模型，就是改模擬器機制，要先寫生物假說文件（N2）、帶週會。8 株和單細胞不同代（p14／p19 對 p23）。
- **優點：** 直接回答老師「符合真實生物演化」那一半，而且和待辦 3 共用同一份工作。

### 方案三：分類器雙樣本檢定（C2ST）

- **核心想法：** 每個 SNV（或 SNV 對）做成特徵向量，訓練分類器分辨「真實 HG008」和「diplosim」。正確率約 50% ＝ 分不出；看特徵重要度找差在哪。依據 Lopez-Paz & Oquab 2017〔論文〕B §4。
- **能證明：** 給一個不必自己挑統計量的整體判準，也能抓到方案一沒想到的差異。
- **不能證明：** 樹正確；正確率高只說「不一樣」。
- **風險：** 分類器最先抓到的會是觀測限制（unphased、mistag、VMR），而不是生物差異；所以一樣要先過濾。SNV 之間不獨立，交叉驗證要以染色體或 PS 分組。比方案一難向老師解釋。

### 排除或不建議

- **只比總 ref／alt 或 VAF：** 新舊同分布，答案必為「一樣」〔實測〕。只能當內部檢查（新舊在非 HP 欄應逐位元相同）。
- **ABC model choice／Bayes factor 比新舊：** summary 不含 HP 時 Bayes factor 必為 1；含 HP 時答案近乎預定；且 summary 不足時模型選擇不一致（Robert 2011）〔論文〕B §4。
- **直接比 likelihood（PSIS-LOO、AIC）：** 兩模型資料空間不同，舊模型要先補 HP 觀測模型，結論受補法影響〔推論〕B §4。
- **HCC1395：** 驗證暫停中。**PRCGAP、COLO829 T2T：** 只有組裝層級 depth／VAF，沒有 clone 真值；COLO829 已結案（D）。
- **SBC（Talts 2018）：** 只檢查 haploclone 推論校準，屬待辦 2，不回答待辦 1。

## 目前傾向

**方案一＋方案二並行**：兩者回答不同的問題（資料層、演化層），分開報告（P3）。方案一的觀測限制處理傾向 (a)＋(b)。方案三等方案一做完、若想要整體判準再加。理由：方案一不改模擬器、不違反 O6、成本最低；方案二和待辦 3 共用工作，而且已有一個可能改變決定的結果（枝長）。

## 要使用者決定的

1. 選哪個（或哪些）方案。
2. 方案一的觀測限制處理用 (a)、(b)、(c) 哪個。
3. 是否接受用 HG008 參考樹當模擬輸入（O6 例外；要改模擬器）。目前傾向：不接受，用 diplosim 隨機樹。

## 沒核對到原文的（用之前要回原文）

CONIPHER Nature Protocols、HATCHet／MASCoTE、VISOR、Sun 2017、Sottoriva 2015、Waclaw 2015、Roerink 2018、Noble 2022 後半、GIAB HG008 2026-05 預印本、ClairS-TO、Donmez 摘要（A §5、C、E）。cis／trans AA 數（6／330）和 HG008 SNV 聚集 2.6 倍是 subagent 數字，我沒有重算。

## 補充：diplosim 是不是唯一有 HP 的 long-read 模擬器（使用者 2026-11-18 問）

不是。在下列來源內，至少有這些工具會把體細胞突變放在指定的一條同源染色體上：
- SISTEM（allele 0／1，隨機長出 clone tree，輸出 bulk ref／alt 計數）〔程式〕`research/simulation_pipeline_research/notes/07_SISTEM.md` §1
- HeteroGenesis（A／B copy，樹由使用者給）〔程式〕`notes/09_HOW_SIMULATORS_ARE_BUILT.md` §4.6
- SMC-Het（PhaseTools 分 phase 的 read pool）〔程式＋論文〕`notes/09` 結論 5
- PSiTE、Synggen、MASCoTE、tHapMix（事件或 CN 可指定 haplotype）〔論文〕`subagent_reports/E_hp_observables.md` §4
- VISOR：「structural variants and small/single-nucleotide variants in a haplotype-resolved manner」，支援 PacBio、ONT long read，以及「tumour purity」「mix of several subclones」〔程式文件〕https://davidebolo1993.github.io/visordoc/（2026-11-18 讀）。樹要使用者給，沒有 clone tree 生成（同文件沒寫到樹）。

「爸爸／媽媽」：在 `notes/11_SIMULATOR_EVOLUTION_ASSUMPTIONS.md` 查過的 4 個工具都不分父母；diplosim 也不分：HP1／HP2 只是兩條同源染色體的標籤，50% 對稱，沒有 parent-of-origin、imprinting 或 Xi。

diplosim 和它們的差別只在組合：CONIPHER 的隨機 clone tree 真值＋計數層直接輸出每個 SNV 的 HP1／HP2 ref／alt（可直接餵 haploclone）。這是工程上的方便，不是新穎性。共現移除後（2026-11-18），diplosim 沒有任何 long-read 特有的機制：它不產生 read，「long read」只體現在「每條 read 都能 phase」這個假設。新穎性若有，應在 haploclone（用 HP 建樹），而那也要另外逐方法比對（P7）。

### VISOR 怎麼驗證（2026-11-18 查）

- 論文 Bolognini et al. 2020 Bioinformatics 36(4):1267（doi:10.1093/bioinformatics/btz719，Applications Note，非 OA）。正文（OUP 頁面）沒有任何「模擬 read 對真實資料」的比較、沒有統計量；只說 read 模擬「modelling current sequencing error rates, fragment sizes and read-lengths」，並說輸出可用來評估 SV caller（Supp. Fig. S5，補充資料未取得）。Methods 沒提到任何真實資料集〔論文〕。
- read 層真實感交給外部工具：論文版 long read 用 PBSIM；現行程式（GitHub `a889e59`，2024-10-21）改用 Badread v4，預設 15 kb ± 13 kb、identity 90–95%、error model `nanopore2023` 等〔程式〕`VISOR/VISOR.py:104-132`。Badread 的模型由真實 read 訓練，但 README 沒有量化比較，作者自述「does not try to be best at imitating real reads (though it's not too bad)」〔程式文件〕https://github.com/rrwick/Badread。
- 演化層：沒有。subclone 是使用者給的多個 haplotype 資料夾＋`--clonefraction` 比例，沒有 clone tree，也沒有突變繼承〔程式〕`VISOR/VISOR.py:60, 77, 136`；〔論文〕Methods「When multiple input folders are given, these are considered as sub-clones」。SNV 由使用者寫進每條 haplotype 的 BED（`VISOR/HACk/HACk.py:203, 330`）。

### SMC-Het 怎麼比模擬與真實腫瘤（2026-11-18 讀原文）

來源：Salcedo et al. 2020 Nat Biotechnol, doi:10.1038/s41587-019-0364-z, PMC6956735（Europe PMC 全文 XML）。
- 模擬端：5 顆模擬腫瘤，樹照已發表的 prostate、lung、CLL、breast、colon subclonal 結構；用真實 GIAB read 依 phase 分成「每條染色體兩個 BAM，各代表一條親代 copy」，再把 read 分給樹的節點、用 BAMSurgeon 加突變〔論文〕Results「Simulation of a tumor BAM with underlying tree topology」。
- 真實端：1 顆真實腫瘤 PD4120（188×），參考答案是 full-depth 的高品質 consensus 重建（文獻 41），不是真值〔論文〕。
- 同一套流程：6 顆腫瘤都 down-sample 成 8／16／32／64／128×，CNA（Battenberg）、4 個 SNV caller、2 個重建方法（PhyloWGS、DPClust）全部組合跑，用同一套評分〔論文〕。
- 比較方式：GLM 估各因子效果，再看「模擬與真實的方向是否相同」。結果：深度每加倍分數約 +0.1（模擬與真實都有）；CNA 用高或低深度都沒影響（兩邊都沒有）；DPClust 在 SC1 勝、PhyloWGS 在 SC2 勝，真實腫瘤也一樣（Supp. Table 4）；但 MutationSeq 在真實腫瘤比模擬好很多（Supp. Fig. 5a-f），是不一致的地方〔論文〕。
- 沒做的：沒有把模擬 BAM 和真實 BAM 的資料特徵做比較；沒有比樹像不像；真實端只有 1 顆，「一致」是看方向，不是正式的一致性檢定。作者選模擬的理由：單細胞「has pervasive errors」，現有 DNA 資料深度與廣度不足〔論文〕Introduction。
