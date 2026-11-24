# 參考構圖：haploclone 怎麼從計數得到 clone 與樹（11-25 第 3 頁 hc-steps）

日期：2026-11-20。用途：`report_rule.md` F-1 的參考圖搜尋。本檔只提出構圖。草圖要等使用者同意才畫成品。

這張圖要讓人看懂：haploclone 先給每個 SNV 的每個 CCF 值打分數，再反覆改樹、找分數最高的樹。加 HP 只改「給 SNV 打分數」這一步。

內容依據：`lab_report/haploclone_reconstruction/2026-11-20_pure_tumor_baseline/README.md` §5（五步、base 與 A1 的差異，附程式行號）。

## 0. 先查過的既有規格

- `report/VISUAL_SPEC.md` §1「Clone tree、CCF 與 sum rule」已有樹和 sum rule 的畫法：子節點 CCF 總和 ≤ 父節點，用括號或虛線框標出。第 ③ 步直接沿用，不另找新畫法。
- `VISUAL_SPEC.md` §2「bulk 定序：reads → ref/alt → VAF」已有 read 堆疊的畫法。第 ① 步可以沿用。
- 規格裡沒有的概念：「每個 SNV 在 CCF 格點上的分數」和「MCMC 改樹搜尋」。所以本次搜尋以這兩個為主。

## 1. 參考圖

查看方式：「看過圖」是指我把本機 PDF 轉成圖片，親眼看過版面。「只讀圖說」是指網頁只給得到圖說，我沒看到圖。只讀圖說的參考，版面描述來自圖說，可能和原圖不同。

### R1　PhyClone Figure 1（模型總覽）〔論文，看過圖〕

- 來源：Hurtado et al., "PhyClone: Accurate Bayesian reconstruction of cancer phylogenies from bulk sequencing", *Bioinformatics* 41(7): btaf344 (2025)，Figure 1。預印本：https://www.biorxiv.org/content/10.1101/2024.08.14.607069v1.full 。本機 PDF：`research/phyclone_research/phyclone.pdf` 第 2 頁。
- 構圖：一列由左到右排開，共 5 個圓角大框。
  1. 「Multi-Sample Bulk Sequencing」：上方是彩色細胞團（每個 clone 一種顏色），用虛線放大成 Sample 1…Sample M 兩個圓。
  2. 「Allele-Specific Copy Number Calling」：左邊放 major／minor CN 的紅藍線段圖。
  3. 「SNV Calling + Read Counts」：右邊放 read 堆疊，alt 鹼基標紅色。
  4. 下方虛線框是「PyClone-VI 預先分群」：一張表，欄位是 Ref Count、Alt Count、Major CN、Minor CN、Cluster。
  5. 中間「PhyClone」框：圖形模型（plate notation）加生成式公式（CRP、Uniform、Dirichlet、Σ ρ）。
  - 最右邊的框是「Reconstructed Cancer Clonal Phylogeny」，有 4 個彩色橢圓節點（1→2→3、1→4）。
- 可借用：
  - 由左到右「計數表 → 方法框 → 樹」的大結構。我們的五步可以排成同一個方向。
  - 計數表的欄位（ref、alt、CN）。這就是第 ① 步的輸入，正好可以做成「檔案」圖示裡的小表。
  - 輸出的樹，節點用彩色圓，配 clone 顏色。
- 不適合借用：
  - 中間 PhyClone 框是 plate notation 加公式，違反 T-3（黑話）與 F-2（文字卡）。它沒有說出「打分數 → 搜尋」的過程，正是我們要補的部分。
  - 多 sample、CN calling、PyClone-VI 預先分群這三塊，我們都沒有（T-5 單一 sample；1+1 沒有 CNA；haploclone 不預先分群）。整塊不要畫。

### R2　PhyClone Supplementary Figure S4（SMC）與 S8（particle Gibbs SMC）〔論文，看過圖〕

- 來源：同上，Supplementary data，Figure S4「Sequential Monte Carlo Sampling」、Figure S8「Particle Gibbs SMC Sampler」。本機：`research/phyclone_research/btaf344_supplementary_data/supp.pdf` 第 15、19 頁。
- 構圖：3 列 × 4 欄的方框格。每一列是一個 particle（一個候選樹的版本），每一欄是一個時間點：t=1、t=2、Resampling、t=3。每格裡面是節點圓（寫 SNV 編號 1、2、3）加箭頭，SNV 一個一個加進樹。有些格把 1、2 放在同一個節點（「1,2」）。虛線表示 resampling 時複製了哪一列。S8 在左邊另放「Old Tree」，把要保留的那一列塗灰。
- 可借用：
  - 「SNV 一個一個加進樹，每一步長出不同的候選樹」，用「節點圓＋SNV 編號」表示。這可以縮成第 ④ 步的小圖：2–3 個候選樹並排，下面各標分數，留下分數高的。
  - 節點圓裡寫 SNV 名稱（SNV1、SNV2），符合 E-4。
- 不適合借用：
  - 12 格的完整 SMC 格陣太細，F-5 要求「只畫前幾步讓人看懂規則」。resampling 的虛線是演算法內部細節，老師不需要。
  - 只講 SMC，沒講後面 3,000 次的移 SNV、剪接子樹。頁面要用一個「改樹」動作代表全部。

### R3　PhyClone Supplementary Figure S3（PyClone 計數模型的三群細胞）〔論文，看過圖〕

- 來源：同上，Supplementary Figure S3「Population structure assumed by the PyClone emission density」，supp.pdf 第 14 頁。原始模型出自 Roth et al., *Nat Methods* 11:396 (2014)，PMC4864026。
- 構圖：三個方框。黑框「Normal Population」：圓形細胞，各 2 條綠色染色體。藍框「Reference Population」：不規則形的腫瘤細胞，沒有星星。紅框「Variant Population」：不規則形的腫瘤細胞，染色體上有紅星。
- 可借用：
  - 細胞畫成圓、染色體畫成橫條、突變畫成紅星，和 F-2 的學習網站風格一致。
  - 第 ② 步左右並排時，可以用「一個細胞，兩條橫條（HP1 藍、HP2 橘），紅星只在其中一條」來說明為什麼預期 VAF 是 CCF÷2（全部 read）或 CCF（只看同一條 HP）。
- 不適合借用：
  - Normal 群在純腫瘤條件下不存在，不畫（純度 1）。
  - 「Reference Population」（腫瘤細胞但沒有這個 SNV）概念上對應 CCF < 1 的部分。它會多出一個名詞，頁面上不需要。改用「CCF＝帶這個 SNV 的腫瘤細胞比例」一句白話代替。

### R4　Pairtree Figure 1 與 Figure 2〔論文，只讀圖說〕

- 來源：Wintersinger et al., "Reconstructing Complex Cancer Evolutionary Histories from Multiple Bulk DNA Samples Using Pairtree", *Blood Cancer Discovery* 3(3):208–219 (2022)，Figure 1、Figure 2。https://pmc.ncbi.nlm.nih.gov/articles/PMC9780082/
- 構圖（依圖說）：
  - Fig. 1A：腫瘤隨時間長大，每個 clone 一種顏色，虛線標出取樣時間。1B：每個 sample 一條橫條，顯示各 clone 的頻率。1C：上方是 clone tree，下方是每個 clone 的比例。子 clone 的高度包含在父 clone 的高度裡。
  - Fig. 2A：VAF → 兩兩關係的機率表 → 初始樹。2B：MCMC。上方找出關係不合的 subclone，右下把它移到別處，左下依和 VAF 合不合決定接受或拒絕。2C：輸出多棵樹，各帶後驗機率。
- 可借用：
  - Fig. 2B 的「一次改一個動作：挑一個節點 → 移到別處 → 比分數 → 接受或拒絕」。這是第 ④ 步最清楚的說法，比 R2 的 12 格簡單。
  - Fig. 1C「子節點的比例包含在父節點裡」的堆疊。可以當第 ③ 步 sum rule 的另一種畫法：父節點畫成一條長條，子節點的長條放在裡面，總長不超過父節點。
- 不適合借用：
  - 兩兩關係表（Pairs Tensor）是 Pairtree 自己的步驟，haploclone 沒有。
  - 多 sample 的橫條圖不適用（T-5）。
  - 我沒看到原圖，畫的時候只借「動作順序」，不借版面細節。

### R5　Tarabichi 2021 Figure 1 與 Box 1（實務指南）〔論文，只讀圖說〕

- 來源：Tarabichi et al., "A practical guide to cancer subclonal reconstruction from DNA sequencing", *Nat Methods* 18:144–155 (2021)，Figure 1、Box 1。https://pmc.ncbi.nlm.nih.gov/articles/PMC7867630/
- 構圖（依圖說）：a 是一個玩具腫瘤：祖先 clone 的 CCF 100%，兩個子 clone 50% 與 25%。b 是 read 比對與 SNV calling。c 是 CN。d 是 VAF → CCF → 依 CCF 分群 → 建樹，並提醒 CCF > 1 的群是警訊。Box 1 用文字定義 pigeonhole（sum）rule：分支子 clone 的 CCF 和要小於父 clone。
- 可借用：
  - a→d 的步驟和我們的 ①→⑤ 方向相同。`VISUAL_SPEC.md` §1、§2 已經依這張圖寫好規格，可以直接用。
  - 「依 CCF 分群」的數線：SNV 點落在 0–1 數線上，聚成幾團。第 ⑤ 步輸出時，可以加一條 CCF 數線，每群一團。
- 不適合借用：
  - CN 推算那一步（c）不在我們的範圍（SNV-only，1+1）。
  - 它是「先算 CCF 點估計，再分群」的兩段式。haploclone 不算點估計，而是保留整條 101 格的分數，分群和建樹一起做。直接照抄會讓人誤以為 haploclone 先算出一個 CCF 值。這是本頁最容易畫錯的地方〔推論，依 README §5 第 2、3 步〕。

### 其他查過但不採用

- PhyloWGS Figure 1（Deshwar et al., *Genome Biol* 16:35, 2015，PMC4359439）〔只讀圖說〕：(i) 腫瘤組成隨時間變化 → (ii) VAF 直方圖 → (iii) VAF 分群 → (iv) 演化樹。用意和 R5 重疊，而且沒有畫 likelihood 或搜尋，所以不採用。
- CONIPHER Figure 1（Grigoriadis et al., *Nat Protoc* 19:159, 2024，UCL 作者稿 https://discovery.ucl.ac.uk/10184439/ ）〔只讀圖說〕：a–j 十格，包括多 sample 的存在／缺失分組、Dirichlet 分群、Wilcoxon 巢狀檢定、修剪成樹、排列出替代樹、依 sum condition error 排序。它是多 sample、規則式（不是 likelihood＋MCMC）的流程，和 haploclone 的運作方式不同，所以不採用。唯一可參考的是 g「CCF 和超過門檻的樹層要剔除」，但 VISUAL_SPEC §1 已有 sum rule 的畫法。
- PyClone-VI（Gillis & Roth, *BMC Bioinformatics* 21:571, 2020）：在網頁搜尋的結果裡，沒找到畫出 CCF 格點 likelihood 的方法圖。Figure 1 是準確度比較圖。
- 「CCF likelihood grid」的教學示意：在網頁搜尋（關鍵字 PyClone-VI grid、cellular prevalence grid）的結果裡沒找到現成的圖。第 ② 步的曲線圖要自己畫，新圖示要先請使用者認可（見 §3）。

## 2. 借用元素總表

| 步驟 | 借什麼 | 來自 | 沿用／修改／新寫（C-5） |
|---|---|---|---|
| ① 讀入計數 | 文件圖示裡放一張小表：SNV、ref、alt（A1 再多 HP1、HP2 兩欄） | R1 的計數表 | base 沿用；A1 新寫 |
| ② 每個 SNV 的 CCF 分數 | 一個細胞、兩條 HP 橫條、紅星在其中一條；右邊一條「CCF 0–1 → 分數」曲線 | R3 細胞與染色體；曲線新畫 | base 沿用；A1 新寫 |
| ③ 樹的分數 | 父節點 CCF ≥ 子節點 CCF 和的括號標示 | VISUAL_SPEC §1、R5 Box 1、R4 Fig. 1C | 沿用 |
| ④ 反覆改樹 | 挑一個節點 → 移到別處 → 比分數 → 留或不留 | R4 Fig. 2B；R2 的節點圓樣式 | 沿用 |
| ⑤ 輸出 | 分數最高的一棵樹，節點標 CCF 與 SNV 個數 | R1 右框；ICONS「演化樹」 | 沿用 |

## 3. 整合草圖（16:9）

借用：R1 的左到右大結構，R3 的細胞與 HP 橫條，VISUAL_SPEC §1 的 sum rule，R4 Fig. 2B 的改樹動作。

```
┌────────────────────────────────────────────────────────────────────────────────────────┐
│ 標題：haploclone 先給每個 SNV 的 CCF 打分數，再找分數最高的樹；加 HP 只改第 ② 步          │
├────────────────────────────────────────────────────────────────────────────────────────┤
│                                                                                        │
│ ① 讀入計數    ② 每個 SNV 的 CCF 分數            ③ 樹的分數     ④ 反覆改樹     ⑤ 輸出     │
│ ┌──────┐     ┌───────────────┬───────────────┐                                         │
│ │📄     │     │ 不加 HP (base)│ 加 HP (A1)    │   (示意)       (示意)        (示意)       │
│ │SNV ref│ ──▶ │  ○ 細胞       │  ○ 細胞       │ ─▶  ●A     ─▶  ●→●  🎲 ─▶  ●A 1.0       │
│ │ alt   │     │ ━━━━━━ HP1    │ ━━━━━━ HP1    │    ╱  ╲       挑一群       ╱  ╲         │
│ │1,000個│     │ ━━★━━━ HP2    │ ━━★━━━ HP2    │  ●B   ●C      移到別處   ●B   ●C        │
│ │ SNV   │     │ 用全部 read   │ 只用 HP2 read │  └─B+C≤A─┘    分數高才留  0.6  0.3        │
│ │+HP1/2 │     │ 預期 VAF      │ 預期 VAF      │  父 ≥ 子的和  ↻ 重複       分數最高      │
│ │(A1)   │     │ ＝CCF÷2       │ ＝CCF         │  才給分       4,000 次     的一棵樹      │
│ └──────┘     │ ┌───────────┐ │ ┌───────────┐ │                                         │
│              │ │分數 ╱╲     │ │ │分數  ╱╲    │ │                                         │
│              │ │   ╱  ╲    │ │ │    ╱  ╲   │ │                                         │
│              │ │  0 CCF 1  │ │ │  0 CCF 1  │ │                                         │
│              │ │較寬=較不準│ │ │較窄=較準  │ │                                         │
│              │ └───────────┘ │ └───────────┘ │                                         │
│              └───────────────┴───────────────┘                                         │
│   沿用            base 沿用 ｜ A1 新寫          沿用           沿用          沿用          │
│                                                                                        │
├────────────────────────────────────────────────────────────────────────────────────────┤
│ 圖例：★ somatic SNV　━ 藍 HP1／橘 HP2　● clone（一群 SNV）　🎲 隨機改樹　曲線＝示意     │
└────────────────────────────────────────────────────────────────────────────────────────┘
```

- 版面：主圖約佔 80%。① 和 ⑤ 窄，② 最寬（約 35%），因為 base／加 HP 的並排只在這一步。其他步驟不並排，因為兩版完全相同（C-5「並排架構圖」只放在有差異的地方）。
- 圖外文字：標題 37 字＋最下列「沿用／新寫」約 20 字，共約 60 字，在 80 字內。步驟標籤和圖例屬於圖。
- 數字：1,000 個 SNV（設定）；CCF 0–1 切成 101 格（講稿說，頁面只畫 0 和 1）；4,000 次（burn-in 1,000＋3,000，4 條 chain，記在 BRIEF）；節點 CCF 0.6、0.3 是「示意」值（E-3），不是實際結果。⑤ 的樹若改用同一個貫穿例子（E-1），數字要換成 BRIEF 指定的例子。
- 圖示：
  - 用 ICONS.md 已認可的：檔案（文件圖）、細胞（圓）、染色體／haplotype（橫條，HP1 藍、HP2 橘）、somatic SNV（紅星）、流程（箭頭）、隨機步驟（骰子，第 ④ 步改樹是隨機提議）、演化樹（節點圓＋連線）。
  - 新圖示，需使用者認可：
    1. 「每個 SNV 在 CCF 0–1 上的分數曲線」。橫軸「CCF（0–1）」，縱軸「這組 read 數出現的機率（分數）」。ICONS.md「不要用」已列「沒有縱軸的分布曲線」，所以兩軸一定要標名稱。
    2. 「父 ≥ 子的和」的括號。VISUAL_SPEC §1 有寫，但 ICONS.md 沒有收錄；而且「彩色括號表示包住／交叉」在「不要用」裡。替代畫法：改用 R4 Fig. 1C 的長條堆疊（父節點一條長條，B、C 兩段放在裡面）。請使用者二選一。
    3. 「↻ 重複」迴圈箭頭，表示第 ④ 步反覆做。也可以只寫「重複 4,000 次」，不加新圖示。
- 第 ② 步的曲線寬窄是〔推論〕：README §5 寫的是「A1 去掉另一條 HP 上一定是 ref 的 read，所以 CCF 估得較準」，是推論，不是實測。頁面標「示意」，講稿說「這是我們的推論」（S-6）。

### 要先決定的地方（給使用者）

1. 第 ③ 步用括號，或用長條堆疊（R4 Fig. 1C）？
2. 第 ② 步的曲線：用一個 SNV 的真實分數曲線（從 haploclone 輸出畫，標「實際結果」），或用示意曲線？用真實曲線比較有說服力，但要確認程式能輸出這一個 SNV 在 101 格上的分數。
3. A1 在「不知道 SNV 在哪條 HP」時，兩條 HP 各算一次取平均（README §5）。diplosim 沒有 HP0，所以 1,000 個 SNV 大多不會碰到這種情況。建議頁面不畫，記在 BRIEF。

## 4. 本次搜尋紀錄

- 網頁搜尋關鍵字：PhyClone Figure 1；PyClone-VI method overview cellular prevalence grid；Pairtree Figure 1 overview；Tarabichi practical guide pigeonhole；CONIPHER overview figure；PhyloWGS Figure 1。
- 看過原圖：R1、R2、R3（本機 PDF 轉成圖片）。只讀圖說：R4、R5、PhyloWGS、CONIPHER。
- 沒找到：專門畫「CCF 格點 likelihood」的已發表示意圖（範圍：上述搜尋與 PhyClone 正文、補充資料 S1–S9 的圖說）。
