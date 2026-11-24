# 參考構圖：diplosim 五步產生樹和計數

用途：11-25 週報「模擬器五步」那一頁的主圖（report_rule.md F-1、F-2、F-5、F-6）。
搜尋日期：2026-11-20。工具：WebSearch、WebFetch（PMC 全文頁、UCL 作者稿 PDF）。

**限制（先讀）：** WebFetch 只能讀圖說文字，看不到圖片本身。下面的「構圖」是從圖說與內文推出來的〔推論〕，不是看圖的描述。畫成品前，請使用者或主 agent 打開連結截圖核對（F-1、記憶「Verify before drawing」）。

這一頁要讓人看懂：diplosim 用五個隨機步驟，從一棵樹走到每個 SNV 位置的 ref／alt 計數；輸出只有計數。

---

## 參考 1：PhyloWGS Figure 1（最接近「樹 → VAF」的故事線）

- **來源：** Deshwar et al. 2015, *Genome Biology* 16:35, "PhyloWGS: reconstructing subclonal composition and evolution from whole-genome sequencing of tumors"，Figure 1。https://pmc.ncbi.nlm.nih.gov/articles/PMC4359439
- **圖說〔論文〕：** "Tumor composition over time (i), the resulting distribution of variant allele frequencies (VAFs) (ii), the result of successful inference of the VAF clusters (iii), and the desired output of subclonal inference (iiii)."
- **構圖〔推論，依圖說〕：** 四格由左到右。(i) 細胞群隨時間演變：灰色正常細胞 A → 綠色腫瘤 B → 分出藍 C、黃 D（B 最後消失）。(ii) VAF 直方圖。(iii) 找到的群與中心 VAF。(iiii) 推回的樹。範例中所有突變都是二倍體區域的單一複本 SNV（論文寫 CCF＝2×VAF）。
- **可以借用：**
  - 「正常細胞當根、腫瘤 clone 從裡面長出來」的時間軸畫法 → 放在步驟①上方，說明根是正常細胞。
  - 每個 clone 一個顏色，顏色從樹一路帶到後面的計數。
  - 二倍體、單一複本的設定和 diplosim SNV-only 一樣，可以照它的簡化方式畫。
- **不適合借用：** (ii)–(iiii) 是「重建」的步驟（群集、推樹），屬於 haploclone，不屬於模擬器；這一頁不畫。VAF 直方圖要有縱軸名稱（ICONS.md「不要用」：沒有縱軸的分布曲線）。

## 參考 2：Tarabichi et al. 2021 Figure 1（「clone 比例 → reads → VAF → CCF」）

- **來源：** Tarabichi et al. 2021, *Nature Methods* 18:144–155, "A practical guide to cancer subclonal reconstruction from DNA sequencing"，Figure 1 "Standard workflow and input data for subclonal reconstruction"。https://pmc.ncbi.nlm.nih.gov/articles/PMC7867630
- **圖說〔論文〕：** (a) "a tumor containing two subclones at 50% (purple) and 25% (yellow) CCF, both descended from a common ancestral clone (100% CCF, black)"；(b) 從 aligned reads 找突變；(c) CNA 重建；(d) VAF 轉 CCF、分群、推樹。
- **構圖〔推論〕：** 左邊 (a) 一個 clone 結構示意（祖先黑、兩個子 clone 紫和黃，標 CCF 百分比）；右邊 (b)→(d) 一條工作流程。
- **可以借用：**
  - 每個 clone 旁直接標 CCF 數字（100%、50%、25%）→ 用在步驟④，示範「CCF＝自己＋後代」。
  - 「每個 clone 帶哪些突變」直接畫在細胞或 read 上 → 步驟②、③的產物。
- **不適合借用：** (b) 畫 aligned reads、(c) CNA。diplosim 不產生 read 也不模擬 CNA，畫 read 堆疊會讓人誤以為有 BAM。

## 參考 3：CNAsim Figure 1（模擬器五格「每步一格」）

- **來源：** Weiner & Bansal 2023, *Bioinformatics* 39(7):btad434, "CNAsim: improved simulation of single-cell copy number profiles and DNA-seq data from tumors"，Figure 1 "CNAsim features and key steps"。https://pmc.ncbi.nlm.nih.gov/articles/PMC10363024/
- **圖說〔論文〕：** (A) 先產生 cell lineage tree；(B) 根放 healthy diploid genome，沿枝加 CNA；(C) normal／pseudo-normal 細胞在根附近，tumor founder 之後分出 subclone；(D) focal CNA；(E) 葉端產生資料，上路是 CNP、下路是 reads。
- **構圖〔推論〕：** 五個標字母的格子，照步驟順序；同一棵樹貫穿 A–D，每格在樹上加一種東西；E 在葉端分出輸出。
- **可以借用：**
  - **同一棵樹貫穿各步，每步只在樹上多加一樣東西**（樹形 → 加 SNV → 加 HP → 加比例）。老師不必每格重新認一棵樹。
  - 根是正常二倍體細胞，和 diplosim 一致。
  - 最後一格「從樹走到資料」單獨一格，和前面分開。
- **不適合借用：** single-cell、CNA、reads 這三樣 diplosim 都沒有；E 的「下路產生 reads」不能照畫。

## 參考 4：Simpson 2024（smrest）Figure 1（HP1／HP2 上的 somatic SNV）

- **來源：** Simpson 2024, "Detecting Somatic Mutations Without Matched Normal Samples Using Long Reads"（bioRxiv 2024.02.26.582089），Figure 1。https://pmc.ncbi.nlm.nih.gov/articles/PMC10925087
- **圖說〔論文〕：** (a) 細胞譜系累積突變；(b) 腫瘤樣本是腫瘤和正常細胞的混合，突變只出現在部分 reads；(d) "If the haplotype of each read (H0, H1) can be determined using nearby heterozygous SNPs"，分三種情況：germline het SNP、somatic mutation、定序錯誤。
- **構圖〔推論〕：** 上排細胞譜系與樣本混合，下排 read 依 haplotype 分兩區。
- **可以借用：**
  - 「somatic SNV 只在一條 haplotype 上、只在部分細胞」的對比 → 步驟③：同一個 SNV 只落在 HP1 或 HP2 一條。
  - 樣本是正常＋腫瘤細胞混合的示意 → 提醒 alt 比例上限是 0.5（二倍體）。
- **不適合借用：** read 依 haplotype 分區、定序錯誤這一格。diplosim 不產生 read，也不模擬定序錯誤（N1、使用者 2026-11-06）。HP 用 F-3 配色（HP1 藍 `#2C5F9E`、HP2 橘 `#D9772B`），不用論文的顏色。

## 參考 5：CONIPHER Figure 1（只當「不要這樣畫」的對照）

- **來源：** Grigoriadis et al. 2024, *Nature Protocols* 19, "CONIPHER: a computational framework for scalable phylogenetic reconstruction with error correction"，Figure 1 "Overview of the CONIPHER clustering and tree building methods"。https://www.nature.com/articles/s41596-023-00913-9（作者稿 https://discovery.ucl.ac.uk/10184439/）
- **圖說〔論文，作者稿〕：** a. subclonal CN 校正；b. 依各 sample 有無分組；c. Dirichlet clustering；d. CN 後處理；e. 每群 PhyloCCF 長條圖與 95% CI，"Pie chart shading represents the mean CCF of that cluster in each sample"；f. 兩兩 Wilcoxon 檢定判斷能否嵌套。
- **構圖〔推論〕：** a–f 六格流程，多 sample。
- **可以借用：** 「圓餅陰影＝CCF」→ 步驟④可以把樹節點畫成部分塗色的圓，塗色比例＝CCF（需使用者認可，見下方新圖示）。
- **不適合借用：** 這是重建流程、多 sample、含 CN 校正；這一頁是模擬，不畫。PhyloCCF、Wilcoxon 都是黑話（F-5）。

## （補充）Pairtree Figure 1

- Wintersinger et al. 2022, *Blood Cancer Discovery* 3(3):208–219，Figure 1。https://pmc.ncbi.nlm.nih.gov/articles/PMC9780082
- 圖說〔論文〕："Each subpopulation emerges within the mass of its parent"；"Bar length indicates the subclonal frequency of each subpopulation and its descendants"。
- 可借：子 clone 畫在父 clone 裡面（套疊），長條長度＝自己＋後代 → 正好是「CCF＝自己＋後代」的視覺。ICONS.md 已有「一層套一層的細胞群（套疊橢圓）」可直接用。
- 注意：論文本文沒寫模擬資料怎麼產生（細節在補充與 `morrislab/pearsim`），這篇不能當「模擬流程圖」的參考，只借 CCF 畫法。

---

## 整合草圖（16:9）

借用：同一棵樹貫穿各步（參考 3 CNAsim）；根是正常細胞（參考 1 PhyloWGS、參考 3）；節點旁標 CCF、套疊表示「自己＋後代」（參考 2 Tarabichi、Pairtree）；SNV 只落在一條 HP（參考 4 smrest）；每步下方畫產物（F-5）；骰子與機率（F-6）。

```
┌──────────────────────────────────────────────────────────────────────────────┐
│ diplosim 五步：從一棵樹到每個位置的 ref／alt 計數                            │
│ 隨機規則：樹形 直線 68%／分支 32% ｜ HP1:HP2 = 1/2:1/2 ｜ 比例~Dirichlet(1,1,1)│
│          ｜ 深度~Poisson(60) ｜ alt~Binomial                                 │
├──────────────────────────────────────────────────────────────────────────────┤
│ ①樹形 🎲     ②放 SNV 🎲     ③選 HP 🎲     ④clone 比例 🎲    ⑤讀計數 🎲      │
│ ─────▶────────────▶─────────────▶─────────────▶──────────────▶             │
│                                                                              │
│  (N)正常      (N)            (N)            (N)              ┌──────────┐    │
│   │           │ ★×500 主幹   │              │                │位置 ref alt│  │
│  (A)         (A)            (A) ★→HP1 藍   (A) CCF 1.00     │ 1   31  27 │  │
│  / \  或 │   / \ ★×剩餘     / \            / \              │ 2   58   0 │  │
│ (B)(C)  (B)(B) (C) 隨機切段 (B) (C)       (B)  (C)           │ …    …   … │  │
│ 分支 32% │   ★…  ★…        HP1 ═══★═══   0.45  0.30         │ 1,000 列   │  │
│ 直線 68%(C)                 HP2 ═══════   ◎套疊=自己+後代    └──────────┘    │
│                             (1/2 藍 1/2 橘)  🍰 生活比喻:     depth 60       │
│                                             一塊蛋糕切三份    alt 只來自帶   │
│                                                              SNV 那條 HP     │
│ 產物：         產物：         產物：         產物：           產物：         │
│ 3 clone 的樹   1,000 個 SNV   每個 SNV 的 HP 每 clone CCF    計數表（檔案）   │
│                在哪條枝                                       沒有 read／BAM  │
├──────────────────────────────────────────────────────────────────────────────┤
│ 真值（樹、SNV 所在枝、HP、CCF）全部保留，給 haploclone 重建後比對。          │
└──────────────────────────────────────────────────────────────────────────────┘
```

**版面配置：** 頂部一列隨機規則（F-6）；中間五欄等寬（約佔 80%），每欄上面步驟名加骰子，中間是同一棵 4 節點樹逐步加東西，底下一行「產物」；最下面一行結論。

**圖外文字（約 60 字）：** 標題（約 20 字）、底部結論（約 35 字）。隨機規則列與每欄標籤屬於圖（F-2）。

**會用到的圖示：**

| 圖示 | 狀態 |
|---|---|
| 細胞（圓）、演化樹（節點圓＋連線，標名稱與 CCF） | ICONS.md 已認可 |
| 紅星（SNV，標個數） | ICONS.md 已認可 |
| 染色體橫條 HP1／HP2（F-3 配色） | ICONS.md 已認可 |
| 骰子（標機率，上下式分數） | ICONS.md 已認可 |
| 檔案（文件圖，計數表） | ICONS.md 已認可 |
| 流程箭頭 | ICONS.md 已認可 |
| 一層套一層的細胞群（套疊橢圓，示範 CCF＝自己＋後代） | ICONS.md 已認可 |
| 蛋糕切三份（Dirichlet 生活比喻，F-6 要求） | **新圖示，需使用者認可** |
| 節點部分塗色＝CCF（借 CONIPHER 圓餅陰影） | **新圖示，需使用者認可**；不認可就只在節點旁寫數字 |

**會用到的數字：** 3 個 clone＋正常根；直線 68%／分支 32%；1,000 個 SNV、主幹 500；HP 1/2:1/2；Dirichlet(1,1,1)；深度 Poisson(60)；範例 CCF（0.45、0.30 只是示意值，畫成品時換成一次實際模擬的值並註明 seed）。

**待確認〔推論〕：**
1. 68%／32% 是委託方給的比例；畫之前到 `diplosim/` 程式核對來源（`檔案:行號`）。
2. 步驟①要畫一種樹形還是兩種並排：上圖兩種都畫在第①欄；若太擠，另一版是只畫分支，在骰子旁寫「直線 68%」。這兩種版面請使用者選（F-1）。
3. 步驟⑤的範例計數（31／27、58／0）是示意，成品要換成實際輸出的前幾列。
