# 參考構圖：評分規則頁（score）與結果頁（result）

日期：2026-11-20。用途：`OUTLINE_v1.md` 第 4 頁（score）、第 5 頁（result）的 F-1 參考圖片。
讀過的規則：`report_rule.md` F-1、F-2、F-4、V-1、V-2；`ICONS.md`；`BIO_DRAWING_RULES.md` C 節。

## 結論

- 找到 5 個已發表的圖。真值樹和預測樹並排畫的，只有 SMC-Het 2025 Fig. 1c 和 SMC-Het 2020 Fig. 2a–b。其他 benchmark 圖只畫指標的 boxplot 或點，不畫樹。
- 評分頁借 SMC-Het 2025 Fig. 1c：一欄真值、旁邊幾欄預測，每列一件要判的事。我們把「列」改成兩個判斷（clone 數、樹形），格子裡放 ✓／✗。
- 結果頁借 SMC-Het 2025 Extended Data Fig. 6a 的「一格＝一個 {腫瘤, 方法}」方格，加上 TRACERx Extended Data Fig. 4e 的「一點＝一個模擬資料集」與「按條件分欄」。
- 在本次搜尋的 5 篇裡，沒看到「整棵樹完全對」的二元方格圖。這幾篇都用連續分數（AD F-score、pair 關係準確率、JS divergence）。我們的二元判斷是自己的設計，頁上不要寫成沿用文獻。〔推論〕

---

## 參考 1：SMC-Het 2025，Fig. 1c（真值與預測並排）★ 評分頁主參考

- **來源：** Salcedo et al., "Crowd-sourced benchmarking of single-sample tumor subclonal reconstruction", *Nature Biotechnology* 43:581–592 (2025), Fig. 1b–c。https://pmc.ncbi.nlm.nih.gov/articles/PMC11994449/ 〔論文，圖說原文經 Europe PMC 全文 XML 核對〕
- **構圖：** 圖說原文："For each simulated tumor, its tree topology is shown on top of the truth (column 1) and two example methods predictions (columns 2 and 3) for each subchallenge (rows)." 也就是：第 1 欄真值、第 2–3 欄兩個方法的預測；每列一個子挑戰（sc1 組成、sc2 SNV 分群、sc3 樹）。Fig. 1b 把 51 顆模擬腫瘤的參數畫成分布，其中一格就是 "linear versus branching topologies"。
- **可借用：**
  - 「真值一欄＋重建一欄，同列比同一件事」的格線版面（也符合 F-4：基準在左）。
  - 每列一個判斷項目：我們只有 2 列（① clone 數、② 樹形）。
  - Fig. 1b 把樹形分成「linear／branching」兩類：文獻也用這兩類，可在講稿說「SMC-Het 也這樣分」。
- **不適合：** 原圖有 sc1、sc2 的 CCF、SNV 分群列，我們刻意不看 SNV 分到哪群，這些列不借。原圖沒有 ✓／✗，只畫樹，要靠讀者自己比。

## 參考 2：SMC-Het 2020（DREAM），Fig. 2a–b（錯誤情境示意）

- **來源：** Salcedo et al., "A community effort to create standards for evaluating tumor subclonal reconstruction", *Nature Biotechnology* 38:97–107 (2020), Fig. 2a–b。https://pmc.ncbi.nlm.nih.gov/articles/PMC6956735/ 〔論文，圖說核對〕
- **構圖：** 30 種樹形，每種衍生 7–8 個 "mistake scenarios"（錯誤情境，例如把兩群併成一群、把子節點掛錯父節點）。Fig. 2b 畫一棵真值樹和 6 個錯誤情境，旁邊列 4 位專家與 2 個指標給的排名。
- **可借用：** 「一棵真值樹 → 幾種典型錯法」的示意方式。評分頁可以畫三個例子：全對、少一群、群數對但樹形錯，對應 OUTLINE 第 4 頁的需求。
- **不適合：** 原圖重點是「指標排名和專家排名一不一致」，有排名數字表；我們不需要排名，只需要 ✓／✗。

## 參考 3：SMC-Het 2025，Extended Data Fig. 6a 與 Fig. 9b（每格一個樣本的方格圖）★ 結果頁主參考

- **來源：** 同參考 1，Extended Data Fig. 6a、Extended Data Fig. 9b。〔論文，圖說核對〕
- **構圖：**
  - ED Fig. 6a："Error in subclone number estimation for each algorithm on each tumour (center)"：中間是方格，一格＝一個 {演算法, 腫瘤}，顏色＝群數估錯多少；上方附每顆腫瘤的深度（NRPCC）。
  - ED Fig. 9b：方格顯示 "the proportion of algorithms that correctly, over- or under-estimate the number of subclones"，即把群數結果分成「剛好／多估／少估」三類。
- **可借用：**
  - 一格＝一棵樹的方格；兩個方法（base、加 HP）各一塊，左右並排。
  - 群數結果分「剛好／多／少」三類：我們的 ✗ 可以再寫「少 1 群」或「多 1 群」，比只寫 ✗ 有資訊。
- **不適合：** 原圖用連續色階表示誤差大小，沒有 ✓／✗，也沒有分組標籤；F-4 要求結果不能只靠顏色，所以格子裡要放 ✓／✗ 或文字。

## 參考 4：TRACERx 421（CONIPHER），Extended Data Fig. 4e（一點＝一個模擬資料集，按條件分欄）

- **來源：** Frankell et al., "The evolution of lung cancer and impact of subclonal selection in TRACERx", *Nature* 616:525–533 (2023), Extended Data Fig. 4。https://pmc.ncbi.nlm.nih.gov/articles/PMC10115649/ 〔論文，圖說核對〕。同一組 150 顆模擬腫瘤的比較也在 CONIPHER 論文 Grigoriadis et al., *Nature Protocols* 19:159–183 (2024), Fig. 2（https://doi.org/10.1038/s41596-023-00913-9，作者接受稿 https://discovery.ucl.ac.uk/10184439/）。
- **構圖：** a–d 是模擬流程（樹形 → 每條邊的事件 → 多個樣本 → 定序資料）。e 每列一個指標（成功跑完數、ARI、presence precision、ancestral relationship accuracy），每欄一組條件（2–3、4–7、>7 個樣本），"Every dot refers to a different simulated dataset"。第一列用實心／斜線／條紋區分成功、失敗、逾時。
- **可借用：**
  - 「按條件分欄」：我們按真值樹形分「直線」「分支」兩區。
  - 「一點＝一個模擬資料集」：每棵樹都看得到，不藏在平均數裡。
  - 成功／失敗用填色以外的花紋區分：可用 ✓／✗ 加上斜線底（F-4「基準沒有的東西用斜線底」）。
  - a–d 的流程縮圖可對應我們第 2 頁 sim-steps，不必在評分頁重畫。
- **不適合：** 最後一列 "ancestral relationship accuracy" 是 SNV pair 指標，第二列是 ARI；這正是我們不用的指標（11-14 使用者決定）。只借版面，不借指標。

## 參考 5：DiNardo et al. 2020，Fig. 2–3（兩棵樹怎麼比）

- **來源：** DiNardo, Tomlinson, Ritz, Oesper, "Distance measures for tumor evolutionary trees", *Bioinformatics* 36:2090–2097 (2020), Fig. 2–3。https://pmc.ncbi.nlm.nih.gov/articles/PMC7141873/ 〔論文，圖說核對〕
- **構圖：** Fig. 2A 畫一對 10 個 clone 的樹，B、C 示範兩種距離怎麼算；Fig. 3A 把「只換標籤」、3B 把「只動一個葉子位置」的樹畫在點圖上方，顯示每種改動讓距離變多少。
- **可借用：** Fig. 3 把「標籤不同、形狀相同」和「形狀不同」分開示範。我們的規則「不看 clone 編號」可以畫成：兩棵形狀相同但編號不同的樹，判 ✓。
- **不適合：** 10 個 clone 的樹太複雜；距離是連續值。我們 3 群只有兩種形狀，不需要距離。
- 備註：任務提到的 Kulman & El-Kebir 樹距離圖，用 WebSearch「Kulman El-Kebir 2023 comparing tumor trees distance measures figure」沒找到原文，所以改用這篇。Pairtree（Wintersinger 2022，PMC9780082）的 Fig. 3 只有成功率長條、VAF loss 與 relationship error boxplot，不畫樹；PhyClone 預印本（bioRxiv 10.1101/2024.08.14.607069）模擬圖只有 V-measure 與 AD F-score，只有 Fig. 6（真實 HGSOC）把真值樹與各方法的樹並排。這兩篇只當背景，不列為主參考。

---

## 草圖 A：評分規則頁（score）

這張圖要讓人看懂：每次重建只判兩件事，clone 數一樣、有根樹形狀一樣；兩件都對才算完整重建。

借用：版面借參考 1（真值一欄＋重建一欄，同列比同一件事）；三個例子借參考 2（錯誤情境）；「編號不同仍算對」借參考 5。

```
┌──────────────────────────────────────────────────────────────────────────────┐
│ 評分：每次重建只判兩件事                                                    │
├──────────────────────────────────────────────────────────────────────────────┤
│            真值樹（模擬）   │ 例 1 全對        │ 例 2 少一群     │ 例 3 形狀錯 │
│                             │                  │                 │             │
│ 樹         ●根             │   ●根            │   ●根           │   ●根       │
│            │               │   │              │   │             │  ╱ ╲        │
│            ●A 60%          │   ●X 58%         │   ●A+B         │ ●X  ●Y      │
│            │               │   │              │  (半邊兩色)     │             │
│            ●B 30%          │   ●Y 31%         │                 │             │
│            直線 3 群        │ 編號不同也算對   │                 │             │
├────────────────────────────┼──────────────────┼─────────────────┼─────────────┤
│ ① clone 數                 │ 3 群  ✓          │ 2 群  ✗ 少 1 群 │ 3 群  ✓     │
│ ② 有根樹形狀               │ 直線  ✓          │  —（不判）      │ 分支  ✗     │
├────────────────────────────┼──────────────────┼─────────────────┼─────────────┤
│ 完整重建                   │ ✓ 成功           │ ✗               │ ✗           │
└──────────────────────────────────────────────────────────────────────────────┘
 右下角小框：3 群只有兩種形狀 ●─●─●（直線）、●<●●（分支）
            → 群數對時，形狀猜對機率高（限制）
 頁底一行：不看每個 SNV 分到哪群；不用 pair accuracy、ARI。
```

- 文字（圖外）：標題 + 頁底兩行，約 55 字。
- 圖示：演化樹（ICONS「演化樹」，節點標名稱與 CCF，照 C 節）；✓／✗ 加文字（ICONS「通過／不通過」）；「兩群被併成一群」半邊兩色圓（ICONS 已認可，例 2 用）。
- 數字：真值 3 群（含根？見下「待確認」）；CCF 例值 60%／30% 只是示意，要換成實際某棵樹的值。
- C 節對照：C-1／C-3 要求真值樹與軟體輸出樹「依 HP1、HP2 分成兩棵並排」。這一頁判的是 clone 樹形，不是 SNV 落在哪條 HP，所以不分 HP 畫。這是偏離 C 節的地方，草圖要請使用者確認。
- 例 2 的 ② 寫「不判」還是「✗」要選一種：群數錯時形狀無法比，建議寫「—（群數錯就不比形狀）」。

## 草圖 B：結果頁（result）

這張圖要讓人看懂：20 棵真值樹、每棵 2 個 seed，加 HP 之後完整重建的次數有沒有變多，直線樹和分支樹分開看。

借用：一格一棵樹的方格與左右兩塊借參考 3；按條件分組、每個資料集都看得到借參考 4。

```
┌──────────────────────────────────────────────────────────────────────────────┐
│ 結果：40 次重建（20 棵樹 × 2 seed）完整重建幾次                              │
├─────────────────────────────────────┬────────────────────────────────────────┤
│ base（不用 HP）                      │ 加 HP                                  │
│                                      │                                        │
│ 直線樹（n₁ 棵）                      │ 直線樹（n₁ 棵）                        │
│ ┌──┬──┬──┬──┬──┬──┬──┬──┬──┬──┐     │ ┌──┬──┬──┬──┬──┬──┬──┬──┬──┬──┐       │
│ │✓✓│✓✗│✓✓│…│  │  │  │  │  │  │     │ │✓✓│✓✓│✓✓│…│  │  │  │  │  │  │       │
│ └──┴──┴──┴──┴──┴──┴──┴──┴──┴──┘     │ └──┴──┴──┴──┴──┴──┴──┴──┴──┴──┘       │
│  樹 1  2  3 …                        │  樹 1  2  3 …（同一順序）              │
│ 完整重建 a / 2n₁ 次                  │ 完整重建 a' / 2n₁ 次                   │
│                                      │                                        │
│ 分支樹（n₂ 棵）                      │ 分支樹（n₂ 棵）                        │
│ ┌──┬──┬──┬──┬──┬──┬──┬──┬──┬──┐     │ ┌──┬──┬──┬──┬──┬──┬──┬──┬──┬──┐       │
│ │✗✗│✓✗│…│  │  │  │  │  │  │  │     │ │✓✗│✓✓│…│  │  │  │  │  │  │  │       │
│ └──┴──┴──┴──┴──┴──┴──┴──┴──┴──┘     │ └──┴──┴──┴──┴──┴──┴──┴──┴──┴──┘       │
│ 完整重建 b / 2n₂ 次                  │ 完整重建 b' / 2n₂ 次                   │
├─────────────────────────────────────┴────────────────────────────────────────┤
│ 圖例：一格＝一棵真值樹，左半＝seed 1、右半＝seed 2                           │
│       ✓ 完整重建（群數＋形狀都對）  ✗少1群 / ✗多1群 / ✗形狀錯（寫在格內小字） │
│ 兩邊合計：base X / 40 次  →  加 HP Y / 40 次                                │
└──────────────────────────────────────────────────────────────────────────────┘
```

- 文字（圖外）：標題 + 合計一行，約 40 字；圖例屬於圖（F-2）。
- 左右兩塊的樹順序相同，同一格上下對齊就是同一棵樹（F-4：同一列放同一件事，基準在左）。
- ✗ 不只靠顏色：格內寫錯在哪（少 1 群／多 1 群／形狀錯），借參考 3 ED Fig. 9b 的「剛好／多估／少估」。
- n₁、n₂、a、b、X、Y 都是待填的實際數字。OUTLINE 第 2 頁寫樹形隨機抽（直線 68%／分支 32%），所以 20 棵裡兩組棵數不一定相等；方格寬度照實際棵數排，不要補空格。〔推論，數字待從 lab_report 讀〕
- 圖示：
  - ✓／✗ 加文字：ICONS 已認可。
  - **「一格＝一棵樹、左右半格＝兩個 seed」的方格：新圖示，需使用者認可。** 最接近的已認可圖示是「幾株帶同一個 SNV：一列 8 格，一格＝一株」，但意思不同，要另提。
  - 每區標題旁可放一棵小樹（直線／分支）當分組標記：用 ICONS「演化樹」。

## 兩種草圖都要使用者確認的點

1. 評分頁不分 HP1／HP2 畫樹，偏離 `BIO_DRAWING_RULES.md` C-1、C-3；理由是這頁判的是 clone 樹形。
2. 「真值 3 群」是否含根節點（正常細胞或最早的 clone）：OUTLINE 第 2 頁寫「3 個腫瘤 clone（不含正常細胞）」，畫樹時根要不要算一群，要和 lab_report §3 的定義一致（P6）。
3. 結果頁方格是新圖示（見上）。
4. 群數錯時，② 形狀寫「—（不比）」還是「✗」。

## 來源清單

- Salcedo et al. 2025, *Nat Biotechnol* 43:581：https://pmc.ncbi.nlm.nih.gov/articles/PMC11994449/
- Salcedo et al. 2020, *Nat Biotechnol* 38:97：https://pmc.ncbi.nlm.nih.gov/articles/PMC6956735/
- Frankell et al. 2023, *Nature* 616:525（Extended Data Fig. 4）：https://pmc.ncbi.nlm.nih.gov/articles/PMC10115649/
- Grigoriadis et al. 2024, *Nat Protoc* 19:159（Fig. 2）：https://doi.org/10.1038/s41596-023-00913-9、https://discovery.ucl.ac.uk/10184439/
- DiNardo et al. 2020, *Bioinformatics* 36:2090：https://pmc.ncbi.nlm.nih.gov/articles/PMC7141873/
- 背景（未採用為主參考）：Wintersinger et al. 2022, *Blood Cancer Discov* 3:208（https://pmc.ncbi.nlm.nih.gov/articles/PMC9780082/）；PhyClone 預印本（https://www.biorxiv.org/content/10.1101/2024.08.14.607069v1）

圖說核對方式：Europe PMC REST `fullTextXML` 取全文，抽 `<fig>` 圖說；CONIPHER 用作者接受稿 PDF 以 pdftotext 抽圖說。本次沒有看原圖影像，構圖描述依圖說文字；用前建議開原圖確認版面。〔L3〕
