# M38 PACTION（Sashittal, Zaccaria, El-Kebir；Algorithms Mol Biol 2022；會議版 WABI 2021）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號：第 1–114 行是期刊版，第 118 行起是 WABI 2021 會議版（"Parsimonious Clone Tree Reconciliation in Cancer"，問題名 PCR／PCTR，內容與期刊版的 PCI／PCTI 相同方向、模擬設定相同 [L.835–841]）。下面引用以期刊版為主。Additional file 1 沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（隨機樹＋Dirichlet 比例＋雜訊 h）；真實資料（10 位轉移性攝護腺癌、49 份樣本）沒有真值，只和原論文手工標 CNA 的樹比。讀長：無關（輸入是其他工具推好的 clone 比例與樹）。輸入：SNV clone 的比例 U1 與樹 T1、CNA clone 的比例 U2 與樹 T2。單樣本：可以跑（m＝1 有測），但解最多。程式：公開（`elkebir-group/paction`，MILP 用 Gurobi）。〔論文〕[L.18、L.81、L.94、L.101]
- 方法：SNV 分出的 clone 和 CNA 分出的 clone 是同一群細胞的兩種切法；真 clone 是兩者的配對 (i, j)。在「整合樹同時是 T1 和 T2 的細分」的限制下，找比例修正量（L1）最小的配對與樹。〔論文〕[L.27、L.39–43]

## 方法〔論文〕

- PCI（只有比例）：找最少的配對 Π ⊆ Π1×Π2，使配對比例加總回 U1、U2；n1·n2 是上界，max(支持數) 是下界；固定 Π 時判斷可行是最大流問題。[L.32–34、L.48–52]
- PCTI（加樹）：整合樹 T 的每條邊只能改 SNV 狀態或 CNA 狀態其中一個，所以 clone 數固定為 n1＋n2−1；目標是最小化 U1、U2 的 L1 修正量。[L.39–43、L.69–73]
- 兩個問題在只有 1 份樣本時都是 NP-hard（由 3-partition 歸約）。[L.54、L.76]
- 兩個 MILP，變數 O(n1·n2·m)，Gurobi 9.1 求解。[L.81–87]

## 結果〔論文〕

- 模擬 360 組：n1、n2 ∈ {3, 5, 8}，樣本 m ∈ {1, 2, 5}，雜訊 h ∈ {0, 0.05, 0.1, 0.15}，每組合 10 個。[L.94]
  - clone recall：PCTI 高於 PCI，樣本越多越高；m＝5、h ≤ 0.05 時 PCTI recall 中位數 1。[L.95]
  - 樹距離：m＝5、h ≤ 0.1 時親子距離中位數 0；樣本越少表現越差，因為**解的個數隨樣本數減少而變多**（Fig. 4e）。[L.97]
  - 時間：PCTI 中位數 0.77 秒。[L.98]
- 攝護腺癌：SNV 樹 5–16 個 clone、CNA 樹 4–8 個 clone、2–10 份樣本；CNA 樹沒給，就列舉所有二元樹，取修正量最小者（每人唯一）。[L.102]
  - 10 人中 9 人（A29 以外）兩種 clone 比例不修正就整合不起來；SNV 和 CNA 兩邊都要修正，不能固定一邊。[L.103]
  - A12：整合樹 12 個 clone，多出原論文沒有的分支 [L.105]；A10：17 個 clone，顯示 subclonal CNA 發生在同一條邊上的 SNV 群之前。[L.107]
- 未來方向：用 SPRUCE 列舉所有解、輸入一組候選樹而不是一棵、加入比例的機率模型。[L.112]

## 限制

- 〔論文〕輸入樹與比例視為給定；不確定性只靠 L1 修正吸收。[L.112]
- 〔論文〕單樣本時解很多。[L.97]
- 〔推論〕需要 Gurobi 授權；本機沒有 gurobipy，但 scipy 1.15 的 `scipy.optimize.milp`（HiGHS）可重寫這個規模的 MILP。

## 對本研究的意義〔推論〕

- **問題 2（subclonal CN 讓分群多切／少切）**：PACTION 給的是另一種分工：**不要把 subclonal CN 塞進 SNV 分群**。SNV 群只用拷貝數 1 的 HP 上的 SNV 估（haploclone 已經這樣做），CN clone 另外由各段 HP 深度比估出細胞比例，最後用 PCTI 把兩者整合；CN 區的 SNV 再依整合樹分派 m。整數 CN 與小數 CN 都失敗，正是因為一個 SNV 群和一段 CN 的關係被當成固定輸入。
- **問題 4（相容集合大）**：CN clone 樹是 SNV 之外的第二組約束，可刪掉一部分 sum rule 相容的樹形；但論文本身顯示 m＝1 時解仍多 [L.97]，效果要實測。
- HG008：8 株已有 SNV 分支與 CN 事件表（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/branch_cn_events.tsv`），可以直接當 PACTION 的兩組輸入。

## autoexp 可能方向

1. **問題 2：SNV 群與 CN 段分開估，再用 PCTI 整合。** 做法：預先分群只用 1+1 區（或拷貝數 1 的 HP）的 SNV；每段 subclonal CN 由 HP 深度比估細胞比例，相同比例的段併成 CN clone；兩者跑 PCTI（單樣本）；CN 區 SNV 依整合樹指派。需要：用 `scipy.optimize.milp` 重寫 PCTI（n1、n2 ≤ 8，規模小）、diplosim 開 subclonal CN 的批次。第一步試探：用真值 SNV clone CCF 和真值 CN 段比例（加 ±0.03 雜訊）跑 PCTI，數整合出的 clone 數與真值相同的比例；這是不受分群誤差影響的上限。
2. **問題 4：CN clone 樹能刪掉多少相容樹形。** 做法：對 autoexp 相容集合（`autoexp/20261208/feasible_trees.py`）裡每棵 SNV 樹，問是否存在 J＝0（或 J ≤ 雜訊）的 PCTI 解；不存在就刪。需要：同上的 MILP、模擬真值 CN 樹。第一步試探：5 clone、相容集合 ≥ 3 棵的模擬樹，看加 CN 約束後平均集合大小從多少降到多少。

## 相關

- [M09](../M09_spruce_2016/summary.md) SPRUCE：誤差為 0 的 PCTI 等於 SPRUCE 的多狀態完美系統樹特例；論文用 SPRUCE 數解的個數。[L.74、L.97]
- [M36](../M36_scarlet_2020/summary.md) SCARLET：同作者群（Zaccaria），單細胞層級的 SNV＋CN 整合。
- [M37](../M37_conet_2022/summary.md) CONET：產生 CN 樹的單細胞方法。
- [M05](../M05_tusv_ext_2022/summary.md) TUSV-ext：bulk 上 SNV、CNA、SV 一起推的方法〔推論〕：屬於 PACTION 說的「SNV＋CNA 聯合但難擴展」那一類 [L.17]，論文沒點名它。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：同一實驗室（El-Kebir），樣本少時解不唯一。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：SNV 樹的來源之一。
