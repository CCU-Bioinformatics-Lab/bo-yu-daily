# M36 SCARLET（Satas, Zaccaria, Mon, Raphael；Cell Systems 2020）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（PMC 作者稿）。補充資料沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（50 組）；真實資料（大腸癌 CRC2 單細胞 panel）沒有真值，只和已發表的 SCITE 樹比是否符合拷貝數。讀長：無關（輸入每顆細胞每個 SNV 的讀數）。輸入：單細胞 SNV 讀數＋每顆細胞的拷貝數 profile＋一棵拷貝數樹＋「哪些位點允許 SNV 消失」清單。單樣本：不適用（純單細胞）。程式：公開（`raphael-group/scarlet`）。〔論文〕[L.6、L.15、L.127]
- 方法：**loss-supported phylogeny**：SNV 只能在拷貝數下降（缺失或 LOH）的地方消失，其他地方照 ISA。先有拷貝數樹，再用 SNV 把它細分。〔論文〕[L.16、L.47]

## 方法〔論文〕

- 模型位置：ISA（不能消失）是 ℒ＝∅ 的特例；Dollo／finite sites（哪裡都能消失）是 ℒ＝全部的特例；SCARLET 用拷貝數決定中間的 ℒ。[L.16]
- 定義：對兩個拷貝數 profile c、c′，ℒ(c, c′)＝落在拷貝數下降區的 SNV 位點；邊上 SNV 從 1 變 0 只允許在 ℒ 裡。[L.42–44]
- 祖先細胞的拷貝數看不到，所以改解「細分問題」：給一棵拷貝數樹（多分岔），在每個拷貝數狀態內部用 SNV 長出完美系統樹。[L.45–48]
- 細分問題可拆成 k 個 Incomplete Directed Perfect Phylogeny 子問題 [L.57]；最大似然版是 NP-hard [L.109]。讀數模型處理 allelic dropout 與錯誤。[L.15]
- 拷貝數樹不知道時：列舉所有拷貝數樹，各跑一次取似然最高者。[L.20]

## 結果〔論文〕

- 模擬：50 棵樹、20 個 SNV、4 個拷貝數 profile、每棵 1–8 個 SNV 消失；100 顆細胞、深度 100×、ADO 0.15。[L.18、L.120–121]
  - 突變矩陣誤差與祖先關係誤差都贏 SCITE、SciΦ、SPhyR（k-Dollo）、SiFit（finite sites）；允許任意消失的方法沒有比 ISA 方法好，作者認為是「消失」和「偽陰」分不開。[L.19]
  - 拷貝數樹未知（列舉 16 棵）時，46／50 和給真樹的結果相同。[L.20]
  - SNV 到 100 個、profile 到 10 個，準確度不降，每組 < 3 分鐘。拷貝數分群錯時，「多切」比「少併」傷得多。[L.21]
- CRC2：原發 141 顆＋肝轉移 45 顆細胞、1000 基因 panel、36 個 SNV。[L.23]
  - 原 SCITE 樹有兩支轉移分支，代表一整組染色體缺失要獨立發生兩次。[L.23]
  - SCARLET：所有轉移細胞同一支，3 個 SNV 消失（FHIT、LRP1B、LINGO2），每個都有讀深下降支持 → 單次播種。[L.25]
  - 支持「消失」的檢定：10 Mb bin 讀深比，Wilcoxon p < 0.01。[L.124–125]

## 限制

- 〔論文〕要先給拷貝數樹，或列舉全部拷貝數樹；只適合 profile 數少的情形。[L.30]
- 〔論文〕拷貝數解析度低（10 Mb）時，小缺失偵測不到，ATP7B 無法判定。[L.27]
- 〔推論〕只有模擬真值；模型是單細胞的，不能直接用在 bulk。

## 對本研究的意義〔推論〕

- **問題 2（subclonal CN 讓分群多切）**：SCARLET 的核心是「拷貝數下降才准 SNV 變少」。換到 bulk：落在 subclonal 缺失／LOH 區的 SNV，CCF 看起來變小，很可能被誤開成新群。可以反過來用：一個新群如果幾乎全部 SNV 都落在同一段 subclonal CN 下降區，就先假設它是「同一群被 CN 削掉」，不是新 clone。long read 的 HP 層更直接：SNV 所在那條 HP 的深度下降，才准它的 hVAF 下降。
- HG008 已有對應證據：8 株中缺少的 SNV 多數落在該株的缺失區（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/mutation_loss.tsv`，2D6 缺失 26 個 SNV）。
- **問題 4**：SCARLET 用拷貝數樹當骨架、SNV 細分，等於多一組獨立約束；CRC2 例子裡拷貝數直接推翻了 SNV-only 的樹形 [L.23–25]。

## autoexp 可能方向

1. **問題 2：「CN 支持的併群」規則。** 做法：預先分群後，對每個候選群計算它的 SNV 落在 subclonal CN 下降段（HP 深度比下降）的比例；比例高、且把該段 SNV 用「CN 調整後的 m」重算後 CCF 和另一群一致，就併回去。規則一次定好，不反覆調門檻。需要：diplosim 開 subclonal CN 的批次（真值 CN 段）、haploclone 預先分群輸出。第一步試探：只用真值，數多切出來的群裡有多少比例的 SNV 落在 subclonal CN 段；若 > 80%，這條路值得做。
2. **問題 4：HG008 用拷貝數事件替兩個 subclone 排關係。** 做法：從 8 株的 `branch_cn_events.tsv` 找只在某支出現的 CN 事件，檢查它和 SNV 分支是否巢狀（loss-supported 的一致性），把不一致的樹形從相容集合刪掉。需要：既有 HG008 表格，不用新資料。第一步試探：列出兩個 subclone 各自專屬的 CN 事件，看是否有一個事件只能放在「分支」或只能放在「直線」。

## 相關

- [M04](../M04_pharming_2026/summary.md) Pharming：單細胞 SNV＋CNA 聯合樹，Dollo 式 SNV 消失，是 SCARLET 的後繼方向。
- [M37](../M37_conet_2022/summary.md) CONET：能產生 SCARLET 需要的單細胞拷貝數樹。
- [M38](../M38_paction_2022/summary.md) PACTION：同一群作者（Zaccaria），bulk 層級的 SNV 樹＋CN 樹整合。
- [M35](../M35_bscite_2019/summary.md) B-SCITE：SCARLET 指出它用 ISA、不處理 CN 造成的消失。[L.10]
- [B05](../B05_medicc2_2022/summary.md) MEDICC2：拷貝數演化樹，可當輸入的拷貝數樹來源。
